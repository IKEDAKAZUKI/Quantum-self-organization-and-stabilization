// Exact Gillespie dynamics of bosonic dimers coupled to irreversible local
// environmental activation. All rates and couplings are time independent.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Fenwick {
    int n; std::vector<double> bit, val;
    explicit Fenwick(int n): n(n), bit(n+1,0), val(n,0) {}
    void set(int i,double v) {
        if(v<0 || !std::isfinite(v)) throw std::runtime_error("Invalid event rate");
        const double d=v-val[i]; val[i]=v;
        for(int j=i+1;j<=n;j+=j&-j) bit[j]+=d;
    }
    double total() const { double a=0;for(int j=n;j;j-=j&-j)a+=bit[j];return a; }
    int choose(double v) const {
        int i=0,k=1;while(2*k<=n)k*=2;
        for(;k;k/=2) {int j=i+k;if(j<=n && bit[j]<=v) {i=j;v-=bit[j];}}
        return std::min(i,n-1);
    }
};


// Read-only relative-entropy instrumentation. No method below changes a
// physical event rate, configuration, or pseudo-random generator state.
struct EntropyWindow {
    int id,kind; double start,end;
    std::array<double,10> rf{}, kf{};
    double rc=0,rz=0,kc=0,kz=0;
    std::vector<int8_t> n0,s0,h0;
    std::vector<double> fc,ec,ez,lambda,loglambda;
    EntropyWindow(int id,int kind,double start,double end):id(id),kind(kind),start(start),end(end){}
};

int main(int argc,char**argv) {
 try {
    if(argc!=3) throw std::runtime_error("Usage: autonomous_jump CONFIG OUTPUT_PREFIX");
    const auto cfg=std::filesystem::absolute(argv[1]);
    std::ifstream input(cfg); if(!input)throw std::runtime_error("Cannot read configuration");
    const std::set<std::string> allowed={"nx","ny","eps","U","delta","D2","D4","zeta","nu","b","c","r","eta","leak","repair","Db","smooth","Dcl","disorder","T","save","seed","disseed","init","gamma","beta","activity_scale","classical_efficiency","quantum_enabled","environment_initial","m0","verify_every"};
    std::map<std::string,std::string> p;std::string line;
    while(std::getline(input,line)) {
        std::istringstream row(line);std::string key,value;
        if(!(row>>key)||key[0]=='#')continue;
        std::getline(row>>std::ws,value);
        if(!allowed.count(key)||value.empty()||p.count(key))throw std::runtime_error("Invalid/duplicate key: "+key);
        p[key]=value;
    }
    auto get=[&](const std::string& k,double def){if(!p.count(k))return def;size_t used;double v=std::stod(p.at(k),&used);if(used!=p.at(k).size()||!std::isfinite(v))throw std::runtime_error("Invalid value: "+k);return v;};
    auto integer=[&](const std::string& k,int def){double v=get(k,def);if(v!=std::round(v)||v<0||v>1000000000)throw std::runtime_error("Invalid integer: "+k);return int(v);};
    auto seed_value=[&](const std::string& k){if(!p.count(k))throw std::runtime_error("Missing "+k);size_t j;auto v=std::stoull(p.at(k),&j);if(j!=p.at(k).size()||p.at(k)[0]=='-')throw std::runtime_error("Invalid seed");return v;};
    const int nx=integer("nx",48),ny=integer("ny",56),M=nx*ny;
    const bool quantum=integer("quantum_enabled",1)!=0;
    const int initial_h=integer("environment_initial",0);
    const double eps=get("eps",.01),U=get("U",1),delta=get("delta",.3),D2=get("D2",1.6),D4=get("D4",1),zeta=get("zeta",0),nu=get("nu",0),b=get("b",1),c=get("c",.1),r=get("r",20),eta=get("eta",1),leak=get("leak",.0002),repair=get("repair",2),Db=get("Db",.00001),smooth=get("smooth",.002),Dcl=get("Dcl",.001),dis=get("disorder",.05),T=get("T",1200),save=get("save",5),gamma=get("gamma",.002),beta=get("beta",.08),scale=get("activity_scale",.10),eff=get("classical_efficiency",.91),m0=get("m0",0);
    if(nx<5||ny<5||M>1000000||eps<=0||U<=0||D4<=0||b<=0||delta<=0||smooth<=0||scale<=0||T<0||save<=0||dis<0||dis>=1||initial_h>1||std::abs(m0)>1)throw std::runtime_error("Invalid geometry or positive parameter");
    for(double x:{D2,zeta,c,r,eta,leak,repair,Db,Dcl,gamma,beta,eff})if(x<0)throw std::runtime_error("Negative rate");
    if(std::abs(U/eps-std::round(U/eps))>1e-8)throw std::runtime_error("U/eps must be integral");
    const int cap=std::lround(U/eps),verify_every=integer("verify_every",1000000);
    std::mt19937_64 rng(seed_value("seed")),drng(seed_value("disseed"));
    std::uniform_real_distribution<double> uniform(0,1);
    auto random=[&](){return std::max(uniform(rng),1e-300);};
    std::vector<int32_t> n(M); std::vector<int8_t> s(M),h(M,initial_h);
    std::vector<double> u(M),base(M),up(M),down(M),env_local(M),env_spread(M),dd(M),bx(M),by(M);
    std::vector<std::array<int,4>> nb(M);
    std::vector<std::array<int,13>> support(M);
    std::vector<std::array<double,13>> coeff(M);
    std::vector<std::array<double,4>> edge(M);
    if(!p.count("init"))throw std::runtime_error("Missing init");
    std::filesystem::path ip=p.at("init");if(ip.is_relative())ip=cfg.parent_path()/ip;
    std::ifstream ini(ip);if(!ini)throw std::runtime_error("Cannot read initial state");
    for(int i=0;i<M;i++) {
        int ns,ss;if(!(ini>>ns>>ss)||ns< -cap||ns>cap||(ss!=-1&&ss!=0&&ss!=1&&ss!=9))throw std::runtime_error("Invalid initial state");
        n[i]=ns;s[i]=ss==9?(random()<(1+m0)/2?1:-1):ss;
        if((!quantum||h[i])&&s[i]!=0)s[i]=1;
        u[i]=eps*(n[i]-(s[i]==0?.5:0));
        dd[i]=delta*(1+dis*(2*uniform(drng)-1));
        bx[i]=D2*(1+dis*(2*uniform(drng)-1));by[i]=D2*(1+dis*(2*uniform(drng)-1));
    }
    std::string extra;if(ini>>extra)throw std::runtime_error("Extra initialization entries");
    auto index=[&](int x,int y){return ((y%ny+ny)%ny)*nx+(x%nx+nx)%nx;};
    const int dx[13]={0,1,-1,0,0,1,1,-1,-1,2,-2,0,0};
    const int dy[13]={0,0,0,1,-1,1,-1,1,-1,0,0,2,-2};
    for(int i=0;i<M;i++) {
        int x=i%nx,y=i/nx;nb[i]={index(x+1,y),index(x-1,y),index(x,y+1),index(x,y-1)};
        edge[i]={bx[i],bx[index(x-1,y)],by[i],by[index(x,y-1)]};
        coeff[i]={dd[i]+20*D4+2*zeta-4*Dcl,-8*D4+Dcl,-8*D4+Dcl,-8*D4-zeta+Dcl,-8*D4-zeta+Dcl,2*D4,2*D4,2*D4,2*D4,D4,D4,D4,D4};
        for(int k=0;k<13;k++){support[i][k]=index(x+dx[k],y+dy[k]);base[i]+=coeff[i][k]*u[support[i][k]];}
    }

    std::vector<EntropyWindow> windows;
    windows.emplace_back(0,0,0,0.001);
    windows.emplace_back(1,0,0,0.002);
    windows.emplace_back(2,0,0,0.0050000000000000001);
    windows.emplace_back(3,0,0,0.01);
    windows.emplace_back(4,0,0,0.02);
    windows.emplace_back(5,0,0,0.050000000000000003);
    windows.emplace_back(6,0,0.024999999999999994,0.074999999999999997);
    windows.emplace_back(7,0,0.050000000000000003,0.10000000000000001);
    windows.emplace_back(8,0,0.099999999999999992,0.14999999999999999);
    windows.emplace_back(9,0,0.15000000000000002,0.20000000000000001);
    windows.emplace_back(10,0,0.25,0.29999999999999999);
    windows.emplace_back(11,0,0.45000000000000001,0.5);
    windows.emplace_back(12,0,0.69999999999999996,0.75);
    windows.emplace_back(13,0,0.94999999999999996,1);
    windows.emplace_back(14,0,0.90000000000000002,1);
    windows.emplace_back(15,0,0.80000000000000004,1);
    windows.emplace_back(16,0,1.45,1.5);
    windows.emplace_back(17,0,1.95,2);
    windows.emplace_back(18,0,2.9500000000000002,3);
    windows.emplace_back(19,0,4.9500000000000002,5);
    windows.emplace_back(20,1,0,5);
    windows.emplace_back(21,0,7.4500000000000002,7.5);
    windows.emplace_back(22,1,2.5,7.5);
    windows.emplace_back(23,0,9.9499999999999993,10);
    windows.emplace_back(24,0,9.9000000000000004,10);
    windows.emplace_back(25,0,9.8000000000000007,10);
    windows.emplace_back(26,1,5,10);
    windows.emplace_back(27,1,9,10);
    windows.emplace_back(28,1,0,10);
    windows.emplace_back(29,0,14.949999999999999,15);
    windows.emplace_back(30,1,10,15);
    windows.emplace_back(31,0,19.949999999999999,20);
    windows.emplace_back(32,1,15,20);
    windows.emplace_back(33,0,24.949999999999999,25);
    windows.emplace_back(34,1,20,25);
    windows.emplace_back(35,0,29.949999999999999,30);
    windows.emplace_back(36,1,25,30);
    windows.emplace_back(37,0,34.950000000000003,35);
    windows.emplace_back(38,1,30,35);
    windows.emplace_back(39,0,39.950000000000003,40);
    windows.emplace_back(40,1,35,40);
    windows.emplace_back(41,0,44.950000000000003,45);
    windows.emplace_back(42,1,40,45);
    windows.emplace_back(43,0,49.950000000000003,50);
    windows.emplace_back(44,0,49.899999999999999,50);
    windows.emplace_back(45,0,49.799999999999997,50);
    windows.emplace_back(46,1,45,50);
    windows.emplace_back(47,1,49,50);
    windows.emplace_back(48,1,40,50);
    windows.emplace_back(49,0,52.450000000000003,52.5);
    windows.emplace_back(50,1,47.5,52.5);
    windows.emplace_back(51,0,54.950000000000003,55);
    windows.emplace_back(52,1,50,55);
    windows.emplace_back(53,0,57.450000000000003,57.5);
    windows.emplace_back(54,1,52.5,57.5);
    windows.emplace_back(55,0,59.950000000000003,60);
    windows.emplace_back(56,1,55,60);
    windows.emplace_back(57,0,62.450000000000003,62.5);
    windows.emplace_back(58,1,57.5,62.5);
    windows.emplace_back(59,0,64.950000000000003,65);
    windows.emplace_back(60,1,60,65);
    windows.emplace_back(61,0,67.450000000000003,67.5);
    windows.emplace_back(62,1,62.5,67.5);
    windows.emplace_back(63,0,69.950000000000003,70);
    windows.emplace_back(64,1,65,70);
    windows.emplace_back(65,0,72.450000000000003,72.5);
    windows.emplace_back(66,1,67.5,72.5);
    windows.emplace_back(67,0,74.950000000000003,75);
    windows.emplace_back(68,1,70,75);
    windows.emplace_back(69,0,77.450000000000003,77.5);
    windows.emplace_back(70,1,72.5,77.5);
    windows.emplace_back(71,0,79.950000000000003,80);
    windows.emplace_back(72,1,75,80);
    windows.emplace_back(73,0,82.450000000000003,82.5);
    windows.emplace_back(74,1,77.5,82.5);
    windows.emplace_back(75,0,84.950000000000003,85);
    windows.emplace_back(76,1,80,85);
    windows.emplace_back(77,0,87.450000000000003,87.5);
    windows.emplace_back(78,1,82.5,87.5);
    windows.emplace_back(79,0,89.950000000000003,90);
    windows.emplace_back(80,1,85,90);
    windows.emplace_back(81,0,92.450000000000003,92.5);
    windows.emplace_back(82,1,87.5,92.5);
    windows.emplace_back(83,0,94.950000000000003,95);
    windows.emplace_back(84,1,90,95);
    windows.emplace_back(85,0,97.450000000000003,97.5);
    windows.emplace_back(86,1,92.5,97.5);
    windows.emplace_back(87,0,99.950000000000003,100);
    windows.emplace_back(88,0,99.900000000000006,100);
    windows.emplace_back(89,0,99.799999999999997,100);
    windows.emplace_back(90,1,95,100);
    windows.emplace_back(91,1,99,100);
    windows.emplace_back(92,1,90,100);
    windows.emplace_back(93,0,102.45,102.5);
    windows.emplace_back(94,1,97.5,102.5);
    windows.emplace_back(95,0,104.95,105);
    windows.emplace_back(96,1,100,105);
    windows.emplace_back(97,0,107.45,107.5);
    windows.emplace_back(98,1,102.5,107.5);
    windows.emplace_back(99,0,109.95,110);
    windows.emplace_back(100,1,105,110);
    windows.emplace_back(101,0,112.45,112.5);
    windows.emplace_back(102,1,107.5,112.5);
    windows.emplace_back(103,0,114.95,115);
    windows.emplace_back(104,1,110,115);
    windows.emplace_back(105,0,117.45,117.5);
    windows.emplace_back(106,1,112.5,117.5);
    windows.emplace_back(107,0,119.95,120);
    windows.emplace_back(108,1,115,120);
    windows.emplace_back(109,0,122.45,122.5);
    windows.emplace_back(110,1,117.5,122.5);
    windows.emplace_back(111,0,124.95,125);
    windows.emplace_back(112,1,120,125);
    windows.emplace_back(113,0,127.45,127.5);
    windows.emplace_back(114,1,122.5,127.5);
    windows.emplace_back(115,0,129.94999999999999,130);
    windows.emplace_back(116,1,125,130);
    windows.emplace_back(117,0,132.44999999999999,132.5);
    windows.emplace_back(118,1,127.5,132.5);
    windows.emplace_back(119,0,134.94999999999999,135);
    windows.emplace_back(120,1,130,135);
    windows.emplace_back(121,0,137.44999999999999,137.5);
    windows.emplace_back(122,1,132.5,137.5);
    windows.emplace_back(123,0,139.94999999999999,140);
    windows.emplace_back(124,1,135,140);
    windows.emplace_back(125,0,142.44999999999999,142.5);
    windows.emplace_back(126,1,137.5,142.5);
    windows.emplace_back(127,0,144.94999999999999,145);
    windows.emplace_back(128,1,140,145);
    windows.emplace_back(129,0,147.44999999999999,147.5);
    windows.emplace_back(130,1,142.5,147.5);
    windows.emplace_back(131,0,149.94999999999999,150);
    windows.emplace_back(132,0,149.90000000000001,150);
    windows.emplace_back(133,0,149.80000000000001,150);
    windows.emplace_back(134,1,145,150);
    windows.emplace_back(135,1,149,150);
    windows.emplace_back(136,1,140,150);
    windows.emplace_back(137,0,152.44999999999999,152.5);
    windows.emplace_back(138,1,147.5,152.5);
    windows.emplace_back(139,0,154.94999999999999,155);
    windows.emplace_back(140,1,150,155);
    windows.emplace_back(141,0,157.44999999999999,157.5);
    windows.emplace_back(142,1,152.5,157.5);
    windows.emplace_back(143,0,159.94999999999999,160);
    windows.emplace_back(144,1,155,160);
    windows.emplace_back(145,0,162.44999999999999,162.5);
    windows.emplace_back(146,1,157.5,162.5);
    windows.emplace_back(147,0,164.94999999999999,165);
    windows.emplace_back(148,1,160,165);
    windows.emplace_back(149,0,167.44999999999999,167.5);
    windows.emplace_back(150,1,162.5,167.5);
    windows.emplace_back(151,0,169.94999999999999,170);
    windows.emplace_back(152,1,165,170);
    windows.emplace_back(153,0,172.44999999999999,172.5);
    windows.emplace_back(154,1,167.5,172.5);
    windows.emplace_back(155,0,174.94999999999999,175);
    windows.emplace_back(156,1,170,175);
    windows.emplace_back(157,0,177.44999999999999,177.5);
    windows.emplace_back(158,1,172.5,177.5);
    windows.emplace_back(159,0,179.94999999999999,180);
    windows.emplace_back(160,1,175,180);
    windows.emplace_back(161,0,182.44999999999999,182.5);
    windows.emplace_back(162,1,177.5,182.5);
    windows.emplace_back(163,0,184.94999999999999,185);
    windows.emplace_back(164,1,180,185);
    windows.emplace_back(165,0,187.44999999999999,187.5);
    windows.emplace_back(166,1,182.5,187.5);
    windows.emplace_back(167,0,189.94999999999999,190);
    windows.emplace_back(168,1,185,190);
    windows.emplace_back(169,0,192.44999999999999,192.5);
    windows.emplace_back(170,1,187.5,192.5);
    windows.emplace_back(171,0,194.94999999999999,195);
    windows.emplace_back(172,1,190,195);
    windows.emplace_back(173,0,197.44999999999999,197.5);
    windows.emplace_back(174,1,192.5,197.5);
    windows.emplace_back(175,0,199.94999999999999,200);
    windows.emplace_back(176,0,199.90000000000001,200);
    windows.emplace_back(177,0,199.80000000000001,200);
    windows.emplace_back(178,1,195,200);
    windows.emplace_back(179,1,199,200);
    windows.emplace_back(180,1,190,200);
    windows.emplace_back(181,0,202.44999999999999,202.5);
    windows.emplace_back(182,1,197.5,202.5);
    windows.emplace_back(183,0,204.94999999999999,205);
    windows.emplace_back(184,1,200,205);
    windows.emplace_back(185,0,207.44999999999999,207.5);
    windows.emplace_back(186,1,202.5,207.5);
    windows.emplace_back(187,0,209.94999999999999,210);
    windows.emplace_back(188,1,205,210);
    windows.emplace_back(189,0,212.44999999999999,212.5);
    windows.emplace_back(190,1,207.5,212.5);
    windows.emplace_back(191,0,214.94999999999999,215);
    windows.emplace_back(192,1,210,215);
    windows.emplace_back(193,0,217.44999999999999,217.5);
    windows.emplace_back(194,1,212.5,217.5);
    windows.emplace_back(195,0,219.94999999999999,220);
    windows.emplace_back(196,1,215,220);
    windows.emplace_back(197,0,222.44999999999999,222.5);
    windows.emplace_back(198,1,217.5,222.5);
    windows.emplace_back(199,0,224.94999999999999,225);
    windows.emplace_back(200,1,220,225);
    windows.emplace_back(201,0,227.44999999999999,227.5);
    windows.emplace_back(202,1,222.5,227.5);
    windows.emplace_back(203,0,229.94999999999999,230);
    windows.emplace_back(204,1,225,230);
    windows.emplace_back(205,0,232.44999999999999,232.5);
    windows.emplace_back(206,1,227.5,232.5);
    windows.emplace_back(207,0,234.94999999999999,235);
    windows.emplace_back(208,1,230,235);
    windows.emplace_back(209,0,237.44999999999999,237.5);
    windows.emplace_back(210,1,232.5,237.5);
    windows.emplace_back(211,0,239.94999999999999,240);
    windows.emplace_back(212,1,235,240);
    windows.emplace_back(213,0,242.44999999999999,242.5);
    windows.emplace_back(214,1,237.5,242.5);
    windows.emplace_back(215,0,244.94999999999999,245);
    windows.emplace_back(216,1,240,245);
    windows.emplace_back(217,0,247.44999999999999,247.5);
    windows.emplace_back(218,1,242.5,247.5);
    windows.emplace_back(219,0,249.94999999999999,250);
    windows.emplace_back(220,1,245,250);
    windows.emplace_back(221,0,254.94999999999999,255);
    windows.emplace_back(222,1,250,255);
    windows.emplace_back(223,0,259.94999999999999,260);
    windows.emplace_back(224,1,255,260);
    windows.emplace_back(225,0,264.94999999999999,265);
    windows.emplace_back(226,1,260,265);
    windows.emplace_back(227,0,269.94999999999999,270);
    windows.emplace_back(228,1,265,270);
    windows.emplace_back(229,0,274.94999999999999,275);
    windows.emplace_back(230,1,270,275);
    windows.emplace_back(231,0,279.94999999999999,280);
    windows.emplace_back(232,1,275,280);
    windows.emplace_back(233,0,284.94999999999999,285);
    windows.emplace_back(234,1,280,285);
    windows.emplace_back(235,0,289.94999999999999,290);
    windows.emplace_back(236,1,285,290);
    windows.emplace_back(237,0,294.94999999999999,295);
    windows.emplace_back(238,1,290,295);
    windows.emplace_back(239,0,299.94999999999999,300);
    windows.emplace_back(240,1,295,300);
    windows.emplace_back(241,0,300,300.05000000000001);
    windows.emplace_back(242,0,299.94999999999999,300.05000000000001);
    windows.emplace_back(243,0,299.85000000000002,300.05000000000001);
    windows.emplace_back(244,1,295.05000000000001,300.05000000000001);
    windows.emplace_back(245,1,299.05000000000001,300.05000000000001);
    windows.emplace_back(246,1,290.05000000000001,300.05000000000001);
    windows.emplace_back(247,0,309.94999999999999,310);
    windows.emplace_back(248,1,305,310);
    windows.emplace_back(249,0,319.94999999999999,320);
    windows.emplace_back(250,1,315,320);
    windows.emplace_back(251,0,329.94999999999999,330);
    windows.emplace_back(252,1,325,330);
    windows.emplace_back(253,0,339.94999999999999,340);
    windows.emplace_back(254,1,335,340);
    windows.emplace_back(255,0,349.94999999999999,350);
    windows.emplace_back(256,1,345,350);
    windows.emplace_back(257,0,359.94999999999999,360);
    windows.emplace_back(258,1,355,360);
    windows.emplace_back(259,0,369.94999999999999,370);
    windows.emplace_back(260,1,365,370);
    windows.emplace_back(261,0,379.94999999999999,380);
    windows.emplace_back(262,1,375,380);
    windows.emplace_back(263,0,389.94999999999999,390);
    windows.emplace_back(264,1,385,390);
    windows.emplace_back(265,0,399.94999999999999,400);
    windows.emplace_back(266,0,399.89999999999998,400);
    windows.emplace_back(267,0,399.80000000000001,400);
    windows.emplace_back(268,1,395,400);
    windows.emplace_back(269,1,399,400);
    windows.emplace_back(270,1,390,400);
    std::vector<int> active_sys,active_env;
    std::vector<std::array<double,3>> actions;
    for(const auto&w:windows){actions.push_back({w.start,1.,double(w.id)});actions.push_back({w.end,0.,double(w.id)});}
    std::sort(actions.begin(),actions.end());
    size_t action_idx=0; double entropy_clock=0;
    const double reference_lambda=(gamma+beta)>0?.002:0.;
    const std::array<double,10> alphas={5.,5.,5.,10.,10.,10.,20.,20.,20.,40.}, bases={1.,2.,4.,1.,2.,4.,1.,2.,4.,4.};
    auto kt=[](double a,double q){return a>0?a*std::log(a/q)-a+q:q;};
    auto field_window_update=[&](EntropyWindow&w,int i){
      const int dn=n[i]-int(w.n0[i]);
      for(int c=0;c<10;c++){
        const double v=kt(up[i],bases[c]+alphas[c]*std::max(-dn,0))+kt(down[i],bases[c]+alphas[c]*std::max(dn,0));
        w.rf[c]+=v-w.fc[c*M+i];w.fc[c*M+i]=v;
      }
    };
    auto environment_window_update=[&](EntropyWindow&w,int i){
      double c=0,z=0;
      if(!h[i]&&reference_lambda>0){
        const double a=env_local[i]+env_spread[i];
        c=kt(a,reference_lambda);
        if(w.kind==1)z=kt(a,w.lambda[i]);
      }
      w.rc+=c-w.ec[i];w.ec[i]=c;
      if(w.kind==1){w.rz+=z-w.ez[i];w.ez[i]=z;}
    };
    auto field_entropy_update=[&](int i){for(int id:active_sys)field_window_update(windows[id],i);};
    auto environment_entropy_update=[&](int i){
      for(int id:active_sys)environment_window_update(windows[id],i);
      for(int id:active_env)environment_window_update(windows[id],i);
    };
    auto entropy_advance=[&](double t){
      const double d=t-entropy_clock;if(d< -1e-10)throw std::runtime_error("Entropy time reversal");
      for(int id:active_sys){auto&w=windows[id];for(int c=0;c<10;c++)w.kf[c]+=w.rf[c]*d;w.kc+=w.rc*d;}
      for(int id:active_env){auto&w=windows[id];w.kc+=w.rc*d;w.kz+=w.rz*d;}
      entropy_clock=t;
    };

    Fenwick tree(3*M);
    auto gain=[&](int i){return h[i]?eff:(quantum?double(s[i]):0.0);};
    auto update_field=[&](int i){
        const double v=u[i];double f=-base[i]+nu*v*v-b*v*v*v-c*v*v*v*v*v;
        for(int k=0;k<4;k++)f+=edge[i][k]*.5*(gain(i)+gain(nb[i][k]))*(v-u[nb[i][k]]);
        const double q=std::hypot(f,smooth);up[i]=n[i]>=cap?0:(q+f)/(2*eps)+Db/(eps*eps);down[i]=n[i]<=-cap?0:(q-f)/(2*eps)+Db/(eps*eps);
        tree.set(i,up[i]+down[i]);
        field_entropy_update(i);
    };
    auto update_phase=[&](int i){double flip=quantum&&!h[i]?(s[i]<0?r+eta:eta):0;tree.set(M+i,s[i]==0?repair:leak+flip);};
    auto update_environment=[&](int i){
        if(h[i]){env_local[i]=env_spread[i]=0;tree.set(2*M+i,0);environment_entropy_update(i);return;}
        double a=u[i]*u[i],activated=0;
        for(int k:nb[i]){a+=u[k]*u[k];activated+=h[k];}
        const double z=a/(5*scale),z2=z*z,z4=z2*z2;
        env_local[i]=gamma*z4/(1+z4);env_spread[i]=beta*activated/4;
        tree.set(2*M+i,env_local[i]+env_spread[i]);
        environment_entropy_update(i);
    };
    for(int i=0;i<M;i++){update_field(i);update_phase(i);update_environment(i);}
    const std::string prefix=argv[2];auto parent=std::filesystem::path(prefix).parent_path();if(!parent.empty())std::filesystem::create_directories(parent);
    for(auto ext:{".bin",".csv","_events.csv","_engine.json"})if(std::filesystem::exists(prefix+ext))throw std::runtime_error("Output exists: "+prefix+ext);
    std::ofstream out(prefix+".bin",std::ios::binary),log(prefix+".csv"),events(prefix+"_events.csv");
    if(!out||!log||!events)throw std::runtime_error("Cannot write outputs");
    int32_t hdr[3]={nx,ny,M};out.write((char*)hdr,sizeof hdr);
    log<<std::setprecision(17)<<"t,mean_squared_contrast,mean_contrast,coherence,leakage,activated_fraction,inactive_nonleaked_fraction,quantum_transport,classical_transport,max_abs,field_events,phase_events,leak_events,repair_events,activation_events\n";
    events<<std::setprecision(17)<<"t,site,cause,activity_rate,propagation_rate\n";

    std::ofstream windowout(prefix+"_windows.bin",std::ios::binary);
    int32_t whdr[2]={nx,ny};windowout.write((char*)whdr,sizeof whdr);
    auto window_action=[&](int id,bool begin){
      auto&w=windows[id];
      if(begin){
        w.n0.resize(M);for(int i=0;i<M;i++)w.n0[i]=int8_t(n[i]);w.s0=s;w.h0=h;w.ec.assign(M,0);
        if(w.kind==0){w.fc.assign(10*M,0);active_sys.push_back(id);}
        else {w.ez.assign(M,0);w.lambda.resize(M);w.loglambda.resize(M);for(int i=0;i<M;i++){w.lambda[i]=std::max(.002,env_local[i]+env_spread[i]);w.loglambda[i]=std::log(w.lambda[i]);}active_env.push_back(id);}
        for(int i=0;i<M;i++){if(w.kind==0)field_window_update(w,i);environment_window_update(w,i);}
      }else{
        int32_t wi[2]={w.id,w.kind};double wd[14]={w.start,w.end,w.kf[0],w.kf[1],w.kf[2],w.kf[3],w.kf[4],w.kf[5],w.kf[6],w.kf[7],w.kf[8],w.kf[9],w.kc,w.kz};
        windowout.write((char*)wi,sizeof wi);windowout.write((char*)wd,sizeof wd);
        windowout.write((char*)w.n0.data(),M);windowout.write((char*)w.s0.data(),M);windowout.write((char*)w.h0.data(),M);
        auto&active=w.kind==0?active_sys:active_env;active.erase(std::remove(active.begin(),active.end(),id),active.end());
        w.n0.clear();w.s0.clear();w.h0.clear();w.fc.clear();w.ec.clear();w.ez.clear();w.lambda.clear();w.loglambda.clear();
      }
    };
    auto process_actions=[&](double t){
      while(action_idx<actions.size()&&actions[action_idx][0]<=t){
        const auto a=actions[action_idx++];entropy_advance(a[0]);window_action(int(a[2]),a[1]>0);
      }
      entropy_advance(t);
    };
    process_actions(0);

    uint64_t nf=0,np=0,nl=0,nr=0,na=0,nbound=0;int remaining=initial_h?0:M;
    double time=0,first=-1,complete=initial_h?0:-1,maxerr=0,maxrateerr=0;
    auto record=[&](double t){
        double E=0,av=0,cs=0,ls=0,hs=0,qn=0,tq=0,tc=0,mx=0;
        for(int i=0;i<M;i++) {
            E+=u[i]*u[i];av+=u[i];cs+=quantum&&!h[i]?s[i]:0;ls+=s[i]==0;hs+=h[i];qn+=!h[i]&&s[i]!=0;
            mx=std::max(mx,std::abs(u[i]));
            for(int k=0;k<4;k++){double v=u[i]-u[nb[i][k]],w=edge[i][k]*v*v;tq+=w*(quantum&&!h[i]?s[i]:0);tc+=w*(h[i]?eff:0)+Dcl*v*v;}
        }
        out.write((char*)&t,8);out.write((char*)n.data(),4*M);out.write((char*)s.data(),M);out.write((char*)h.data(),M);
        log<<t<<","<<E/M<<","<<av/M<<","<<cs/M<<","<<ls/M<<","<<hs/M<<","<<qn/M<<","<<tq/M<<","<<tc/M<<","<<mx<<","<<nf<<","<<np<<","<<nl<<","<<nr<<","<<na<<"\n";
    };
    std::vector<double> saves={0,0.001,0.002,0.0050000000000000001,0.01,0.02,0.050000000000000003,0.074999999999999997,0.10000000000000001,0.14999999999999999,0.20000000000000001,0.29999999999999999,0.5,0.75,1,1.5,2,3,5,7.5,10,15,20,25,30,35,40,45,50,52.5,55,57.5,60,62.5,65,67.5,70,72.5,75,77.5,80,82.5,85,87.5,90,92.5,95,97.5,100,102.5,105,107.5,110,112.5,115,117.5,120,122.5,125,127.5,130,132.5,135,137.5,140,142.5,145,147.5,150,152.5,155,157.5,160,162.5,165,167.5,170,172.5,175,177.5,180,182.5,185,187.5,190,192.5,195,197.5,200,202.5,205,207.5,210,212.5,215,217.5,220,222.5,225,227.5,230,232.5,235,237.5,240,242.5,245,247.5,250,255,260,265,270,275,280,285,290,295,300,300.05000000000001,310,320,330,340,350,360,370,380,390,400};
    while(!saves.empty()&&saves.back()>T)saves.pop_back();
    size_t save_idx=0;record(0);save_idx=1;
    const auto start=std::chrono::steady_clock::now();
    while(time<T) {
        const double total=tree.total();if(total<=0) {while(save_idx<saves.size())record(saves[save_idx++]);break;}
        const double next=time-std::log(random())/total;
        while(save_idx<saves.size()&&saves[save_idx]<=std::min(next,T))record(saves[save_idx++]);
        process_actions(std::min(next,T));
        if(next>T)break;time=next;
        int j=tree.choose(random()*total);double du=0;bool changed_u=false,changed_h=false;
        if(j<M) {
            int step=random()*(up[j]+down[j])<up[j]?1:-1;n[j]+=step;du=eps*step;changed_u=true;nf++;if(std::abs(n[j])>=cap)nbound++;
        } else if(j<2*M) {
            j-=M;
            if(s[j]==0){s[j]=!quantum||h[j]?1:(random()<.5?-1:1);du=eps/2;nr++;changed_u=true;}
            else {double flip=quantum&&!h[j]?(s[j]<0?r+eta:eta):0;if(random()*(leak+flip)<leak){s[j]=0;du=-eps/2;nl++;changed_u=true;}else{s[j]=-s[j];np++;}}
            update_phase(j);
        } else {
            j-=2*M;if(h[j])throw std::runtime_error("Double environmental activation");
            const bool local=random()*(env_local[j]+env_spread[j])<env_local[j];events<<time<<","<<j<<","<<(local?"activity":"propagation")<<","<<env_local[j]<<","<<env_spread[j]<<"\n";
            h[j]=1;if(s[j]!=0)s[j]=1;na++;remaining--;changed_h=true;
            if(first<0)first=time;if(!remaining)complete=time;update_phase(j);
        }
        if(changed_u) {
            u[j]=eps*(n[j]-(s[j]==0?.5:0));
            for(int k=0;k<13;k++)base[support[j][k]]+=coeff[j][k]*du;
            for(int i:support[j])update_field(i);
            update_environment(j);for(int i:nb[j])update_environment(i);
        } else {
            update_field(j);for(int i:nb[j])update_field(i);
            if(changed_h){update_environment(j);for(int i:nb[j])update_environment(i);}
        }
        if(verify_every>0&&(nf+np+nl+nr+na)%verify_every==0) {
            for(int i=0;i<M;i++){double v=0;for(int k=0;k<13;k++)v+=coeff[i][k]*u[support[i][k]];maxerr=std::max(maxerr,std::abs(v-base[i]));base[i]=v;double old=up[i]+down[i];update_field(i);maxrateerr=std::max(maxrateerr,std::abs(old-up[i]-down[i]));}
        }
    }
    process_actions(T);
    while(save_idx<saves.size())record(saves[save_idx++]);
    if(!windowout)throw std::runtime_error("Window stream error");
    if(!out||!log||!events)throw std::runtime_error("Output stream error");
    std::ofstream meta(prefix+"_engine.json");
    meta<<std::setprecision(17)<<"{\"field_events\":"<<nf<<",\"phase_events\":"<<np<<",\"leak_events\":"<<nl<<",\"repair_events\":"<<nr<<",\"activation_events\":"<<na<<",\"boundary_hits\":"<<nbound<<",\"first_activation_time\":"<<first<<",\"all_activated_time\":"<<complete<<",\"remaining_inactive\":"<<remaining<<",\"max_stencil_error\":"<<maxerr<<",\"max_rate_recomputation_error\":"<<maxrateerr<<",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
    return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
