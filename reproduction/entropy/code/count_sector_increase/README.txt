Finite-time bounds for the mean entropy within count sectors
===========================================================

Run from the distribution root with Python 3 and its standard library:

  python code/count_sector_increase/verify_count_sector_increase.py \
    --output /tmp/count_sector_increase/results.json

The default inputs and output are data/count_sector_increase/inputs.json
and results.json. --inputs and --source-root may select another complete
distribution. Replay is deterministic. There are four files in this component.

Claim and scope
---------------
For each original leakage/repair output, at rates a=1/5000 and b=2 and
initially zero leakage,

  H(J_i(400)) > 283/1000,
  H(J_i(1200)) < 603/1000,
  H(J_i(1200))-H(J_i(400)) < 8/25.

J_i is one cell's total count after summing both polarization ports. The
original autonomous flag law is independent across cells, so the full
vector count entropy is M H(J_i). The output's orthogonal count blocks give

  mean entropy within count sectors = s_Bi-M H(J_i).

The quantum-output increment is checked against the pinned full-generator evaluation:

  [s_Bi(1200)-s_Bi(400)]/M >= 57/100.

Combining it with the count correction proves a strict mean sector
entropy increase >1/4 nats/cell. The retained endpoints also prove strict
bounds >0.251378 for leakage and >0.251122 for repair. This statement is
deterministic for all six original conditions at fixed lattice/cutoff.

At the two endpoints, the same mean entropy accounts for more than 61%
and 72% of each output entropy, respectively. The paper summarizes
these retained evaluations as more than half at both endpoints. The exact lower bounds are
30/49 at 400 and 1606/2209 at 1200. These fractions are dimensionless.

The full-generator component evaluates the quantum temporal-mode upper bound.
This count component pins both its existing result file and the integrated
analytic comparison in Appendix E.6. It verifies the original rates, endpoint
times, J=22 and the evaluated quantum increment before applying the count
correction. The general mean-sector proof is pinned separately. The paper
contains the analytic expressions and final physical conclusions. Numerical
interval algorithms and intermediate certification values are documented here.

The source selections use the markers
  % Begin analytic output increment bound.
  % End analytic output increment bound.
and
  % Begin analytic count-sector increment bound.
  % End analytic count-sector increment bound.
Their equation labels are eq:entropy-reservoir-persistence-increase and
eq:entropy-count-sector-increase. No decimal threshold is required as a literal
in the manuscript proof block.

The script also checks the separately pinned rational record certificate.
For the fractions it recomputes a scalar lower bound from the record formula.
Hash pins identify individual dependencies and avoid manifest cycles.

Proof of the count-entropy upper bounds
--------------------------------------
A rate-a Poisson candidate process, with candidates accepted only when the
flag is zero, realizes the leakage count. Thus J_r <= J_l <= Z pathwise,
where Z has Poisson mean mu=a*t. Relative entropy to that Poisson
law gives

  H(J_i) <= mu-E[J_i] log(mu)+E[log(J_i!)].

The inequality k<=2^(k-1) gives log(n!)<=n(n-1) log(2)/2. Poisson domination
therefore bounds E[J_i]<=mu and E[J_i(J_i-1)]<=mu^2. Since mu<1,

  H(J_i(t)) <= mu*(1+log(1/mu)) + (mu^2/2)*log(2).

At 400 and 1200, mu is 2/25 and 6/25. Rational logarithm bounds give

  H(J_i(400)) <= 0.284276362522452261 < 57/200,
  H(J_i(1200)) <= 0.602470564153761405 < 603/1000.

This finite cross-entropy bound also establishes finiteness of the count
entropy. No entropy-tail truncation is used for this upper bound.

Proof of the endpoint fractions
------------------------------
The output-entropy inequality s_Bi(t)/M >= L(t) gives

  [s_Bi(t)-M H(J_i(t))]/s_Bi(t) >= 1-H(J_i(t))/L(t).

With a=1/5000 and b=2, the record bound is

  L(t) = ab/(a+b)*(t-(1-exp(-(a+b)*t))/(a+b))*log(b/a).

The exponential term is strictly positive. At both selected times,
t>1/(a+b), so dropping that term and bounding the logarithm below gives

  L(400) > 0.735832704544636837 > 147/200,
  L(1200) > 2.209339813349945544 > 2209/1000.

The code checks these thresholds independently against the rational lower
endpoints in the pinned record certificate. Thus, for both output families,

  fraction at 400 > 1-(57/200)/(147/200) = 30/49 > 61/100,
  fraction at 1200 > 1-(603/1000)/(2209/1000) = 1606/2209 > 18/25.

The record law and count upper bounds are common to all six original
conditions. These are statements at the two endpoints. The finite-time
increase of the mean itself is certified by the separate calculation below.

Proof of the early count-entropy lower bound
------------------------------------------
At t=400 put d=b-a, A=exp(-a*t), B=exp(-b*t). The alternating exponential
waiting law, or its elementary Laplace transforms, gives the joint flag
and repair-count probabilities

  p00 = A,
  p10 = a*(A-B)/d,
  p01 = a*b*((d*t-1)*A+B)/d^2,
  p11 = a^2*b*((d*t-2)*A+(d*t+2)*B)/d^3.

Here pfn=P(flag=f,J_r=n). The transforms for all n>=0 are

  L[p0n](s) = (a*b)^n / ((s+a)^(n+1)*(s+b)^n),
  L[p1n](s) = a*(a*b)^n / ((s+a)^(n+1)*(s+b)^(n+1)).

The three coarse events are zero counts, one count, and at least two.
Their probabilities are

  leakage: q0=p00,     q1=p01+p10, q2=1-q0-q1,
  repair:  q0=p00+p10, q1=p01+p11, q2=1-q0-q1.

Deterministic coarse graining gives H(J_i)>=H(q0,q1,q2). Every count >=2 is
retained in q2, with no renormalization or entropy-tail assumption.

Exact arithmetic and explicit remainders
---------------------------------------
The script uses only integers and fractions.Fraction, including all decimal
endpoints. Floating-point JSON values are rejected. For x=a*400=2/25, the
even Taylor polynomial through degree 24 bounds exp(-x) above, and the
following degree-25 polynomial bounds it below. Alternating terms decrease
on [0,1]. The interval width is exactly x^25/25!. The bound e>2 gives
0<exp(-800)<2^(-800). These intervals propagate through the four formulas.

Each probability interval is rounded outward to a decimal grid of 10^-18.
This keeps intermediate rational denominators small without losing the
enclosure. For a positive rational x, extract a power of 2 to reduce its
logarithm to y in [1,2]. For z=(y-1)/(y+1), with N=32,

  log(y) = 2*sum(k=0..N-1) z^(2*k+1)/(2*k+1) + R,
  0 <= R <= 2*z^(2*N+1)/((2*N+1)*(1-z^2)).

The same series bounds log(2). Signed interval multiplication handles the
extracted power. For p in [l,u] inside (0,1), positive interval products
give

  l * lower(log(1/u)) <= -p log(p) <= u * upper(log(1/l)).

The three lower terms give the certified early coarse-entropy lower
bounds 0.283849416488462739 and 0.283592648423806139. Published endpoints
are outward-rounded exact rationals. The count-increment upper endpoint
and sector-increment lower endpoint are composed directly from these
published rational endpoints, then checked against the strict targets.

Interpretation and reproducibility
----------------------------------
The increase compares two specified endpoints. It does not
assert monotonicity at every intervening time, an increase for each fixed
count sector, or an entanglement or coherence measure. The six-condition
entropy statement does not extend the spatial-pattern observation window.
The existing register histories reach 1200, while no-register pattern
histories stop at 400. There are no new trajectories, output spectra,
fitted references, confidence events, or statistical allocations.

Appendix E.6 gives the count laws and analytic entropy comparisons. The
exponential and logarithm evaluation algorithms are documented in this README.
The selected source pins identify the original-rate parameters, the rational
record evaluation, both analytic increment proofs and the full-generator
endpoint result. The exact current source delimiters are listed above. The
full_generator_bounds component recomputes the temporal-mode upper bound from
the same constants.
