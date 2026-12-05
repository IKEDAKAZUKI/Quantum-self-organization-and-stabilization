Full-generator output-entropy bounds
====================================

Run from the entropy component root with Python 3 (standard library only):

  python code/full_generator_bounds/evaluate_bounds.py

The component root is inferred from the script location. Outputs are written to
reproduced/full_generator_bounds/results.json and curve.csv. Set QTP_OUTPUT_DIR
to select a different parent output directory. The retained reference copies
are data/full_generator_bounds/results.json and curve.csv. These two files are
deterministic and can be compared byte for byte with a clean replay.

Inputs
------

data/full_generator_bounds/inputs.json contains exact quoted parameters, the
finite temporal-level search and the two endpoint targets. It pins and checks
the original parameter table, the conversion-parameter equation in methods.tex,
and data/models/coherence_parameters.json. The script also reads the displayed
table values and compares them numerically with the input parameters. The source
rate is r=20. The leakage and repair rates are a=1/5000 and b=2.

The inputs reproduce Appendix E.6. With U_e=U+epsilon/2,
J_e=D2*(1+w) and delta_+=delta*(1+w), the field bound is

  gamma_f <= 4*J_e*U_e/epsilon
    + (delta_+ + 64*D4 + 4*zeta + 8*Dcl + 8*J_e
       + 2*abs(nu)*U_e + 3*b3*U_e^2 + 5*c5*U_e^4)/4.

The coherence bound adds (a+b)/2+eta, and additionally Gamma+beta+2*Gamma
with registers. All these calculations use exact Fraction arithmetic. The
largest of the six bounds is 782.611887562578125, attained by labyrinth with
registers. Its ceiling is the common c*=783 used in the manuscript. The script
requires this ceiling. The coefficients b3,c5 here are the nonlinear drift
coefficients b,c in the parameter table, distinct from the repair rate b.

For each output family the generator gives the per-cell Gram constants

  C_l = a^2 + 2*a*c* + a*r/2,
  C_r = a*b + a*b/(a+b)*(2*c* + r/2).

The exact mean photon numbers per cell, with k=a+b, are

  N_l(t) = a*b*t/k + a^2*(1-exp(-k*t))/k^2,
  N_r(t) = a*b*t/k - a*b*(1-exp(-k*t))/k^2.

Writing d=2^(J+1), beta=C_i*t^2/(16*4^J) and
g(x)=(1+x)*ln(1+x)-x*ln(x), the retained-mode bound plus the Haar tail is

  U_i,J(t) = d*g(N_i(t)/d)
     + d*(2*beta*(1-ln(beta)+ln(4)) + 4*beta^2/7),

whenever beta<=1. At t=0 the vacuum outputs have zero entropy. The retained
quantities are upper bounds on the fine-grained entropy of the full interacting
outputs. They do not assume independent quantum output cells or Gaussian states.

For each positive grid time and family, the script considers J=0,...,32 with
beta<=1 and selects the smallest computed upper endpoint. Any such finite
minimum is a valid upper bound. No claim that it is the global minimum over
all integer J is needed. The common plotted upper curve is the maximum of the
two selected family upper bounds. The lower curve is

  L(t) = a*b/k^2 * (k*t-1+exp(-k*t)) * ln(b/a).

This is the simple record lower bound in Appendix E.6. No exact record-information
rate, digamma function, new simulation, model fitting or confidence event
enters this calculation.

Outward arithmetic and endpoint verification
-------------------------------------------

All non-rational evaluations use Decimal intervals at precision 80. Each
addition, subtraction, multiplication and division is rounded downwards for
its lower endpoint and upwards for its upper endpoint. Python's Decimal exp
and ln are correctly rounded with ROUND_HALF_EVEN. Each evaluated endpoint is
expanded to its adjacent representable number before use. Monotonicity of exp
and ln then gives an enclosure for every input interval. The final reported
lower values are rounded downwards and upper values upwards to 18 decimal
places. The method therefore supplies explicit enclosures rather than treating
printed high-precision approximations as certificates.

The Decimal guarantees are documented in the Python standard library:
https://docs.python.org/3/library/decimal.html#decimal.Decimal.exp
https://docs.python.org/3/library/decimal.html#decimal.Decimal.ln

results.json includes every exact coherence bound, both exact Gram constants,
the separate beta, retained-mode and tail intervals at t=400,J=22, and the
endpoint comparisons. They certify

  U_common,22(400) <= 1.631937014091992956 < 1.632,
  L(1200) >= 2.209339813349945544 > 2.209,
  L(1200)-U_common,22(400) >= 0.577402799257952588 > 0.57.

These are deterministic bounds for both output families in all six original
conditions. The common conservative increment is >=0.57.

curve.csv has 121 rows at times 0,10,...,1200. Its columns are time,
lower_L_nats_per_cell, upper_common_nats_per_cell,
upper_leakage_nats_per_cell, upper_repair_nats_per_cell,
J_leakage and J_repair. Entropies use natural logarithms.
