Figure composition
==================

python code/figures/compose_figures.py --output-dir /absolute/output

The script produces Figures 6 and 7 from the empirical vector panels in
data/figure_panels and the analytic bounds in data/full_generator_bounds.
Empirical curves, error bars, confidence limits and endpoint markers
retain their recorded coordinates. Labels use Tinos body text and STIX math.

Figure 6(a,c) uses neutral gray fills. Panel (a) uses opacity 0.12 and
RGB (0.5, 0.5, 0.5) for each region.
Panel (c) uses #e0e0e0 with #333333 bound curves. Upper bounds are solid
and lower bounds are dashed throughout Figure 6, including the conversion
output in (b). The bound legends and manuscript caption follow this rule.
Styling is applied to the retained vector panel during composition.

Figure 6(c) draws the simple lower bound and full-generator upper bound
from data/full_generator_bounds/curve.csv for the leakage and repair outputs.

The source width is 543.6 PDF points. Panel titles are outside the plots
and all fonts are embedded. The included unmodified Tinos-Regular.ttf is distributed
with its SIL Open Font License in fonts/LICENSE.txt. STIX is supplied
by the Matplotlib version recorded in requirements.txt.

data/figure_panels/provenance.json records the source hashes
and crop rectangles. This script reproduces typography, layout and the
analytic curves. It does not regenerate empirical curves from physical
trajectories or refitted reference models.

All logarithms are natural. The curve table contains directed enclosures in
nats per cell. The upper curve is common to leakage and repair. The
marked comparison uses U(400) and L(1200) from the original full generator.
