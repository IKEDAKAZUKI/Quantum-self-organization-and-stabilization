Figure composition
==================

python code/figures/compose_figures.py --output-dir /absolute/output

The script produces Figures 6 and 7. Figures 1--5 remain the original
publication assets. The three source panels in data/figure_panels retain
the original empirical curves, error bars and confidence limits as vectors.
Their old text is removed and rebuilt with Tinos body text and STIX math.
The source panels and the analytic curve table are byte-identical to v52.

Revision 66 applies neutral gray fills in Figure 6(a,c). Panel (a) keeps
the original 0.12 opacity and uses RGB (0.5, 0.5, 0.5) for each region.
Panel (c) uses #e0e0e0 with #333333 bound curves. Upper bounds are solid
and lower bounds are dashed throughout Figure 6, including the conversion
output in (b). The bound legends and manuscript caption follow this rule.
The style edits operate on the retained vector panel during composition.
Its path coordinates, widths, error bars and markers are unchanged.

Figure 6(c) draws the simple lower bound and full-generator upper bound
from data/full_generator_bounds/curve.csv. Its title is "Leakage and
repair outputs". Figure 6(a) includes the time-axis label t. The two reservoir-entropy
axis labels use the same subscript notation s_B as the manuscript.

Figures 5--7 all have a source width of 543.6 PDF points and are included
at the same manuscript width. Panel titles are 9.4 points, axis labels
9.7, ticks 8.5 and legends 8.0 before placement. The final title size is
8.39166 points in the paper. Panel titles are outside the plots. All fonts
are embedded. The included unmodified Tinos-Regular.ttf is distributed
with its SIL Open Font License in fonts/LICENSE.txt. STIX is supplied
by the Matplotlib version recorded in requirements.txt.

data/figure_panels/provenance.json records the historical source hashes
and crop rectangles. This script reproduces typography, layout and the
analytic curves. It does not regenerate empirical curves from physical
trajectories or refitted reference models.

All logarithms are natural. Curve.csv contains directed enclosures in
nats per cell. The upper curve is common to leakage and repair. The
marked comparison uses U(400) and L(1200) from the original full generator.
