Entropy reference definition
============================

This directory contains the source definitions used for the complete entropy
reference in Appendix E.5. SOURCE_SHA256SUMS.txt identifies the files.
The common observation engine and window plan also have source hashes in
data/protocol_entropy/main_summary.json.

Reference process
-----------------
The occupation reference includes a finite label generator independent
of the occupation variables. In all three parameter families with registers,
its conversion clock rate is 0.002. The source, dephasing, leakage and
repair rates remain exact. The occupation and conversion contributions
are both included in the trajectory relative entropy before forming the
conditional entropy lower score.

Source files
------------
common_time_entropy_jump.cpp and window_plan.json define the matched
observation windows and accumulate occupation and conversion path costs
without changing the physical trajectory.

reference_probabilities.py contains the five-state compressed label
generator and positive occupation endpoint calculation. Converted
retained labels represent two equal physical phase weights.

score_common_windows.py adds the two path costs. finalize_bounds.py
uses their sum for the conditional occupation lower bound and restores
the exact leakage entropy and converted-sign contribution.

refine_homogeneous_reference.py preserves the conversion cost in the
selected labyrinth reference. support_consistency.json documents
the occupation-independent label extension to all integer occupations.

late_entropy_observer.cpp and score_lower.py use the same conversion
rate and both cost contributions in the later observation windows.
lower_provenance.json records the interpretation of the lower score.

Calculation scope
-----------------
The supported entry point is reproduce.py in the entropy component root.
It verifies these source hashes and reaggregates the supplied saved scores.
Direct scoring and fitting require separate raw-history and reference-model
inputs. score_lower.py takes --work-dir for frozen_plan.json, raw/ and
execution/, --checkpoint-root for the checkpoint histories, and the three
--initial-stripe-scores, --initial-spot-scores and --initial-labyrinth-scores
CSV paths. refine_homogeneous_reference.py takes --reference-root containing
recover_lower_reference.py, its imported modules, lower_recovery/ inputs and
upper_final/ scores. Its --mode develop command fits and freezes a selection,
which --mode evaluate then uses. These two source programs also require pandas.

reference_definition_audit.json records source hashes and the properties
checked against the reference definition.
