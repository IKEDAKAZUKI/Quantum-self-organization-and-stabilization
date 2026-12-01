REFERENCE-DEFINITION AUDIT EXCERPT

This directory preserves the minimal original implementation used to
verify the complete entropy reference in Appendix E5. Its source files
are unchanged copies from the earlier calculation packages. Every copied
file matches the SHA-256 entry in the user-supplied v31 archive manifest.
The common-time engine and window plan additionally match the source
hashes already retained in data/protocol_entropy/main_summary.json.

Purpose
  The occupation reference includes a finite label generator independent
  of the occupation variables. In all three parameter families with registers
  its conversion clock rate is 0.002. The source, dephasing, leakage and
  repair rates remain exact. The occupation and conversion contributions
  are both included in the trajectory relative entropy before forming the
  conditional entropy lower score.

Files and evidence
  common_time_entropy_jump.cpp and window_plan.json define the original
  matched observation windows and accumulate occupation and conversion
  path costs without changing the physical trajectory.

  reference_probabilities.py contains the five-state compressed label
  generator and positive occupation endpoint calculation. Converted
  retained labels represent two equal physical phase weights.

  score_common_windows.py adds the two path costs. finalize_bounds.py
  uses their sum for the conditional occupation lower bound and restores
  the exact leakage entropy and converted-sign contribution.

  refine_homogeneous_reference.py preserves the conversion cost in the
  selected labyrinth reference. support_consistency.json documents
  the occupation-independent label extension to all integer occupations.

  late_entropy_observer.cpp and score_lower.py verify the same conversion
  rate and both cost contributions in the later observation windows.
  lower_provenance.json records the original lower-score interpretation.

Scope
  These are audit excerpts. They retain their historical imports and data
  paths and are not an independent reproduction pipeline. The regular v53
  build does not execute these scripts. Full reproduction of their original
  calculations requires the corresponding archived data and dependencies.
  No new trajectories, reference fitting or entropy scores were generated
  for this revision. Existing numerical data were left unchanged.

  reference_definition_audit.json maps each copy to its original archive
  path and Drive file ID, records hashes and states the checked claims.
  SOURCE_SHA256SUMS.txt verifies the unchanged copied files locally.
