# Preserve uncertainty for unique species rows

Issue #315 showed that using a species identifier column suppressed
numeric uncertainty even when every species had one row. The prediction
guard now checks the stored observation-to-species mapping for repeated
species. It still withholds numeric record-level uncertainty when there
are repeats. The diagnostic draw safeguards follow the resulting
uncertainty note.

The AVONET example with Species_Key and seed 1 returned all 2,100 SE
entries and finite baseline coverage for the continuous traits. The
focused test file recorded 47 passes and one local GNN refinement error.
The same GNN test failed on unchanged main at 6db6da8d before reaching
prediction. The repeated-observation uncertainty checks and the new
unique-species regression passed.
