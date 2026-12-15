# Pigauto 0.12.0 website review and release checkpoint

The review started from main at `85cd852e4f4c68cf33d8c858c03a888d43846527`. The regular package uses Classic by default and offers the GNN as an option. Sparse Joint remains a separate preview. The 1.0.0 work is paused.

| Page | What a reader can do | Finding and action |
|---|---|---|
| Homepage | Choose an installation and find the first tutorial | The title, Getting Started entry point and Articles menu loaded in the live HTML audit. |
| Getting Started | Hide a measured bird mass and fit the bundled tree using CRAN 0.11.1 | A clean install passed the example. All 300 species matched and the predicted value was 924.18 g for a hidden measurement of 300.7 g. The other measured values were preserved. Added the comparison plot and instructions for including a tree tip absent from the input table. |
| Visualisation | Plot where measurements are missing and assess predictions against hidden measurements | All five figures were present on the live site. Added missing alternative text and labelled the mass axis for both measured and predicted values. |
| Multiple imputation | Read the point estimate, predictive SD and draws for the same bird | Ran the example on development main. It returned 500 finite draws, a point prediction of 286.7 g, a predictive SD of 194.9 g and a 95% interval of 102.6 to 861.9 g. Added the resulting histogram while retaining its R code. The historic 300-bird figures agree with PR #322. The raw comparison fits were unavailable in this checkout, so the values were checked against the PR receipt. |
| GNN explanation | Find a paired prediction check and interpret the weight assigned to the GNN | Removed a link to a section retired when Getting Started was shortened. The paired example remains on the page. |
| CTmax validation | Compare the baseline and GNN at the same revision | The public comparison reports the two holdout designs, the seed that loses to Classic, and timing. No benchmark was rerun. |
| Sparse Joint | Install the preview from source and run public synthetic examples | The Articles link and all three figures loaded. The archive matched its published SHA-256. Added a link to the checksum file next to the download. |

## Issue triage

| Issue | Disposition |
|---|---|
| #315 and #316 | Release checks. The focused suites passed all 58 assertions with CPU selected. The same run with automatic device selection twice failed the #315 GNN test on this M1 Ultra. The Metal command-buffer error preceded a tensor-length mismatch. A test change to mask indexing got through training but prediction still failed, so that experiment was left out of the patch. Reproduce on the release runner before deciding whether the failure is specific to this host. |
| #318 | Fix for 0.12.0. The split figure is already live in Mixed Types. The remaining website checks include console output and the handoff to using one's own data. Keep the issue open for Malgorzata's review. |
| #320 | Fix for 0.12.0. Explain explicit target rows in Getting Started. Erick's first-run feedback and Classic memory at plant-data scale can carry forward. |
| #257 | Check for 0.12.0. The live page has the missingness and prediction plots. Added descriptive text for readers using screen readers. Await Szymon's feedback on the revised page. |
| #135 and #260 | Follow-up. Wider comparator and seed studies are separate from the site release. Keep #260 open. |
| #321 | Follow-up for the experimental preview. Keep the issue open and the collaborator data and follow-up results private. |

## Website build evidence

The full local pkgdown build completed using the installed development package with CPU selected for the GNN. A second reviewer used Chrome device emulation at 390 and 1280 CSS pixels. The reviewed pages fit the viewport, informative figures had alternative text, and the bird histogram showed the measured value. The default-device check remains open because of the local Metal failure.

## Freeze checkpoint

Waiting for Eduardo's retest of #328, Iwo's separate Mac RNG retest, Erick's first-run feedback, Szymon's visualisation feedback and Malgorzata's Getting Started review. Ask which can carry forward before freezing. The local Metal failure remains an open verification item.

The manually dispatched candidate workflow builds one archive, records the commit and SHA-256, and checks the same bytes on five platform and R-version combinations. The identity check passed a local fixture and rejected both a wrong checksum and a changed archive. Candidate construction is gated on DESCRIPTION declaring version 0.12.0. Candidate build, platform checks and publication are pending.
