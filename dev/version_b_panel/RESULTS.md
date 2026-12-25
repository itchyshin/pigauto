# Results after the repairs, 25 December 2026

Version B after twenty-two outside reviews and their repairs, against 0.13.0 and `predict_method = "exact"`;
202 settings, 40 data sets each (blocks 201 to 204). Settings with a result that was not a clear pass got 120
other data sets (blocks 205 to 216), judged by themselves. No fit failed. The run was made at commit 2d291e60; 80 of
its runs, repeated at the final code (a14a4a79), gave the same numbers to 0.000002. All numbers: `results-blocks-201-204.csv`
and `results-blocks-205-216.csv`.

| Rule | 40 data sets: numeric tables | mixed tables | The 120 others: numeric | mixed |
|---|---|---|---|---|
| Error, at most 2% above 0.13.0 | 133 of 133 pass | 403 of 405 pass, 2 fail | 7 of 7 pass | 84 of 84 pass |
| Shift | 126 of 133 pass, 7 unclear | 127 of 135 pass, 8 unclear | 5 of 7 pass, 2 unclear | 23 of 28 pass, 5 unclear |
| "se" intervals, 93 to 97% | 96 of 96 pass | 49 of 50 pass, 1 unclear | 2 of 2 pass | 5 of 5 pass |
| Shift of zero-heavy counts (see README) | | 63 of 66 pass, 3 unclear | | 12 of 14 pass, 2 unclear |

20 mixed traits x 1,000 species took 95 to 110 s on one core in three tables (limit 300 s).

- The two errors that failed at first (a categorical trait, 100 species) pass with the 120 other data sets.
- The shifts that stay unclear are at most 0.091 SD (exact 0.078) for traits other than zero-heavy counts, and
  0.109 (exact 0.109, 0.13.0 0.197) for these. None is over the limit by more than 2 SE.
- The interval rule failed in three settings in the first run (birds with gaps that depend on mass, curved
  relations). They now hold 93.4 to 94.8%.
- With whole clades missing, which the rule leaves out, intervals of the numeric bird table hold 91.8% (0.13.0 92.9%).
- Blocks 201 to 216 were used again after each round of repairs. No setting was tuned on them, but they are no
  longer data that nobody has looked at.

# First decision run, 24 December 2026

Version B at commit 450971b4 (before it was squashed), 0.13.0 and `predict_method = "exact"`; 202 settings,
40 data sets each (blocks 101 to 104). No fit failed. All numbers: `results-blocks-101-104.csv`.
26 settings had at least one result that was not a clear pass. They were run again with 120 new data
sets (blocks 105 to 116), as the README asks for unclear results.

| Rule | Numeric tables | Mixed tables |
|---|---|---|
| Error, at most 2% above 0.13.0 | 133 of 133 pass | 403 of 405 pass, 1 unclear, 1 fails |
| Shift | 129 of 133 pass, 4 unclear | 118 of 135 pass, 17 unclear |
| "se" intervals, 93 to 97% | 92 of 96 pass, 3 unclear, 1 fails | 47 of 50 pass, 2 unclear, 1 fails |
| 20 traits x 1,000 species in 300 s | 47 and 63 s | 260, 278 and 342 s |

After the 120 new data sets, with all 160 together:

- Error: no fail. The one failure (zero-heavy count, 100 species, unrelated traits, 2.7% above) did
  not come back. One setting stays unclear (ordered trait, 100 species, whole clades missing, 2.0% above, SE 1.4%).
- Shift: no fail. Two count settings and one numeric setting stay unclear. The two with curved
  relations are over the limit for 0.13.0 as well.
- Intervals still fail in three settings, and 0.13.0 fails in the same three: birds with
  gaps that depend on mass (numeric table 88.4%, 0.13.0 89.9%; mixed table 88.4%, 0.13.0 90.0%), and curved
  relations in a mixed table (92.1%, 0.13.0 92.4%).

Read strictly, version B therefore does not pass every rule, for either kind of table. Whether a miss that
0.13.0 shares may be waived is for the owner to decide. No exception has been approved.

Not judged by the rules, but known:

- The shift of zero-heavy counts is larger than with 0.13.0 in many settings; the README says why it is not judged.
- With two separate groups of related traits, 100 species and weak signal, the numeric shift was -0.10 SD
  (0.13.0 -0.16, exact -0.06). With 14 traits in two groups it was -0.08 (0.13.0 -0.07, exact -0.04).
- Not tested: accuracy of mixed tables above 300 species.
