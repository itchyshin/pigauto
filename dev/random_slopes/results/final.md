# Final simulation, 26 December 2026

13,500 tables made with the code of commit e029543d (`check/final.sh`), summary by `check/final_summary.R`, limits by `gates/BUILD.R`. Settings: 1 common slope; 2 tree slopes; 3 non-tree slopes; 4 both; 5 both, raw covariate; 6 both, two traits with dependent gaps; 7 and 8 with a group effect (in 8 one group is far off); 9 no variance of slopes. The analysis is a mixed model with the tree and the terms of the truth.

One limit is missed (C4): pooled intervals with tree slopes held the truth in 91.2% to 92.5% of tables, below 93%. The same model on data without gaps gave 91.0% to 92.4%.

The column `fill` and the line on fills below used the wrong row order; the second table replaces them.

```
 set    n failed b_pool cov_pool cov_full cov_meas b_draws cov_draws      sv
   1 1998      2  0.500     95.9     95.0     95.6     NaN       NaN     NaN
   2 2000      0  0.503     92.0     92.4     91.6   0.503      93.8 0.19307
   3 2000      0  0.501     97.8     96.5     96.7   0.501      99.2 0.20506
   4 2000      0  0.495     91.8     91.1     90.5   0.495      94.1 0.20273
   5 2000      0  0.500     92.5     92.2     91.8   0.501      94.6 0.20181
   6 1993      7  0.496     91.2     91.0     88.7   0.496      93.3 0.20585
   7  500      0    NaN      NaN      NaN      NaN   0.504      94.6 0.19983
   8  500      0    NaN      NaN      NaN      NaN   0.510      93.1 0.20273
   9  500      0    NaN      NaN      NaN      NaN   0.498     100.0 0.00792
 sv_tree sv_pool sv_full fill group   sec
     NaN     NaN     NaN 94.4   NaN  4.33
  0.1806   0.196   0.192 94.1   NaN  7.82
  0.0122   0.207   0.203 93.3   NaN  7.52
  0.1028   0.206   0.202 93.7   NaN  7.46
  0.1017   0.204   0.201 93.6   NaN  7.46
  0.1048   0.207   0.204 93.3   NaN 15.68
  0.0999     NaN     NaN 93.8 0.103  6.62
  0.1020     NaN     NaN 93.6 0.845  8.16
  0.0032     NaN     NaN 94.5   NaN  3.83

1 multi_impute(): the draws did not settle (R-hat 1.024, worth 182 independent draws), so no tables were made.
1 multi_impute(): the draws did not settle (R-hat 1.046, worth 92 independent draws), so no tables were made. 
6 multi_impute(): the draws did not settle (R-hat 1.011, worth 164 independent draws), so no tables were made.
6 multi_impute(): the draws did not settle (R-hat 1.023, worth 176 independent draws), so no tables were made.
6 multi_impute(): the draws did not settle (R-hat 1.028, worth 146 independent draws), so no tables were made.
6 multi_impute(): the draws did not settle (R-hat 1.043, worth 145 independent draws), so no tables were made.
6 multi_impute(): the draws did not settle (R-hat 1.053, worth 65 independent draws), so no tables were made. 
6 multi_impute(): the draws did not settle (R-hat 1.084, worth 38 independent draws), so no tables were made. 
6 multi_impute(): the draws did not settle (R-hat 1.143, worth 21 independent draws), so no tables were made. 
PASS  C1 common slope, pooled 
MISS  C4 species slopes, pooled 
PASS  C4b species slopes, interval from draws at least 93% 
PASS  C3 slope variance within 10% 
PASS  C3 slope variance at most 0.01 when 0 
PASS  C3 fills cover 93 to 97% 
PASS  C5 group variance within 15% 
PASS  C5 slope within 5%, one group far off 
PASS  at most 5% of tables fail
```

Coverage of the fills in %, 500 tables per setting, each fill with its own standard error (`right`), the old mistake (`wrong`), and rows of species without any measured value (`new`, `n_new` rows):

```
  set right wrong  new n_new tables
1   1  95.0  94.5 95.4  3078    500
2   2  95.2  94.1 95.4  3118    500
3   3  95.0  93.2 94.6  3075    500
4   4  95.1  93.6 95.6  3249    500
5   5  95.1  93.7 95.4  3185    500
6   6  94.9  93.3 94.6  5947    500
7   7  95.1  93.8 95.1  2993    500
8   8  95.0  93.6 95.0  3216    500
9   9  95.0  94.5 94.3  3173    500
```
