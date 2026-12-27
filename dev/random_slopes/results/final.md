# Final simulation, 26 December 2026

13,500 tables made with the code of commit b64e75d1 (`check/final.sh`), summary by `check/final_summary.R`, limits by `gates/BUILD.R`. Settings: 1 common slope; 2 tree slopes; 3 non-tree slopes; 4 both; 5 both, raw covariate; 6 both, two traits with dependent gaps; 7 and 8 with a group effect (in 8 one group is far off); 9 no variance of slopes. The analysis is a mixed model with the tree and the terms of the truth.

One limit is missed (C4): pooled intervals with tree slopes held the truth in 91.2% to 92.5% of tables, below 93%. The same model on data without gaps gave 91.0% to 92.4%.

The column `fill` is the coverage of the filled values, each with its own standard error. One table of 13,500 was refused. In setting 9 (no variance of slopes) the interval from the draws held the truth in all 500 tables, so it is too wide there.

```
 set    n failed b_pool cov_pool cov_full cov_meas b_draws cov_draws      sv
   1 2000      0  0.500     96.0     95.0     95.7     NaN       NaN     NaN
   2 2000      0  0.503     92.0     92.4     91.6   0.503      93.8 0.19307
   3 2000      0  0.501     97.8     96.5     96.7   0.501      99.2 0.20506
   4 2000      0  0.495     91.8     91.1     90.5   0.495      94.1 0.20273
   5 2000      0  0.500     92.5     92.2     91.8   0.501      94.6 0.20181
   6 1999      1  0.495     91.2     91.0     88.6   0.495      93.3 0.20590
   7  500      0    NaN      NaN      NaN      NaN   0.504      94.6 0.19983
   8  500      0    NaN      NaN      NaN      NaN   0.510      93.4 0.20273
   9  500      0    NaN      NaN      NaN      NaN   0.498     100.0 0.00792
 sv_tree sv_pool sv_full fill group   sec
     NaN     NaN     NaN 94.9   NaN  4.72
  0.1806   0.196   0.192 95.1   NaN  8.45
  0.0122   0.207   0.203 94.9   NaN  8.13
  0.1028   0.206   0.202 95.1   NaN  8.07
  0.1017   0.204   0.201 95.1   NaN  8.09
  0.1050   0.207   0.204 95.0   NaN 17.00
  0.0999     NaN     NaN 95.1 0.103  8.85
  0.1020     NaN     NaN 95.1 0.845 11.76
  0.0032     NaN     NaN 95.0   NaN  5.01

6 multi_impute(): the draws did not settle (R-hat 1.078, worth 45 independent draws), so no tables were made. 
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

Fills in more detail, from the run before (commit e029543d, 500 tables per setting). Coverage of the fills in %, 500 tables per setting, each fill with its own standard error (`right`), the old mistake (`wrong`), and rows of species without any measured value (`new`, `n_new` rows):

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
