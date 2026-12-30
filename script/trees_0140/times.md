# multi_impute_trees(): several trees side by side

Measured on 30 December 2026 on a shared Linux server (384 cores, R 4.6.1, OpenBLAS 0.3.26 with OpenMP), with the
default draws, `seed = 1` and `log_transform` TRUE for the birds and FALSE for the mixed table. One run of each,
while others were using the server (load average 7 to 100), so read the seconds as rough.

```sh
for w in birds mixed; do for k in 1 2 4 8; do bash run.sh $w $k out; done; done
Rscript same.R out
```

Peak memory is the sum over the R process and its forked processes (PSS from /proc, read 5 times a second).

| data | trees | threads | seconds | peak memory (MB) |
|---|---|---|---|---|
| birds (avonet300, 300 species, 20% blanked) | 50 | 1 | 465 | 251 |
| | | 2 | 229 | 538 |
| | | 4 | 120 | 791 |
| | | 8 | 63 | 1546 |
| mixed (2,000 species, 4 traits, 20% blank) | 20 | 1 | 273 | 369 |
| | | 2 | 140 | 814 |
| | | 4 | 74 | 1314 |
| | | 8 | 42 | 2229 |

`same.R` found the results for 2, 4 and 8 threads identical to those for 1 thread (both tables), after the
recorded run time of each fit (`posterior$by_tree[[t]]$wall_s`) was removed.
