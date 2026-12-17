# Results in this repository

`results/bench-results.csv` is the raw measurement file behind every number in the paper.
`results/analysis-output.txt` is the output of `python3 analyze.py results/bench-results.csv`.

Protocol: 8 independent instances per cell, one warm-up run and three timed repetitions each,
algorithm order shuffled per block, every run validated against a std::stable_sort reference
plus std::is_sorted. 7,360 rows, 0 invalid.

Machine: a Windows laptop running Ubuntu on WSL2. CPU model, core count and RAM were not
recorded. perf_event_open is not available under WSL2, so the cache and branch counter
columns are zero throughout and no counter analysis is reported.

To regenerate the tables from the raw file:

    python3 analyze.py results/bench-results.csv
