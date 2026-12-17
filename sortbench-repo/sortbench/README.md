# sortbench: one file, six sorters, one question

For which input distributions and key types do radix sort, pdqsort and IPS4o
beat `std::sort`, and how much of that is cache misses and branch
mispredictions rather than comparison counts?

Everything is in `sortbench.cpp`. Six sorters, five input distributions, three
key types, a correctness check, the timed harness and the CSV writer. The file
is about 900 lines including comments and it is meant to be read end to end.

## Run it

```bash
./build.sh          # one g++ line, about 10 seconds
./run.sh            # benchmark + analysis, about 12-20 minutes
```

`./run.sh 3 3` does a shorter pass (3 instances per cell, 3 timed repetitions)
in about 6 minutes.

Or by hand:

```bash
g++ -O3 -std=c++17 -Wall -Wextra -pthread -isystem third_party \
    -DSORTBENCH_HAVE_IPS4O sortbench.cpp -o sortbench -latomic
./sortbench --out results.csv --instances 5 --reps 3 --warmups 1
python3 analyze.py results.csv
```

The analysis needs NumPy, pandas and SciPy:

```bash
pip install numpy pandas scipy
```

## What is in the file, in order

| part | what it does | why it matters |
|---|---|---|
| 1. utilities | SplitMix64 random generator, FNV-1a checksum, the clock | the generator is hand-written so the same seed gives the same data on every compiler; the checksum is how a run is validated |
| 2a. `std_sort` | `std::sort` | the baseline everybody actually uses |
| 2b. `introsort` | median-of-three quicksort, insertion sort below 16, heapsort at a depth limit | written out so the baseline is not a black box: this is the shape of libstdc++'s `std::sort` |
| 2c. `radixlsd` | LSD radix, 8-bit and 11-bit digits, counting pass, ping-pong buffers | no comparisons at all; 4 passes for `u32` and 8 for `u64` at 8 bits, 3 and 6 at 11 bits |
| 2d. `radixmsd` | MSD radix, "American flag", for variable-length strings | the only radix variant that handles strings without padding every key to the longest |
| 2e. `pdqsort` | a call into the vendored header | pattern-defeating quicksort, the state of the art among comparison sorts |
| 2f. `ips4o` | a call into the vendored library, optional | in-place samplesort, a distribution sort that still uses a comparator |
| 3. registry | `name -> callable` table | lets the harness loop over algorithms instead of repeating itself six times |
| 4. generation | five distributions x three key types, in memory | seeded, so an instance is reproducible from one number; nothing touches the disk except the CSV |
| 5. correctness | every sorter against `std::stable_sort` on small adversarial inputs | runs before any timing, and stops the run if anything is wrong |
| 6. counters | `perf_event_open` for cycles, cache misses, branch mispredictions | optional: whatever the kernel refuses is recorded as 0 and the run continues |
| 7. harness | warm-up, timed runs, shuffled order, validation, CSV | the actual measurement |
| 8. `main` | options and the loop over the grid | |

## The measurement protocol, in plain words

For every instance:

1. Build the input from its seed. Not timed.
2. Sort a copy with `std::stable_sort` and keep the checksum of the result. Not
   timed. This is the answer every timed run has to reproduce.
3. For each repetition block: shuffle the algorithm order, then for each
   algorithm copy the input again (not timed), start the clock, call the sort,
   stop the clock, and check the output against the checksum.

The shuffle matters: whoever goes first in a block pays the cold cache and the
frequency ramp. A fixed order would hand a permanent penalty to one algorithm.
The shuffle seed comes from the instance and the block number, so the order is
reproducible from the CSV.

The first block is a warm-up (`phase=warmup`) and the analysis throws it away.
It exists so the radix scratch buffer is allocated and its pages are touched,
and so the first timed block is not the first thing the process ever does.

Every run is validated. A wrong answer is never a datapoint: the program exits
non-zero if any run produces something that is not a sorted permutation of its
input.

## The grid

- key types: `u32`, `u64`, byte strings (mean length 16, 26-letter alphabet)
- sizes: 10^5, 10^6, 10^7 for integers; 10^5, 10^6 for strings
  (a 10^7-key `std::string` sort is minutes per run, which would dominate)
- distributions: `uniform`, `zipf` (s = 1.1), `nearly_sorted` (sorted, then 1 per
  cent of positions swapped pairwise), `dup2` and `dup256` (keys drawn from 2 or
  256 distinct values)
- 5 instances per cell, 1 warm-up block, 3 timed blocks

That is 40 cells, 88 instances, about 2 800 timed sort calls.

## What comes out

`results.csv`, one row per (instance, algorithm, repetition):

| column | meaning |
|---|---|
| `instance` | e.g. `u64_zipf_n1000000_i03` |
| `algorithm` | `std_sort`, `introsort`, `pdqsort`, `ips4o`, `radix_lsd8`, `radix_lsd11`, `radix_msd` |
| `key_type`, `size`, `distribution` | which cell |
| `repetition` | block number |
| `phase` | `warmup` or `timed` |
| `nanoseconds` | the timed sort call only |
| `validity` | 1 if the output was sorted and matched the reference checksum |
| `cache_misses`, `branch_misses`, `cycles` | hardware counters for that one call, 0 if unavailable |

`python3 analyze.py results.csv` prints the median/IQR table with speedups, the
Wilcoxon signed-rank test against `std::sort` with Holm correction, and the
counter rates per sorted key. It also writes `wilcoxon.csv`.

## About the hardware counters

The counter block is Linux specific (`perf_event_open`) and completely
optional. On a stock kernel (`perf_event_paranoid = 2`) it works for user space,
which is all a sort touches. If your machine or container refuses, the counter
columns stay 0 and the timings are still valid; the program says so once at the
start. To open everything up:

```bash
sudo sysctl -w kernel.perf_event_paranoid=1
```

## About IPS4o

IPS4o is 19 headers, so it cannot be a single file. It is included when
`third_party/ips4o.hpp` exists, and `build.sh` turns it on automatically. Delete
the `third_party/ips4o*` files and the program still builds and runs with five
sorters; the CSV simply has no `ips4o` rows, and `analyze.py` prints `-` in that
column. `-latomic` is needed because IPS4o's parallel path uses 16-byte atomics.

Both vendored libraries are unmodified and are somebody else's code: you do not
need to explain `third_party/` in the presentation, only the call into it.

## Timing, measured on one core of a Xeon 8375C at 2.90 GHz

| what | time |
|---|---|
| `./build.sh` | 10 s |
| one pass over the grid (88 instances, 1 block) | 48 s |
| `./run.sh 3 3` (3 instances, 3 repetitions) | ~6 min |
| `./run.sh` (5 instances, 1 warm-up + 3 repetitions) | ~12-13 min |

A laptop core runs this code within about 1.5x of that Xeon, so budget **20
minutes** for the default run. Disk: a few hundred kilobytes, all of it the CSV.

## If you have five minutes before the presentation

Read section 7 (the harness) and section 2c (the radix sort). Those two are the
ones a question is most likely to land on: why the order is shuffled, why the
input is copied per run, why the radix sort keeps a buffer around, and why 11-bit
digits need fewer passes but a bigger counting array.
