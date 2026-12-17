#!/usr/bin/env python3
"""Read the results CSV and print the two tables the paper needs.

    python3 analyze.py results.csv

  1. Median and inter-quartile range of the sort time per cell, one column per
     algorithm, with the speedup over std::sort underneath.
  2. A two-sided Wilcoxon signed-rank test of every algorithm against std::sort,
     paired by instance, with Holm correction inside each cell.

Why paired: every algorithm in a repetition block sorted a fresh copy of the
same instance, in the same process, seconds apart. Pairing by instance removes
the instance-to-instance variation, which is much larger than the difference
between algorithms.

Why Holm: each cell is one family of tests (five algorithms against the
baseline), and five uncorrected p-values would give roughly a one-in-four chance
of a false positive somewhere in the cell.
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats

ALGO_ORDER = ["std_sort", "introsort", "pdqsort", "ips4o", "radix_lsd8", "radix_lsd11",
              "radix_msd"]


def holm(pvals):
    """Holm-Bonferroni step-down adjustment; NaNs are skipped and stay NaN."""
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan)
    idx = np.where(np.isfinite(p))[0]
    if idx.size == 0:
        return out
    order = idx[np.argsort(p[idx])]
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (order.size - rank) * p[i])
        out[i] = min(1.0, running)
    return out


def stars(p):
    if not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def wilcoxon(x, y):
    """Two-sided Wilcoxon signed-rank p for paired samples; degenerate cases are
    reported rather than raised."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    if x.size == 0:
        return np.nan
    if np.allclose(x - y, 0.0):
        return 1.0  # indistinguishable, not an error
    try:
        return float(stats.wilcoxon(x, y, zero_method="wilcox", alternative="two-sided").pvalue)
    except Exception:
        return np.nan


def main(path):
    df = pd.read_csv(path)
    bad = df[df["validity"] != 1]
    if len(bad):
        print("WARNING: %d runs produced an invalid result; they are excluded" % len(bad))
    df = df[(df["phase"] == "timed") & (df["validity"] == 1)]
    if df.empty:
        sys.exit("no timed rows in %s" % path)

    per_instance = df.groupby(["key_type", "size", "distribution", "instance", "algorithm"],
                              as_index=False)["nanoseconds"].median()
    wide = per_instance.pivot_table(index=["key_type", "size", "distribution", "instance"],
                                    columns="algorithm", values="nanoseconds")

    # How many paired instances each cell has: the pivot index holds one row per
    # (cell, instance), so this is the pairing count the test actually gets.
    per_cell = wide.groupby(level=["key_type", "size", "distribution"]).size()
    n_inst = int(per_cell.median())
    print("grid: %d timed repetitions per run, %d instances per cell, %d rows\n"
          % (int(df["repetition"].nunique()), n_inst, len(df)))
    print("median sort time in milliseconds, with the speedup over std::sort in brackets")
    print("(*** p<0.001, ** p<0.01, * p<0.05 after Holm, ns = not significant)\n")

    algos = [a for a in ALGO_ORDER if a in wide.columns]
    header = "%-4s %9s %-14s" % ("key", "n", "distribution")
    header += "".join("%22s" % a for a in algos)
    print(header)
    print("-" * len(header))

    rows = []
    for (kt, size, dist), sub in wide.groupby(level=["key_type", "size", "distribution"]):
        sub = sub.droplevel(["key_type", "size", "distribution"])
        algos_here = [a for a in algos if sub[a].notna().any()]
        base = sub["std_sort"].to_numpy()
        fam = [a for a in algos_here if a != "std_sort"]
        pvals = [wilcoxon(sub[a].to_numpy(), base) for a in fam]
        padj = holm(pvals)
        line = "%-4s %9d %-14s" % (kt, size, dist)
        for a in algos:
            if a not in algos_here:
                line += "%22s" % "-"
                continue
            med = np.nanmedian(sub[a].to_numpy()) / 1e6
            speed = np.nanmedian(base) / np.nanmedian(sub[a].to_numpy())
            mark = "" if a == "std_sort" else stars(padj[fam.index(a)])
            line += "%22s" % ("%.3f (%.2fx) %s" % (med, speed, mark))
        print(line)
        for a, p, q in zip(fam, pvals, padj):
            rows.append({"key_type": kt, "size": size, "distribution": dist, "algorithm": a,
                         "speedup": np.nanmedian(base) / np.nanmedian(sub[a].to_numpy()),
                         "p_value": p, "p_holm": q})

    tests = pd.DataFrame(rows)
    sig = int((tests["p_holm"] < 0.05).sum())
    print("\n%d paired comparisons against std::sort, %d significant at 0.05 after Holm."
          % (len(tests), sig))
    floor = min(1.0, 5 * 2.0 / 2 ** n_inst) if n_inst else float("nan")
    print("With %d pairs the smallest Holm-adjusted p this design can reach is %.4f%s"
          % (n_inst, floor, "" if floor <= 0.05 else
             " - too few pairs for any significance claim"))

    if "cache_misses" in df.columns and df["cache_misses"].abs().sum() > 0:
        print("\nhardware counters per sorted key (median over instances)")
        print("%-4s %9s %-14s %-12s %14s %16s %12s" %
              ("key", "n", "distribution", "algorithm", "LLC miss/key", "branch miss/key",
               "cycles/key"))
        for (kt, size, dist), sub in df.groupby(["key_type", "size", "distribution"]):
            for a in [x for x in algos if x in set(sub["algorithm"])]:
                s = sub[sub["algorithm"] == a]
                per_run = s.groupby("instance")[["cache_misses", "branch_misses", "cycles"]].median()
                m = per_run.median()
                print("%-4s %9d %-14s %-12s %14.3f %16.3f %12.1f" %
                      (kt, size, dist, a, m["cache_misses"] / size, m["branch_misses"] / size,
                       m["cycles"] / size))
    tests.to_csv("wilcoxon.csv", index=False)
    print("\nwrote wilcoxon.csv")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "results.csv")
