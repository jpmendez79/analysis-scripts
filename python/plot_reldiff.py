#!/usr/bin/env python3
"""
Plot the relative difference between N data files and a fixed truth file.

Truth file : truth.dat   -> columns 2, 3, 4 used (1-indexed)
Each input : file args   -> columns 4, 5, 6 used (1-indexed)

Relative difference = (file - truth) / truth, computed column by column.
Each input file adds one line to each panel.

Usage:
    python plot_reldiff.py run1.dat run2.dat run3.dat ...
    python plot_reldiff.py run*.dat -o reldiff.png
"""

import argparse
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# ---------------- configuration ----------------
TRUTH_FILE = "truth.dat"
TRUTH_COLS = (2, 3, 4)          # 1-indexed columns in truth.dat
FILE_COLS = (4, 5, 6)           # 1-indexed columns in each input file
X_MIN, X_MAX = 1, 27            # x-axis runs 1..27 (one value per row)
COL_LABELS = (r"$\sin^2(2\theta_{\mu\mu})$",
              r"$\Delta m^2_{41}$",
              r"$g^2$")
USE_ABS = False                 # True -> plot |rel diff| on a log scale
# -----------------------------------------------


def load_cols(path, cols):
    """Load the given 1-indexed columns from a whitespace-delimited file."""
    idx = [c - 1 for c in cols]
    data = np.loadtxt(path, usecols=idx, comments="#", ndmin=2)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", help="data files to compare against truth")
    parser.add_argument("-o", "--output", help="save figure to this file instead of showing it")
    args = parser.parse_args()

    if not os.path.isfile(TRUTH_FILE):
        sys.exit(f"Error: truth file '{TRUTH_FILE}' not found.")

    truth = load_cols(TRUTH_FILE, TRUTH_COLS)
    x_truth = np.arange(X_MIN, X_MIN + len(truth))
    xlabel = ""

    ncols = len(TRUTH_COLS)
    fig, axes = plt.subplots(ncols, 1, sharex=True, figsize=(8, 2.6 * ncols),
                             constrained_layout=True)
    axes = np.atleast_1d(axes)

    # default color cycle minus red, which is reserved for the zero line
    colors = [c for c in plt.rcParams["axes.prop_cycle"].by_key()["color"]
              if mcolors.to_hex(c).lower() != "#d62728"]
    linestyles = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1)), (0, (3, 1, 1, 1))]

    for i, path in enumerate(args.files):
        color = colors[i % len(colors)]
        ls = linestyles[i % len(linestyles)]
        try:
            data = load_cols(path, FILE_COLS)
        except Exception as e:
            print(f"Warning: skipping '{path}': {e}", file=sys.stderr)
            continue

        n = min(len(data), len(truth))
        if len(data) != len(truth):
            print(f"Warning: '{path}' has {len(data)} rows, truth has {len(truth)}; "
                  f"comparing first {n}.", file=sys.stderr)

        t = truth[:n]
        d = data[:n]
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(t != 0, ((d - t) / t) * 100, np.nan)

        label = os.path.basename(path)
        for j, ax in enumerate(axes):
            y = np.abs(rel[:, j]) if USE_ABS else rel[:, j]
            ax.plot(x_truth[:n], y, lw=1.8, color=color, ls=ls, label=label)

    for j, ax in enumerate(axes):
        ax.set_ylabel(f"{COL_LABELS[j]}\nPercent %")
        if USE_ABS:
            ax.set_yscale("log")
        else:
            ax.axhline(0.0, color="red", lw=0.8, ls="--")
        ax.grid(alpha=0.3)

    axes[-1].set_xlim(X_MIN, X_MAX)
    axes[-1].set_xticks(np.arange(X_MIN, X_MAX + 1))
    axes[-1].set_xlabel(xlabel)
    axes[0].legend(fontsize="small", frameon=False, loc="best", handlelength=3.5)
    fig.suptitle(f"Percent difference vs {TRUTH_FILE}")

    if args.output:
        fig.savefig(args.output, dpi=200)
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
