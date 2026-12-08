#!/usr/bin/env python3
"""
Plot a 2D heat map from a whitespace-delimited grid file, optionally
overlaying a path from a second file.

Grid file (one point per line), e.g.:
    109830 215430 240.688 59 0.94406 50 33.4965 30 0.107977
    Default: x = col 5, y = col 7, z = col 3   (columns counted from 1)

Path file, e.g.:
    307  dm2 -4.04287e+14  s22t14 0.999998  s2t24 0  g2 0.107978  chi2 -nan
    Default: x = token 4, y = token 2   (tokens counted from 0, so x is the
    value after "s22t14" and y is the value after "dm2")

Usage:
    python heatmap_path.py grid.dat
    python heatmap_path.py grid.dat --path path.dat
    python heatmap_path.py grid.dat --path path.dat --logy -o out.png
"""
import argparse
import math
import sys

import numpy as np
import matplotlib
import matplotlib.pyplot as plt


def to_float(tok):
    """Parse a token as float; returns nan for labels or junk ('dm2', '-nan')."""
    try:
        return float(tok)
    except ValueError:
        return math.nan


def read_columns(fname, cols):
    """Read the given 0-based token positions from each line of a file."""
    rows = []
    with open(fname) as f:
        for lineno, line in enumerate(f, 1):
            toks = line.split()
            if not toks or toks[0].startswith("#"):
                continue
            if max(cols) >= len(toks):
                print(f"warning: {fname}:{lineno} has only {len(toks)} columns, skipped",
                      file=sys.stderr)
                continue
            rows.append([to_float(toks[c]) for c in cols])
    return np.array(rows, dtype=float).reshape(-1, len(cols))


def grid_from_points(x, y, z, agg, bins):
    """
    Turn scattered (x, y, z) into a 2D array.
    If the points sit on a regular grid (few unique x and y), use those
    values directly; otherwise bin them. Multiple z values landing in one
    cell are combined with `agg` (min is the profile for a chi2 scan).
    """
    aggfun = {"min": np.fmin, "max": np.fmax}.get(agg)
    ux, uy = np.unique(x), np.unique(y)
    on_grid = len(ux) * len(uy) <= 4 * len(x) and len(ux) > 1 and len(uy) > 1

    if on_grid and bins is None:
        ix = np.searchsorted(ux, x)
        iy = np.searchsorted(uy, y)
        xc, yc = ux, uy
    else:
        nb = bins or 100
        xe = np.linspace(x.min(), x.max(), nb + 1)
        ye = np.linspace(y.min(), y.max(), nb + 1)
        ix = np.clip(np.digitize(x, xe) - 1, 0, nb - 1)
        iy = np.clip(np.digitize(y, ye) - 1, 0, nb - 1)
        xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])

    Z = np.full((len(yc), len(xc)), np.nan)
    if aggfun is not None:
        for i, j, v in zip(iy, ix, z):
            Z[i, j] = v if np.isnan(Z[i, j]) else aggfun(Z[i, j], v)
    else:  # mean
        s = np.zeros_like(Z)
        n = np.zeros_like(Z)
        np.add.at(s, (iy, ix), z)
        np.add.at(n, (iy, ix), 1)
        with np.errstate(invalid="ignore"):
            Z = np.where(n > 0, s / n, np.nan)
    return xc, yc, Z


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("grid", help="grid/heat-map data file")
    p.add_argument("--path", help="optional path file to draw on top")
    p.add_argument("--xcol", type=int, default=5, help="grid x column, 1-based (default 5)")
    p.add_argument("--ycol", type=int, default=7, help="grid y column, 1-based (default 7)")
    p.add_argument("--zcol", type=int, default=3, help="grid z column, 1-based (default 3)")
    p.add_argument("--path-xcol", type=int, default=4,
                   help="path x token, 0-based (default 4 = value after 's22t14')")
    p.add_argument("--path-ycol", type=int, default=2,
                   help="path y token, 0-based (default 2 = value after 'dm2')")
    p.add_argument("--agg", choices=["min", "mean", "max"], default="min",
                   help="how to combine z values that share an (x,y) cell (default min)")
    p.add_argument("--bins", type=int, default=None,
                   help="force binning with N bins per axis (default: auto-detect grid)")
    p.add_argument("--logx", action="store_true", help="log-scale x axis")
    p.add_argument("--logy", action="store_true", help="log-scale y axis")
    p.add_argument("--logz", action="store_true", help="log color scale")
    p.add_argument("--zmin", type=float, help="color scale minimum")
    p.add_argument("--zmax", type=float, help="color scale maximum")
    p.add_argument("--cmap", default="Blues_r",
                   help="matplotlib colormap (default Blues_r: dark = low z)")
    p.add_argument("--xlabel", default=r"$\sin^2 2\theta_{14}$")
    p.add_argument("--ylabel", default=r"$\Delta m^2$")
    p.add_argument("--zlabel", default=r"$\chi^2$")
    p.add_argument("--title", default=None)
    p.add_argument("--clip-path", action="store_true",
                   help="drop path points outside the heat map range instead of "
                        "letting them leave the frame")
    p.add_argument("--path-cmap", default="YlOrRd",
                   help="colormap for the path, start -> end (default YlOrRd: yellow -> red)")
    p.add_argument("--path-arrows", type=int, default=8,
                   help="number of direction arrows along the path (0 = none, default 8)")
    p.add_argument("-o", "--output", help="save to file (png/pdf/...) instead of showing")
    a = p.parse_args()

    if a.output:
        matplotlib.use("Agg")

    # ---- heat map ----
    d = read_columns(a.grid, [a.xcol - 1, a.ycol - 1, a.zcol - 1])
    d = d[np.all(np.isfinite(d), axis=1)]
    if len(d) == 0:
        sys.exit(f"error: no finite (x, y, z) rows in {a.grid}")
    x, y, z = d.T
    xc, yc, Z = grid_from_points(x, y, z, a.agg, a.bins)

    fig, ax = plt.subplots(figsize=(7, 5.5), constrained_layout=True)
    # Z keeps the real data; Zdisp is only what gets colored. The color
    # scale must never move the minimum marker.
    Zdisp = Z
    norm = None
    if a.logz:
        from matplotlib.colors import LogNorm
        Zpos = Z[Z > 0]
        if Zpos.size == 0:
            sys.exit("error: --logz needs at least one positive z value")
        vmin = a.zmin if (a.zmin is not None and a.zmin > 0) else Zpos.min()
        vmax = a.zmax if a.zmax is not None else Zpos.max()
        if a.zmin is not None and a.zmin <= 0:
            print(f"note: --zmin {a.zmin:g} can't go on a log scale; using {vmin:.4g}",
                  file=sys.stderr)
        norm = LogNorm(vmin=vmin, vmax=vmax)
        # z <= 0 can't be shown on a log scale: draw those cells in the
        # lowest color instead of leaving holes
        Zdisp = np.where(Z > 0, Z, np.where(np.isnan(Z), np.nan, vmin))
    mesh = ax.pcolormesh(xc, yc, Zdisp, cmap=a.cmap, shading="nearest", norm=norm,
                         vmin=None if norm else a.zmin, vmax=None if norm else a.zmax)
    cb = fig.colorbar(mesh, ax=ax)
    cb.set_label(a.zlabel)
    cb.outline.set_visible(False)

    # Mark the true minimum of the data (independent of the color scale)
    imin = np.unravel_index(np.nanargmin(Z), Z.shape)
    ax.plot(xc[imin[1]], yc[imin[0]], marker="*", ms=14, color="white",
            mec="black", mew=1, ls="none", label=f"map min ({np.nanmin(Z):.4g})", zorder=4)

    xlim, ylim = ax.get_xlim(), ax.get_ylim()

    # ---- path overlay ----
    if a.path:
        pth = read_columns(a.path, [a.path_xcol, a.path_ycol])
        good = np.all(np.isfinite(pth), axis=1)
        if a.logx:
            good &= pth[:, 0] > 0
        if a.logy:
            good &= pth[:, 1] > 0
        nbad = (~good).sum()
        pth = pth[good]
        if a.clip_path and len(pth):
            inside = ((pth[:, 0] >= x.min()) & (pth[:, 0] <= x.max()) &
                      (pth[:, 1] >= y.min()) & (pth[:, 1] <= y.max()))
            nbad += (~inside).sum()
            pth = pth[inside]
        if nbad:
            print(f"note: skipped {nbad} path point(s) that were nan/inf"
                  f"{', non-positive on a log axis' if (a.logx or a.logy) else ''}"
                  f"{' or outside the map' if a.clip_path else ''}", file=sys.stderr)
        if len(pth):
            from matplotlib.collections import LineCollection
            px, py = pth.T
            step = np.arange(len(px))
            from matplotlib.colors import ListedColormap
            # skip the palest end of the colormap so the start stays visible
            pcmap = ListedColormap(plt.get_cmap(a.path_cmap)(np.linspace(0.3, 1.0, 256)))
            pnorm = plt.Normalize(0, max(len(px) - 1, 1))
            # one segment per consecutive pair, colored by its starting step
            segs = np.stack([pth[:-1], pth[1:]], axis=1)
            # white underlay so the path stands out on any part of the map
            ax.add_collection(LineCollection(segs, colors="black", linewidths=4.5, zorder=3))
            lc = LineCollection(segs, cmap=pcmap, norm=pnorm, linewidths=2.5, zorder=3)
            lc.set_array(step[:-1] + 0.5)
            ax.add_collection(lc)
            ax.scatter(px, py, c=step, cmap=pcmap, norm=pnorm, s=14,
                       edgecolors="black", linewidths=0.6, zorder=4)
            # arrowheads along the path
            if a.path_arrows > 0 and len(px) > 1:
                idx = np.unique(np.linspace(0, len(px) - 2, min(a.path_arrows, len(px) - 1))
                                .round().astype(int))
                for i in idx:
                    ax.annotate("", xy=(px[i + 1], py[i + 1]), xytext=(px[i], py[i]),
                                arrowprops=dict(arrowstyle="-|>", fc=pcmap(pnorm(i + 0.5)),
                                                ec="black", lw=0.8, mutation_scale=22,
                                                shrinkA=0, shrinkB=0),
                                zorder=5)
            ax.plot(px[0], py[0], "o", ms=9, color=pcmap(pnorm(0)), mec="black", mew=1,
                    zorder=6, ls="none", label="start")
            ax.plot(px[-1], py[-1], "s", ms=9, color=pcmap(pnorm(len(px) - 1)), mec="black",
                    mew=1, zorder=6, ls="none", label="end")
            pcb = fig.colorbar(plt.cm.ScalarMappable(norm=pnorm, cmap=pcmap), ax=ax,
                               pad=0.01)
            pcb.set_label("path step (file order)")
            pcb.outline.set_visible(False)
        else:
            print("warning: no usable points in path file", file=sys.stderr)
        # keep the axes on the heat map even if the path wanders off
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

    if a.logx:
        ax.set_xscale("log")
    if a.logy:
        ax.set_yscale("log")
    ax.set_xlabel(a.xlabel)
    ax.set_ylabel(a.ylabel)
    if a.title:
        ax.set_title(a.title)
    ax.legend(loc="best", framealpha=0.85, fontsize=9)

    if a.output:
        fig.savefig(a.output, dpi=200)
        print(f"saved {a.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
