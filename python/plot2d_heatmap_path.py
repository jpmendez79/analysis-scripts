#!/usr/bin/env python3
"""
Plot a 2D heat map from a whitespace-delimited grid file, optionally
overlaying the Minuit2 path (accepted minimum states) and the probe
evaluations produced by split_minuit.sh.

Grid file (one point per line), e.g.:
    109830 215430 240.688 59 0.94406 50 33.4965 30 0.107977
    Default: x = col 5, y = col 7, z = col 3   (columns counted from 1)

Accepted file (split_minuit.sh *_accepted.txt), drawn as the path:
    #state  call  dm2  s22t14  s2t24  g2  chi2(FCN)  Edm  NCalls
    1       12    0.334965  0.0296722  0  4.99611  4.957e-05  2.73e-07  18

Probes file (split_minuit.sh *_probes.txt), drawn as scatter points:
    #phase  call  dm2  s22t14  s2t24  g2  chi2
    iter1   10    0.334965  0.0497678  0  4.13249  0.001183

Columns in these two files are chosen by header name (--xvar / --yvar,
default x = s22t14, y = dm2). Probes are colored by the accepted step
they belong to, on the same color scale as the path, so you can see which
probes Minuit used to reach each point.

Usage:
    python plot2d_heatmap_path.py grid.dat
    python plot2d_heatmap_path.py grid.dat --accepted run_accepted.txt --probes run_probes.txt
    python plot2d_heatmap_path.py grid.dat --accepted run_accepted.txt --probes run_probes.txt \\
        --logx --logy -o out.png
    # only the last 4 accepted points and their probes, zoomed in on them
    python plot2d_heatmap_path.py grid.dat --accepted run_accepted.txt --probes run_probes.txt \\
        --last 4 --zoom -o last4.png
"""
import argparse
import math
import sys

import numpy as np
import matplotlib
import matplotlib.pyplot as plt


def to_float(tok):
    """Parse a token as float; returns nan for labels or junk ('dm2', '-nan', 'NA')."""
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


def read_minuit_table(fname, xvar, yvar):
    """
    Read a split_minuit.sh output file. Columns are found by the names in
    its '#' header line ('chi2(FCN)' is matched as 'chi2').
    Returns (labels, points): the first-column labels and an (N, 2) array.
    """
    names, labels, rows = None, [], []
    with open(fname) as f:
        for lineno, line in enumerate(f, 1):
            toks = line.split()
            if not toks:
                continue
            if toks[0].startswith("#"):
                if names is None:
                    names = [t.lstrip("#").split("(")[0] for t in toks]
                    for v in (xvar, yvar):
                        if v not in names:
                            sys.exit(f"error: column '{v}' not in {fname}; "
                                     f"available: {' '.join(names[1:])}")
                    ix, iy = names.index(xvar), names.index(yvar)
                continue
            if names is None:
                sys.exit(f"error: {fname} has no '#' header line "
                         "(expected split_minuit.sh output)")
            if max(ix, iy) >= len(toks):
                print(f"warning: {fname}:{lineno} has only {len(toks)} columns, skipped",
                      file=sys.stderr)
                continue
            labels.append(toks[0])
            rows.append([to_float(toks[ix]), to_float(toks[iy])])
    return labels, np.array(rows, dtype=float).reshape(-1, 2)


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


def usable(pts, a, x, y):
    """Mask of overlay points that can be drawn: finite, positive on log axes,
    and (with --clip-path) inside the heat-map range."""
    good = np.all(np.isfinite(pts), axis=1)
    if a.logx:
        good &= pts[:, 0] > 0
    if a.logy:
        good &= pts[:, 1] > 0
    if a.clip_path:
        good &= ((pts[:, 0] >= x.min()) & (pts[:, 0] <= x.max()) &
                 (pts[:, 1] >= y.min()) & (pts[:, 1] <= y.max()))
    return good


def padded_range(v, log, frac=0.08):
    """Axis limits around values v with a margin; handles a zero span (a fixed
    parameter) and log axes."""
    lo, hi = np.min(v), np.max(v)
    if log:
        lo, hi = np.log10(lo), np.log10(hi)
        pad = frac * (hi - lo) if hi > lo else 0.1
        return 10 ** (lo - pad), 10 ** (hi + pad)
    pad = frac * (hi - lo) if hi > lo else (0.05 * abs(hi) if hi != 0 else 1e-3)
    return lo - pad, hi + pad


def note_skipped(n, what, a):
    if n:
        print(f"note: skipped {n} {what} point(s) that were nan/inf"
              f"{', non-positive on a log axis' if (a.logx or a.logy) else ''}"
              f"{' or outside the map' if a.clip_path else ''}", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("grid", help="grid/heat-map data file")
    p.add_argument("--accepted", help="split_minuit.sh *_accepted.txt, drawn as the path")
    p.add_argument("--probes", help="split_minuit.sh *_probes.txt, drawn as scatter points")
    p.add_argument("--xcol", type=int, default=5, help="grid x column, 1-based (default 5)")
    p.add_argument("--ycol", type=int, default=7, help="grid y column, 1-based (default 7)")
    p.add_argument("--zcol", type=int, default=3, help="grid z column, 1-based (default 3)")
    p.add_argument("--xvar", default="s22t14",
                   help="accepted/probes column for x, by header name (default s22t14)")
    p.add_argument("--yvar", default="dm2",
                   help="accepted/probes column for y, by header name (default dm2)")
    p.add_argument("--path-xscale", type=float, default=1.0,
                   help="multiply path/probe x by this, to match the grid's units (default 1)")
    p.add_argument("--path-yscale", type=float, default=1.0,
                   help="multiply path/probe y by this, to match the grid's units (default 1)")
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
                   help="drop path and probe points outside the heat map range instead of "
                        "letting them leave the frame")
    p.add_argument("--path-cmap", default="YlOrRd",
                   help="colormap for the path and probes, start -> end "
                        "(default YlOrRd: yellow -> red)")
    p.add_argument("--path-arrows", type=int, default=8,
                   help="number of direction arrows along the path (0 = none, default 8)")
    p.add_argument("--probe-color", default="step",
                   help="'step' = color probes by the accepted step they belong to (default); "
                        "or any matplotlib color, e.g. 'gray'")
    p.add_argument("--probe-size", type=float, default=16, help="probe marker size (default 16)")
    p.add_argument("--no-hesse", action="store_true",
                   help="leave out the Hesse probes (phase 'hesse')")
    p.add_argument("--last", type=int, default=None, metavar="N",
                   help="show only the last N accepted points and the probes that belong "
                        "to them (the probes Minuit spent reaching each of those points, "
                        "plus the Hesse probes)")
    p.add_argument("--zoom", action="store_true",
                   help="set the axes to the drawn path and probes instead of the full heat "
                        "map (useful with --last)")
    p.add_argument("-o", "--output", help="save to file (png/pdf/...) instead of showing")
    a = p.parse_args()
    if a.last is not None and a.last < 1:
        p.error("--last must be at least 1")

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
    scale = np.array([a.path_xscale, a.path_yscale])

    from matplotlib.colors import ListedColormap
    # skip the palest end of the colormap so the start stays visible
    pcmap = ListedColormap(plt.get_cmap(a.path_cmap)(np.linspace(0.3, 1.0, 256)))
    pnorm = None
    label_step = {}   # accepted-state label -> path step index
    first_step = 0    # first step shown (moves up with --last)
    drawn = []        # points actually drawn, for --zoom

    # ---- accepted path ----
    if a.accepted:
        lab, P = read_minuit_table(a.accepted, a.xvar, a.yvar)
        P = P * scale
        if len(P) == 0:
            print("warning: no rows in accepted file", file=sys.stderr)
        else:
            # The same point can appear twice in a row (seed = iteration 0,
            # last iteration = post-Hesse state): keep it once, as one step.
            keep = np.ones(len(P), bool)
            keep[1:] = np.any(P[1:] != P[:-1], axis=1)
            row_step = np.cumsum(keep) - 1
            label_step = dict(zip(lab, row_step))
            P = P[keep]
            nsteps = len(P)
            pstep = np.arange(nsteps)
            if a.last:
                first_step = max(0, nsteps - a.last)
                P, pstep = P[first_step:], pstep[first_step:]
                print(f"note: showing accepted steps {first_step}-{nsteps - 1} "
                      f"of 0-{nsteps - 1}", file=sys.stderr)
            # color scale spans only the steps shown, for contrast
            pnorm = plt.Normalize(first_step, max(nsteps - 1, first_step + 1))

            good = usable(P, a, x, y)
            note_skipped((~good).sum(), "path", a)
            P, pstep = P[good], pstep[good]

            if len(P):
                from matplotlib.collections import LineCollection
                drawn.append(P)
                px, py = P.T
                # one segment per consecutive pair, colored by its starting step
                segs = np.stack([P[:-1], P[1:]], axis=1)
                # dark underlay so the path stands out on any part of the map
                ax.add_collection(LineCollection(segs, colors="black", linewidths=4.5, zorder=3))
                lc = LineCollection(segs, cmap=pcmap, norm=pnorm, linewidths=2.5, zorder=3)
                lc.set_array(pstep[:-1] + 0.5)
                ax.add_collection(lc)
                ax.scatter(px, py, c=pstep, cmap=pcmap, norm=pnorm, s=30,
                           edgecolors="black", linewidths=0.8, zorder=4,
                           label=f"accepted ({len(px)})")
                # arrowheads along the path
                if a.path_arrows > 0 and len(px) > 1:
                    idx = np.unique(np.linspace(0, len(px) - 2,
                                                min(a.path_arrows, len(px) - 1))
                                    .round().astype(int))
                    for i in idx:
                        ax.annotate("", xy=(px[i + 1], py[i + 1]), xytext=(px[i], py[i]),
                                    arrowprops=dict(arrowstyle="-|>",
                                                    fc=pcmap(pnorm(pstep[i] + 0.5)),
                                                    ec="black", lw=0.8, mutation_scale=22,
                                                    shrinkA=0, shrinkB=0),
                                    zorder=5)
                ax.plot(px[0], py[0], "o", ms=9, color=pcmap(pnorm(pstep[0])), mec="black",
                        mew=1, zorder=6, ls="none", label="start")
                ax.plot(px[-1], py[-1], "s", ms=9, color=pcmap(pnorm(pstep[-1])), mec="black",
                        mew=1, zorder=6, ls="none", label="end (best fit)")
            else:
                print("warning: no usable points in accepted file", file=sys.stderr)

    # ---- probe scatter ----
    if a.probes:
        plab, Q = read_minuit_table(a.probes, a.xvar, a.yvar)
        Q = Q * scale
        if a.no_hesse:
            keep = np.array([l != "hesse" for l in plab], bool)
            plab, Q = [l for l, k in zip(plab, keep) if k], Q[keep]

        # Which accepted step each probe belongs to: probes tagged 'iterN' were
        # spent finding state N; 'seed' probes are the gradient at the start;
        # 'hesse' probes are around the final point.
        iters = [int(l[4:]) for l in plab if l.startswith("iter") and l[4:].isdigit()]
        last = (max(label_step.values()) if label_step
                else (max(iters) + 1 if iters else 0))

        def step_of(l):
            if l == "seed":
                return label_step.get("seed", 0)
            if l == "hesse":
                return last
            if l.startswith("iter") and l[4:].isdigit():
                return label_step.get(l[4:], int(l[4:]))
            return math.nan
        qstep = np.array([step_of(l) for l in plab], dtype=float)

        if pnorm is None:   # no accepted file: steps come from the probe labels alone
            if a.last:
                first_step = max(0, last + 1 - a.last)
            pnorm = plt.Normalize(first_step, max(last, first_step + 1))
        if a.last:
            sel = qstep >= first_step       # nan (unknown phase) is dropped too
            Q, qstep = Q[sel], qstep[sel]

        good = usable(Q, a, x, y)
        note_skipped((~good).sum(), "probe", a)
        Q, qstep = Q[good], qstep[good]

        if len(Q):
            drawn.append(Q)
            qx, qy = Q.T
            kw = dict(marker="D", s=a.probe_size, edgecolors="black", linewidths=0.4,
                      alpha=0.85, zorder=3.5, label=f"probes ({len(qx)})")
            if a.probe_color == "step":
                ax.scatter(qx, qy, c=qstep, cmap=pcmap, norm=pnorm, plotnonfinite=True, **kw)
            else:
                ax.scatter(qx, qy, color=a.probe_color, **kw)
        else:
            print("warning: no usable points in probes file", file=sys.stderr)

    if pnorm is not None and (a.accepted or a.probe_color == "step"):
        pcb = fig.colorbar(plt.cm.ScalarMappable(norm=pnorm, cmap=pcmap), ax=ax, pad=0.01)
        from matplotlib.ticker import MaxNLocator
        pcb.locator = MaxNLocator(integer=True)
        pcb.update_ticks()
        pcb.set_label("Minuit step (accepted point index)")
        pcb.outline.set_visible(False)

    if a.accepted or a.probes:
        # keep the axes on the heat map even if the path or probes wander off
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

    if a.zoom:
        if drawn:
            D = np.vstack(drawn)
            ax.set_xlim(padded_range(D[:, 0], a.logx))
            ax.set_ylim(padded_range(D[:, 1], a.logy))
        else:
            print("note: --zoom has nothing to zoom to (no path or probes drawn)",
                  file=sys.stderr)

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
