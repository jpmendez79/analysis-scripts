#!/usr/bin/env python3
"""
3D heatmap of grid data from a whitespace-separated text file.

Expected columns (1-based, as in the file):
    1: row id (ignored)
    2: value               -> colour
    3: i index             -> x
    5: j index             -> y
    7: k index             -> z
With --values the axes use the actual values in columns 4, 6, 8 instead of
the indices, on log-scaled axes by default (--log, e.g. --log xy, --log none).
The colour value (column 2) is never log-scaled.

Optional path (--path FILE), e.g. a fit/minimizer trajectory:
    1-based columns given by --path-cols T X Y Z (default 1 5 3 9), e.g.
      37  dm2 3.34965  s22t14 0.0334891  s2t24 0  g2 0.00501187  chi2 9.53e-09
    The path's x, y, z are drawn in the SAME coordinates as the heatmap grid
    (no rescaling). The curve is smoothed through the points (--method) and
    coloured by t; start = green, end = red, --mark / --point = blue.

Backends
--------
  matplotlib (default) : interactive window, rotate/zoom with the mouse,
                         sliders to set the visible value range (cuts away
                         the outer layers so you can see inside the volume).
  plotly               : true volume rendering in the browser (WebGL),
                         fast even for 60^3+ grids.
  root                 : CERN ROOT TH3D drawn with "BOX2Z" in a TCanvas
                         (rotate with the mouse, right-click for options).

Examples
--------
  python plot3d_heatmap.py data.txt
  python plot3d_heatmap.py data.txt --min-pct 90 --cmap inferno
  python plot3d_heatmap.py data.txt --backend plotly
  python plot3d_heatmap.py data.txt --backend root
  python plot3d_heatmap.py data.txt --values             # actual values, log x y z
  python plot3d_heatmap.py data.txt --values --log xy     # z linear
  python plot3d_heatmap.py data.txt --path output.txt --mark 39
  python plot3d_heatmap.py data.txt --path output.txt --backend plotly
"""

import argparse
import sys

import numpy as np

# 0-based column indices (the file's 1-based columns are:
#   2 = value, 3/5/7 = linear grid indices, 4/6/8 = actual coordinate values)
COL_VALUE = 2
COL_IX, COL_IY, COL_IZ = 3, 5, 7     # grid indices  (default axes)
COL_VX, COL_VY, COL_VZ = 4, 6, 8     # actual values (--values)


# --------------------------------------------------------------------------- #
# Data loading
# --------------------------------------------------------------------------- #
def load_grid(path, agg="mean"):
    """Read the file and return (ix, iy, iz, values, coords) with one entry per
    unique grid cell. Duplicate cells are combined with `agg`. `coords` is an
    (N, 3) array of the actual values in columns 4, 6, 8."""
    data = np.loadtxt(path, usecols=(COL_VALUE, COL_IX, COL_IY, COL_IZ,
                                     COL_VX, COL_VY, COL_VZ), ndmin=2)
    vals = data[:, 0]
    idx = data[:, 1:4].astype(np.int64)
    coords = data[:, 4:7]

    # Combine duplicates, if any
    uniq, first, inv = np.unique(idx, axis=0, return_index=True, return_inverse=True)
    coords = coords[first]
    inv = inv.ravel()
    if len(uniq) != len(idx):
        print(f"Note: {len(idx) - len(uniq)} duplicate grid cells, combined with '{agg}'.")
        if agg == "sum":
            out = np.bincount(inv, weights=vals)
        elif agg == "max":
            out = np.full(len(uniq), -np.inf)
            np.maximum.at(out, inv, vals)
        else:  # mean
            out = np.bincount(inv, weights=vals) / np.bincount(inv)
        vals = out
    else:
        vals = vals[first]
    idx = uniq

    return idx[:, 0], idx[:, 1], idx[:, 2], vals, coords


def make_geometry(ix, iy, iz, coords, args):
    """Decide what the x/y/z axes show. Returns a dict with per-cell plot
    coordinates (px, py, pz), per-index lookup tables (tables), axis titles,
    which axes are log, and a transform `tf(axis, values)` for other points
    (the path) so they land in the same plot coordinates."""
    idx = (ix, iy, iz)
    names = "xyz"
    if not args.values:
        log = (False, False, False)
        titles = {   # same labels in each backend's own syntax
            "plotly": ("sin<sup>2</sup>2θ<sub>μμ</sub>", "j (col 5)", "k (col 7)"),
            "matplotlib": (r"$\sin^2 2\theta_{\mu\mu}$", "j (col 5)", "k (col 7)"),
            "root": ("sin^{2}2#theta_{#mu#mu}", "j (col 5)", "k (col 7)"),
        }
        raw = [a.astype(float) for a in idx]
    else:
        log = tuple(n in args.log for n in names)
        titles = {   # same labels in each backend's own syntax
            "plotly": ("sin<sup>2</sup>2θ<sub>μμ</sub>",
                       "Δm<sup>2</sup><sub>41</sub> [eV<sup>2</sup>]",
                       "g<sup>2</sup>"),
            "matplotlib": (r"$\sin^2 2\theta_{\mu\mu}$",
                           r"$\Delta m^2_{41}$ [eV$^2$]",
                           r"$g^2$"),
            "root": ("sin^{2}2#theta_{#mu#mu}",
                     "#Deltam^{2}_{41} [eV^{2}]",
                     "g^{2}"),
        }
        raw = [coords[:, a] for a in range(3)]
        for a in range(3):
            if log[a] and np.any(raw[a] <= 0):
                sys.exit(f"Error: column {(4, 6, 8)[a]} has values <= 0, can't use a log "
                         f"{names[a]} axis. Use e.g. --log {names.replace(names[a], '') or 'none'}")

    def tf(a, v):
        v = np.asarray(v, dtype=float)
        return np.log10(v) if log[a] else v

    pc = [tf(a, raw[a]) for a in range(3)]
    tables = []
    for a in range(3):
        t = np.full(np.ptp(idx[a]) + 1, np.nan)
        t[idx[a] - idx[a].min()] = pc[a]
        tables.append(t)
    return dict(px=pc[0], py=pc[1], pz=pc[2], tables=tables, titles=titles, log=log, tf=tf)


def log_ticks(lo, hi):
    """Tick positions (in log10 space) and labels showing the actual values."""
    if hi - lo >= 2:
        vals = np.arange(np.ceil(lo), np.floor(hi) + 1)
    else:
        vals = np.linspace(lo, hi, 5)
    return vals, [f"{10 ** v:.3g}" for v in vals]


def to_dense(ix, iy, iz, vals, fill=np.nan):
    """Place sparse cells into a dense 3D array indexed [x, y, z]."""
    x0, y0, z0 = ix.min(), iy.min(), iz.min()
    shape = (ix.max() - x0 + 1, iy.max() - y0 + 1, iz.max() - z0 + 1)
    cube = np.full(shape, fill, dtype=float)
    cube[ix - x0, iy - y0, iz - z0] = vals
    return cube, (x0, y0, z0)


def load_path(args, geo):
    """Read the path file. Returns a dict with the data points (t, x, y, z),
    the smoothed curve (ts, xs, ys, zs), the index of --mark, and --point."""
    if not args.path:
        return None
    ct, cx, cy, cz = (c - 1 for c in args.path_cols)   # to 0-based
    t, x, y, z = np.loadtxt(args.path, usecols=(ct, cx, cy, cz), unpack=True, ndmin=2)
    order = np.argsort(t)
    t, x, y, z = t[order], x[order], y[order], z[order]
    # splines need strictly increasing t: drop repeated t values
    t, keep = np.unique(t, return_index=True)
    x, y, z = x[keep], y[keep], z[keep]

    # put the path into the same plot coordinates as the grid (log10 on log axes)
    bad = np.zeros(len(t), bool)
    for a, v in enumerate((x, y, z)):
        if geo["log"][a]:
            bad |= v <= 0
    if bad.any():
        print(f"note: dropping {bad.sum()} path points with values <= 0 on a log axis")
        t, x, y, z = t[~bad], x[~bad], y[~bad], z[~bad]
    x, y, z = geo["tf"](0, x), geo["tf"](1, y), geo["tf"](2, z)

    if args.method == "linear" or len(t) < 3:
        ts, xs, ys, zs = t, x, y, z
    else:
        from scipy.interpolate import CubicSpline, PchipInterpolator
        Interp = CubicSpline if args.method == "cubic" else PchipInterpolator
        ts = np.linspace(t[0], t[-1], args.npts)
        xs, ys, zs = (Interp(t, v)(ts) for v in (x, y, z))

    mark = None
    if args.mark is not None:
        mark = int(np.argmin(np.abs(t - args.mark)))   # nearest data row in t
        if t[mark] != args.mark:
            print(f"note: no path row with t={args.mark:g}; using nearest t={t[mark]:g}")

    print(f"Loaded path: {len(t)} points, t {t[0]:g} .. {t[-1]:g}")
    point = args.point
    if point is not None:
        point = tuple(float(geo["tf"](a, point[a])) for a in range(3))
    return dict(t=t, x=x, y=y, z=z, ts=ts, xs=xs, ys=ys, zs=zs,
                mark=mark, point=point, point_raw=args.point)


def extents(ix, iy, iz, path):   # takes plot coordinates
    """Axis limits covering the grid and (if given) the path / extra point."""
    xs, ys, zs = [ix.astype(float)], [iy.astype(float)], [iz.astype(float)]
    if path is not None:
        xs += [path["x"], path["xs"]]
        ys += [path["y"], path["ys"]]
        zs += [path["z"], path["zs"]]
        if path["point"] is not None:
            px, py, pz = path["point"]
            xs.append([px]); ys.append([py]); zs.append([pz])
    lims = []
    for v in (np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)):
        lo, hi = float(v.min()), float(v.max())
        pad = 0.03 * (hi - lo) if hi > lo else (abs(lo) * 0.05 or 1e-3)
        lims.append((lo - pad, hi + pad))
    return lims


# --------------------------------------------------------------------------- #
# Matplotlib backend
# --------------------------------------------------------------------------- #
def plot_matplotlib(ix, iy, iz, vals, args, path, geo):
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, TextBox
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    dmin, dmax = float(vals.min()), float(vals.max())
    lo0 = args.vmin if args.vmin is not None else float(np.percentile(vals, args.min_pct))
    hi0 = args.vmax if args.vmax is not None else dmax
    # slider range covers the data and any value given on the command line
    smin, smax = min(dmin, lo0, hi0), max(dmax, lo0, hi0)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_axes([0.0, 0.15, 0.76 if path else 0.85, 0.82], projection="3d")
    ax.computed_zorder = False          # so the path is always drawn on top
    cax = fig.add_axes([0.88, 0.25, 0.025, 0.6])
    tax = fig.add_axes([0.81, 0.25, 0.02, 0.6]) if path else None
    px, py, pz = geo["px"], geo["py"], geo["pz"]
    lims = extents(px, py, pz, path)
    ax_lo = fig.add_axes([0.15, 0.07, 0.52, 0.025])
    ax_hi = fig.add_axes([0.15, 0.03, 0.52, 0.025])
    ax_tlo = fig.add_axes([0.80, 0.065, 0.12, 0.033])
    ax_thi = fig.add_axes([0.80, 0.025, 0.12, 0.033])

    cmap = plt.get_cmap(args.cmap)
    norm = plt.Normalize(lo0, hi0)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, cax=cax, label="value (col 2)")

    path_cmap = plt.get_cmap(args.path_cmap)
    if path:
        t_norm = plt.Normalize(path["t"][0], path["t"][-1])
        fig.colorbar(plt.cm.ScalarMappable(norm=t_norm, cmap=path_cmap), cax=tax, label="t (path)")
        tax.yaxis.set_ticks_position("left")
        tax.yaxis.set_label_position("left")

    def draw_path():
        P = path
        pts = np.column_stack([P["xs"], P["ys"], P["zs"]]).reshape(-1, 1, 3)
        segs = np.concatenate([pts[:-1], pts[1:]], axis=1)
        lc = Line3DCollection(segs, cmap=path_cmap, norm=t_norm,
                              linewidth=args.path_width, zorder=10)
        lc.set_array(0.5 * (P["ts"][:-1] + P["ts"][1:]))
        ax.add_collection(lc)
        ax.scatter(P["x"], P["y"], P["z"], c=P["t"], cmap=path_cmap, norm=t_norm, s=14,
                   edgecolors="k", linewidths=0.3, depthshade=False, zorder=11)
        ax.scatter(P["x"][0], P["y"][0], P["z"][0], color="green", s=60, zorder=12,
                   depthshade=False, label=f"start (t={P['t'][0]:g})")
        ax.scatter(P["x"][-1], P["y"][-1], P["z"][-1], color="red", s=60, zorder=12,
                   depthshade=False, label=f"end (t={P['t'][-1]:g})")
        if P["mark"] is not None:
            i = P["mark"]
            ax.scatter(P["x"][i], P["y"][i], P["z"][i], color="blue", s=60, zorder=12,
                       depthshade=False, label=f"t={P['t'][i]:g}")
        if P["point"] is not None:
            qx, qy, qz = P["point"]
            rx, ry, rz = P["point_raw"]
            ax.scatter(qx, qy, qz, color="blue", s=60, zorder=12, depthshade=False,
                       label=f"({rx:g}, {ry:g}, {rz:g})")
        ax.legend(loc="upper left")

    def draw(lo, hi):
        ax.cla()
        # min/max set both which cells are shown and the colour-scale limits
        norm.vmin, norm.vmax = lo, (hi if hi > lo else lo + 1e-12)
        m = (vals >= lo) & (vals <= hi)
        v = vals[m]
        rgba = cmap(norm(v))
        # opacity rises with value inside the visible window, so low-value
        # outer cells are faint and the high-value core shows through
        t = (v - lo) / (hi - lo) if hi > lo else np.ones_like(v)
        rgba[:, 3] = args.alpha * (0.05 + 0.95 * t ** args.alpha_gamma)
        ax.scatter(px[m], py[m], pz[m], c=rgba,
                   s=args.marker_size, marker="s",
                   depthshade=False, edgecolors="none", zorder=1)
        if path:
            draw_path()
        ax.set_xlim(*lims[0])
        ax.set_ylim(*lims[1])
        ax.set_zlim(*lims[2])
        for a, (axis, setlab) in enumerate(((ax.xaxis, ax.set_xlabel),
                                            (ax.yaxis, ax.set_ylabel),
                                            (ax.zaxis, ax.set_zlabel))):
            setlab(geo["titles"]["matplotlib"][a])
            if geo["log"][a]:
                tv, tt = log_ticks(*lims[a])
                axis.set_ticks(tv)
                axis.set_ticklabels(tt)
        ax.set_title(f"{args.file}   —   showing {m.sum():,} / {len(vals):,} cells")
        sm.set_norm(norm)
        cbar.update_normal(sm)

    s_lo = Slider(ax_lo, "min value", smin, smax, valinit=lo0)
    s_hi = Slider(ax_hi, "max value", smin, smax, valinit=hi0)
    t_lo = TextBox(ax_tlo, "min ", initial=f"{lo0:.6g}")
    t_hi = TextBox(ax_thi, "max ", initial=f"{hi0:.6g}")
    busy = [False]   # guard so slider <-> text box updates don't loop

    def update(_=None):
        if busy[0]:
            return
        busy[0] = True
        lo, hi = min(s_lo.val, s_hi.val), max(s_lo.val, s_hi.val)
        t_lo.set_val(f"{lo:.6g}")
        t_hi.set_val(f"{hi:.6g}")
        busy[0] = False
        # keep the 3D view angle when redrawing
        elev, azim = ax.elev, ax.azim
        draw(lo, hi)
        ax.view_init(elev=elev, azim=azim)
        fig.canvas.draw_idle()

    def widen_sliders(x):
        """Let typed values go outside the current slider range."""
        for s in (s_lo, s_hi):
            if x < s.valmin:
                s.valmin = x
            if x > s.valmax:
                s.valmax = x
            s.ax.set_xlim(s.valmin, s.valmax)

    def submit(slider, text):
        if busy[0]:
            return
        try:
            x = float(text)
        except ValueError:
            return
        widen_sliders(x)
        slider.set_val(x)   # triggers update()

    t_lo.on_submit(lambda txt: submit(s_lo, txt))
    t_hi.on_submit(lambda txt: submit(s_hi, txt))
    s_lo.on_changed(update)
    s_hi.on_changed(update)
    draw(lo0, hi0)

    if args.save:
        fig.savefig(args.save, dpi=150)
        print(f"Saved {args.save}")
    if not args.no_show:
        print("Drag to rotate, right-drag / scroll to zoom. Sliders / boxes set the visible range and colour scale (type a value, press Enter).")
        plt.show()


# --------------------------------------------------------------------------- #
# Plotly backend (browser, WebGL volume rendering)
# --------------------------------------------------------------------------- #
def plot_plotly(ix, iy, iz, vals, args, path, geo):
    """Writes a single self-contained HTML file (plotly.js + data embedded),
    with min/max sliders and typed min/max boxes. Works offline."""
    import json
    import plotly.graph_objects as go

    dmin, dmax = float(vals.min()), float(vals.max())
    lo = args.vmin if args.vmin is not None else float(np.percentile(vals, args.min_pct))
    hi = args.vmax if args.vmax is not None else dmax
    smin, smax = min(dmin, lo, hi), max(dmax, lo, hi)
    complete = len(vals) == (np.ptp(ix) + 1) * (np.ptp(iy) + 1) * (np.ptp(iz) + 1)

    if complete:
        cube, (x0, y0, z0) = to_dense(ix, iy, iz, vals)
        I, J, K = np.indices(cube.shape)
        tx, ty, tz = geo["tables"]
        trace = go.Volume(
            x=tx[I.ravel()], y=ty[J.ravel()], z=tz[K.ravel()],
            value=cube.ravel().astype(np.float32),
            isomin=lo, isomax=hi, cmin=lo, cmax=hi,
            opacity=args.alpha * 0.3, surface_count=args.surfaces,
            colorscale=args.cmap, colorbar=dict(title="value"),
        )
        full_data_js = "null"
    else:
        print("Grid is not complete; using a 3D scatter instead of volume rendering.")
        m = (vals >= lo) & (vals <= hi)
        trace = go.Scatter3d(
            x=geo["px"][m].tolist(), y=geo["py"][m].tolist(), z=geo["pz"][m].tolist(), mode="markers",
            marker=dict(size=3, color=vals[m].tolist(), colorscale=args.cmap, cmin=lo, cmax=hi,
                        opacity=args.alpha, colorbar=dict(title="value")),
        )
        # full arrays kept in the page so the controls can re-filter points
        full_data_js = json.dumps({"x": geo["px"].tolist(), "y": geo["py"].tolist(),
                                   "z": geo["pz"].tolist(),
                                   "v": np.round(vals, 8).tolist()})

    # ---- plotly sliders (fixed steps); the actual update is done in JS ----
    steps_vals = np.linspace(smin, smax, args.slider_steps)

    def make_slider(name, init, y):
        active = int(np.argmin(np.abs(steps_vals - init)))
        return dict(
            name=name, active=active, x=0.05, len=0.9, y=y, yanchor="top",
            currentvalue=dict(prefix=f"{name}: ", visible=True),
            pad=dict(t=10, b=0),
            steps=[dict(method="skip", label=f"{v:.4g}", value=repr(float(v)))
                   for v in steps_vals],
        )

    fig = go.Figure(trace)   # heatmap is trace 0; the controls only touch trace 0

    if path:
        P = path
        fig.add_trace(go.Scatter3d(
            x=P["xs"], y=P["ys"], z=P["zs"], mode="lines", name="path",
            line=dict(color=P["ts"], colorscale=args.path_cmap, width=6),
            text=[f"t={v:.4g}" for v in P["ts"]], hoverinfo="text+x+y+z"))
        fig.add_trace(go.Scatter3d(
            x=P["x"], y=P["y"], z=P["z"], mode="markers", name="path points",
            marker=dict(size=3, color=P["t"], colorscale=args.path_cmap,
                        line=dict(color="black", width=1)),
            text=[f"t={v:g}" for v in P["t"]], hoverinfo="text+x+y+z"))

        def dot(xx, yy, zz, color, name):
            fig.add_trace(go.Scatter3d(x=[xx], y=[yy], z=[zz], mode="markers", name=name,
                                       marker=dict(size=7, color=color)))
        dot(P["x"][0], P["y"][0], P["z"][0], "green", f"start (t={P['t'][0]:g})")
        dot(P["x"][-1], P["y"][-1], P["z"][-1], "red", f"end (t={P['t'][-1]:g})")
        if P["mark"] is not None:
            i = P["mark"]
            dot(P["x"][i], P["y"][i], P["z"][i], "blue", f"t={P['t'][i]:g}")
        if P["point"] is not None:
            qx, qy, qz = P["point"]
            rx, ry, rz = P["point_raw"]
            dot(qx, qy, qz, "blue", f"({rx:g}, {ry:g}, {rz:g})")

    lims = extents(geo["px"], geo["py"], geo["pz"], path)

    def axis(a):
        d = dict(title=geo["titles"]["plotly"][a], range=list(lims[a]))
        if geo["log"][a]:
            tv, tt = log_ticks(*lims[a])
            d.update(tickvals=list(tv), ticktext=tt)
        return d
    fig.update_layout(
        title=args.file,
        legend=dict(x=0, y=1),
        scene=dict(xaxis=axis(0), yaxis=axis(1), zaxis=axis(2),
                   aspectmode="cube"),
        sliders=[make_slider("min", lo, 0.0), make_slider("max", hi, -0.12)],
        margin=dict(b=160),
        height=850,
    )

    # ---- JavaScript: text boxes + slider handling ----
    js = r"""
var gd = document.getElementById('{plot_id}');
var FULL = __FULL__;
var STEPS = __STEPS__;
var state = {lo: __LO__, hi: __HI__};
var busy = false;

function nearest(v) {
    var best = 0;
    for (var i = 1; i < STEPS.length; i++)
        if (Math.abs(STEPS[i] - v) < Math.abs(STEPS[best] - v)) best = i;
    return best;
}

function apply(lo, hi) {
    if (lo > hi) { var t = lo; lo = hi; hi = t; }
    state.lo = lo; state.hi = hi;
    boxLo.value = +lo.toPrecision(6);
    boxHi.value = +hi.toPrecision(6);
    if (FULL === null) {
        // volume: min/max set both the drawn range and the colour scale
        Plotly.restyle(gd, {isomin: lo, isomax: hi, cmin: lo, cmax: hi}, [0]);
    } else {
        var x = [], y = [], z = [], v = [];
        for (var i = 0; i < FULL.v.length; i++) {
            if (FULL.v[i] >= lo && FULL.v[i] <= hi) {
                x.push(FULL.x[i]); y.push(FULL.y[i]); z.push(FULL.z[i]); v.push(FULL.v[i]);
            }
        }
        Plotly.restyle(gd, {x: [x], y: [y], z: [z], 'marker.color': [v],
                            'marker.cmin': lo, 'marker.cmax': hi}, [0]);
    }
}

function syncSliders() {
    busy = true;
    Plotly.relayout(gd, {'sliders[0].active': nearest(state.lo),
                         'sliders[1].active': nearest(state.hi)})
          .then(function () { busy = false; });
}

// text boxes above the plot
var bar = document.createElement('div');
bar.style.cssText = 'font-family:sans-serif;font-size:14px;margin:8px 0 0 60px;';
bar.innerHTML = 'min <input id="boxLo" type="number" step="any" style="width:9em"> ' +
                '&nbsp; max <input id="boxHi" type="number" step="any" style="width:9em"> ' +
                '<button id="boxApply">Apply</button> ' +
                '<span style="color:#888">(type values and press Enter; they may lie outside the slider range)</span>';
gd.parentNode.insertBefore(bar, gd);
var boxLo = document.getElementById('boxLo');
var boxHi = document.getElementById('boxHi');
boxLo.value = +state.lo.toPrecision(6);
boxHi.value = +state.hi.toPrecision(6);

function fromBoxes() {
    var lo = parseFloat(boxLo.value), hi = parseFloat(boxHi.value);
    if (isNaN(lo) || isNaN(hi)) return;
    apply(lo, hi);
    syncSliders();
}
document.getElementById('boxApply').onclick = fromBoxes;
[boxLo, boxHi].forEach(function (b) {
    b.addEventListener('keydown', function (e) { if (e.key === 'Enter') fromBoxes(); });
});

gd.on('plotly_sliderchange', function (e) {
    if (busy) return;
    var v = parseFloat(e.step.value);
    if (e.slider.name === 'min') apply(v, state.hi);
    else apply(state.lo, v);
});
"""
    js = (js.replace("__FULL__", full_data_js)
            .replace("__STEPS__", json.dumps([float(v) for v in steps_vals]))
            .replace("__LO__", repr(float(lo)))
            .replace("__HI__", repr(float(hi))))

    out = args.save or "heatmap3d.html"
    if not out.endswith(".html"):
        out += ".html"
    # include_plotlyjs=True embeds the full plotly library -> one standalone file
    fig.write_html(out, include_plotlyjs=True, full_html=True, post_script=js)
    print(f"Saved {out} (self-contained; open it on any computer, no internet needed)")
    if not args.no_show:
        import webbrowser, os
        webbrowser.open("file://" + os.path.abspath(out))


# --------------------------------------------------------------------------- #
# CERN ROOT backend
# --------------------------------------------------------------------------- #
def plot_root(ix, iy, iz, vals, args, path, geo):
    import ROOT
    from array import array

    def edges(table):
        """Bin edges halfway between grid coordinates (works for any spacing)."""
        c = np.sort(table[~np.isnan(table)])
        if len(c) == 1:
            return array("d", [c[0] - 0.5, c[0] + 0.5])
        mid = 0.5 * (c[1:] + c[:-1])
        return array("d", np.concatenate([[c[0] - (mid[0] - c[0])], mid,
                                          [c[-1] + (c[-1] - mid[-1])]]))

    # ROOT axes are drawn in plot coordinates; on log axes that is log10(value)
    t = [("log10 " if geo["log"][a] else "") + geo["titles"]["root"][a]
         for a in range(3)]
    ex, ey, ez = (edges(tb) for tb in geo["tables"])
    h = ROOT.TH3D("h3", f"{args.file};{t[0]};{t[1]};{t[2]}",
                  len(ex) - 1, ex, len(ey) - 1, ey, len(ez) - 1, ez)
    for x, y, z, v in zip(geo["px"], geo["py"], geo["pz"], vals):
        h.SetBinContent(h.FindBin(float(x), float(y), float(z)), float(v))

    lo = args.vmin if args.vmin is not None else float(np.percentile(vals, args.min_pct))
    hi = args.vmax if args.vmax is not None else float(vals.max())
    h.SetMinimum(lo)               # hide cells below / colour-scale low end
    h.SetMaximum(hi)               # colour-scale high end
    h.SetStats(False)

    ROOT.gStyle.SetPalette(ROOT.kBird)
    c = ROOT.TCanvas("c", "3D heatmap", 900, 800)
    c.SetRightMargin(0.15)
    h.Draw("BOX2Z")                # coloured boxes + colour bar

    keep = []                      # ROOT objects must stay alive while drawn
    if path:
        P = path
        n = len(P["ts"])
        line = ROOT.TPolyLine3D(n)
        for k in range(n):
            line.SetPoint(k, float(P["xs"][k]), float(P["ys"][k]), float(P["zs"][k]))
        line.SetLineColor(ROOT.kMagenta + 2)
        line.SetLineWidth(3)
        line.Draw()
        keep.append(line)

        def dots(xs_, ys_, zs_, color, style=20, size=1.0):
            pm = ROOT.TPolyMarker3D(len(xs_), style)
            for k, (a, b, cc) in enumerate(zip(xs_, ys_, zs_)):
                pm.SetPoint(k, float(a), float(b), float(cc))
            pm.SetMarkerColor(color)
            pm.SetMarkerSize(size)
            pm.Draw()
            keep.append(pm)
        dots(P["x"], P["y"], P["z"], ROOT.kBlack, 20, 0.6)
        dots([P["x"][0]], [P["y"][0]], [P["z"][0]], ROOT.kGreen + 1, 20, 1.6)
        dots([P["x"][-1]], [P["y"][-1]], [P["z"][-1]], ROOT.kRed, 20, 1.6)
        if P["mark"] is not None:
            i = P["mark"]
            dots([P["x"][i]], [P["y"][i]], [P["z"][i]], ROOT.kBlue, 20, 1.6)
        if P["point"] is not None:
            px, py, pz = P["point"]
            dots([px], [py], [pz], ROOT.kBlue, 20, 1.6)
    c.Update()

    if args.save:
        c.SaveAs(args.save)
    if not args.no_show:
        print("Rotate with the mouse. Close the window (or Ctrl-C) to exit.")
        ROOT.gApplication.Run()


# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser(description="Interactive 3D heatmap of grid data.")
    p.add_argument("file", help="input text file")
    p.add_argument("--backend", choices=["matplotlib", "plotly", "root"], default="matplotlib")
    p.add_argument("--values", action="store_true",
                   help="use the actual values in columns 4, 6, 8 for x y z instead of the indices in 3, 5, 7")
    p.add_argument("--log", default="xyz", metavar="AXES",
                   help="with --values: which axes are log-scaled, e.g. xyz (default), xy, z, none")
    p.add_argument("--min-pct", type=float, default=75.0,
                   help="initially hide cells below this percentile of the values (default 75; 0 = show all)")
    p.add_argument("--vmin", type=float, help="initial min value (cut + colour-scale low end); overrides --min-pct")
    p.add_argument("--vmax", type=float, help="initial max value (cut + colour-scale high end)")
    p.add_argument("--agg", choices=["mean", "sum", "max"], default="mean",
                   help="how to combine duplicate grid cells")
    p.add_argument("--cmap", default="viridis", help="colormap name")
    p.add_argument("--marker-size", type=float, default=20, help="marker size (matplotlib)")
    p.add_argument("--alpha", type=float, default=0.8, help="maximum opacity 0-1")
    p.add_argument("--alpha-gamma", type=float, default=1.5,
                   help="how fast opacity grows with value (matplotlib); higher = low values fainter")
    p.add_argument("--slider-steps", type=int, default=101, help="number of slider positions (plotly)")
    p.add_argument("--surfaces", type=int, default=15, help="iso-surface count (plotly)")
    g = p.add_argument_group("path overlay")
    g.add_argument("--path", metavar="FILE", help="text file with a path to draw through the volume")
    g.add_argument("--path-cols", type=int, nargs=4, default=[1, 5, 3, 9], metavar=("T", "X", "Y", "Z"),
                   help="1-based columns for t x y z in the path file (default 1 5 3 9)")
    g.add_argument("--method", choices=["cubic", "pchip", "linear"], default="cubic",
                   help="curve through the path points: cubic (smooth, can overshoot), "
                        "pchip (no overshoot), linear (straight segments)")
    g.add_argument("--npts", type=int, default=2000, help="points on the smoothed curve")
    g.add_argument("--mark", type=float, metavar="T", help="colour the path point at this t blue")
    g.add_argument("--point", type=float, nargs=3, metavar=("X", "Y", "Z"),
                   help="draw a blue point at these coordinates")
    g.add_argument("--path-cmap", default="plasma", help="colormap for t along the path")
    g.add_argument("--path-width", type=float, default=2.5, help="path line width (matplotlib)")
    p.add_argument("--save", help="also save the figure to this file")
    p.add_argument("--no-show", action="store_true", help="don't open a window")
    args = p.parse_args()

    args.log = "" if args.log.lower() == "none" else args.log.lower()
    ix, iy, iz, vals, coords = load_grid(args.file, args.agg)
    geo = make_geometry(ix, iy, iz, coords, args)
    print(f"Loaded {len(vals):,} cells, grid "
          f"{np.ptp(ix)+1} x {np.ptp(iy)+1} x {np.ptp(iz)+1}, "
          f"values {vals.min():.4g} .. {vals.max():.4g}")

    path = load_path(args, geo)

    {"matplotlib": plot_matplotlib, "plotly": plot_plotly, "root": plot_root}[args.backend](
        ix, iy, iz, vals, args, path, geo)


if __name__ == "__main__":
    sys.exit(main())
