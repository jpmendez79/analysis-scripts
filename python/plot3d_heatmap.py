#!/usr/bin/env python3
"""
3D heatmap of grid data from a whitespace-separated text file.

Expected columns (1-based, as in the file):
    1: row id (ignored)
    2: value               -> colour
    3: i index             -> x
    5: j index             -> y
    7: k index             -> z
(columns 4, 6, 8 are ignored)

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
"""

import argparse
import sys

import numpy as np

# 0-based column indices
COL_VALUE, COL_X, COL_Y, COL_Z = 2, 3, 5, 7


# --------------------------------------------------------------------------- #
# Data loading
# --------------------------------------------------------------------------- #
def load_grid(path, agg="mean"):
    """Read the file and return (ix, iy, iz, values) with one entry per
    unique grid cell. Duplicate cells are combined with `agg`."""
    data = np.loadtxt(path, usecols=(COL_VALUE, COL_X, COL_Y, COL_Z), ndmin=2)
    vals = data[:, 0]
    idx = data[:, 1:4].astype(np.int64)

    # Combine duplicates, if any
    uniq, inv = np.unique(idx, axis=0, return_inverse=True)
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
        vals, idx = out, uniq

    return idx[:, 0], idx[:, 1], idx[:, 2], vals


def to_dense(ix, iy, iz, vals, fill=np.nan):
    """Place sparse cells into a dense 3D array indexed [x, y, z]."""
    x0, y0, z0 = ix.min(), iy.min(), iz.min()
    shape = (ix.max() - x0 + 1, iy.max() - y0 + 1, iz.max() - z0 + 1)
    cube = np.full(shape, fill, dtype=float)
    cube[ix - x0, iy - y0, iz - z0] = vals
    return cube, (x0, y0, z0)


# --------------------------------------------------------------------------- #
# Matplotlib backend
# --------------------------------------------------------------------------- #
def plot_matplotlib(ix, iy, iz, vals, args):
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, TextBox

    dmin, dmax = float(vals.min()), float(vals.max())
    lo0 = args.vmin if args.vmin is not None else float(np.percentile(vals, args.min_pct))
    hi0 = args.vmax if args.vmax is not None else dmax
    # slider range covers the data and any value given on the command line
    smin, smax = min(dmin, lo0, hi0), max(dmax, lo0, hi0)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_axes([0.02, 0.15, 0.85, 0.82], projection="3d")
    cax = fig.add_axes([0.88, 0.25, 0.025, 0.6])
    ax_lo = fig.add_axes([0.15, 0.07, 0.52, 0.025])
    ax_hi = fig.add_axes([0.15, 0.03, 0.52, 0.025])
    ax_tlo = fig.add_axes([0.80, 0.065, 0.12, 0.033])
    ax_thi = fig.add_axes([0.80, 0.025, 0.12, 0.033])

    cmap = plt.get_cmap(args.cmap)
    norm = plt.Normalize(lo0, hi0)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, cax=cax, label="value (col 2)")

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
        ax.scatter(ix[m], iy[m], iz[m], c=rgba,
                   s=args.marker_size, marker="s",
                   depthshade=False, edgecolors="none")
        ax.set_xlim(ix.min(), ix.max())
        ax.set_ylim(iy.min(), iy.max())
        ax.set_zlim(iz.min(), iz.max())
        ax.set_xlabel("i (col 3)")
        ax.set_ylabel("j (col 5)")
        ax.set_zlabel("k (col 7)")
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
def plot_plotly(ix, iy, iz, vals, args):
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
        X, Y, Z = np.mgrid[x0:x0 + cube.shape[0], y0:y0 + cube.shape[1], z0:z0 + cube.shape[2]]
        trace = go.Volume(
            x=X.ravel().astype(np.int32), y=Y.ravel().astype(np.int32),
            z=Z.ravel().astype(np.int32), value=cube.ravel().astype(np.float32),
            isomin=lo, isomax=hi, cmin=lo, cmax=hi,
            opacity=args.alpha * 0.3, surface_count=args.surfaces,
            colorscale=args.cmap, colorbar=dict(title="value"),
        )
        full_data_js = "null"
    else:
        print("Grid is not complete; using a 3D scatter instead of volume rendering.")
        m = (vals >= lo) & (vals <= hi)
        trace = go.Scatter3d(
            x=ix[m].tolist(), y=iy[m].tolist(), z=iz[m].tolist(), mode="markers",
            marker=dict(size=3, color=vals[m].tolist(), colorscale=args.cmap, cmin=lo, cmax=hi,
                        opacity=args.alpha, colorbar=dict(title="value")),
        )
        # full arrays kept in the page so the controls can re-filter points
        full_data_js = json.dumps({"x": ix.tolist(), "y": iy.tolist(), "z": iz.tolist(),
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

    fig = go.Figure(trace)
    fig.update_layout(
        title=args.file,
        scene=dict(xaxis_title="i (col 3)", yaxis_title="j (col 5)",
                   zaxis_title="k (col 7)", aspectmode="cube"),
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
        Plotly.restyle(gd, {isomin: lo, isomax: hi, cmin: lo, cmax: hi});
    } else {
        var x = [], y = [], z = [], v = [];
        for (var i = 0; i < FULL.v.length; i++) {
            if (FULL.v[i] >= lo && FULL.v[i] <= hi) {
                x.push(FULL.x[i]); y.push(FULL.y[i]); z.push(FULL.z[i]); v.push(FULL.v[i]);
            }
        }
        Plotly.restyle(gd, {x: [x], y: [y], z: [z], 'marker.color': [v],
                            'marker.cmin': lo, 'marker.cmax': hi});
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
def plot_root(ix, iy, iz, vals, args):
    import ROOT

    nx, ny, nz = np.ptp(ix) + 1, np.ptp(iy) + 1, np.ptp(iz) + 1
    h = ROOT.TH3D("h3", f"{args.file};i (col 3);j (col 5);k (col 7)",
                  int(nx), ix.min() - 0.5, ix.max() + 0.5,
                  int(ny), iy.min() - 0.5, iy.max() + 0.5,
                  int(nz), iz.min() - 0.5, iz.max() + 0.5)
    for x, y, z, v in zip(ix, iy, iz, vals):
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
    p.add_argument("--save", help="also save the figure to this file")
    p.add_argument("--no-show", action="store_true", help="don't open a window")
    args = p.parse_args()

    ix, iy, iz, vals = load_grid(args.file, args.agg)
    print(f"Loaded {len(vals):,} cells, grid "
          f"{np.ptp(ix)+1} x {np.ptp(iy)+1} x {np.ptp(iz)+1}, "
          f"values {vals.min():.4g} .. {vals.max():.4g}")

    {"matplotlib": plot_matplotlib, "plotly": plot_plotly, "root": plot_root}[args.backend](
        ix, iy, iz, vals, args)


if __name__ == "__main__":
    sys.exit(main())
