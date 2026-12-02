"""2D spectra (HSQC, edited HSQC, COSY, HMBC) with the MestReNova look.

Contours (positive in red and negative in blue, like MestReNova's edited HSQC), 1D traces on the
edges (the 1D spectra given in the sheet or, otherwise, the «skyline» projection of the 2D), f2
axis at the bottom and f1 axis on the right. Calibrates on the solvent cross peak if visible (or
internally against the peak lists), picks the cross peaks and matches them to the ¹H and ¹³C lists
of the sheet.
"""
import os
import numpy as np
from scipy.ndimage import maximum_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bruker1d import read2d, read1d, _par
import analysis as A
import impurities as imp
import peaklist as L
import figure as F

POS, NEG = "#c00000", "#0000c0"
# solvent cross peak (δH, δC), and ¹H reference of the diagonal for homonuclear spectra. In DMSO
# the cross peak is from CHD2 (DMSO-d5), whose ¹³C is ~0.3 ppm above CD3 (39.52): 39.82. Checked
# with the internal cross peaks of an HSQC against its ¹³C spectrum.
CROSS = {"CDCl3": (7.26, 77.16), "DMSO-d6": (2.50, 39.82), "CD3OD": (3.31, 49.00),
         "acetone-d6": (2.05, 29.84), "CD2Cl2": (5.32, 53.84), "CD3CN": (1.94, 1.32), "C6D6": (7.16, 128.06)}


def kind(expdir):
    ac2 = _par(os.path.join(expdir, "acqu2s"))
    ac = _par(os.path.join(expdir, "acqus"))
    pp = ac.get("PULPROG", "").strip("<>").lower()
    n1 = ac2.get("NUC1", "").strip("<>") or ac.get("NUC1", "").strip("<>")
    homo = "cosy" in pp or "noesy" in pp or "roesy" in pp or "tocsy" in pp
    name = ("edited HSQC" if "hsqced" in pp else "HSQC" if "hsqc" in pp else "HMBC" if "hmbc" in pp
            else "COSY" if "cosy" in pp else "NOESY" if "noesy" in pp else pp.upper())
    return dict(name=name, homo=homo, edited="hsqced" in pp, pulprog=pp,
                nuc_f1="1H" if homo else "13C", n1_acq=n1)


def useful_columns(m, x2, excl_h=None, frac=0.03):
    """F2 columns without the intense singlets (and their t1 noise) or the solvent."""
    e = np.sum(np.abs(m), axis=0)
    ok = e < np.quantile(e, 1 - frac)
    if excl_h is not None:
        ok &= np.abs(x2 - excl_h) > 0.15
    return ok


def rephase_f2(rr, ir, x2, cols=None):
    """Residual F2 phase (zero and first order) maximizing the sharpness Σ re⁴. The global sign is
    decided separately. Return (matrix, ph0, ph1, gain)."""
    cols = np.ones(rr.shape[1], bool) if cols is None else cols
    f = (np.arange(rr.shape[1]) / rr.shape[1] - 0.5)[None, cols]
    sub = slice(None, None, 2)
    r, i = rr[sub][:, cols].astype(np.float64), ir[sub][:, cols].astype(np.float64)
    s0 = np.sum(r ** 4)
    best = (s0, 0.0, 0.0)
    for ph1 in range(-90, 91, 15):
        for ph0 in range(0, 180, 5):
            a = np.radians(ph0 + ph1 * f)
            v = np.sum((np.cos(a) * r - np.sin(a) * i) ** 4)
            if v > best[0]:
                best = (v, ph0, ph1)
    _, ph0, ph1 = best
    for _ in range(2):                         # fine tuning
        cand = [(ph0 + d0, ph1 + d1) for d0 in (-2, -1, 0, 1, 2) for d1 in (-5, 0, 5)]
        ph0, ph1 = max(cand, key=lambda c: np.sum((np.cos(np.radians(c[0] + c[1] * f)) * r
                                                     - np.sin(np.radians(c[0] + c[1] * f)) * i) ** 4))
    a = np.radians(ph0 + ph1 * f)
    g = np.sum((np.cos(a) * r - np.sin(a) * i) ** 4) / s0
    fa = (np.arange(rr.shape[1]) / rr.shape[1] - 0.5)[None, :]
    a = np.radians(ph0 + ph1 * fa)
    return np.cos(a) * rr - np.sin(a) * ir, ph0, ph1, g


def noise(m):
    s = m[::4, ::4].ravel()
    return 1.4826 * np.median(np.abs(s - np.median(s)))


def calibrate(x2, x1, m, sigma, solv, homo):
    """Shift the axes to bring the solvent cross peak to its place. Return (d2, d1, note)."""
    if solv not in CROSS:
        return 0.0, 0.0, f"no reference cross peak for {solv}: TopSpin axes"
    h, c = CROSS[solv]
    if homo:
        c = h
    w2 = np.abs(x2 - h) < 0.1
    w1 = np.abs(x1 - c) < (0.1 if homo else 1.0)
    if not w2.any() or not w1.any():
        return 0.0, 0.0, "the solvent cross peak is outside the window: TopSpin axes"
    sub = np.abs(m[np.ix_(w1, w2)])
    i1, i2 = np.unravel_index(np.argmax(sub), sub.shape)
    if sub[i1, i2] < 8 * sigma:
        return 0.0, 0.0, f"the solvent cross peak ({h}/{c}) is not visible: TopSpin axes"
    d2 = h - x2[w2][i2]
    d1 = (c - x1[w1][i1]) if not homo else d2
    return d2, d1, (f"solvent cross peak ({x2[w2][i2]:.3f}/{x1[w1][i1]:.2f}) moved to {h}/{c}: "
                    f"f2 {d2:+.3f} ppm, f1 {d1:+.3f} ppm")


def cross_peaks(x2, x1, m, k=8.0, sigma=1.0, homo=False):
    """2D peaks: local maxima of |m| (5×5 neighbourhood) above k·σ, so two touching cross peaks
    (e.g. several acetyl CH₃) come out separately. The sign is that of the matrix at the maximum."""
    a = np.abs(m)
    loc = (a == maximum_filter(a, size=(5, 5))) & (a > k * sigma)
    i1, i2 = np.nonzero(loc)
    out = [dict(h=x2[g2], c=x1[g1], v=m[g1, g2], sn=a[g1, g2] / sigma) for g1, g2 in zip(i1, i2)]
    if homo:                                   # drop the diagonal
        out = [p for p in out if abs(p["h"] - p["c"]) > 0.03]
    return sorted(out, key=lambda p: (-p["h"], -p["c"]))


def match(pc, s1h, s13c, homo):
    """For each cross peak, the closest ¹H signal of the list (and ¹³C, or ¹H in f1)."""
    def h_of(d):
        best = None
        for s in s1h:
            hi, lo = s["range"] if s["range"] else (s["d"] + 0.03, s["d"] - 0.03)
            dist = 0 if lo <= d <= hi else min(abs(d - hi), abs(d - lo))
            if dist <= 0.03 and (best is None or dist < best[0]):
                best = (dist, s)
        return best[1] if best else None
    for p in pc:
        sh = h_of(p["h"])
        p["lh"] = sh["txt"] if sh else ""
        p["assign"] = (sh["assign"] or "") if sh else ""
        if homo:
            s2 = h_of(p["c"])
            p["lc"] = s2["txt"] if s2 else ""
            p["assign2"] = (s2["assign"] or "") if s2 else ""
        else:
            c = min(s13c, key=lambda s: abs(s["d"] - p["c"])) if s13c else None
            p["lc"] = c["txt"] if c is not None and abs(c["d"] - p["c"]) <= 0.4 else ""
    return pc


def _proj1d(path, nuc, solv, axis, cfg_base):
    x, y, meta = read1d(os.path.join(cfg_base, path), 1)
    P = A.prepare(x, y, nuc, solv, axis, None, base_degree=3 if nuc == "13C" else 5)
    return P["x"], P["y"]


def _scale(x, y, excl):
    k = np.ones_like(y, bool)
    for e in excl:
        if isinstance(e, tuple):             # (δ, half-width)
            k &= np.abs(x - e[0]) > e[1]
        else:
            k &= np.abs(x - e) > 0.6 if e > 20 else np.abs(x - e) > 0.03
    return np.percentile(y[k], 99.9) if k.any() else y.max()


def draw(x2, x1, m, sigma, axes, levels, proj_top, proj_left, out, edited, homo, excl=((), ())):
    (h2, l2), (h1, l1) = axes
    W, H = 1088, 960
    X0, X1, Y0, Y1 = 150, 990, 150, 870          # 2D box, in pixels
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
    p2 = lambda p: X0 + (h2 - np.asarray(p)) * (X1 - X0) / (h2 - l2)
    # f1 increases downwards (as in MestReNova): l1 at the top, h1 at the bottom
    p1 = lambda p: Y0 + (np.asarray(p) - l1) * (Y1 - Y0) / (h1 - l1)
    s2 = (x2 <= h2) & (x2 >= l2); s1 = (x1 <= h1) & (x1 >= l1)
    sub = m[np.ix_(s1, s2)]
    step = max(1, int(np.ceil(sub.shape[1] / 1400))), max(1, int(np.ceil(sub.shape[0] / 900)))
    sub = sub[::step[1], ::step[0]]
    X, Y = np.meshgrid(p2(x2[s2][::step[0]]), p1(x1[s1][::step[1]]))
    cu = useful_columns(sub, x2[s2][::step[0]], excl[0][0] if excl[0] and not isinstance(excl[0][0], tuple) else None)
    amax = np.percentile(np.abs(sub[:, cu]), 99.99)
    base = max(levels["base_sigma"] * sigma, levels["base_rel"] * amax)
    fac, n = levels["factor"], levels["n"]
    lv = base * fac ** np.arange(n)
    ax.contour(X, Y, sub, levels=lv, colors=POS, linewidths=0.5)
    if edited or homo:
        ax.contour(X, Y, -sub, levels=lv, colors=NEG, linewidths=0.5)
    # frame and axes
    ax.plot([X0, X1, X1, X0, X0], [Y0, Y0, Y1, Y1, Y0], color=F.AXIS, lw=F.LW)
    F.draw_axis(ax, [(h2, l2, X0, X1)], Y1, decimals=None, label="f2 (ppm)")
    # f1 axis on the right
    step1 = F.tick_step(h1 - l1, Y1 - Y0, 45)
    dec = max(0, -int(np.floor(np.log10(step1) + 1e-9)))
    t = np.ceil(l1 / (step1 / 2) - 1e-9) * (step1 / 2)
    while t <= h1 + 1e-9:
        yp = p1(t); major = abs(t / step1 - round(t / step1)) < 1e-6
        ax.plot([X1, X1 + (6 if major else 3)], [yp, yp], color=F.AXIS, lw=F.LW)
        if major:
            ax.text(X1 + 10, yp, f"{t:.{dec}f}", color=F.AXIS, fontsize=F.FS, family=F.FONT, va="center")
        t += step1 / 2
    ax.text(X1 + 62, (Y0 + Y1) / 2, "f1 (ppm)", rotation=90, color=F.AXIS, fontsize=F.FS,
            family=F.FONT, ha="center", va="center")
    # 1D on top (f2) and on the left (f1)
    if proj_top is not None:
        x, y = proj_top
        k = (x <= h2) & (x >= l2)
        y = y[k] / _scale(x[k], y[k], excl[0])
        yy = Y0 - 8 - y * 120
        yy[yy < Y0 - 140] = np.nan
        ax.plot(p2(x[k]), np.maximum(yy, Y0 - 140), color=F.RED, lw=F.LW)
    if proj_left is not None:
        x, y = proj_left
        k = (x <= h1) & (x >= l1)
        y = y[k] / _scale(x[k], y[k], excl[1])
        xx = X0 - 8 - y * 120
        xx[xx < X0 - 140] = np.nan
        ax.plot(xx, p1(x[k]), color=F.RED, lw=F.LW)
    F.save(fig, out)


def run_2d(cfg, precheck_only):
    exp = cfg["data"]
    T = kind(exp)
    ac = _par(os.path.join(exp, "acqus"))
    solv = imp.normalize(ac.get("SOLVENT", "").strip("<>")) or cfg.get("solvent")
    x2, x1, m = read2d(exp, cfg["procno"])
    phase_note = "TopSpin's"
    if cfg.get("phase_f2") is not None and os.path.exists(os.path.join(exp, "pdata", str(cfg["procno"]), "2ir")):
        _, _, ir = read2d(exp, cfg["procno"], "2ir")
        if cfg["phase_f2"] == "auto":
            ch0 = CROSS.get(solv, (None,))[0]
            # only the 2.6–9 ppm region: methyls and their t1 noise mislead the metric
            cols = useful_columns(m, x2, ch0) & (x2 > 2.6) & (x2 < 9.0)
            m2, ph0, ph1, g = rephase_f2(m, ir, x2, cols)
            if g > 1.15:
                m = m2
                phase_note = f"re-phased in F2: ph0 {ph0:+.0f}°, ph1 {ph1:+.0f}° (sharpness ×{g:.1f})"
            else:
                phase_note = f"TopSpin's (re-phasing only improved ×{g:.2f})"
        else:
            ph0, ph1 = cfg["phase_f2"]
            f = (np.arange(m.shape[1]) / m.shape[1] - 0.5)[None, :]
            a = np.radians(ph0 + ph1 * f)
            m = np.cos(a) * m - np.sin(a) * ir
            phase_note = f"re-phased in F2 from the sheet: ph0 {ph0:+.0f}°, ph1 {ph1:+.0f}°"
    sigma = noise(m)
    d2, d1, cal_note = calibrate(x2, x1, m, sigma, solv, T["homo"])
    if cfg.get("measured_reference_2d"):
        rh, rc = cfg["measured_reference_2d"]
        h, c = CROSS[solv]
        d2, d1 = h - rh, (c - rc) if not T["homo"] else h - rh
        cal_note = f"reference fixed in the sheet ({rh}/{rc}): f2 {d2:+.3f}, f1 {d1:+.3f}"
    # internal calibration against the lists (HSQC/HMBC): the (f2, f1) offsets that match the most
    # intense cross peaks with a δH and a δC of the lists. In CDCl₃ the solvent cross peak is a
    # streak of t1 noise and the f1 resolution is 0.2–0.6 ppm, so this is more reliable.
    s1h_c = L.parse_1h(cfg["peak_list_1H"]) if cfg.get("peak_list_1H") else []
    s13_c = L.parse_13c(cfg["peak_list_13C"]) if cfg.get("peak_list_13C") else []
    if (not T["homo"] and s1h_c and s13_c and not cfg.get("measured_reference_2d")
            and cfg.get("calibration_2d", "list") == "list"):
        pc0 = sorted(cross_peaks(x2, x1, m, 10.0, sigma), key=lambda p: -p["sn"])
        pc0 = [p for p in pc0 if not (abs(p["h"] - CROSS.get(solv, (99, 99))[0]) < 0.2)][:40]
        Hs = [((s["range"][0], s["range"][1]) if s["range"] else (s["d"] + 0.01, s["d"] - 0.01)) for s in s1h_c]
        Cs = np.array([s["d"] for s in s13_c])

        def score(a, b):
            n = 0
            for p in pc0:
                h, c = p["h"] + a, p["c"] + b
                if any(lo - 0.015 <= h <= hi + 0.015 for hi, lo in Hs) and np.min(np.abs(Cs - c)) <= 0.25:
                    n += 1
            return n
        grid = [(score(a, b), -abs(a) - abs(b) / 10, a, b)
                for a in np.arange(-0.15, 0.1501, 0.005) for b in np.arange(-1.5, 1.501, 0.05)]
        n_, _, a_, b_ = max(grid)
        n_sol = score(d2, d1)
        if n_ >= max(5, n_sol + 2):
            cal_note = (f"internal, against the lists: f2 {a_:+.3f} ppm, f1 {b_:+.2f} ppm ({n_} of the {len(pc0)} "
                        f"most intense cross peaks match the list; with the solvent, {n_sol} matched). "
                        f"Solvent: {cal_note}")
            d2, d1 = a_, b_
    x2, x1 = x2 + d2, x1 + d1
    o2, o1 = np.argsort(x2), np.argsort(x1)
    x2, x1, m = x2[o2], x1[o1], m[np.ix_(o1, o2)]
    axes = cfg.get("axis_2d") or [[float(np.ceil(x2.max())), float(np.floor(x2.min()))],
                                  [float(np.ceil(x1.max())), float(np.floor(x1.min()))]]
    (h2, l2), (h1, l1) = axes
    lev = {**dict(n=8, base_sigma=10.0, base_rel=0.04, factor=1.6, peak_rel=0.06), **(cfg.get("levels") or {})}
    ch_ = CROSS.get(solv, (99, 99))[0]
    far = (x2 <= h2) & (x2 >= l2) & useful_columns(m, x2, ch_)
    threshold = max(lev.get("peak_sigma", 10.0) * sigma,
                    lev["peak_rel"] * np.percentile(np.abs(m[np.ix_((x1 <= h1) & (x1 >= l1), far)]), 99.99))
    pc = cross_peaks(x2, x1, m, threshold / sigma, sigma=sigma, homo=T["homo"])
    pc = [p for p in pc if not (abs(p["h"] - CROSS.get(solv, (99, 99))[0]) < 0.03
                                and abs(p["c"] - CROSS.get(solv, (99, 99))[1]) < 1.0)]
    pc = [p for p in pc if l2 <= p["h"] <= h2 and l1 <= p["c"] <= h1]
    sign_note = ""
    if not T["homo"]:
        aro = [p["v"] for p in pc if p["h"] > 6.3 and p["c"] > 100]
        if aro and np.sum(np.sign(aro) * np.abs(aro)) < 0:
            m = -m
            for p in pc:
                p["v"] = -p["v"]
            sign_note = "global sign inverted so that aromatic CH come out positive (red)"
    s1h, s13 = s1h_c, s13_c
    if s1h or s13:
        match(pc, s1h, s13, T["homo"])
    # projections
    if cfg.get("projection_f2"):
        top = _proj1d(cfg["projection_f2"], "1H", solv, (h2, l2), cfg["_base"])
    else:
        top = (x2, np.clip(m, 0, None).max(axis=0))
    if cfg.get("projection_f1"):
        left = _proj1d(cfg["projection_f1"], T["nuc_f1"], solv, (h1, l1), cfg["_base"])
    else:
        left = (x1, np.clip(m, 0, None).max(axis=1))
    # report
    os.makedirs(cfg["output"], exist_ok=True)
    base = os.path.join(cfg["output"], f"{cfg['figure'] or 'fig'}_{T['name'].replace(' ', '_')}")
    R = [f"# 2D NMR report ({T['name']}): {cfg['name']} ({cfg['figure']})", "",
         "## Metadata", "",
         f"- Experiment: `{os.path.relpath(exp, cfg['_base'])}`, {ac.get('PULPROG', '').strip('<>')}, "
         f"NS {ac.get('NS')}, {float(ac.get('BF1', 0)):.2f} MHz, {solv}, {ac.get('TE')} K.",
         f"- Matrix {m.shape[1]} (f2) × {m.shape[0]} (f1); noise σ = {sigma:.3g}.",
         f"- Calibration: {cal_note}.",
         f"- Phase: {phase_note}." + (f" {sign_note}." if sign_note else ""),
         f"- Contours: {lev['n']} levels from {lev['base_sigma']}σ, ×{lev['factor']}"
         + ("; negative in blue (CH₂ in the edited HSQC)" if T["edited"] else "") + ".",
         f"- Edge 1D traces: f2 {'`' + cfg['projection_f2'] + '`' if cfg.get('projection_f2') else '2D projection'}; "
         f"f1 {'`' + cfg['projection_f1'] + '`' if cfg.get('projection_f1') else '2D projection'}.", ""]
    R += [f"## Cross peaks ({len(pc)}, above {threshold / sigma:.0f}σ; solvent excluded)", ""]
    head = ["δ f2 (¹H)", "δ f1 (" + ("¹H" if T["homo"] else "¹³C") + ")", "sign", "S/N",
            "¹H signal in the list", "assignment", "f1 line in the list"]
    rows = []
    for p in pc:
        sign = "+" if p["v"] > 0 else "−"
        if T["edited"]:
            sign += " (CH/CH₃)" if p["v"] > 0 else " (CH₂)"
        rows.append((f"{p['h']:.2f}", f"{p['c']:.2f}" if T["homo"] else f"{p['c']:.1f}", sign,
                     f"{p['sn']:.0f}", p.get("lh", ""), p.get("assign", ""), p.get("lc", "")))
    R += ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, f)) + " |" for f in rows] + [""]
    if s1h:
        none_ = [s["txt"] for s in s1h if not any(p.get("lh") == s["txt"] for p in pc)]
        R += ["¹H signals of the list without any cross peak (in an HSQC, normally OH/NH and H on "
              "carbons without H): " + (", ".join(none_) if none_ else "none") + ".", ""]
    if precheck_only:
        open(base + "_report.md", "w").write("\n".join(R))
        print("\n".join(R[:8]))
        return 0
    ch, cc = CROSS.get(solv, (None, None))
    water_h = {"CDCl3": (1.56, 0.08), "DMSO-d6": (3.33, 0.2), "CD3OD": (4.87, 0.1)}.get(solv)
    e2 = tuple(v for v in (ch, water_h) if v)
    excl = (e2, (e2 if T["homo"] else ((cc,) if cc else ())))
    draw(x2, x1, m, sigma, ((h2, l2), (h1, l1)), lev, top, left, base, T["edited"], T["homo"], excl)
    R += ["## Files", "", f"- `{os.path.relpath(base, cfg['_base'])}.png` (and .pdf, _1x.png)"]
    open(base + "_report.md", "w").write("\n".join(R))
    print(f"2D {T['name']}. Report: {base}_report.md")
    return 0
