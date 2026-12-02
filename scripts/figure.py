"""Drawing with the MestReNova look, as measured on MestReNova-exported SI figures.

Pixel canvas (1088 × 759, the size of a typical MestReNova export) and output at 600 dpi, PDF and
a 1x copy.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

_TAHOMA = "/System/Library/Fonts/Supplemental/Tahoma.ttf"
if os.path.exists(_TAHOMA):
    font_manager.fontManager.addfont(_TAHOMA)
    FONT = "Tahoma"
elif any(f.name == "Tahoma" for f in font_manager.fontManager.ttflist):
    FONT = "Tahoma"
else:                                   # no Tahoma installed: closest available
    FONT = "DejaVu Sans"

RED, BLUE, GREEN, GREY, AXIS = "#800000", "#000080", "#008000", "#808080", "#2f2f2f"
W, H = 1088, 759
PX_PT = 0.72
FS, FS2, LW = 12.4 * PX_PT, 9.6 * PX_PT, 1.0 * PX_PT
X0, X1 = 30, W - 1
Y_BASE, Y_TOP, Y_INT0, Y_AXIS, Y_TXT = 656, 265, 250, 721, 58
LABEL_SEP = 9.0


def fan(xs, sep, lo=2, hi=W - 2):
    """Spread labels without overlap: groups centred on their mean (as MestReNova does)."""
    groups = [[v] for v in xs]
    while True:
        pos = []
        for g in groups:
            n = len(g)
            start = min(max(np.mean(g) - (n - 1) * sep / 2, lo), hi - (n - 1) * sep)
            pos.append([start + k * sep for k in range(n)])
        for i in range(len(groups) - 1):
            if pos[i][-1] + sep > pos[i + 1][0] + 1e-6:
                groups = groups[:i] + [groups[i] + groups[i + 1]] + groups[i + 2:]
                break
        else:
            return [p for g in pos for p in g]


def _canvas(h=H):
    fig = plt.figure(figsize=(W / 100, h / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W); ax.set_ylim(h, 0); ax.axis("off")
    return fig, ax


def save(fig, out):
    fig.savefig(out + ".png", dpi=600, facecolor="white")
    fig.savefig(out + ".pdf", facecolor="white")
    fig.savefig(out + "_1x.png", dpi=100, facecolor="white")
    plt.close(fig)


def tick_step(span_ppm, width_px, min_px=55):
    for step in (0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 50):
        if step / span_ppm * width_px >= min_px:
            return step
    return 50


def draw_axis(ax, segments, y_axis, decimals=None, label="f1 (ppm)"):
    """segments: [(hi, lo, xpx_hi, xpx_lo)]. Draw axis, ticks, numbers and «//» between segments."""
    span = sum(a - b for a, b, _, _ in segments)
    width = sum(q - p for _, _, p, q in segments)
    step = tick_step(span, width)
    dec = decimals if decimals is not None else max(0, -int(np.floor(np.log10(step) + 1e-9)))
    for k, (a, b, p, q) in enumerate(segments):
        ax.plot([p, q], [y_axis, y_axis], color=AXIS, lw=LW)
        f = (q - p) / (a - b)
        t = np.ceil(b / (step / 2) - 1e-9) * (step / 2)
        while t <= a + 1e-9:
            xp = p + (a - t) * f
            major = abs(t / step - round(t / step)) < 1e-6
            ax.plot([xp, xp], [y_axis, y_axis + (6 if major else 3)], color=AXIS, lw=LW)
            if major:
                ax.text(xp, y_axis + 10, f"{t + 0.0:.{dec}f}".replace("-0.0", "0.0") if abs(t) < 1e-9 else f"{t:.{dec}f}", color=AXIS, fontsize=FS, family=FONT,
                        ha="center", va="top")
            t += step / 2
        if k < len(segments) - 1:
            xg = (q + segments[k + 1][2]) / 2
            for d in (-2, 2):
                ax.plot([xg + d - 3, xg + d + 3], [y_axis + 4, y_axis - 4], color=AXIS, lw=LW)
    xc = (segments[0][2] + segments[-1][3]) / 2
    ax.text(xc, y_axis + 24, label, color=AXIS, fontsize=FS, family=FONT, ha="center", va="top")


def _labels(ax, labels, ppm2px, ypx, y_txt=Y_TXT, lo=2, hi=W - 2):
    """labels: [(text, ppm, y_data, colour)]. Vertical text, fanned leader and tick above the peak."""
    labels = sorted(labels, key=lambda e: -e[1])
    lx = fan([ppm2px(e[1]) for e in labels], LABEL_SEP, lo, hi)
    for (s, p, yd, col), xl in zip(labels, lx):
        xp = ppm2px(p)
        ax.text(xl, y_txt, s, rotation=90, color=col, fontsize=FS2, family=FONT, ha="center", va="bottom")
        ax.plot([xl, xl, xp, xp], [y_txt + 4, y_txt + 8, y_txt + 15, y_txt + 19], color=col, lw=LW)
        ya = ypx(yd)
        ax.plot([xp, xp], [ya - 10, ya - 2], color=col, lw=LW)


def main_figure(x, y, axis, labels, integrals, out, scale_max, nuc="1H"):
    """Full figure. integrals: [(hi, lo, value)] or []. scale_max: height of the data that reaches
    Y_TOP (anything taller is clipped, like a huge solvent peak)."""
    hi, lo = axis
    ppm2px = lambda p: X0 + (hi - np.asarray(p)) * (X1 - X0) / (hi - lo)
    y_top = Y_TOP if labels else 120
    sc = (Y_BASE - y_top) / scale_max
    ceiling = Y_TXT + 30 if labels else 40
    floor = Y_BASE + (20 if integrals else 40)      # negative noise does not cross the axis
    ypx = lambda v: np.clip(Y_BASE - np.asarray(v) * sc, ceiling, floor)
    fig, ax = _canvas()
    m = (x >= lo) & (x <= hi)
    yt = ypx(y[m])
    yt[Y_BASE - y[m] * sc < ceiling] = np.nan   # what goes over the top is cut, without a plateau
    ax.plot(ppm2px(x[m]), yt, color=RED, lw=LW, solid_joinstyle="round")
    draw_axis(ax, [(hi, lo, ppm2px(hi), ppm2px(lo))], Y_AXIS, decimals=1 if nuc == "1H" else 0)
    if integrals:
        nmax = max(v for _, _, v in integrals)
        px_h = min(18.0, 200.0 / max(nmax, 1e-9))
        for a, b, v in integrals:
            mm = (x <= a) & (x >= b)
            xs, ys = x[mm][::-1], y[mm][::-1]
            cum = np.concatenate([[0], np.cumsum((ys[1:] + ys[:-1]) / 2 * np.abs(np.diff(xs)))])
            cum = cum / cum[-1] * v * px_h if cum[-1] else cum
            ax.plot(ppm2px(xs), Y_INT0 - cum, color=GREEN, lw=LW)
            x0, x1 = ppm2px(a), ppm2px(b)
            ax.plot([x0, x1], [681, 681], color=GREEN, lw=LW)
            for xx in (x0, x1):
                ax.plot([xx, xx], [678, 684], color=GREEN, lw=LW)
        cx = [float((ppm2px(a) + ppm2px(b)) / 2) for a, b, _ in integrals]
        vx = fan(cx, 12)
        for c, (_, _, v), xl in zip(cx, integrals, vx):
            ax.plot([c, c, xl, xl], [684, 686, 690, 692], color=BLUE, lw=LW)
            ax.text(xl, 693, f"{v:.2f}", rotation=90, color=BLUE, fontsize=FS2, family=FONT,
                    ha="center", va="top")
    if labels:
        _labels(ax, labels, ppm2px, ypx)
    save(fig, out)


def zoom(x, y, windows, out, labels=None, exclude=None):
    """Panel with a broken axis (//) like the SI zooms. windows: [(hi, lo)].
    The scale is set by the tallest line in the windows, not counting «exclude» (solvent)."""
    h = 420 if not labels else 520
    y_base, y_axis = h - 90, h - 70
    y_top = 40 if not labels else 150
    gap = 14
    span = sum(a - b for a, b in windows)
    usable = (X1 - X0) - gap * (len(windows) - 1)
    segments, p = [], X0
    for a, b in windows:
        q = p + (a - b) / span * usable
        segments.append((a, b, p, q)); p = q + gap
    mx = 0
    for a, b in windows:
        m = (x <= a) & (x >= b)
        if exclude is not None:
            m &= np.abs(x - exclude) > 0.03
        if m.any():
            mx = max(mx, y[m].max())
    sc = (y_base - y_top) / (mx or 1)
    ypx = lambda v: np.maximum(y_base - np.asarray(v) * sc, y_top - 20)

    def ppm2px(pp):
        pp = np.asarray(pp, float)
        out_ = np.full(pp.shape, np.nan)
        for a, b, p0, q0 in segments:
            m = (pp <= a + 1e-9) & (pp >= b - 1e-9)
            out_[m] = p0 + (a - pp[m]) * (q0 - p0) / (a - b)
        return out_ if out_.shape else float(out_)

    fig, ax = _canvas(h)
    for a, b, p0, q0 in segments:
        m = (x <= a) & (x >= b)
        ax.plot(ppm2px(x[m]), ypx(y[m]), color=RED, lw=LW, solid_joinstyle="round")
    draw_axis(ax, segments, y_axis)
    if labels:
        inside = [e for e in labels if any(b <= e[1] <= a for a, b in windows)]
        _labels(ax, inside, ppm2px, ypx, y_txt=58)
    save(fig, out)
