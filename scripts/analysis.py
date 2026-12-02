"""Analysis of a 1D spectrum against its peak list (and its structure, if given).

Everything decided here ends up in the report: calibration, noise, line width, which lines match
each multiplicity, integrals, second-order effects, impurities, unexplained peaks and the
precheck verdict.
"""
import numpy as np
from scipy.signal import find_peaks, peak_widths

import impurities as imp
from peaklist import N_LINES

PASS, PASS_WARN, FAIL = "PASS", "PASS WITH WARNINGS", "FAIL"

J_CH_SATELLITE = {"CDCl3": 209.0, "DMSO-d6": 137.0, "CD3OD": 140.0, "CD2Cl2": 178.0,
                  "acetone-d6": 126.0, "C6D6": 159.0, "CD3CN": 136.0}


# --------------------------------------------------------------------------- preparation
def prepare(x, y, nuc, solvent, window, measured_ref=None, base_degree=5, smooth=None):
    """Calibrate on the solvent, correct the baseline and measure noise and line width.

    Return dict with x (increasing), y, sigma, offset, ref, fwhm_ppm, warnings.
    """
    warn = []
    o = np.argsort(x)
    x, y = x[o].copy(), y[o].copy()
    ref = imp.REFERENCE.get(solvent, {}).get(nuc)
    offset = 0.0
    if ref is None:
        warn.append(f"No reference δ for {solvent} in {nuc}: not calibrated.")
    else:
        if measured_ref is None:
            v = 0.1 if nuc == "1H" else 0.6
            w = np.abs(x - ref) < v
            measured_ref = x[w][np.argmax(y[w])]
            if nuc == "13C":
                # CDCl3 (1:1:1 t) and DMSO-d6 (sept.): the lines have similar heights and the tallest
                # may be an outer one. Take the central line of the multiplet.
                xi, yi = x[w], y[w]
                pk, _ = find_peaks(yi, height=0.3 * yi.max(), distance=3)
                if len(pk) >= 3:
                    pos = np.sort(xi[pk])
                    measured_ref = pos[len(pos) // 2] if len(pos) % 2 else measured_ref
        offset = ref - measured_ref
        x = x + offset
    hi, lo = window
    s = (x > lo - 0.3) & (x < hi + 0.3)
    x, y = x[s], y[s]
    msk = np.ones_like(y, bool)
    for _ in range(10):
        p = np.polyfit(x[msk], y[msk], base_degree)
        r = y - np.polyval(p, x)
        sd = 1.4826 * np.median(np.abs(r[msk]))
        msk = r < 2.5 * sd
    y = y - np.polyval(p, x)
    if smooth:
        # smooth baseline: running median of the signal-free points (window «smooth» in ppm),
        # interpolated under the peaks and smoothed; iterated so it does not eat the peak bases
        from scipy.ndimage import median_filter, uniform_filter1d
        step = abs(np.mean(np.diff(x)))
        n = max(5, int(smooth / step) | 1)
        for _ in range(3):
            sd = 1.4826 * np.median(np.abs(y[msk]))
            msk = y < 2.5 * sd
            yb = np.interp(x, x[msk], y[msk])
            base = uniform_filter1d(median_filter(yb, size=n, mode="nearest"), size=max(3, n // 4), mode="nearest")
            y = y - base
        msk = y < 2.5 * 1.4826 * np.median(np.abs(y[msk]))
    sigma = 1.4826 * np.median(np.abs(y[msk]))
    fwhm = None
    if ref is not None:
        i = np.argmin(np.abs(x - ref))
        j0 = max(i - 50, 0)
        i = j0 + int(np.argmax(y[j0:i + 50]))
        w = peak_widths(y, [i], rel_height=0.5)[0][0]
        fwhm = w * abs(np.mean(np.diff(x)))          # in ppm
    return dict(x=x, y=y, sigma=sigma, offset=offset, ref=ref, fwhm_ppm=fwhm, warnings=warn)


def peaks(x, y, sigma, k=3.0):
    pk, pr = find_peaks(y, height=k * sigma, prominence=2 * sigma)
    return x[pk], y[pk]


# --------------------------------------------------------------------------- multiplets
def theoretical(tokens, J, merge_hz=2.1):
    """First-order lines (Hz from the centre) and their coefficient matrix in J.

    Lines that together span < merge_hz are merged into one (the spectrum does not resolve them).
    No chain merging: each group is measured from its first line.
    """
    pos = [(0.0, np.zeros(len(J)))]
    for k, (tok, j) in enumerate(zip(tokens, J)):
        n = N_LINES[tok]
        new = []
        for p, c in pos:
            for i in range(n):
                f = i - (n - 1) / 2
                cc = c.copy(); cc[k] += f
                new.append((p + f * j, cc))
        pos = new
    pos.sort(key=lambda t: t[0])
    groups = [[pos[0]]]
    for t in pos[1:]:
        if t[0] - groups[-1][0][0] < merge_hz:
            groups[-1].append(t)
        else:
            groups.append([t])
    hz = np.array([np.mean([t[0] for t in g]) for g in groups])
    coef = np.array([np.mean([t[1] for t in g], axis=0) for g in groups])
    return hz, coef


def water(x, y, sigma, table, signals=(), px=None, py=None, ref=None, k=50.0):
    """Locate the residual solvent H₂O when it hides signals: it must be > k·σ, not coincide with
    a signal declared as s/d/t… (±0.02 ppm) and be taller than any other peak outside ±0.15 ppm
    and the solvent. Otherwise return None (water is treated as one more impurity). Return
    dict(d, h, hi, lo): the window goes from the maximum down to 10 % of its height or to a valley."""
    d0 = next((v for n, v in table if n == "H2O"), None)
    if d0 is None:
        return None
    ok = np.abs(x - d0) < 0.12
    for s_ in signals:
        if not s_["range"] and not s_["mult"].startswith("m"):
            ok &= np.abs(x - s_["d"]) > 0.02
    idx = np.where(ok)[0]
    if not len(idx):
        return None
    i = idx[np.argmax(y[idx])]
    h = y[i]
    if h < k * sigma:
        return None
    if px is not None and len(px):
        others = (np.abs(px - x[i]) > 0.15) & ((np.abs(px - ref) > 0.05) if ref is not None else True)
        if others.any() and py[others].max() > h:
            return None

    def walk(step):
        j = i
        while 0 < j + step < len(x) - 1:
            if y[j + step] < 0.1 * h or (y[j + step] > y[j] and y[j] < 0.5 * h):
                break
            j += step
        return x[j]
    a, b = walk(1), walk(-1)
    return dict(d=float(x[i]), h=float(h), hi=float(max(a, b)), lo=float(min(a, b)))


def fit_signal(px, py, s, sf, tol_hz=1.5, search_ppm=0.015, water=None):
    """Match a declared signal to the peaks. Return dict with status, lines, centre, measured J."""
    out = dict(signal=s, status="", lines=[], centre=None, J_meas=[], range_meas=None, note="")
    # a «br d» with its J is treated as a d (two labels); a «br s» or «br m», as a single one
    complex_ = (s["tokens"] and s["tokens"] != ["s"] and not s["range"]
                and ("br" not in s["mult"] or len(s["J"]) == len(s["tokens"])))
    if complex_ and len(s["J"]) != len(s["tokens"]):
        out["note"] = (f"multiplicity {s['mult']} needs {len(s['tokens'])} J and the list gives "
                       f"{len(s['J'])}; treated as m")
        complex_ = False
    if not complex_:
        if s["range"]:
            hi, lo = s["range"]
        else:
            hi, lo = s["d"] + 0.02, s["d"] - 0.02
        m = (px >= lo - 0.005) & (px <= hi + 0.005)
        if water is not None:                # the H₂O peak does not belong to the signal
            outside = m & ~((px >= water["lo"]) & (px <= water["hi"]))
            if m.any() and not outside.any():
                # the whole signal lies under the water: no label, but it is not missing
                out.update(status="ok", note="hidden by H₂O: no label")
                if s["range"]:
                    out["range_meas"] = (hi, lo)
                return out
            m = outside
        if not m.any():
            out["status"] = "MISSING"
            return out
        i = np.argmax(np.where(m, py, -np.inf))
        out["lines"] = [(px[i], py[i])]
        out["centre"] = px[i]
        if s["range"]:
            sel = m & (py > 0.1 * py[i])
            out["range_meas"] = (px[sel].max(), px[sel].min())
            out["_peak_max"] = py[i]
        out["status"] = "ok"
        return out
    hz, coef = theoretical(s["tokens"], s["J"])
    theo, tol = hz / sf, tol_hz / sf
    best = None
    for c in np.arange(s["d"] - search_ppm, s["d"] + search_ppm + 1e-9, 0.0001):
        idx, err = [], 0.0
        for t in c + theo:
            j = int(np.argmin(np.abs(px - t)))
            if abs(px[j] - t) <= tol and j not in idx:
                idx.append(j); err += abs(px[j] - t)
            else:
                idx.append(None)
        n = sum(i is not None for i in idx)
        hs = [py[i] for i in idx if i is not None]
        # preferred: more lines; then, the weakest line as strong as possible (rules out matching a
        # small neighbouring line); finally, the smallest position error
        key = (n, round(min(hs) / max(py.max(), 1e-12), 3) if hs else 0, -err)
        if best is None or key > best[0]:
            best = (key, c, idx)
    (n, _, _), c, idx = best
    if n == len(theo):
        out["lines"] = [(px[j], py[j]) for j in idx]
        hs = [py[j] for j in idx]
        if max(hs) / min(hs) > 4 and len(hs) <= 4:
            out["note"] = f"very uneven line intensities (×{max(hs) / min(hs):.0f})"
        A = np.column_stack([np.ones(len(theo)), coef])
        b = np.array([px[j] for j in idx]) * sf
        if len(theo) > coef.shape[1]:
            sol = np.linalg.lstsq(A, b, rcond=None)[0]
            out["centre"] = sol[0] / sf
            out["J_meas"] = [abs(v) for v in sol[1:]]
        else:
            out["centre"] = np.mean(b) / sf
            out["J_meas"] = list(s["J"])
        out["status"] = "ok"
    else:
        m = (px >= s["d"] - 0.02) & (px <= s["d"] + 0.02)
        if m.any():
            i = np.argmax(np.where(m, py, -np.inf))
            out["lines"] = [(px[i], py[i])]
            out["centre"] = px[i]
        out["status"] = "MISMATCH"
        out["note"] = f"{n}/{len(theo)} lines within ±{tol_hz} Hz with the declared J"
    return out


def second_order(signals, sf, threshold=5.0):
    """Pairs sharing a J (±0.6 Hz) with Δν/J < threshold: first order does not hold."""
    out = []
    for i, a in enumerate(signals):
        for b in signals[i + 1:]:
            for ja in a["J"]:
                for jb in b["J"]:
                    if ja >= 2 and abs(ja - jb) <= 0.6:
                        r = abs(a["d"] - b["d"]) * sf / ((ja + jb) / 2)
                        if r < threshold:
                            out.append((a, b, (ja + jb) / 2, r))
    return out


# --------------------------------------------------------------------------- integrals
def _extend(x, y, lo, hi, threshold, max_ppm):
    """Widen the region on both sides while the trace stays above the threshold."""
    i_lo = np.searchsorted(x, lo); i_hi = np.searchsorted(x, hi)
    lim_lo = np.searchsorted(x, lo - max_ppm); lim_hi = np.searchsorted(x, hi + max_ppm)
    # stop at the baseline or at a valley (the trace rises again: another signal)
    valley = max(5 * threshold, 0.05 * y[i_lo:i_hi + 1].max() if i_hi > i_lo else 0)
    while i_lo > lim_lo and y[i_lo - 1] > threshold and not (y[i_lo - 1] > y[i_lo] and y[i_lo] < valley):
        i_lo -= 1
    while i_hi < min(lim_hi, len(x) - 2) and y[i_hi + 1] > threshold and not (y[i_hi + 1] > y[i_hi] and y[i_hi] < valley):
        i_hi += 1
    return x[i_lo], x[i_hi]


def auto_regions(fits, sf, fwhm_ppm, impurity_table, x=None, y=None, sigma=None, water=None):
    pad = max(2.0 / sf, 2 * (fwhm_ppm or 0.002))
    regs, hidden = [], []
    for a in fits:
        s = a["signal"]
        if s["range"]:
            hi, lo = a["range_meas"] or s["range"]
            hi, lo = max(hi, s["range"][0]), min(lo, s["range"][1])
        elif a["status"] == "ok" and len(a["lines"]) > 1:
            ls = [p for p, _ in a["lines"]]
            hi, lo = max(ls), min(ls)
        else:
            semi = sum((N_LINES[t] - 1) * j for t, j in zip(s["tokens"], s["J"])) / 2 / sf if s["J"] else 0
            c = a["centre"] if a["centre"] is not None else s["d"]
            hi, lo = c + semi, c - semi
        if x is not None:
            m = (x >= lo - 0.002) & (x <= hi + 0.002)
            hmax = y[m].max() if m.any() else 0
            # at most max(10 Hz, 6 line widths) beyond the lines of the signal
            cap = max(10.0 / sf, 6 * (fwhm_ppm or 0.002))
            if s["mult"].startswith("m") and not s["range"]:
                cap = 0.05                   # an m without a declared range: its width is unknown
            lo, hi = _extend(x, y, lo, hi, max(3 * sigma, 0.01 * hmax), cap)
        if water is not None:
            if lo - pad <= water["d"] <= hi + pad:
                # the H₂O falls inside the signal: it cannot be integrated
                if s["range"] or s["mult"].startswith("m"):
                    a["range_ext"] = (hi, lo)
                hidden.append(dict(hi=hi, lo=lo, members=[a], water=True))
                continue
            if lo < water["hi"] < hi:        # trim whatever enters the water window
                lo = water["hi"] + pad
            if lo < water["lo"] < hi:
                hi = water["lo"] - pad
            near = hi > water["lo"] - 0.1 and lo < water["hi"] + 0.1
            if near and s["range"]:
                # next to the water, the H₂O tail is not part of the signal: use the declared range
                hi, lo = s["range"]
        else:
            near = False
        if s["range"] or s["mult"].startswith("m"):
            a["range_ext"] = (hi, lo)
        regs.append(dict(hi=hi + pad, lo=lo - pad, members=[a], local_base=near))
    regs.sort(key=lambda r: -r["hi"])
    merged = []
    for r in regs:
        if merged and r["hi"] > merged[-1]["lo"]:
            merged[-1]["lo"] = min(merged[-1]["lo"], r["lo"])
            merged[-1]["members"] += r["members"]
            merged[-1]["local_base"] = merged[-1].get("local_base") or r.get("local_base")
        else:
            merged.append(r)
    merged = sorted(merged + hidden, key=lambda r: -r["hi"])
    for r in merged:
        r["theo"] = sum(m["signal"]["nH"] or 0 for m in r["members"])
        r["impurities"] = sorted({n for n, d in impurity_table if r["lo"] <= d <= r["hi"]})
    return merged


def integrate(x, y, regions, reference=None, solvent=None, fwhm_ppm=None):
    """Integrate each region and normalize. reference: δ of a signal of the list (or None = robust
    fit: median of nH/area over the clean regions, i.e. single-signal regions with no impurity or
    solvent inside)."""
    win = max(0.004, 4 * (fwhm_ppm or 0.001))
    for r in regions:
        if r.get("water"):
            r.update(solvent_inside=False, pieces=[], piece_areas=[], area=0.0, solv_scale=1.0)
            continue
        r["solvent_inside"] = solvent is not None and r["lo"] <= solvent <= r["hi"]
        if r["solvent_inside"]:
            # split the region removing the solvent window; if a line of the signal falls inside,
            # scale by the lines left outside
            r["pieces"] = [(r["hi"], solvent + win), (solvent - win, r["lo"])]
            r["pieces"] = [(a, b) for a, b in r["pieces"] if a - b > 0.002]
            lin = [p for mm in r["members"] for p, _ in mm["lines"]]
            covered = sum(abs(p - solvent) < win for p in lin)
            r["solv_scale"] = len(lin) / (len(lin) - covered) if lin and covered < len(lin) else 1.0
            r["solv_note"] = (f"without the solvent window (±{win:.3f} ppm)"
                              + (f"; {covered} of {len(lin)} lines covered, scaled ×{r['solv_scale']:.2f}"
                                 if covered else ""))
        else:
            r["pieces"] = [(r["hi"], r["lo"])]
            r["solv_scale"] = 1.0
        r["piece_areas"] = []
        for a, b in r["pieces"]:
            m = (x >= b) & (x <= a)
            ar = float(np.trapezoid(y[m], x[m])) if m.sum() > 1 else 0.0
            if r.get("local_base") and m.sum() > 1:
                # on the H₂O tail: subtract the straight line between the region ends
                ar -= float((y[m][0] + y[m][-1]) / 2 * (x[m][-1] - x[m][0]))
            r["piece_areas"].append(ar)
        r["area"] = sum(r["piece_areas"]) * r["solv_scale"]
    clean = [r for r in regions if len(r["members"]) == 1 and not r["impurities"] and not r.get("water")
             and not r["solvent_inside"] and r["theo"] and r["area"] > 0]
    if reference == "total":
        use = [r for r in regions if not r.get("water") and r["theo"] and r["area"] > 0]
        f = sum(r["theo"] for r in use) / sum(r["area"] for r in use)
        mode = (f"total: the sum of the {len(use)} integrated regions is set to "
                f"{sum(r['theo'] for r in use):g}H (excluding those hidden by water)")
    elif reference is not None:
        ref = min(regions, key=lambda r: min(abs(m["signal"]["d"] - reference) for m in r["members"]))
        f = ref["theo"] / ref["area"]
        mode = f"reference: the region of {reference} is set to {ref['theo']:g}H"
    else:
        f = float(np.median([r["theo"] / r["area"] for r in clean])) if clean else 1.0
        mode = f"robust fit (median of nH/area over {len(clean)} clean regions)"
    for r in regions:
        r["f"] = f
        if r.get("water"):
            r.update(meas=float("nan"), dev=float("nan"), ok=True)
            continue
        r["meas"] = r["area"] * f
        r["dev"] = r["meas"] - r["theo"]
        r["ok"] = abs(r["dev"]) <= max(0.15 * r["theo"], 0.3)
    return mode


# --------------------------------------------------------------------------- impurities and stray peaks
def find_impurities(px, py, sigma, table, regions, nuc, k=5.0):
    tol = 0.02 if nuc == "1H" else 0.15
    out = []
    for name, d in table:
        m = np.abs(px - d) <= tol
        if not m.any():
            continue
        i = np.argmax(np.where(m, py, -np.inf))
        if py[i] < k * sigma:
            continue
        # if the peak found (or the table δ) falls inside a region of the list, it cannot be told
        # apart from the compound's signal
        inside = any(r["lo"] <= px[i] <= r["hi"] or r["lo"] <= d <= r["hi"] for r in regions)
        out.append(dict(name=name, d=d, d_meas=px[i], h=py[i], overlaps=inside, i=int(i)))
    return out


def group_impurities(found, table, satellite_of):
    """One row per impurity: how many of its free lines appear, and which peaks it shares with
    other impurities or ¹³C satellites. «probable» = all its free lines appear."""
    table_lines = {}
    for n, d in table:
        table_lines.setdefault(n, []).append(d)
    by_peak = {}
    for e in found:
        if not e["overlaps"]:
            by_peak.setdefault(e["i"], []).append(e["name"])
    out = []
    for n, ds in table_lines.items():
        es = [e for e in found if e["name"] == n]
        free = [e for e in es if not e["overlaps"]]
        if not free:
            continue
        covered = len(es) - len(free)
        expected = len(ds) - covered
        notes = []
        for e in free:
            others = [o for o in by_peak[e["i"]] if o != n]
            if others:
                notes.append(f"{e['d_meas']:.3f} shared with {', '.join(others)}")
            sat = satellite_of(e["d_meas"], e["h"])
            if sat:
                notes.append(f"{e['d_meas']:.3f} may be {sat}")
        out.append(dict(name=n, peaks=free, n=len(free), expected=max(expected, len(free)),
                        status="probable" if len(free) >= expected and not notes else "doubtful",
                        notes=notes))
    return out


def satellite_of(lines, sf, solvent=None, ref=None, h_ref=None):
    """Return a function (δ, height) -> text if the peak may be a ¹³C satellite.

    A satellite lies ¹J(C,H)/2 from its signal (¹J between 120 and 220 Hz, i.e. 60–110 Hz) and is
    ~0.55 % of it (up to 1.2 % accepted)."""
    parents = list(lines)
    if ref is not None and h_ref:
        parents.append((ref, h_ref))

    def f(p, h):
        for d, hp in parents:
            if 60 <= abs(p - d) * sf <= 110 and h <= 0.012 * hp:
                return f"¹³C satellite of {d:.2f}" + (" (solvent)" if ref is not None and d == ref else "")
        return ""
    return f


def stray_peaks(px, py, sigma, regions, impurities_found, sat_of, ref, nuc, ref_height):
    """Peaks above max(10σ, 2 % of the typical height) that nothing explains, grouped into
    multiplets (peaks closer than 0.03 ppm in ¹H, 0.3 in ¹³C). sat_of: function from satellite_of."""
    threshold = max(10 * sigma, 0.02 * ref_height)
    tol = 0.01 if nuc == "1H" else 0.15
    stray = []
    for p, h in zip(px, py):
        if h < threshold:
            continue
        if any(r["lo"] - tol <= p <= r["hi"] + tol for r in regions):
            continue
        if ref is not None and abs(p - ref) < (0.03 if nuc == "1H" else 0.6):
            continue
        if any(abs(p - i["d_meas"]) <= tol and not i["overlaps"] for i in impurities_found):
            continue
        stray.append((p, h, sat_of(p, h) if sat_of else ""))
    stray.sort(key=lambda t: -t[0])
    gr = []
    jump = 0.03 if nuc == "1H" else 0.3
    for p, h, sat in stray:
        if gr and gr[-1]["lo"] - p < jump:
            g = gr[-1]; g["lo"] = p; g["n"] += 1; g["h"] = max(g["h"], h); g["sat"].append(sat)
        else:
            gr.append(dict(hi=p, lo=p, n=1, h=h, sat=[sat]))
    for g in gr:
        g["rel"] = g["h"] / ref_height
        g["note"] = g["sat"][0] if all(g["sat"]) else ("partly " + next(x for x in g["sat"] if x)
                                                       if any(g["sat"]) else "")
    return gr


# --------------------------------------------------------------------------- structure vs list
def structure_vs_list_1h(info, signals, solvent):
    warn, severe = [], []
    total = sum(s["nH"] or 0 for s in signals)
    no_nh = [s["txt"] for s in signals if s["nH"] is None]
    exch = info["nH_exchangeable"]
    dif = info["nH"] - total
    line = f"H in the structure: {info['nH']} ({exch} exchangeable); H in the list: {total:g}"
    if no_nh:
        warn.append(f"signals without a number of H in the list: {', '.join(no_nh)}")
    if dif == 0:
        status = "matches"
    elif 0 < dif <= exch:
        status = f"{dif:g}H missing, consistent with {exch} unobserved exchangeable H"
        warn.append(status)
    else:
        status = f"MISMATCH: {abs(dif):g}H {'missing' if dif > 0 else 'too many'}"
        (severe if abs(dif) > max(2, 0.05 * info["nH"]) else warn).append(status)
    n_min = info["env_H_CH"]
    n_max = n_min + info["CH2_diastereotopic"] + info["env_H_XH"]
    n_list = len(signals)
    n_ranges = sum(1 for s in signals if s["range"] or s["mult"].startswith("m"))
    txt_n = (f"signals in the list: {n_list} ({n_ranges} multiplets or ranges that may group "
             f"several environments); expected environments: {n_min}–{n_max}")
    if n_list > n_max:
        severe.append(f"too many signals: {n_list} in the list and at most {n_max} environments")
    elif n_list < n_min and n_list + 3 * n_ranges < n_min:
        warn.append(f"few signals for the structure: {n_list} against at least {n_min} "
                    "environments; there may be undeclared overlaps")
    unassigned = [s["txt"] for s in signals if not s["assign"]]
    if unassigned:
        warn.append(f"unassigned signals: {', '.join(unassigned)}")
    return dict(summary=[line, status, txt_n], warnings=warn, severe=severe)


def structure_vs_list_13c(info, signals):
    warn, severe = [], []
    n, e = len(signals), info["env_C"]
    line = f"carbons: {info['nC']}; environments by symmetry: {e}; lines in the list: {n}"
    if n > e:
        severe.append(f"{n - e} more lines than C environments")
    elif n < e:
        warn.append(f"{e - n} lines missing: accidental overlaps or unobserved quaternary carbons")
    unassigned = [s["txt"] for s in signals if not s["assign"]]
    return dict(summary=[line, f"C types: {info['C_types']}"], warnings=warn, severe=severe,
                unassigned=unassigned)


# --------------------------------------------------------------------------- zooms
def choose_zooms(fits, regions, max_windows=5, max_width=1.2, max_gap=1.0):
    """Windows with complex multiplets, m or merged integrals, grouped into broken-axis panels as
    in an SI. Return [{'windows': [(hi, lo)], 'reason': [...]}]."""
    cand = []
    for r in regions:
        why = []
        for a in r["members"]:
            s = a["signal"]
            nl = len(theoretical(s["tokens"], s["J"])[0]) if s["J"] and len(s["J"]) == len(s["tokens"]) else 1
            if nl >= 4:
                why.append(f"{s['txt']} {s['mult']}")
            elif s["mult"].startswith("m") or s["range"]:
                why.append(f"{s['txt']} m")
            elif a["status"] != "ok":
                why.append(f"{s['txt']} mismatch")
        if len(r["members"]) > 1:
            why.append("overlap of " + ", ".join(m["signal"]["txt"] for m in r["members"]))
        if why:
            cand.append(dict(hi=r["hi"] + 0.01, lo=r["lo"] - 0.01, reason=why))
    cand.sort(key=lambda c: -c["hi"])
    win = []
    for c in cand:
        if win and win[-1]["lo"] - c["hi"] < 0.06:
            win[-1]["lo"] = c["lo"]; win[-1]["reason"] += c["reason"]
        else:
            win.append(dict(c))
    panels = []
    for v in win:
        p = panels[-1] if panels else None
        if p and len(p["windows"]) < max_windows and p["windows"][-1][1] - v["hi"] < max_gap \
                and sum(a - b for a, b in p["windows"]) + v["hi"] - v["lo"] <= max_width:
            p["windows"].append((v["hi"], v["lo"])); p["reason"] += v["reason"]
        else:
            panels.append(dict(windows=[(v["hi"], v["lo"])], reason=list(v["reason"])))
    return panels


# --------------------------------------------------------------------------- verdict
def verdict(severe, warnings, frac_bad):
    if severe or frac_bad > 0.25:
        return FAIL
    return PASS_WARN if warnings else PASS
