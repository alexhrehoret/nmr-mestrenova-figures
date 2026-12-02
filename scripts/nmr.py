#!/usr/bin/env python3
"""MestReNova-style 1D/2D NMR figures from a YAML sheet.

    python nmr.py new <experiment_folder> [-o sheet.yaml]   # create a sheet to fill in
    python nmr.py <sheet.yaml>                              # precheck + figures + report
    python nmr.py <sheet.yaml> --precheck-only

The precheck always runs first. If the verdict is FAIL, the report is written and the program
stops (exit code 2), unless the sheet says «override: true». See README.md.
"""
import argparse, os, sys
import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bruker1d import read1d                      # noqa: E402
import peaklist as L                             # noqa: E402
import impurities as imp                         # noqa: E402
import analysis as A                             # noqa: E402
import figure as F                               # noqa: E402

IMP_SOURCE = ("Impurity table: Fulmer, G. R. et al. *Organometallics* **2010**, *29*, 2176–2179 "
              "(doi 10.1021/om100106e), Tables S1 and S2 of the SI.")

DEFAULTS = dict(procno=1, integrals=dict(mode="auto", reference=None), zooms="auto",
                labels_in_zooms=False, axis="auto", measured_reference=None,
                extra_impurities=[], tolerances=dict(J_hz=1.5, search_ppm=0.015, c13_ppm=0.12),
                override=False, output="output", caption_temperature=None, name="", figure="")

# Sheets written with the original Spanish keys keep working: keys and a few values are mapped.
_ES_KEYS = {
    "nombre": "name", "figura": "figure", "datos": "data", "nucleo": "nucleus", "disolvente": "solvent",
    "temperatura_pie": "caption_temperature", "estructura": "structure", "lista": "peak_list",
    "integrales": "integrals", "ampliaciones": "zooms", "etiquetas_en_ampliaciones": "labels_in_zooms",
    "eje": "axis", "referencia_medida": "measured_reference", "linea_base_suave": "smooth_baseline",
    "impurezas_extra": "extra_impurities", "tolerancias": "tolerances", "salida": "output",
    "desfase_lista": "list_offset", "debiles": "weak", "excluir_picos": "exclude_peaks",
    "centro_fijo": "fixed_center", "region_fija": "fixed_region",
    "proyeccion_f2": "projection_f2", "proyeccion_f1": "projection_f1", "eje_2d": "axis_2d",
    "fase_f2": "phase_f2", "niveles": "levels", "referencia_medida_2d": "measured_reference_2d",
    "lista_1H": "peak_list_1H", "lista_13C": "peak_list_13C", "calibracion_2d": "calibration_2d",
}
_ES_SUBKEYS = {
    "integrals": {"modo": "mode", "referencia": "reference", "regiones": "regions", "valores": "values"},
    "tolerances": {"busca_ppm": "search_ppm"},
    "levels": {"pico_rel": "peak_rel", "pico_sigma": "peak_sigma"},
}
_ES_VALUES = {("integrals", "mode"): {"copiar": "copy"}, ("structure",): {"ninguna": "none"},
              ("calibration_2d",): {"lista": "list"}}
KNOWN = set(DEFAULTS) | set(_ES_KEYS.values()) | {"data", "nucleus", "solvent", "structure", "peak_list"}


def translate_sheet(d):
    """Map Spanish keys/values to English ones; English sheets pass through unchanged."""
    out = {_ES_KEYS.get(k, k): v for k, v in d.items()}
    for k, sub in _ES_SUBKEYS.items():
        if isinstance(out.get(k), dict):
            out[k] = {sub.get(a, a): b for a, b in out[k].items()}
    if isinstance(out.get("extra_impurities"), list):
        out["extra_impurities"] = [{("name" if a == "nombre" else a): b for a, b in e.items()}
                                   for e in out["extra_impurities"]]
    for path, mapping in _ES_VALUES.items():
        node = out
        for p in path[:-1]:
            node = node.get(p) if isinstance(node, dict) else None
        if isinstance(node, dict) and isinstance(node.get(path[-1]), str):
            node[path[-1]] = mapping.get(node[path[-1]], node[path[-1]])
    return out


# --------------------------------------------------------------------------- sheet
def new_sheet(expdir, out):
    _, _, meta = read1d(expdir)
    template = open(os.path.join(HERE, "..", "templates", "sheet_template.yaml")).read()
    rel = os.path.relpath(os.path.abspath(expdir), os.path.dirname(os.path.abspath(out)))
    template = template.replace("__EXPERIMENT__", rel).replace("__NUCLEUS__", meta["nuc"]) \
                       .replace("__SOLVENT__", imp.normalize(meta["solvent"]) or meta["solvent"])
    if os.path.exists(out):
        sys.exit(f"{out} already exists; not overwritten.")
    open(out, "w").write(template)
    te = f"{meta['te']:.1f} K" if meta["te"] else "? K"
    print(f"Sheet created: {out}\nacqus: {meta['nuc']}, {meta['bf']:.2f} MHz, {meta['solvent']}, "
          f"{te}, NS {meta['ns']}, {meta['pulprog']}, {meta['date']}")


def read_sheet(path):
    f = translate_sheet(yaml.safe_load(open(path)) or {})
    unknown = sorted(k for k in f if k not in KNOWN)
    if unknown:
        print(f"Warning: unknown keys in the sheet (ignored): {', '.join(unknown)}", file=sys.stderr)
    cfg = {**DEFAULTS, **f}
    for k in ("integrals", "tolerances"):
        cfg[k] = {**DEFAULTS[k], **(f.get(k) or {})}
    base = os.path.dirname(os.path.abspath(path))
    cfg["_base"] = base
    cfg["data"] = os.path.join(base, cfg["data"])
    cfg["output"] = os.path.join(base, cfg["output"])
    st = cfg.get("structure")
    if isinstance(st, dict) and st.get("cdxml"):
        st["cdxml"] = os.path.join(base, st["cdxml"])
    return cfg


# --------------------------------------------------------------------------- report helpers
def md_table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in f) + " |" for f in rows]
    return "\n".join(out)


def _fmtJ(J):
    return ", ".join(f"{j:.1f}" for j in J) if J else "—"


# --------------------------------------------------------------------------- common analysis
def metadata(cfg, meta, nuc_list, mhz_list, solv_list):
    rows, severe, warnings = [], [], []
    solv_acq = imp.normalize(meta["solvent"])
    solv_sheet = imp.normalize(cfg.get("solvent")) or solv_acq
    nuc = cfg.get("nucleus") or meta["nuc"]
    rows.append(("nucleus", meta["nuc"], nuc, nuc_list or "—"))
    if nuc != meta["nuc"] or (nuc_list and nuc_list != meta["nuc"]):
        severe.append(f"nucleus mismatch: acqus {meta['nuc']}, sheet {nuc}, list {nuc_list}")
    rows.append(("solvent", meta["solvent"], solv_sheet, solv_list or "—"))
    if solv_sheet != solv_acq or (solv_list and imp.normalize(solv_list) != solv_acq):
        severe.append(f"solvent mismatch: acqus {meta['solvent']}, sheet {solv_sheet}, list {solv_list}")
    rows.append(("frequency (MHz)", f"{meta['bf']:.2f}", "—", f"{mhz_list:g}" if mhz_list else "—"))
    if mhz_list and abs(mhz_list - meta["bf"]) > 0.02 * meta["bf"]:
        severe.append(f"the list says {mhz_list:g} MHz and the spectrum is {meta['bf']:.0f} MHz")
    tp = cfg.get("caption_temperature")
    rows.append(("temperature (K)", f"{meta['te']:.1f}" if meta["te"] else "—", f"{tp}" if tp else "—", "—"))
    if tp and meta["te"] and abs(float(tp) - meta["te"]) > 1.0:
        warnings.append(f"the caption says {tp} K and acqus {meta['te']:.1f} K")
    rows.append(("NS / pulse / date", f"{meta['ns']} / {meta['pulprog']} / {meta['date']}", "—", "—"))
    return rows, severe, warnings, solv_acq, nuc


def structure_info(cfg):
    st = cfg.get("structure")
    if not st or st == "none":
        return None, "no structure in the sheet: the list is not checked against the molecule"
    import structure as S                        # RDKit is only needed here
    try:
        return S.analyze(S.load(st)), None
    except Exception as e:
        return None, f"could not read the structure: {e}"


# --------------------------------------------------------------------------- ¹H
def run_1h(cfg, x0, y0, meta, text, precheck_only):
    nuc_l, mhz_l, solv_l = L.header(text)
    meta_rows, severe, warnings, solv, nuc = metadata(cfg, meta, nuc_l, mhz_l, solv_l)
    sf = meta["bf"]
    signals = L.parse_1h(text)
    if not signals:
        sys.exit("No signal could be read from the list: check the format (see README).")
    tol = cfg["tolerances"]
    if cfg["axis"] == "auto":
        hi = np.ceil((max(s["range"][0] if s["range"] else s["d"] for s in signals) + 0.3) * 2) / 2
        lo_s = min(s["range"][1] if s["range"] else s["d"] for s in signals)
        lo = 0.0 if lo_s < 2.5 else np.floor((lo_s - 0.3) * 2) / 2
    else:
        hi, lo = cfg["axis"]
    P = A.prepare(x0, y0, "1H", solv, (hi, lo), cfg["measured_reference"], smooth=cfg.get("smooth_baseline"))
    x, y, sigma = P["x"], P["y"], P["sigma"]
    warnings += P["warnings"]
    px, py = A.peaks(x, y, sigma)
    imp_table = imp.table(solv, "1H", cfg["extra_impurities"])
    water = A.water(x, y, sigma, imp_table, signals, px, py, P["ref"])
    # sharp peaks that do not belong to the compound even though they fall inside a signal (e.g. a
    # ¹³C satellite of the undeuterated solvent): kept out of the line search
    excl = cfg.get("exclude_peaks") or []
    if excl:
        k_ = np.array([not any(abs(p_ - e) <= 0.004 for e in excl) for p_ in px], bool)
        px_a, py_a = px[k_], py[k_]
    else:
        px_a, py_a = px, py
    fits = [A.fit_signal(px_a, py_a, s, sf, tol["J_hz"], tol["search_ppm"], water) for s in signals]
    # centre of a broad signal fixed in the sheet (e.g. read from the HSQC): the label goes there
    for d_fixed in (cfg.get("fixed_center") or []):
        for a_ in fits:
            if abs(a_["signal"]["d"] - d_fixed) < 0.005 and a_["status"] == "ok" and len(a_["lines"]) == 1:
                i_ = int(np.argmin(np.abs(x - d_fixed)))
                a_["lines"] = [(x[i_], y[i_])]
                a_["centre"] = x[i_]
                a_["note"] = (a_["note"] + "; " if a_["note"] else "") + "centre fixed in the sheet"
    if excl:
        warnings.append("peaks excluded from the signals (sheet): " + ", ".join(f"{e:.3f}" for e in excl))
    regions = A.auto_regions(fits, sf, P["fwhm_ppm"], imp_table, x, y, sigma, water)
    # integration range fixed in the sheet {δ: [high, low]}, with a local baseline (straight line
    # between the ends): for a broad signal on another's tail (e.g. next to undeuterated DMSO),
    # or «no»: the signal is not integrated (treated like those hidden by water, with its reason)
    for d_f, v_f in (cfg.get("fixed_region") or {}).items():
        for r_ in regions:
            if any(abs(m_["signal"]["d"] - float(d_f)) < 0.005 for m_ in r_["members"]):
                if v_f in ("no", False):
                    r_.update(water=True, reason="sheet")
                    warnings.append(f"{float(d_f):.2f}: not integrated (sheet)")
                    continue
                h_f, l_f = v_f
                r_.update(hi=float(h_f), lo=float(l_f), local_base=True)
                warnings.append(f"region of {float(d_f):.2f} fixed in the sheet ({h_f}–{l_f}) with a local baseline")
    if water is not None and not any(r.get("water") for r in regions):
        water = None                         # the water hides nothing: no label
    int_mode = A.integrate(x, y, regions, cfg["integrals"].get("reference"), P["ref"], P["fwhm_ppm"])
    heights = [h for a in fits for _, h in a["lines"]]
    ref_h = float(np.median(heights)) if heights else 1.0
    imp_found = A.find_impurities(px, py, sigma, imp_table, regions, "1H")
    h_solv = None
    if P["ref"] is not None:
        k = np.argmin(np.abs(x - P["ref"])); h_solv = y[max(k - 20, 0):k + 20].max()
    sat_of = A.satellite_of([l for a in fits for l in a["lines"]], sf, solv, P["ref"], h_solv)
    imp_grp = A.group_impurities(imp_found, imp_table, sat_of)
    stray = A.stray_peaks(px, py, sigma, regions, imp_found, sat_of, P["ref"], "1H", ref_h)
    so = A.second_order(signals, sf)
    info, err_st = structure_info(cfg)
    st_res = A.structure_vs_list_1h(info, signals, solv) if info else None
    if err_st:
        warnings.append(err_st)
    if st_res:
        severe += st_res["severe"]; warnings += st_res["warnings"]
    bad = [a for a in fits if a["status"] != "ok"]
    for a in bad:
        warnings.append(f"{a['signal']['txt']} ({a['signal']['mult']}): {a['status']} {a['note']}")
    for a in fits:
        if a["status"] == "ok" and a["note"]:
            warnings.append(f"{a['signal']['txt']}: {a['note']}")
    for r in regions:
        if r.get("water") and r.get("reason") != "sheet":     # «sheet» was already reported above
            warnings.append("not integrated: " + " + ".join(m["signal"]["txt"] for m in r["members"])
                            + f": the residual H₂O ({water['d']:.2f} ppm) falls inside")
        if not r["ok"]:
            warnings.append("integral of " + " + ".join(m["signal"]["txt"] for m in r["members"])
                            + f": {r['meas']:.2f}H vs {r['theo']:g}H")
    aro = [r for r in regions if len(r["members"]) == 1 and r["theo"] and not r["solvent_inside"]
           and r["members"][0]["signal"]["d"] > 6.0]
    ali = [r for r in regions if len(r["members"]) == 1 and r["theo"] and not r.get("water")
           and r["members"][0]["signal"]["d"] < 5.0]
    if len(aro) >= 3 and ali:
        ra = np.median([r["meas"] / r["theo"] for r in aro]); rl = np.median([r["meas"] / r["theo"] for r in ali])
        if ra < 0.9 * rl:
            warnings.append(f"Signals above 6 ppm integrate {100 * (1 - ra / rl):.0f} % lower (median) "
                            "than the aliphatic ones. This is usually a short D1 against long T1 "
                            "(aromatic and vinylic CH): it does not mean protons are missing.")
    ver = A.verdict(severe, warnings, len(bad) / len(signals))

    # ---------------- integrals for the figure
    int_fig, cmp_copy = [], []
    if cfg["integrals"]["mode"] == "copy":
        regs_c = cfg["integrals"]["regions"]; vals = cfg["integrals"]["values"]
        int_fig = [(a, b, v) for (a, b), v in zip(regs_c, vals)]
        f_auto = regions[0]["f"] if regions else 1.0
        for (a, b), v in zip(regs_c, vals):
            m = (x <= a) & (x >= b)
            cmp_copy.append((a, b, v, float(np.trapezoid(y[m], x[m])) * f_auto))
        rel_copy = float(np.median([v / w for _, _, v, w in cmp_copy if w > 0]))
    else:
        for r in regions:
            if r.get("water"):
                continue
            if len(r["pieces"]) > 1:
                int_fig += [(a, b, ar * r["f"]) for (a, b), ar in zip(r["pieces"], r["piece_areas"])]
            else:
                int_fig.append((r["hi"], r["lo"], r["meas"]))

    # ---------------- labels
    labels = []
    for a in fits:
        for p, h in a["lines"]:
            labels.append((f"{p:.2f}", p, h, F.BLUE))
    if P["ref"] is not None:
        i = np.argmin(np.abs(x - P["ref"]))
        labels.append((f"{P['ref']:.2f} {solv}", P["ref"], y[max(i - 20, 0):i + 20].max(), F.GREY))
    if water is not None:
        labels.append((f"{water['d']:.2f} H2O", water["d"], water["h"], F.GREY))

    # ---------------- zooms
    if cfg["zooms"] == "auto":
        panels = A.choose_zooms(fits, regions)
    elif cfg["zooms"] in ("no", None, False):
        panels = []
    else:
        panels = [dict(windows=[tuple(v) for v in p], reason=["set in the sheet"]) for p in cfg["zooms"]]

    # ---------------- measured list in MestReNova format
    measured = []
    for a in fits:
        s = a["signal"]
        reg = next(r for r in regions if a in r["members"])
        # nH: the list value if the integral matches (or the region is shared); otherwise measured
        nH_meas = s["nH"] if (reg["ok"] or len(reg["members"]) > 1) else round(reg["meas"])
        measured.append(dict(d=a["centre"] if a["centre"] is not None else s["d"],
                             range=a.get("range_ext") if (s["range"] or s["mult"].startswith("m")) else None,
                             mult=s["mult"],
                             J=a["J_meas"] if a["status"] == "ok" and a["J_meas"] else s["J"],
                             nH=nH_meas, assign=s["assign"], _a=a, _reg=reg))
    list_meas = L.format_1h(meta["bf"], solv, measured)

    # ---------------- report
    os.makedirs(cfg["output"], exist_ok=True)
    base = os.path.join(cfg["output"], f"{cfg['figure'] or 'fig'}_1H")
    R = [f"# ¹H NMR report: {cfg['name']} ({cfg['figure']})", "",
         f"**Precheck verdict: {ver}**" + ("" if ver != A.FAIL or not cfg["override"] else " (override: continuing)"), ""]
    if severe:
        R += ["Problems that prevent an acceptable result:", ""] + [f"- {g}" for g in severe] + [""]
    if warnings:
        R += ["Warnings:", ""] + [f"- {g}" for g in warnings] + [""]
    R += ["## Metadata", "", md_table(["", "acqus", "sheet", "list"], meta_rows), ""]
    R += ["## Spectrum quality", "",
          f"- Calibration: {solv} at {P['ref']} ppm; correction applied {P['offset']:+.4f} ppm "
          f"({P['offset'] * sf:+.1f} Hz)." if P["ref"] is not None else "- Not calibrated.",
          f"- Solvent full width at half maximum: {P['fwhm_ppm'] * sf:.2f} Hz (LB {meta['lb']} Hz)."
          if P["fwhm_ppm"] else "",
          f"- Noise σ = {sigma:.3g}; S/N (height/σ) of the tallest signal in the list: "
          f"{max(heights) / sigma:.0f}; of the smallest: {min(heights) / sigma:.0f}." if heights else "", ""]
    if info or err_st:
        R += ["## Structure vs list", ""]
        if info:
            R += [f"- Formula: {info['formula']}."] + [f"- {t}" for t in st_res["summary"]]
            R += [f"- CH₂ groups that may be diastereotopic: {info['CH2_diastereotopic']}. "
                  "Symmetry is topological: two environments may coincide in δ and a "
                  "diastereotopic CH₂ may appear as one signal."]
        else:
            R += [f"- {err_st}"]
        R += [""]
    R += ["## Signals: list vs spectrum", ""]
    rows = []
    for m in measured:
        a, s = m["_a"], m["_a"]["signal"]
        dm = (f"{m['range'][0]:.2f}–{m['range'][1]:.2f}" if m["range"] else f"{m['d']:.3f}")
        st = a["status"] + (f" ({a['note']})" if a["note"] else "")
        if a["status"] == "ok" and not s["range"] and f"{m['d']:.2f}" != f"{s['d']:.2f}":
            st += f"; CHECK: rounds to {m['d']:.2f}"
        nh_txt = (("not integrated (" + ("sheet" if m["_reg"].get("reason") == "sheet" else "H₂O") + ")")
                  if m["_reg"].get("water") else
                  f"{m['_reg']['meas']:.2f}" if len(m["_reg"]["members"]) == 1 else
                  f"{m['_reg']['meas']:.2f} (shared region)")
        rows.append((s["txt"], dm, s["mult"] or "—", _fmtJ(s["J"]), _fmtJ(a["J_meas"]) if a["status"] == "ok" else "—",
                     len(a["lines"]), f"{s['nH']:g}" if s["nH"] else "—", nh_txt,
                     s["assign"] or "**unassigned**", st))
    R += [md_table(["δ list", "δ measured", "mult.", "J list", "J measured", "lines", "nH list",
                    "nH measured", "assignment", "status"], rows), ""]
    R += ["## Integration", "", f"Normalization: {int_mode}. Criterion: deviations up to "
          "max(15 %, 0.3H) are accepted.", ""]
    R += [md_table(["region (ppm)", "signals", "theoretical", "measured", "Δ", "", "inside"],
                   [(f"{r['hi']:.3f}–{r['lo']:.3f}", " + ".join(m["signal"]["txt"] for m in r["members"]),
                     f"{r['theo']:g}", "—" if r.get("water") else f"{r['meas']:.2f}",
                     "—" if r.get("water") else f"{r['dev']:+.2f}",
                     ("not integrated (sheet)" if r.get("reason") == "sheet" else "not integrated (H₂O)")
                     if r.get("water") else "ok" if r["ok"] else "**deviates**",
                     ", ".join(r["impurities"] + (["solvent"] if r["solvent_inside"] else [])) or "")
                    for r in regions]), ""]
    sol = [r for r in regions if r["solvent_inside"]]
    for r in regions:
        if r.get("local_base"):
            R += [f"- Region {r['hi']:.3f}–{r['lo']:.3f}: next to H₂O; integrated over the declared range "
                  "subtracting the straight line between its ends (the water tail)."]
    if sol:
        R += [f"- Region {r['hi']:.3f}–{r['lo']:.3f} with the solvent inside: integrated {r['solv_note']}."
              for r in sol] + [""]
    if cmp_copy:
        R += ["The figure integrals are those of the sheet (copy mode). Comparison with the "
              "automatic integration over the same regions (same normalization as above). "
              f"In median, the sheet values are ×{rel_copy:.2f} the automatic ones: that is the "
              "normalization difference; what matters is any departure from that factor.", "",
              md_table(["region", "sheet", "automatic", "Δ"],
                       [(f"{a:.3f}–{b:.3f}", f"{v:.2f}", f"{w:.2f}", f"{w - v:+.2f}") for a, b, v, w in cmp_copy]), ""]
    if so:
        R += ["## Second order", "", "Pairs with a common J and Δν/J < 5, if coupled to each other. "
              "The first-order pattern (d, dd, t…) is not exact; expect roofing or extra lines.", ""]
        R += [f"- {a['txt']} and {b['txt']}: J ≈ {j:.1f} Hz, Δν/J = {r:.1f}" for a, b, j, r in so] + [""]
    R += ["## Impurities and solvent", ""]
    covered = sorted({f"{i['name']} ({i['d']:.2f})" for i in imp_found if i["overlaps"]})
    if imp_grp:
        R += ["«probable»: all its lines not covered by the compound appear and none is explained "
              "otherwise. Height relative to the median of the list lines.", "",
              md_table(["impurity", "lines", "δ measured", "max rel. height", "", "notes"],
                       [(g["name"], f"{g['n']}/{g['expected']}",
                         ", ".join(f"{e['d_meas']:.3f}" for e in g["peaks"]),
                         f"{max(e['h'] for e in g['peaks']) / ref_h:.2f}", g["status"], "; ".join(g["notes"]))
                        for g in imp_grp]), ""]
    else:
        R += ["None from the table above 5σ outside the compound's signals.", ""]
    if covered:
        R += ["These fall on signals of the compound, so it cannot be told whether they are present: "
              + ", ".join(covered) + ".", ""]
    R += [IMP_SOURCE, ""]
    if stray:
        R += ["## Peaks not explained by the list", "",
              "Grouped into multiplets; height relative to the median of the list lines.", "",
              md_table(["δ (ppm)", "peaks", "max rel. height", "possible origin"],
                       [((f"{g['hi']:.3f}–{g['lo']:.3f}" if g["n"] > 1 else f"{g['hi']:.3f}"), g["n"],
                         f"{g['rel']:.3f}", g["note"] or "?") for g in stray]), ""]
    R += ["## List in MestReNova format (measured)", "", list_meas, "",
          "Measured δ and J; nH rounded from the integral (the list value if the region is shared); "
          "multiplicity and assignment from the list.", "",
          "## Original list", "", text.strip(), ""]
    if panels:
        R += ["## Zooms", ""] + [
            f"- Panel {k + 1}: " + ", ".join(f"{a:.2f}–{b:.2f}" for a, b in p["windows"]) + ". Reason: "
            + "; ".join(p["reason"]) for k, p in enumerate(panels)] + [""]
    R += ["## Draft caption", "",
          f"Figure {cfg['figure']}. ¹H NMR spectrum ({meta['bf']:.0f} MHz, {L.subscripts(solv)}, "
          f"{meta['te']:.0f} K) of {cfg['name']}." if meta["te"] else "", ""]

    stop = ver == A.FAIL and not cfg["override"]
    if precheck_only or stop:
        R.insert(3, "*Precheck only: no figures generated.*\n" if precheck_only else
                 "*Stopped here: no figures generated. To continue anyway, set «override: true» in the sheet.*\n")
        open(base + "_report.md", "w").write("\n".join(R))
        print("\n".join(R[:12]))
        return 2 if stop else 0

    F.main_figure(x, y, (hi, lo), labels, int_fig, base, max_height(fits), "1H")
    figs = [base + ".png"]
    for k, p in enumerate(panels):
        out = f"{base}_zoom{k + 1}"
        F.zoom(x, y, p["windows"], out, labels if cfg["labels_in_zooms"] else None, P["ref"])
        figs.append(out + ".png")
    R += ["## Files", ""] + [f"- `{os.path.relpath(f, cfg['_base'])}` (and .pdf, _1x.png)" for f in figs]
    open(base + "_report.md", "w").write("\n".join(R))
    print(f"{ver}. Report: {base}_report.md")
    return 0


def max_height(fits):
    h = [h for a in fits for _, h in a["lines"]]
    return max(h) if h else 1.0


# --------------------------------------------------------------------------- ¹³C
def run_13c(cfg, x0, y0, meta, text, precheck_only):
    nuc_l, mhz_l, solv_l = L.header(text)
    meta_rows, severe, warnings, solv, nuc = metadata(cfg, meta, nuc_l, mhz_l, solv_l)
    signals = L.parse_13c(text)
    if not signals:
        sys.exit("No signal could be read from the ¹³C list.")
    off_l = cfg.get("list_offset")
    if off_l:
        # the list was measured with another reference: subtract the offset only to match signals
        for s_ in signals:
            s_["d"] = s_["d"] - off_l
        warnings.append(f"list shifted by {-off_l:+.2f} ppm to match the spectrum (list_offset)")
    tol = cfg["tolerances"]["c13_ppm"]
    if cfg["axis"] == "auto":
        hi = np.ceil((max(s["d"] for s in signals) + 5) / 10) * 10
        lo = max(0.0, np.floor((min(s["d"] for s in signals) - 5) / 10) * 10)
    else:
        hi, lo = cfg["axis"]
    P = A.prepare(x0, y0, "13C", solv, (hi, lo), cfg["measured_reference"], base_degree=3,
                  smooth=cfg.get("smooth_baseline"))
    x, y, sigma = P["x"], P["y"], P["sigma"]
    warnings += P["warnings"]
    px, py = A.peaks(x, y, sigma, k=4.0)
    # is the list referenced with another offset? Try a uniform offset
    matches = lambda off: sum(np.any(np.abs(px - (s["d"] - off)) <= tol) for s in signals)
    n0 = matches(0.0)
    offs = np.arange(-1.0, 1.0001, 0.01)
    best = max(offs, key=lambda o: (matches(o), -abs(o)))
    n1 = matches(best)
    if abs(best) > tol / 2 and n1 >= max(n0 + 3, 1.5 * n0):
        severe.append(f"the list seems referenced with a uniform offset of {best:+.2f} ppm "
                      f"relative to the spectrum ({solv} at {P['ref']}): without the offset {n0}/{len(signals)} "
                      f"match, with it {n1}/{len(signals)}. Check the list reference or set "
                      "«measured_reference» in the sheet")
    rows, used, labels = [], {}, []
    n_missing = 0
    weak = cfg.get("weak")                   # minimum S/N to label a list line without a peak,
    weak_list = None                         # or the list of δ to label even if weak
    if isinstance(weak, (list, tuple)):
        weak_list, weak = [float(v) for v in weak], 0.5
    if weak:
        from scipy.ndimage import uniform_filter1d
        dxp = abs(x[1] - x[0])
        n_s = max(1, int(round(40.0 / meta["sf"] / dxp)))       # 40 Hz smoothing: broad signals
        ys_ = uniform_filter1d(y, n_s) if n_s > 1 else y
        sig_s = float(np.std(ys_[(x > hi - 0.08 * (hi - lo)) | (x < lo + 0.04 * (hi - lo))])) or sigma
    for s in signals:
        m = np.abs(px - s["d"]) <= tol
        if not m.any() and weak and (weak_list is None or any(abs(s["d"] - v) < 0.05 for v in weak_list)):
            w = np.where(np.abs(x - s["d"]) <= tol)[0]
            if len(w) > 2:
                j = w[np.argmax(ys_[w])]
                sn_r, sn_s = y[j] / sigma, ys_[j] / sig_s
                if j not in (w[0], w[-1]) and max(sn_r, sn_s) >= float(weak):
                    rows.append((s["txt"], f"{x[j]:.2f}", f"{sn_r:.1f} ({sn_s:.1f} smoothed)",
                                 s["assign"] or "**unassigned**", "weak: labelled by «weak»"))
                    warnings.append(f"{s['txt']}: weak signal at {x[j]:.2f} (S/N {sn_r:.1f}; {sn_s:.1f} "
                                    "smoothed at 40 Hz), labelled")
                    labels.append((f"{x[j]:.2f}", x[j], y[j], F.BLUE))
                    s["_meas"] = x[j]
                    continue
        if not m.any():
            n_missing += 1
            rows.append((s["txt"], "—", "—", s["assign"] or "**unassigned**", "MISSING"))
            if not severe:
                warnings.append(f"{s['txt']}: no peak within ±{tol} ppm")
            continue
        i = int(np.argmax(np.where(m, py, -np.inf)))
        st = "ok"
        if i in used:
            st = f"same peak as {used[i]}"
            warnings.append(f"{s['txt']} and {used[i]} fall on the same peak ({px[i]:.2f})")
        used[i] = s["txt"]
        if f"{px[i]:.1f}" != f"{s['d']:.1f}":
            st += f"; CHECK: rounds to {px[i]:.1f}"
        rows.append((s["txt"], f"{px[i]:.2f}", f"{py[i] / sigma:.0f}", s["assign"] or "**unassigned**", st))
        labels.append((f"{px[i]:.2f}", px[i], py[i], F.BLUE))
        s["_meas"] = px[i]
    imp_table = imp.table(solv, "13C", cfg["extra_impurities"])
    regions = [dict(hi=s["_meas"] + tol, lo=s["_meas"] - tol) for s in signals if "_meas" in s]
    imp_found = A.find_impurities(px, py, sigma, imp_table, regions, "13C")
    hts = [e[2] for e in labels]
    ref_h = float(np.median(hts)) if hts else 1.0
    stray = A.stray_peaks(px, py, sigma, regions, imp_found, None, P["ref"], "13C", ref_h)
    stray = [g for g in stray if g["h"] > 6 * sigma]
    info, err_st = structure_info(cfg)
    st_res = A.structure_vs_list_13c(info, signals) if info else None
    if err_st:
        warnings.append(err_st)
    if st_res:
        severe += st_res["severe"]; warnings += st_res["warnings"]
        if st_res["unassigned"]:
            warnings.append(f"{len(st_res['unassigned'])} unassigned lines")
    ver = A.verdict(severe, warnings, n_missing / len(signals))
    if P["ref"] is not None:
        i = np.argmin(np.abs(x - P["ref"]))
        labels.append((f"{P['ref']:.2f} {solv}", P["ref"], y[max(i - 20, 0):i + 20].max(), F.GREY))
    list_meas = L.format_13c(meta["bf"], solv, [dict(d=s.get("_meas", s["d"]), assign=s["assign"]) for s in signals])
    os.makedirs(cfg["output"], exist_ok=True)
    base = os.path.join(cfg["output"], f"{cfg['figure'] or 'fig'}_13C")
    R = [f"# ¹³C NMR report: {cfg['name']} ({cfg['figure']})", "", f"**Precheck verdict: {ver}**", ""]
    if severe:
        R += ["Problems that prevent an acceptable result:", ""] + [f"- {g}" for g in severe] + [""]
    if warnings:
        R += ["Warnings:", ""] + [f"- {g}" for g in warnings] + [""]
    R += ["## Metadata", "", md_table(["", "acqus", "sheet", "list"], meta_rows), "",
          "## Spectrum quality", "",
          f"- Calibration: {solv} at {P['ref']} ppm; correction {P['offset']:+.3f} ppm." if P["ref"] is not None else "- Not calibrated.",
          f"- Noise σ = {sigma:.3g}; S/N (height/σ) of the smallest line in the list: {min(hts) / sigma:.0f}." if hts else "", ""]
    if info:
        R += ["## Structure vs list", "", f"- Formula: {info['formula']}."] + [f"- {t}" for t in st_res["summary"]] + [""]
    R += ["## Signals", "", md_table(["δ list", "δ measured", "S/N", "assignment", "status"], rows), ""]
    R += ["## Impurities and solvent", ""]
    R += [md_table(["impurity", "δ table", "δ measured", "note"],
                   [(i["name"], f"{i['d']:.2f}", f"{i['d_meas']:.2f}", "coincides with a list line" if i["overlaps"] else "")
                    for i in imp_found]) if imp_found else "None from the table above 5σ.", ""]
    R += [IMP_SOURCE, ""]
    if stray:
        R += ["## Peaks not explained by the list", "",
              md_table(["δ", "peaks", "S/N"], [((f"{g['hi']:.2f}–{g['lo']:.2f}" if g["n"] > 1 else f"{g['hi']:.2f}"),
                                                g["n"], f"{g['h'] / sigma:.0f}") for g in stray]), ""]
    R += ["## List in MestReNova format (measured)", "", list_meas, "", "## Original list", "", text.strip(), "",
          "## Draft caption", "", f"Figure {cfg['figure']}. ¹³C NMR spectrum ({meta['bf']:.0f} MHz, "
          f"{L.subscripts(solv)}, {meta['te']:.0f} K) of {cfg['name']}." if meta["te"] else "", ""]
    stop = ver == A.FAIL and not cfg["override"]
    if precheck_only or stop:
        open(base + "_report.md", "w").write("\n".join(R))
        print("\n".join(R[:12]))
        return 2 if stop else 0
    F.main_figure(x, y, (hi, lo), labels, [], base, max(hts) if hts else y.max(), "13C")
    panels = [] if cfg["zooms"] in ("no", None, False, "auto") else \
             [dict(windows=[tuple(v) for v in p]) for p in cfg["zooms"]]
    for k, p in enumerate(panels):
        F.zoom(x, y, p["windows"], f"{base}_zoom{k + 1}",
               labels if cfg["labels_in_zooms"] else None, P["ref"])
    open(base + "_report.md", "w").write("\n".join(R))
    print(f"{ver}. Report: {base}_report.md")
    return 0


# --------------------------------------------------------------------------- main
def main():
    if len(sys.argv) > 1 and sys.argv[1] in ("new", "nueva"):
        ap = argparse.ArgumentParser(prog="nmr.py new")
        ap.add_argument("_"); ap.add_argument("experiment"); ap.add_argument("-o", default="sheet.yaml")
        a = ap.parse_args()
        return new_sheet(a.experiment, a.o)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sheet")
    ap.add_argument("--precheck-only", "--solo-prechequeo", dest="precheck_only", action="store_true")
    a = ap.parse_args()
    cfg = read_sheet(a.sheet)
    if os.path.exists(os.path.join(cfg["data"], "acqu2s")):
        import nmr2d
        return nmr2d.run_2d(cfg, a.precheck_only)
    x, y, meta = read1d(cfg["data"], cfg["procno"])
    text = cfg["peak_list"]
    nuc = cfg.get("nucleus") or meta["nuc"]
    fn = run_1h if nuc == "1H" else run_13c
    return fn(cfg, x, y, meta, text, a.precheck_only)


if __name__ == "__main__":
    sys.exit(main())
