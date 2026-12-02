"""Read and write peak lists in MestReNova's format (the one used in Supporting Information).

¹H:  ¹H NMR (500 MHz, CDCl₃) δ 7.95 (d, J = 8.1 Hz, 4H, Ph-H), 5.27 – 5.14 (m, 6H, H-2), …
¹³C: ¹³C NMR (176 MHz, CDCl₃) δ 170.6 (C=O), 145.2, 77.2 (C-1), …

Each signal is a dict with: d (central δ), range (hi, lo) or None, mult, tokens (['d','d']…),
J [Hz], nH, assign (assignment text), txt (δ as written in the list).
"""
import re

N_LINES = {"s": 1, "d": 2, "t": 3, "q": 4, "quint": 5, "p": 5, "sext": 6, "sept": 7, "hept": 7}
_NUM = r"(\d+\.\d+)"
_PAT_H = re.compile(_NUM + r"(?:\s*[–-]\s*" + _NUM + r")?\s*\(([^()]*(?:\([^()]*\)[^()]*)*)\)")
_PAT_C = re.compile(_NUM + r"(?:\s*\(([^()]*(?:\([^()]*\)[^()]*)*)\))?")
_MULT = re.compile(r"^(br\.?\s*)?(s|d|t|q|m|quint\.?|p|sext\.?|sept\.?|hept\.?|[dtq]{2,4})(\s*br\.?)?$")
_SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def header(text):
    """('1H'|'13C'|None, MHz, solvent) read from «¹H NMR (500 MHz, CDCl₃)»."""
    nuc = "13C" if re.search(r"(¹³|13)\s*C", text[:40]) else ("1H" if re.search(r"(¹|1)\s*H", text[:40]) else None)
    m = re.search(r"(\d+)\s*MHz\s*,\s*([^,)]+)", text)
    return nuc, (float(m.group(1)) if m else None), (m.group(2).strip().translate(_SUB) if m else None)


def _tokens(mult):
    clean = re.sub(r"br\.?", "", mult).replace(".", "").strip()
    if clean in N_LINES:
        return ["quint" if clean == "p" else clean]
    if clean and set(clean) <= set("dtq") and " " not in clean:
        return list(clean)
    return []


def parse_1h(text):
    body = text.split("δ", 1)[-1]
    out = []
    for m in _PAT_H.finditer(body):
        a, b, inside = m.group(1), m.group(2), m.group(3)
        parts = [p.strip() for p in inside.split(",")]
        mult = parts[0] if parts and _MULT.match(parts[0]) else ""
        jm = re.search(r"J\s*[=≈]\s*([\d.,\s]+?)\s*Hz", inside)
        J = [float(v) for v in re.findall(r"\d+(?:\.\d+)?", jm.group(1))] if jm else []
        rest = inside[jm.end():] if jm else inside[len(parts[0]):] if mult else inside
        hm = re.search(r"(\d+(?:\.\d+)?)\s*H\b", rest)
        nH = float(hm.group(1)) if hm else None
        assign = rest[hm.end():].strip(" ,;") if hm else ""
        rng = (float(a), float(b)) if b else None
        if rng and rng[0] < rng[1]:
            rng = (rng[1], rng[0])
        d = (float(a) + float(b)) / 2 if b else float(a)
        out.append(dict(d=d, range=rng, mult=mult, tokens=_tokens(mult), J=J, nH=nH,
                        assign=assign, txt=f"{a}–{b}" if b else a))
    return out


def parse_13c(text):
    body = text.split("δ", 1)[-1]
    out = []
    for m in _PAT_C.finditer(body):
        out.append(dict(d=float(m.group(1)), assign=(m.group(2) or "").strip(), txt=m.group(1)))
    return out


def subscripts(s):
    return s.replace("CDCl3", "CDCl₃").replace("DMSO-d6", "DMSO-d₆").replace("CD3OD", "CD₃OD") \
            .replace("D2O", "D₂O").replace("CD2Cl2", "CD₂Cl₂")


def format_1h(mhz, solvent, signals):
    """signals: dicts with d, range, mult, J, nH, assign (already measured values)."""
    parts = []
    for s in signals:
        dd = f"{s['range'][0]:.2f} – {s['range'][1]:.2f}" if s.get("range") else f"{s['d']:.2f}"
        inside = [s.get("mult") or "m"]
        if s.get("J"):
            inside.append("J = " + ", ".join(f"{j:.1f}" for j in s["J"]) + " Hz")
        if s.get("nH") is not None:
            inside.append(f"{s['nH']:.0f}H")
        if s.get("assign"):
            inside.append(s["assign"])
        parts.append(f"{dd} ({', '.join(inside)})")
    return f"¹H NMR ({mhz:.0f} MHz, {subscripts(solvent)}) δ " + ", ".join(parts) + "."


def format_13c(mhz, solvent, signals):
    parts = [f"{s['d']:.1f}" + (f" ({s['assign']})" if s.get("assign") else "") for s in signals]
    return f"¹³C NMR ({mhz:.0f} MHz, {subscripts(solvent)}) δ " + ", ".join(parts) + "."
