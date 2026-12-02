"""Minimal reader for processed Bruker spectra (pdata/N/1r and 2rr), without nmrglue."""
import re, os, datetime
import numpy as np


def _par(path):
    d = {}
    txt = open(path, errors="ignore").read()
    for m in re.finditer(r"##\$(\w+)=\s*(.*)", txt):
        d[m.group(1)] = m.group(2).strip()
    return d


def read1d(expdir, procno=1):
    """Return ppm (decreasing, as in TopSpin), y, meta.

    meta: nuc, solvent, bf (MHz), sf, ns, pulprog, te (K), date, lb (Hz), si, title, expdir.
    """
    p = os.path.join(expdir, "pdata", str(procno))
    pr = _par(os.path.join(p, "procs"))
    ac = _par(os.path.join(expdir, "acqus"))
    si = int(pr["SI"]); off = float(pr["OFFSET"]); sw = float(pr["SW_p"]); sf = float(pr["SF"])
    dt = "<" if pr.get("BYTORDP", "0") == "0" else ">"
    dtype = (dt + "i4") if pr.get("DTYPP", "0") == "0" else (dt + "f8")
    y = np.fromfile(os.path.join(p, "1r"), dtype=dtype).astype(float)[:si] * 2.0 ** int(pr.get("NC_proc", "0"))
    ppm = off - np.arange(si) * (sw / sf) / si
    date = None
    if ac.get("DATE"):
        try:
            date = datetime.datetime.fromtimestamp(int(ac["DATE"])).strftime("%Y-%m-%d")
        except ValueError:
            pass
    tit = os.path.join(p, "title")
    meta = dict(nuc=ac.get("NUC1", "").strip("<>"), solvent=ac.get("SOLVENT", "").strip("<>"),
                bf=float(ac["BF1"]), sf=sf, ns=int(ac["NS"]), pulprog=ac.get("PULPROG", "").strip("<>"),
                te=float(ac["TE"]) if "TE" in ac else None, date=date,
                lb=float(pr.get("LB", "0")), si=si, expdir=os.path.abspath(expdir),
                title=open(tit, errors="ignore").read().strip() if os.path.exists(tit) else "")
    return ppm, y, meta


def read2d(expdir, procno=1, quadrant="2rr"):
    """Read pdata/N/2rr (or 2ir, 2ri, 2ii; XDIM submatrices). Return ppm_F2 (1H), ppm_F1, matrix [F1, F2].
    2ir is the imaginary part in F2 (used to re-phase F2)."""
    p = os.path.join(expdir, "pdata", str(procno))
    p2 = _par(os.path.join(p, "procs")); p1 = _par(os.path.join(p, "proc2s"))
    si2, si1 = int(p2["SI"]), int(p1["SI"]); x2, x1 = int(p2["XDIM"]), int(p1["XDIM"])
    dt = "<" if p2.get("BYTORDP", "0") == "0" else ">"
    raw = np.fromfile(os.path.join(p, quadrant), dtype=dt + ("i4" if p2.get("DTYPP", "0") == "0" else "f8")).astype(float)
    raw *= 2.0 ** int(p2.get("NC_proc", "0"))
    nb2, nb1 = si2 // x2, si1 // x1
    m = raw.reshape(nb1, nb2, x1, x2).transpose(0, 2, 1, 3).reshape(si1, si2)
    ax = lambda pr, si: float(pr["OFFSET"]) - np.arange(si) * (float(pr["SW_p"]) / float(pr["SF"])) / si
    return ax(p2, si2), ax(p1, si1), m
