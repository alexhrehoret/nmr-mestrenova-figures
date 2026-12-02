"""Deuterated solvents (reference) and common impurities.

Source: Fulmer, G. R. et al. Organometallics 2010, 29, 2176–2179, Tables S1 (¹H) and S2 (¹³C) of
the SI (same data as Tables 1 and 2 of the article), checked value by value against the SI. TMS is
not in Fulmer: it is the reference by definition. «grease» = H grease (Apiezon) in Fulmer; signals
reported as a range are given by their centre. To add impurities specific to one experiment, use
«extra_impurities» in the sheet.
"""

# δ of the residual solvent signal (¹H) and of the solvent (¹³C)
REFERENCE = {
    "CDCl3":   {"1H": 7.26, "13C": 77.16},
    "DMSO-d6": {"1H": 2.50, "13C": 39.52},
    "CD3OD":   {"1H": 3.31, "13C": 49.00},
    "D2O":     {"1H": 4.79, "13C": None},
    "acetone-d6": {"1H": 2.05, "13C": 29.84},
    "CD2Cl2":  {"1H": 5.32, "13C": 53.84},
    "CD3CN":   {"1H": 1.94, "13C": 1.32},
    "C6D6":    {"1H": 7.16, "13C": 128.06},
}
ALIAS = {"cdcl3": "CDCl3", "chloroform-d": "CDCl3", "dmso": "DMSO-d6", "dmso-d6": "DMSO-d6",
         "meod": "CD3OD", "cd3od": "CD3OD", "methanol-d4": "CD3OD", "d2o": "D2O",
         "acetone": "acetone-d6", "acetone-d6": "acetone-d6", "cd2cl2": "CD2Cl2",
         "cd3cn": "CD3CN", "acetonitrile-d3": "CD3CN", "c6d6": "C6D6", "benzene-d6": "C6D6"}


def normalize(solv):
    if not solv:
        return None
    k = solv.strip().replace("₃", "3").replace("₆", "6").replace("₄", "4").replace("₂", "2").lower()
    return ALIAS.get(k, solv)


# (name, [δ ¹H], [δ ¹³C]) per solvent
IMPURITIES = {
    "CDCl3": [
        ("H2O", [1.56], []),
        ("acetone", [2.17], [207.07, 30.92]),
        ("MeCN", [2.10], [116.43, 1.89]),
        ("AcOH", [2.10], []),
        ("benzene", [7.36], [128.37]),
        ("CH2Cl2", [5.30], [53.52]),
        ("DMF", [8.02, 2.96, 2.88], [162.62, 36.50, 31.45]),
        ("DMSO", [2.62], [40.76]),
        ("Et2O", [3.48, 1.21], [65.91, 15.20]),
        ("EtOAc", [4.12, 2.05, 1.26], [171.36, 60.49, 21.04, 14.19]),
        ("EtOH", [3.72, 1.25], [58.28, 18.41]),
        ("grease", [1.25, 0.86], [29.71]),
        ("pump oil", [1.26, 0.86], [29.84]),
        ("hexane", [1.26, 0.88], [31.64, 22.70, 14.14]),
        ("MeOH", [3.49], [50.41]),
        ("THF", [3.76, 1.85], [67.97, 25.62]),
        ("toluene", [7.25, 7.17, 2.36], [137.89, 129.07, 128.26, 125.33, 21.46]),
        ("Et3N", [2.53, 1.03], [46.25, 11.61]),
        ("pyridine", [8.62, 7.68, 7.29], [149.90, 135.96, 123.75]),
        ("silicone grease", [0.07], [1.19]),
        ("TMS", [0.00], [0.00]),
    ],
    "DMSO-d6": [
        ("H2O", [3.33], []),
        ("acetone", [2.09], [206.31, 30.56]),
        ("MeCN", [2.07], [117.91, 1.03]),
        ("AcOH", [1.91], []),
        ("benzene", [7.37], [128.30]),
        ("CHCl3", [8.32], [79.16]),
        ("CH2Cl2", [5.76], [54.84]),
        ("DMF", [7.95, 2.89, 2.73], [162.29, 35.73, 30.73]),
        ("Et2O", [3.38, 1.09], [62.05, 15.12]),
        ("EtOAc", [4.03, 1.99, 1.17], [170.31, 59.74, 20.68, 14.40]),
        ("EtOH", [4.63, 3.44, 1.06], [56.07, 18.51]),
        ("grease", [1.24, 0.85], []),
        ("hexane", [1.25, 0.86], [30.95, 22.05, 13.88]),
        ("MeOH", [4.01, 3.16], [48.59]),
        ("THF", [3.60, 1.76], [67.03, 25.14]),
        ("toluene", [7.25, 7.18, 2.30], [137.35, 128.88, 128.18, 125.29, 20.99]),
        ("Et3N", [2.43, 0.93], [45.74, 11.74]),
        ("pyridine", [8.58, 7.79, 7.39], [149.58, 136.05, 123.84]),
        ("silicone grease", [-0.06], []),
    ],
    "CD3OD": [("H2O", [4.87], [])],
    "D2O": [],
    "acetone-d6": [("H2O", [2.84], [])],
    "CD2Cl2": [("H2O", [1.52], [])],
    "CD3CN": [("H2O", [2.13], [])],
    "C6D6": [("H2O", [0.40], [])],
}


def table(solvent, nuc, extra=None):
    """[(name, δ)] of impurities for that solvent and nucleus (1H or 13C)."""
    i = 1 if nuc == "1H" else 2
    out = [(n, d) for row in IMPURITIES.get(solvent, []) for n, d in [(row[0], v) for v in row[i]]]
    for e in extra or []:
        for v in e.get(nuc, []):
            out.append((e["name"], v))
    return out
