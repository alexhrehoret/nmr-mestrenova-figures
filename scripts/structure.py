"""What spectrum to expect from a structure: total H and C, environments by topological symmetry,
exchangeable H and CH₂ groups that may be diastereotopic. Requires RDKit.

The structure is given as a SMILES or as a ChemDraw .cdxml (with «formula» to pick the molecule
if the file contains several). BODIPYs drawn with a four-bonded B and a four-bonded N without
charges are fixed automatically (B⁻, N⁺).

Limitations (stated in the report): the symmetry is topological, not conformational; two different
environments may coincide in δ by chance, and a diastereotopic CH₂ may appear as a single signal.
That is why the comparison gives a range, not a number.
"""
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")


def _fix_charges(m):
    m = Chem.RWMol(m)
    for a in m.GetAtoms():
        v = sum(b.GetBondTypeAsDouble() for b in a.GetBonds())
        if a.GetSymbol() == "B" and v == 4 and a.GetFormalCharge() == 0:
            a.SetFormalCharge(-1)
        if a.GetSymbol() == "N" and v == 4 and a.GetFormalCharge() == 0:
            a.SetFormalCharge(1)
    m.UpdatePropertyCache(False)
    Chem.SanitizeMol(m)
    return Chem.RemoveHs(m)


def load(st):
    """st: structure dict from the sheet (smiles | cdxml + formula). Return an RDKit Mol."""
    if st.get("smiles"):
        m = Chem.MolFromSmiles(st["smiles"], sanitize=False)
        return _fix_charges(m)
    import os
    err = os.dup(2); nul = os.open(os.devnull, os.O_WRONLY); os.dup2(nul, 2)
    try:                                   # RDKit prints ChemDraw warnings to stderr
        ms = Chem.MolsFromCDXMLFile(st["cdxml"], sanitize=False, removeHs=False)
    finally:
        os.dup2(err, 2); os.close(nul); os.close(err)
    cand = {}
    for m in ms:
        if m is None:
            continue
        try:
            m = _fix_charges(m)
        except Exception:
            continue
        f = rdMolDescriptors.CalcMolFormula(m)
        cand.setdefault(f, m)
    if st.get("formula"):
        if st["formula"] not in cand:
            raise ValueError(f"There is no {st['formula']} molecule in {st['cdxml']}. "
                             f"Formulas found: {', '.join(sorted(cand))}")
        return cand[st["formula"]]
    if len(cand) != 1:
        raise ValueError("The .cdxml contains several molecules: set «formula» in the sheet. "
                         f"Formulas: {', '.join(sorted(cand))}")
    return next(iter(cand.values()))


def _symmetry_ranks(m):
    """Symmetry classes on the graph without bond orders or charges.

    With localized double bonds, the two halves of a BODIPY (N⁺=C on one side, N–B⁻ on the other)
    or of a carboxylate come out different even though they are equivalent by resonance. The
    element, the number of H and the chirality of each atom are kept.
    """
    g = Chem.RWMol(m)
    for a in g.GetAtoms():
        nh = a.GetTotalNumHs()
        a.SetFormalCharge(0); a.SetIsAromatic(False); a.SetNoImplicit(True); a.SetNumExplicitHs(nh)
    for b in g.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False); b.SetStereo(Chem.BondStereo.STEREONONE)
    g.UpdatePropertyCache(False)
    return list(Chem.CanonicalRankAtoms(g, breakTies=False, includeChirality=True))


def analyze(m):
    rank = _symmetry_ranks(m)
    chiral = len(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)) > 0
    stereo = {i for i, _ in Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)}
    dist = Chem.GetDistanceMatrix(m)
    groups_h, groups_c = {}, {}
    for a in m.GetAtoms():
        nh = a.GetTotalNumHs()
        if nh:
            g = groups_h.setdefault(rank[a.GetIdx()], dict(el=a.GetSymbol(), nh=nh, n=0, atoms=[],
                                                           arom=a.GetIsAromatic(),
                                                           hyb=str(a.GetHybridization())))
            g["n"] += 1
            g["atoms"].append(a.GetIdx())
        if a.GetSymbol() == "C":
            g = groups_c.setdefault(rank[a.GetIdx()], dict(nh=nh, n=0, hyb=str(a.GetHybridization())))
            g["n"] += 1
    n_exch = sum(g["nh"] * g["n"] for g in groups_h.values() if g["el"] in ("O", "N", "S"))
    diastereo = 0
    for g in groups_h.values():
        if g["el"] == "C" and g["nh"] == 2:
            i = g["atoms"][0]
            a = m.GetAtomWithIdx(i)
            if a.GetHybridization() == Chem.HybridizationType.SP2:      # =CH₂
                diastereo += 1
            elif chiral and any(dist[i][j] <= 4 for j in stereo):
                diastereo += 1
    ctype = Counter()
    for g in groups_c.values():
        ctype[{0: "C", 1: "CH", 2: "CH2", 3: "CH3"}[g["nh"]]] += 1
    nH = sum(a.GetTotalNumHs() for a in m.GetAtoms())
    return dict(
        formula=rdMolDescriptors.CalcMolFormula(m),
        nH=nH, nC=sum(1 for a in m.GetAtoms() if a.GetSymbol() == "C"),
        nH_exchangeable=n_exch,
        env_H_CH=sum(1 for g in groups_h.values() if g["el"] == "C"),
        env_H_XH=sum(1 for g in groups_h.values() if g["el"] != "C"),
        CH2_diastereotopic=diastereo,
        env_C=len(groups_c), C_types=dict(ctype),
        chiral=chiral,
        groups_H=[dict(el=g["el"], nh=g["nh"], n=g["n"], arom=g["arom"]) for g in groups_h.values()],
    )
