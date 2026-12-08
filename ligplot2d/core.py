"""LigPlot+-STYLE 2D protein–ligand interaction diagram → editable SVG (+ optional PNG). LOCAL, no egress.

What it draws (the visual grammar of LIGPLOT, Wallace/Laskowski/Thornton 1995, and LigPlot+):
  • the ligand atom-by-atom as ball-and-stick, purple bonds, every atom named;
  • every residue that hydrogen-bonds the ligand, also atom-by-atom (backbone + side chain), orange bonds,
    joined to the ligand by a green dashed line carrying the heavy-atom distance in Å;
  • every residue that only makes hydrophobic contacts as a red "eyelash" arc with its name, the spokes pointing
    at the ligand atoms it touches, and matching spokes on those ligand atoms;
  • waters / metal ions bound to the ligand as single labelled spheres.

This is an independent re-implementation of the STYLE on gemmi + RDKit + numpy/scipy. It is NOT LigPlot+ and does
not run HBPLUS; a figure made here must be described as "LigPlot-style diagram drawn with ligplot2d", not as LigPlot+
output. This module draws atom-level ligand and H-bond partner chemistry alongside hydrophobic eyelash arcs.

Criteria (all exposed as parameters, all heavy-atom because deposited models carry no H):
  • hydrogen bond   N/O/S···N/O/S ≤ `hb_max` (3.35 Å) with a donor on one side and an acceptor on the other, and
                    every antecedent–atom···partner angle ≥ `hb_angle` (90°).
  • hydrophobic     C/S···C/S ≤ `hyd_max` (3.90 Å).
  • metal           metal···N/O/S ≤ `metal_max` (2.80 Å).     • covalent link  any pair ≤ 2.00 Å.
  3.35 / 3.90 are the values recalled as the LigPlot+ dialog defaults; the LigPlot+ manual was not reachable when
  this module was written, so treat "same as LigPlot+" as UNVERIFIED and quote the numbers themselves.

Honesty (flag-not-fabricate):
  • bond ORDERS of the ligand are drawn only when they are known (a SMILES template that matches the heavy-atom
    graph, or an SDF/MOL ligand file). Otherwise every ligand bond is drawn single and the result says so.
  • donor/acceptor roles of the ligand follow the supplied chemistry (tautomer / protonation as written); with no
    chemistry every ligand N/O is allowed both roles. Polar pairs inside the cutoff that were REJECTED (role or
    angle) and pairs just outside it are returned in `rejected` / `near_misses`, never silently dropped.
  • a docked or placed pose has no electron density behind it: pass `caption=` to say what the coordinates are.
"""
from __future__ import annotations

import contextvars
import math
import os

__version__ = "1.2"

_AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO",
       "SER", "THR", "TRP", "TYR", "VAL", "MSE", "SEC", "PYL", "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN"}
_METALS = {"LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE", "CO", "NI", "CU", "ZN", "CD", "HG",
           "MO", "W", "V", "CR", "AL", "GA", "PT", "PD", "AU", "AG", "PB", "TB", "GD", "EU", "YB", "SM", "LA"}
# protein donor / acceptor atoms (heavy atom names). Backbone N/O handled separately.
_DON = {"ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"}, "HIS": {"ND1", "NE2"}, "LYS": {"NZ"},
        "SER": {"OG"}, "THR": {"OG1"}, "TYR": {"OH"}, "TRP": {"NE1"}, "CYS": {"SG"}}
_ACC = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"}, "GLN": {"OE1"}, "HIS": {"ND1", "NE2"},
        "SER": {"OG"}, "THR": {"OG1"}, "TYR": {"OH"}, "CYS": {"SG"}, "MET": {"SD"}}
_ALIAS = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "CYX": "CYS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS",
          "MSE": "MET"}

# --- style (px; 1 depiction unit = _S px, an RDKit bond is 1.5 units) ----------
_S = 40.0
_C_LIG, _C_NON, _C_HB, _C_HYD, _C_METAL = "#9a1cf0", "#d8880c", "#00a000", "#d40000", "#7a2aa0"
_STYLES = {
    # the program's own look: serif, every atom named, every distance printed, full legend
    "ligplot": {"r_atom": 15.0, "bond_w": 8.5, "fs_atom": 15.0, "fs_res": 30.0, "fs_lash": 24.0, "fs_dist": 20.0,
                "font": "Times New Roman, Times, serif", "c_reslab": "#00584c", "hb_w": 3.2, "c_hb": "#00a000",
                "atom_names": True, "distances": True, "legend": "full", "label_style": "ligplot",
                "cw": 1.0},
    # the look these diagrams take in a paper figure: sans, one-letter residue labels, no atom names,
    # thin bonds, element key instead of the legend
    "paper": {"r_atom": 11.5, "bond_w": 5.0, "fs_atom": 13.0, "fs_res": 30.0, "fs_lash": 30.0, "fs_dist": 17.0,
              "font": "Arial, Helvetica, sans-serif", "c_reslab": "#000000", "hb_w": 2.0, "c_hb": "#1e7a1e",
              "atom_names": False, "distances": False, "legend": "elements", "label_style": "one-letter",
              "cw": 1.1},
    # the paper look carrying the data of the ligplot one: distances on every hydrogen bond, names on the atoms
    # that make them, and a key for both the elements and the symbols
    "combined": {"r_atom": 11.5, "bond_w": 5.0, "fs_atom": 14.0, "fs_res": 30.0, "fs_lash": 30.0, "fs_dist": 17.0,
                 "font": "Arial, Helvetica, sans-serif", "c_reslab": "#000000", "hb_w": 2.0, "c_hb": "#1e7a1e",
                 "atom_names": "bonded", "distances": True, "legend": "both", "label_style": "one-letter",
                 "cw": 1.1},
}
_STYLE = contextvars.ContextVar("ligplot2d_style", default=None)


class _StyleView:
    """The style of the CURRENT call. Each ligplot_diagram() call sets its own in a context variable and resets it on
    the way out, so two calls in two threads never see each other's style and a failed call leaves nothing behind."""

    def __getitem__(self, k):
        return (_STYLE.get() or _STYLES["ligplot"])[k]


_ST = _StyleView()
_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
        "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
        "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O", "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C",
        "ASH": "D", "GLH": "E", "LYN": "K"}
_ELEM = {"C": "#0c0c0c", "N": "#1414ff", "O": "#ff0d0d", "S": "#e6c400", "P": "#ff8000", "F": "#66cc33",
         "CL": "#1fbf1f", "BR": "#a52a2a", "I": "#940094", "SE": "#e0a000", "B": "#ffb5b5"}
_C_WATER, _C_METALFILL = "#19c8d8", "#3cb371"


# =========================== structure → groups ================================
def _read_groups(path: str):
    """gemmi parse (first model, first altloc, no H) → list of residue groups."""
    import gemmi
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    groups = []
    for chain in st[0]:
        for res in chain:
            atoms = [{"name": a.name.strip(), "elem": a.element.name.upper(), "xyz": (a.pos.x, a.pos.y, a.pos.z)}
                     for a in res]
            if not atoms:
                continue
            icode = res.seqid.icode.strip()
            groups.append({"chain": chain.name, "resn": res.name.strip().upper(),
                           "resi": f"{res.seqid.num}{icode}", "het": res.het_flag == "H",
                           "water": res.is_water(), "atoms": atoms})
    return groups


def _pdb_block(g):
    """One PDB block for a group. A merged ligand keeps each atom's own residue name and a running residue number,
    so RDKit's residue table still gives amino-acid parts their bond orders."""
    out, seen = [], {}
    for i, a in enumerate(g["atoms"]):
        resn = a.get("resn", g["resn"])
        num = seen.setdefault((a.get("chain"), resn, a.get("resi")), len(seen) + 1)
        rec = "ATOM  " if resn in _AA else "HETATM"
        el = a["elem"].capitalize()
        nm = a.get("raw", a["name"])[:4]
        nm = f" {nm:<3}" if (len(nm) < 4 and len(el) == 1) else f"{nm:<4}"
        x, y, z = a["xyz"]
        out.append(f"{rec}{i + 1:>5} {nm} {resn[:3]:>3} A{num:>4}    {x:8.3f}{y:8.3f}{z:8.3f}"
                   f"  1.00  0.00          {el:>2}")
    return "\n".join(out) + "\nEND\n"


def _soft_sanitize(mol):
    from rdkit import Chem
    err = Chem.SanitizeMol(mol, catchErrors=True)
    if err != Chem.SanitizeFlags.SANITIZE_NONE:
        mol.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol)
        return False
    return True


def _group_mol(g, smiles=None):
    """RDKit mol in the SAME atom order as g['atoms'] → (mol, orders_known, note).
    Standard amino acids get their bond orders from RDKit's residue table; any other group has connectivity only
    unless `smiles` matches its heavy-atom graph."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromPDBBlock(_pdb_block(g), sanitize=False, removeHs=False, proximityBonding=True)
    if mol is None or mol.GetNumAtoms() != len(g["atoms"]):
        return None, False, "RDKit could not rebuild this group from its coordinates"
    known = g.get("all_aa", g["resn"] in _AA)
    note = ""
    if smiles:
        tmpl = Chem.MolFromSmiles(smiles)
        if tmpl is None:
            return None, False, f"SMILES does not parse: {smiles!r}"
        tmpl = Chem.RemoveHs(tmpl)
        if tmpl.GetNumAtoms() != mol.GetNumAtoms():
            return None, False, (f"SMILES has {tmpl.GetNumAtoms()} heavy atoms, the ligand in the file has "
                                 f"{mol.GetNumAtoms()} — wrong compound, or atoms missing from the model")
        try:
            _soft_sanitize(mol)
            mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
            known = True
        except Exception as e:  # graph mismatch
            return None, False, f"SMILES does not match the ligand's atom graph ({type(e).__name__}: {e})"
    ok = _soft_sanitize(mol)
    if not ok:
        note = "sanitisation failed; drawn from connectivity"
        known = False
    return mol, known, note


def _mol_from_ligand_file(path):
    """SDF/MOL ligand (bond orders known) → (group, mol)."""
    from rdkit import Chem
    mol = Chem.MolFromMolFile(path, removeHs=True)
    if mol is None or mol.GetNumConformers() == 0:
        return None, None
    conf = mol.GetConformer()
    atoms = []
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        atoms.append({"name": f"{a.GetSymbol().upper()}{a.GetIdx() + 1}", "elem": a.GetSymbol().upper(),
                      "xyz": (p.x, p.y, p.z)})
    g = {"chain": "", "resn": "LIG", "resi": "1", "het": True, "water": False, "atoms": atoms}
    return g, mol


# =========================== interactions ======================================
def _lig_roles(mol, known):
    """per ligand atom → (donor?, acceptor?)."""
    roles = []
    for a in mol.GetAtoms():
        el = a.GetSymbol().upper()
        if el not in ("N", "O", "S"):
            roles.append((False, False))
        elif not known:
            roles.append((el in ("N", "O"), el in ("N", "O")))
        else:
            nh = a.GetTotalNumHs()
            if el == "O":
                roles.append((nh > 0, True))
            elif el == "N":
                acc = (a.GetFormalCharge() <= 0 and nh == 0 and a.GetDegree() < 4
                       and (a.GetDegree() <= 2 or not any(b.GetIsConjugated() for b in a.GetBonds())))
                roles.append((nh > 0, acc))
            else:
                roles.append((nh > 0, False))
    return roles


def _prot_role(g, name, elem):
    rn = _ALIAS.get(g["resn"], g["resn"])
    if g["water"]:
        return True, True
    if g["resn"] in _AA:
        if name == "N":
            return rn != "PRO", False
        if name in ("O", "OXT"):
            return False, True
        return name in _DON.get(rn, ()), name in _ACC.get(rn, ())
    if _polymer_like(g):                    # modified residue in the chain (LLP, SEP, …): its backbone is a backbone
        if name == "N":
            return True, False
        if name in ("O", "OXT"):
            return False, True
    return elem in ("N", "O"), elem in ("N", "O")


_BB = ("N", "CA", "C", "O", "OXT")
_RCOV = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "SE": 1.20}
_LINKABLE = {frozenset(x) for x in (("C",), ("C", "N"), ("C", "O"), ("C", "S"), ("S",), ("C", "SE"), ("O", "P"),
                                    ("N", "P"))}


def _bond_like(e1, e2, d):
    """Could two atoms this close be ONE covalent bond between ligand and protein? Element pair that forms such
    links (C–C, C–N, C–O, C–S, S–S, C–Se, P–O, P–N) and a distance within −0.30 / +0.25 Å of the summed covalent radii.
    Anything else at ≤ 2.0 Å is two atoms on top of each other: a clash in the model, not chemistry."""
    if frozenset((e1, e2)) not in _LINKABLE:
        return False
    r = _RCOV[e1] + _RCOV[e2]
    return r - 0.30 <= d <= r + 0.25


def _polymer_like(g):
    return {"N", "CA", "C"} <= {a.get("raw", a["name"]) for a in g["atoms"]}


def _as_bool(v, name):
    """True/False from a bool or from the strings an LLM or a CLI passes; anything else is refused, not guessed."""
    if isinstance(v, bool) or v is None:
        return v
    if isinstance(v, (int, float)) and v in (0, 1):
        return bool(v)
    if isinstance(v, str):
        t = v.strip().lower()
        if t in ("true", "yes", "on", "1"):
            return True
        if t in ("false", "no", "off", "0"):
            return False
    raise ValueError(f"{name} must be true or false, got {v!r}")


def _as_choice(v, name, mapping):
    key = v.strip().lower() if isinstance(v, str) else v
    if key not in mapping:
        raise ValueError(f"{name} must be one of {sorted(str(k) for k in mapping if isinstance(k, str))}, got {v!r}")
    return mapping[key]


def _merge_ligand(parts):
    """Several residues drawn as ONE ligand (cofactor + substrate, a peptide, a glycan)."""
    names = [a["name"] for g in parts for a in g["atoms"]]
    atoms = []
    for g in parts:
        for a in g["atoms"]:
            shown = f"{g['resn']}:{a['name']}" if names.count(a["name"]) > 1 else a["name"]
            atoms.append({**a, "name": shown, "raw": a["name"], "resn": g["resn"], "resi": g["resi"],
                          "chain": g["chain"]})
    return {"chain": parts[0]["chain"], "resn": "+".join(dict.fromkeys(g["resn"] for g in parts)),
            "resi": "+".join(g["resi"] for g in parts), "het": True, "water": False, "atoms": atoms,
            "parts": list(parts), "all_aa": all(g["resn"] in _AA for g in parts)}


def _neighbour_mol(g, neighbour_smiles, notes):
    """(mol, orders_known) of a neighbour; `neighbour_smiles[resn]` supplies chemistry for a cofactor or a modified
    residue. A SMILES that does not match is reported and ignored, never bent to fit."""
    smi = (neighbour_smiles or {}).get(g["resn"])
    gm, gk, why = _group_mol(g, smi)
    if gm is None and smi:
        msg = f"neighbour_smiles[{g['resn']}] not used for {g['chain']}/{g['resi']}: {why}"
        if msg not in notes:
            notes.append(msg)
        gm, gk, why = _group_mol(g)
    return gm, gk


def _angle(a, b, c):
    """angle a–b–c in degrees."""
    v1 = [a[i] - b[i] for i in range(3)]
    v2 = [c[i] - b[i] for i in range(3)]
    n1 = math.sqrt(sum(x * x for x in v1)) or 1e-9
    n2 = math.sqrt(sum(x * x for x in v2)) or 1e-9
    cs = max(-1.0, min(1.0, sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)))
    return math.degrees(math.acos(cs))


def _detect(lig, ligmol, known, groups, *, hb_max, hb_angle, hyd_max, metal_max, waters, near_margin=0.6,
            neighbour_smiles=None, notes=None):
    """→ (drawn interactions, rejected polar pairs, near misses, peptide links of an in-chain ligand)."""
    import numpy as np
    notes = notes if notes is not None else []
    L = np.array([a["xyz"] for a in lig["atoms"]], float)
    lel = [a["elem"] for a in lig["atoms"]]
    lraw = [a.get("raw", a["name"]) for a in lig["atoms"]]
    lpart = [(a.get("chain"), a.get("resn"), a.get("resi")) for a in lig["atoms"]]
    roles = _lig_roles(ligmol, known)
    lnbr = [[n.GetIdx() for n in a.GetNeighbors()] for a in ligmol.GetAtoms()]
    reach = max(hb_max + near_margin, hyd_max, metal_max) + 0.01
    own = [lig] + list(lig.get("parts") or ())
    inter, rejected, near, chain_links, clashes = [], [], [], [], []
    cache = {}

    def ginfo(gi, g):                       # bonded neighbours of every atom, and roles when chemistry was supplied
        if gi not in cache:
            nb, rl = [[] for _ in g["atoms"]], None
            if len(g["atoms"]) > 1:
                gm, gk = _neighbour_mol(g, neighbour_smiles, notes)
                if gm is not None:
                    nb = [[n.GetIdx() for n in a.GetNeighbors()] for a in gm.GetAtoms()]
                    if gk and g["resn"] not in _AA:
                        rl = _lig_roles(gm, True)
            cache[gi] = (nb, rl)
        return cache[gi]

    for gi, g in enumerate(groups):
        if any(g is o for o in own):
            continue
        G = np.array([a["xyz"] for a in g["atoms"]], float)
        D = np.linalg.norm(L[:, None, :] - G[None, :, :], axis=2)
        if D.min() > reach:
            continue
        is_metal = len(g["atoms"]) == 1 and g["atoms"][0]["elem"] in _METALS
        if g["water"] and not waters:
            continue
        poly = _polymer_like(g)
        g_int, g_rej, g_near, bonded, is_chain, g_close, g_clash = [], [], [], [], False, [], []
        for i, j in zip(*np.where(D <= reach)):
            d = float(D[i, j])
            ga = g["atoms"][j]
            e1, e2 = lel[i], ga["elem"]
            base = {"gi": gi, "lig_idx": int(i), "lig_atom": lig["atoms"][i]["name"], "res_idx": int(j),
                    "res_atom": ga["name"], "chain": g["chain"], "resn": g["resn"], "resi": g["resi"],
                    "distance": round(d, 2)}
            if is_metal:
                if e1 in ("N", "O", "S") and d <= metal_max:
                    g_int.append({**base, "type": "metal"})
                continue
            if e1 in _METALS:
                continue
            if d <= 2.0:
                if poly and d <= 1.7 and {lraw[i], ga["name"]} == {"N", "C"}:
                    bonded.append((int(i), int(j)))
                    chain_links.append({**base, "type": "chain"})      # the peptide bond of an in-chain ligand
                    is_chain = True
                elif _bond_like(e1, e2, d):
                    g_close.append(base)                               # decided below, once the group is known
                else:
                    g_clash.append({**base, "type": "clash"})
                continue
            polar = e1 in ("N", "O", "S") and e2 in ("N", "O", "S")
            if polar and d <= hb_max + near_margin:
                if d > hb_max:
                    g_near.append({**base, "type": "hbond", "reason": f"distance > {hb_max:.2f} Å"})
                else:
                    nb, rl = ginfo(gi, g)
                    if rl is not None and not (poly and ga["name"] in ("N", "O", "OXT")):
                        pd, pa = rl[j]
                    else:
                        pd, pa = _prot_role(g, ga["name"], e2)
                    ld, la = roles[i]
                    paired = (ld and pa) or (la and pd)
                    proton = (not paired and e1 == "N" and la and ga["name"] in ("OD1", "OD2", "OE1", "OE2")
                              and _ALIAS.get(g["resn"], g["resn"]) in ("ASP", "GLU"))
                    if not paired and not proton:
                        g_rej.append({**base, "type": "hbond", "reason": "no donor–acceptor pairing"})
                    else:
                        if proton:
                            base = {**base, "reason": "protonation-dependent: N written without H next to a "
                                                      "carboxylate O; one of the two must carry the proton"}
                        angs = [_angle(L[k], L[i], G[j]) for k in lnbr[i]] + \
                               [_angle(G[k], G[j], L[i]) for k in nb[j]]
                        worst = min(angs) if angs else 180.0
                        if worst < hb_angle:
                            g_rej.append({**{k: v for k, v in base.items() if k != "reason"}, "type": "hbond",
                                          "reason": f"antecedent angle {worst:.0f}° < {hb_angle:.0f}°"})
                        else:
                            g_int.append({**base, "type": "hbond"})
            if e1 in ("C", "S") and e2 in ("C", "S") and d <= hyd_max and not g["water"]:
                g_int.append({**base, "type": "hydrophobic"})
        # a covalent link is one or two bond-length pairs to a residue that touches the ligand nowhere else at
        # ≤ 2.0 Å; more than that, or any pair that cannot be a bond, means the pose overlaps the residue
        if g_close and len(g_close) <= 2 and not g_clash:
            for b in g_close:
                bonded.append((b["lig_idx"], b["res_idx"]))
                g_int.append({**b, "type": "covalent"})
        else:
            g_clash += [{**b, "type": "clash"} for b in g_close]
        clashes += g_clash
        if bonded:
            # atoms one or two bonds from a covalent link are close by construction: not contacts
            nb, _ = ginfo(gi, g)
            excl = {(a, b) for i, j in bonded for a in [i] + lnbr[i] for b in [j] + nb[j]}

            def keep(it):
                if it["type"] == "covalent":
                    return True
                if (it["lig_idx"], it["res_idx"]) in excl:
                    return False
                return not (is_chain and (lraw[it["lig_idx"]] in _BB or it["res_atom"] in _BB))
            g_int, g_rej, g_near = [x for x in g_int if keep(x)], [x for x in g_rej if keep(x)], \
                [x for x in g_near if keep(x)]
        inter += g_int
        rejected += g_rej
        near += g_near
    if chain_links:
        # an in-chain ligand (a modified residue): its backbone is the protein chain, not a binding surface
        parts = {lpart[c["lig_idx"]] for c in chain_links}
        bb = {i for i, n in enumerate(lraw) if n in _BB and lpart[i] in parts}
        n_before = len(inter)
        inter = [x for x in inter if x["lig_idx"] not in bb or x["type"] == "covalent"]
        rejected = [x for x in rejected if x["lig_idx"] not in bb]
        near = [x for x in near if x["lig_idx"] not in bb]
        notes.append("the ligand is part of the protein chain (peptide bond to " + ", ".join(sorted(
            {f"{c['resn']}{c['resi']}" for c in chain_links})) + f"): contacts made by its backbone atoms N/CA/C/O "
            f"are not listed ({n_before - len(inter)} dropped), and the chain continues at the wavy lines")
    if clashes:
        notes.append(f"{len(clashes)} ligand–protein atom pair(s) at ≤ 2.0 Å that cannot be a covalent bond (shortest "
                     f"{min(c['distance'] for c in clashes):.2f} Å, residues " + ", ".join(sorted(
                         {f"{c['resn']}{c['resi']}" for c in clashes})) + "): the ligand OVERLAPS the protein in this "
                     "model. They are listed as clashes and not drawn; the other contacts of such a pose are not "
                     "reliable either")
    return inter, rejected, near, chain_links, clashes


# =========================== 2D layout =========================================
def _coords2d(mol):
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    m = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(m)
    c = m.GetConformer()
    return np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())], float)


def _pose(Q, th, fl, tx, ty):
    import numpy as np
    c, s = math.cos(th), math.sin(th)
    x, y = Q[:, 0] * fl, Q[:, 1]
    return np.stack([c * x - s * y + tx, s * x + c * y + ty], 1)


def _seg_pt(a, b, P):
    import numpy as np
    ab = b - a
    t = np.clip(((P - a) @ ab) / max(float(ab @ ab), 1e-9), 0.0, 1.0)
    return np.linalg.norm(P - (a + t[:, None] * ab), axis=1)


def _cross(p1, p2, p3, p4):
    def o(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2, d3, d4 = o(p3, p4, p1), o(p3, p4, p2), o(p1, p2, p3), o(p1, p2, p4)
    return (d1 * d2 < 0) and (d3 * d4 < 0)


def _cross_count(p, q, A, B):
    """how many of the segments A[i]–B[i] does the segment p–q properly cross (vectorised)."""
    if len(A) == 0:
        return 0

    def o(a, b, c):
        return (b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0])
    return int(((o(A, B, p) * o(A, B, q) < 0) & (o(p, q, A) * o(p, q, B) < 0)).sum())


_R_CLASH, _R_MID, _L_HB, _CLEAR = 0.95, 0.5, 3.6, 0.85


class _Draw:
    """one drawn neighbour: kind = 'full' (atom-by-atom) | 'atom' (water / metal) | 'lash' (eyelash)."""

    def __init__(self, kind, g, Q, bonds, links, rho=0.0):
        self.kind, self.g, self.Q, self.bonds, self.links, self.rho = kind, g, Q, bonds, links, rho
        self.pose = (0.0, 1, 0.0, 0.0)
        self.label = ""
        self.hyd_atoms = {}     # res atom idx → [lig idx]  (full residues that also touch hydrophobically)
        self.stubs = []         # (atom idx, ghost idx) — bonds cut by truncation, drawn as a wavy line

    def xy(self, pose=None):
        return _pose(self.Q, *(pose or self.pose))

    def own_r(self):
        import numpy as np
        if self.kind == "lash":
            return np.array([self.rho + 0.45])
        return np.full(len(self.Q), _R_CLASH)

    def obstacles(self):
        import numpy as np
        xy = self.xy()
        pts, rr = [xy], [self.own_r()]
        if self.bonds:
            mid = np.array([(xy[i] + xy[j]) / 2 for i, j, _ in self.bonds])
            pts.append(mid)
            rr.append(np.full(len(mid), _R_MID))
        return np.vstack(pts), np.concatenate(rr)

    def segments(self, PL):
        xy = self.xy()
        if self.kind == "lash":
            return [(xy[0], PL[a]) for _, a, _, _ in self.links]
        return [(xy[j], PL[a]) for j, a, _, _ in self.links]


def _layout(PL, lig_bonds, draws, extra=None):
    import numpy as np
    from scipy.optimize import minimize
    lig_mid = np.array([(PL[i] + PL[j]) / 2 for i, j, _ in lig_bonds]) if lig_bonds else np.zeros((0, 2))
    if extra is not None and len(extra):
        lig_mid = np.vstack([lig_mid, np.asarray(extra, float)])
    nL = len(PL)
    placed = []

    gc = PL.mean(axis=0)
    OUTW = np.zeros_like(PL)
    for a in range(nL):
        near = PL[np.linalg.norm(PL - PL[a], axis=1) < 4.6]
        v = PL[a] - near.mean(axis=0)
        if np.linalg.norm(v) < 0.25:
            v = PL[a] - gc
        OUTW[a] = v / (np.linalg.norm(v) or 1.0)
    lig_bA = np.array([PL[i] for i, j, _ in lig_bonds]).reshape(-1, 2)
    lig_bB = np.array([PL[j] for i, j, _ in lig_bonds]).reshape(-1, 2)

    def world(exclude):
        pts = [PL, lig_mid]
        rr = [np.full(nL, _R_CLASH), np.full(len(lig_mid), _R_MID)]
        segs, bA, bB = [], [lig_bA], [lig_bB]
        for d in placed:
            if d is exclude:
                continue
            p, r = d.obstacles()
            pts.append(p)
            rr.append(r)
            if d.kind != "lash":
                segs.extend(d.segments(PL))
            if d.bonds:
                xy = d.xy()
                bA.append(np.array([xy[i] for i, j, _ in d.bonds]))
                bB.append(np.array([xy[j] for i, j, _ in d.bonds]))
        return np.vstack(pts), np.concatenate(rr), (segs, np.vstack(bA), np.vstack(bB))

    def energy(d, pose, O, Or, segs3):
        segs, bA, bB = segs3
        xy = d.xy(pose)
        own = d.own_r()
        e = 0.0
        if d.bonds:                          # own bonds vs everybody's interaction lines
            oA = np.array([xy[i] for i, j, _ in d.bonds])
            oB = np.array([xy[j] for i, j, _ in d.bonds])
            for s0, s1 in segs:
                e += 30.0 * _cross_count(s0, s1, oA, oB)
        else:
            oA = oB = np.zeros((0, 2))
        D = np.linalg.norm(xy[:, None, :] - O[None, :, :], axis=2)
        pen = np.clip(own[:, None] + Or[None, :] - D, 0.0, None)
        e += 60.0 * float((pen ** 2).sum())
        # stay off other groups' interaction lines, and hug the ligand (compact figure)
        need = (d.rho + 0.3) if d.kind == "lash" else _CLEAR
        for s0, s1 in segs:
            e += 25.0 * float((np.clip(need - _seg_pt(s0, s1, xy), 0.0, None) ** 2).sum())
        if d.kind == "full":
            near = np.linalg.norm(xy[:, None, :] - PL[None, :, :], axis=2).min(axis=1)
            e += 0.3 * float((near ** 2).mean())
        for j, a, Lt, w in d.links:
            p, q = xy[j], PL[a]
            dist = float(np.linalg.norm(p - q))
            e += (w if dist < Lt else 0.6 * w) * (dist - Lt) ** 2      # too short costs more than too long
            # radiate: the line leaves the ligand outward, and the residue's body lies beyond its bonded atom
            e += (4.0 if d.kind != "lash" else 1.5) * (1.0 - float((p - q) @ OUTW[a]) / max(dist, 1e-6))
            if d.kind == "full":
                back = float((xy.mean(axis=0) - p) @ OUTW[a])
                e += 3.0 * min(0.0, back) ** 2
            keep = np.ones(len(O), bool)
            keep[a] = False
            clr = np.clip(_CLEAR - _seg_pt(p, q, O[keep]), 0.0, None)
            e += (25.0 if d.kind != "lash" else 4.0) * float((clr ** 2).sum())
            if d.kind == "full" and len(xy) > 1:
                ownk = np.ones(len(xy), bool)
                ownk[j] = False
                clr = np.clip(_CLEAR - _seg_pt(p, q, xy[ownk]), 0.0, None)
                e += 25.0 * float((clr ** 2).sum())
            if d.kind != "lash":
                e += 30.0 * (_cross_count(p, q, bA, bB) + _cross_count(p, q, oA, oB))   # a line never cuts a bond
                e += 20.0 * sum(1 for s in segs if _cross(p, q, s[0], s[1]))
                e += 20.0 * sum(1 for j2, a2, _, _ in d.links
                                if (j2, a2) > (j, a) and _cross(p, q, xy[j2], PL[a2]))
        return e

    def place(d, resample=True):
        O, Or, segs = world(d)
        cands = []
        if not resample and energy(d, d.pose, O, Or, segs) > 4.0:
            resample = True
        if resample:
            if d.kind == "lash":
                for _, a, Lt, _ in d.links[:5]:
                    for phi in np.arange(0, 2 * math.pi, math.pi / 18):
                        for dl in (0.0, 0.9, 1.8, 2.7):
                            t = PL[a] + (Lt + dl) * np.array([math.cos(phi), math.sin(phi)])
                            if np.linalg.norm(PL - t, axis=1).min() < d.rho + 1.0:
                                continue
                            cands.append((0.0, 1, float(t[0]), float(t[1])))
            else:
                j0, a0, L0, _ = d.links[0]
                ths = np.arange(0, 2 * math.pi, math.pi / 9) if d.kind == "full" else [0.0]
                for fl in ((1, -1) if d.kind == "full" else (1,)):
                    for th in ths:
                        rel = _pose(d.Q[j0:j0 + 1], th, fl, 0.0, 0.0)[0]
                        for phi in np.arange(0, 2 * math.pi, math.pi / 9):
                            for dl in (0.0, 1.5):
                                t = PL[a0] + (L0 + dl) * np.array([math.cos(phi), math.sin(phi)])
                                if np.linalg.norm(PL - t, axis=1).min() < 1.6:
                                    continue
                                cands.append((float(th), fl, float(t[0] - rel[0]), float(t[1] - rel[1])))
        cands.append(d.pose)
        scored = sorted(((energy(d, c, O, Or, segs), c) for c in cands), key=lambda t: t[0])
        best_e, best = scored[0]
        for e0, c in scored[:(3 if resample else 1)]:
            fl = c[1]
            if d.kind == "full":
                res = minimize(lambda v: energy(d, (v[0], fl, v[1], v[2]), O, Or, segs), [c[0], c[2], c[3]],
                               method="Nelder-Mead", options={"maxiter": 500, "xatol": 1e-2, "fatol": 1e-3})
                cand = (float(res.x[0]), fl, float(res.x[1]), float(res.x[2]))
            else:
                res = minimize(lambda v: energy(d, (0.0, 1, v[0], v[1]), O, Or, segs), [c[2], c[3]],
                               method="Nelder-Mead", options={"maxiter": 300, "xatol": 1e-2, "fatol": 1e-3})
                cand = (0.0, 1, float(res.x[0]), float(res.x[1]))
            if res.fun < best_e:
                best_e, best = float(res.fun), cand
        d.pose = best
        return best_e

    order = sorted(draws, key=lambda d: ({"full": 0, "atom": 1, "lash": 2}[d.kind], -len(d.links)))
    for d in order:
        place(d)
        placed.append(d)
    for _ in range(3):                       # relax every group against the finished neighbourhood
        for d in order:
            place(d, resample=False)

    # quality numbers a gate can read
    n_overlap, n_cross = 0, 0
    allsegs = []
    for d in placed:
        O, Or, _ = world(d)
        xy = d.xy()
        own = d.own_r()
        D = np.linalg.norm(xy[:, None, :] - O[None, :, :], axis=2)
        n_overlap += int(((own[:, None] + Or[None, :]) * 0.62 - D > 0).sum())
        if d.kind != "lash":
            allsegs.extend(d.segments(PL))
    for i in range(len(allsegs)):
        for j in range(i + 1, len(allsegs)):
            if _cross(allsegs[i][0], allsegs[i][1], allsegs[j][0], allsegs[j][1]):
                n_cross += 1
    n_cut = 0
    allA = [lig_bA] + [np.array([d.xy()[i] for i, j, _ in d.bonds]) for d in placed if d.bonds]
    allB = [lig_bB] + [np.array([d.xy()[j] for i, j, _ in d.bonds]) for d in placed if d.bonds]
    for s0, s1 in allsegs:
        n_cut += _cross_count(s0, s1, np.vstack(allA), np.vstack(allB))
    return {"hard_overlaps": n_overlap // 2 if n_overlap else 0, "hbond_line_crossings": n_cross,
            "hbond_lines_cutting_a_bond": n_cut}


def _truncate(g, gm, Q, bonds, seeds, depth=3):
    """Keep the atoms within `depth` bonds of the contacting atoms (+ whole rings, + dangling terminals).
    → (sub-group, Q with one ghost point per cut bond appended, bonds, old→new index map, n_cut) or None."""
    import numpy as np
    nbr = [[n.GetIdx() for n in a.GetNeighbors()] for a in gm.GetAtoms()]
    keep, frontier = set(seeds), set(seeds)
    for _ in range(depth):
        frontier = {n for i in frontier for n in nbr[i]} - keep
        keep |= frontier
    rings = [set(r) for r in gm.GetRingInfo().AtomRings()]
    changed = True
    while changed:
        changed = False
        for r in rings:
            if r & keep and not r <= keep:
                keep |= r
                changed = True
    keep |= {n for i in list(keep) for n in nbr[i] if len(nbr[n]) == 1}
    if len(keep) >= len(g["atoms"]) - 2:
        return None
    idx = sorted(keep)
    remap = {old: new for new, old in enumerate(idx)}
    ghosts, stubs = [], []
    for i in idx:
        for n in nbr[i]:
            if n not in keep:
                v = Q[n] - Q[i]
                ghosts.append(Q[i] + v / (np.linalg.norm(v) or 1.0) * 1.25)
                stubs.append((remap[i], len(idx) + len(ghosts) - 1))
    Q2 = np.vstack([Q[idx]] + ([np.array(ghosts)] if ghosts else []))
    g2 = dict(g)
    g2["atoms"] = [g["atoms"][i] for i in idx]
    b2 = [(remap[i], remap[j], o) for i, j, o in bonds if i in keep and j in keep]
    return g2, Q2 - Q2.mean(axis=0), b2, remap, stubs


# =========================== SVG ==============================================
def _tw(s, fs):
    w = 0.0
    for ch in s:
        w += 0.70 if ch.isupper() else 0.5 if ch.isdigit() else 0.34 if ch in "()-. " else 0.47
    return w * fs * _ST["cw"]


def _esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _res_label(g, style, with_chain):
    rn, num = g["resn"], g["resi"]
    if len(g["atoms"]) == 1 and g["atoms"][0]["elem"] in _METALS:
        return f"{g['atoms'][0]['elem'].capitalize()}{num}"
    if style == "upper-dash":
        s = f"{rn}-{num}"
    elif style == "one-letter":
        s = f"{_ONE[rn]}{num}" if rn in _ONE else f"{rn}{num}" if not g["water"] else f"W{num}"
    else:
        s = f"{rn.capitalize() if rn in _AA else rn}{num}"
    if with_chain and g["chain"]:
        s += f"({g['chain']})"
    return s


class _Labels:
    """greedy collision-avoiding text placement (px)."""

    def __init__(self):
        self.discs = []     # (x, y, r)
        self.boxes = []     # (x0, y0, x1, y1)

    def add_disc(self, x, y, r):
        self.discs.append((x, y, r))

    def add_seg(self, a, b, r, step=6.0):
        n = max(1, int(math.hypot(b[0] - a[0], b[1] - a[1]) / step))
        for k in range(n + 1):
            t = k / n
            self.discs.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), r))

    def add_box(self, cx, cy, w, h):
        self.boxes.append((cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2))

    def score(self, cx, cy, w, h):
        import numpy as np
        x0, y0, x1, y1 = cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2
        s = 0.0
        if self.discs:
            A = self._arr if getattr(self, "_n", -1) == len(self.discs) else None
            if A is None:
                A = self._arr = np.array(self.discs, float)
                self._n = len(self.discs)
            dx = np.maximum(np.maximum(x0 - A[:, 0], 0), A[:, 0] - x1)
            dy = np.maximum(np.maximum(y0 - A[:, 1], 0), A[:, 1] - y1)
            s += float(np.clip(A[:, 2] + 1.5 - np.hypot(dx, dy), 0, None).sum())
        for bx0, by0, bx1, by1 in self.boxes:
            ox = min(x1, bx1) - max(x0, bx0)
            oy = min(y1, by1) - max(y0, by0)
            if ox > 0 and oy > 0:
                s += 3.0 * min(ox, oy) + 4.0
        return s


def _render(lig, PL, lig_bonds, draws, inter, *, style, with_chain, legend, title, caption, footer, known,
            ligand_label=None, lig_stubs=None):
    import numpy as np
    xs, ys = [PL[:, 0]], [PL[:, 1]]
    for d in draws:
        xy = d.xy()
        pad = d.rho + 0.6 if d.kind == "lash" else 1.4
        xs += [xy[:, 0] - pad, xy[:, 0] + pad]
        ys += [xy[:, 1] - pad, xy[:, 1] + pad]
    xmin, xmax = float(np.concatenate(xs).min()) - 1.2, float(np.concatenate(xs).max()) + 1.2
    ymin, ymax = float(np.concatenate(ys).min()) - 1.2, float(np.concatenate(ys).max()) + 1.2
    top = 70.0 if title else 30.0

    def px(p):
        return ((p[0] - xmin) * _S + 30.0, (ymax - p[1]) * _S + top)

    PLp = [px(p) for p in PL]
    lab = _Labels()
    layers = {k: [] for k in ("hb", "bonds", "spokes", "atoms", "lash", "text")}

    def bond(layer, a, b, order, col):
        if order >= 2:
            dx, dy = b[0] - a[0], b[1] - a[1]
            n = math.hypot(dx, dy) or 1.0
            ox, oy = -dy / n * _ST["bond_w"] * 0.31, dx / n * _ST["bond_w"] * 0.31
            offs = [(-1, 0.36), (1, 0.36)] if order == 2 else [(-1.25, 0.26), (0, 0.26), (1.25, 0.26)]
            for sgn, wf in offs:
                layer.append(f'<line x1="{a[0] + sgn * ox:.1f}" y1="{a[1] + sgn * oy:.1f}" '
                             f'x2="{b[0] + sgn * ox:.1f}" y2="{b[1] + sgn * oy:.1f}" stroke="{col}" '
                             f'stroke-width="{_ST["bond_w"] * wf:.1f}" stroke-linecap="butt"/>')
        else:
            layer.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="{col}" '
                         f'stroke-width="{_ST["bond_w"]:.1f}" stroke-linecap="round"/>')
        lab.add_seg(a, b, _ST["bond_w"] / 2)

    elems_drawn = set()

    def atom(layer, p, elem, g=None):
        elems_drawn.add("HOH" if (g is not None and g["water"]) else elem)
        if g is not None and g["water"]:
            col = _C_WATER
        elif elem in _METALS:
            col = _C_METALFILL
        else:
            col = _ELEM.get(elem, "#808080")
        layer.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{_ST["r_atom"]:.1f}" fill="{col}" stroke="#000" '
                     f'stroke-width="1.2"/>')
        layer.append(f'<circle cx="{p[0] - _ST["r_atom"] * 0.36:.1f}" cy="{p[1] - _ST["r_atom"] * 0.36:.1f}" '
                     f'r="{_ST["r_atom"] * 0.17:.1f}" fill="#fff" fill-opacity="0.85"/>')
        lab.add_disc(p[0], p[1], _ST["r_atom"])

    def spokes(layer, p, toward, r0, r1, n=5, spread=34.0):
        ang = math.atan2(toward[1] - p[1], toward[0] - p[0])
        for k in range(n):
            a = ang + math.radians(-spread + 2 * spread * k / (n - 1))
            x0, y0 = p[0] + r0 * math.cos(a), p[1] + r0 * math.sin(a)
            x1, y1 = p[0] + r1 * math.cos(a), p[1] + r1 * math.sin(a)
            layer.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{_C_HYD}" '
                         f'stroke-width="1.6" stroke-linecap="round"/>')
            lab.add_disc((x0 + x1) / 2, (y0 + y1) / 2, (r1 - r0) / 2 + 1)

    def wavy(a, b):                         # a bond that leaves the drawing: truncated cofactor, chain continuation
        n = math.hypot(b[0] - a[0], b[1] - a[1]) or 1.0
        ux, uy = (b[0] - a[0]) / n, (b[1] - a[1]) / n
        pts = []
        for q in range(0, 41):
            t = q / 40.0
            off = 5.0 * math.sin(2 * math.pi * 3.5 * t)
            pts.append((a[0] + ux * n * t - uy * off, a[1] + uy * n * t + ux * off))
        layers["bonds"].append('<path class="cut" d="M ' + " L ".join(f"{x:.1f} {y:.1f}" for x, y in pts) +
                               '" fill="none" stroke="#000" stroke-width="1.8"/>')
        lab.add_seg(a, b, 6.0)

    # ---- ligand
    for i, tip in (lig_stubs or ()):
        wavy(PLp[i], px(tip))
    for i, j, o in lig_bonds:
        bond(layers["bonds"], PLp[i], PLp[j], o, _C_LIG)
    for i, a in enumerate(lig["atoms"]):
        atom(layers["atoms"], PLp[i], a["elem"])

    # ---- neighbours
    dist_text = []
    lig_spoke_dirs = {}
    for d in draws:
        xy = [px(p) for p in d.xy()]
        if d.kind == "lash":
            c = xy[0]
            tg = [PLp[a] for _, a, _, _ in d.links]
            mx, my = sum(p[0] for p in tg) / len(tg), sum(p[1] for p in tg) / len(tg)
            ang = math.atan2(my - c[1], mx - c[0])
            rho = d.rho * _S
            pts = []
            for k in range(-58, 59, 4):
                a = ang + math.radians(k)
                pts.append((c[0] + rho * math.cos(a), c[1] + rho * math.sin(a)))
            layers["lash"].append('<path d="M ' + " L ".join(f"{x:.1f} {y:.1f}" for x, y in pts) +
                                  f'" fill="none" stroke="{_C_HYD}" stroke-width="2.6" stroke-linecap="round"/>')
            for k in range(-54, 55, 12):
                a = ang + math.radians(k)
                layers["lash"].append(
                    f'<line x1="{c[0] + (rho + 3) * math.cos(a):.1f}" y1="{c[1] + (rho + 3) * math.sin(a):.1f}" '
                    f'x2="{c[0] + (rho + 13) * math.cos(a):.1f}" y2="{c[1] + (rho + 13) * math.sin(a):.1f}" '
                    f'stroke="{_C_HYD}" stroke-width="1.6" stroke-linecap="round"/>')
            for q in pts:
                lab.add_disc(q[0], q[1], 8.0)
            w = _tw(d.label, _ST["fs_lash"])
            lab.add_box(c[0], c[1], w, _ST["fs_lash"] * 0.8)
            layers["text"].append(
                f'<text x="{c[0]:.1f}" y="{c[1] + _ST["fs_lash"] * 0.33:.1f}" font-size="{_ST["fs_lash"]:.0f}" '
                f'text-anchor="middle" fill="{_ST["c_reslab"]}">{_esc(d.label)}</text>')
            for _, a, _, _ in d.links:
                lig_spoke_dirs.setdefault(a, []).append(c)
            continue
        for i, j, o in d.bonds:
            bond(layers["bonds"], xy[i], xy[j], o, _C_NON)
        for k, gk in d.stubs:
            wavy(xy[k], xy[gk])
        for k, a in enumerate(d.g["atoms"]):
            atom(layers["atoms"], xy[k], a["elem"], d.g)
        for j, a, _, _ in d.links:
            it = d.link_info[(j, a)]
            col = {"hbond": _ST["c_hb"], "metal": _C_METAL, "covalent": "#444444"}[it["type"]]
            dash = "" if it["type"] == "covalent" else ' stroke-dasharray="9,7"'
            layers["hb"].append(f'<line x1="{xy[j][0]:.1f}" y1="{xy[j][1]:.1f}" x2="{PLp[a][0]:.1f}" '
                                f'y2="{PLp[a][1]:.1f}" stroke="{col}" stroke-width="{_ST["hb_w"]}"{dash}/>')
            lab.add_seg(xy[j], PLp[a], 2.5)
            if _ST["distances"]:
                dist_text.append((xy[j], PLp[a], f"{it['distance']:.2f}", col))
        for j, ligs in d.hyd_atoms.items():
            tg = [PLp[a] for a in ligs]
            m = (sum(p[0] for p in tg) / len(tg), sum(p[1] for p in tg) / len(tg))
            spokes(layers["spokes"], xy[j], m, _ST["r_atom"] + 3, _ST["r_atom"] + 11)
            for a in ligs:
                lig_spoke_dirs.setdefault(a, []).append(xy[j])
    for a, tgs in lig_spoke_dirs.items():
        done = []
        for t in tgs:
            ang = math.atan2(t[1] - PLp[a][1], t[0] - PLp[a][0])
            if any(abs((ang - x + math.pi) % (2 * math.pi) - math.pi) < math.radians(50) for x in done):
                continue
            done.append(ang)
            spokes(layers["spokes"], PLp[a], t, _ST["r_atom"] + 3, _ST["r_atom"] + 11)

    # ---- text: distances (fixed), residue names, atom names (searched)
    for pa, pb, s, col in dist_text:
        w, h = _tw(s, _ST["fs_dist"]) + 6, _ST["fs_dist"] * 0.86
        best = None
        for t in (0.5, 0.44, 0.56, 0.38, 0.62, 0.32, 0.68):
            cx, cy = pa[0] + t * (pb[0] - pa[0]), pa[1] + t * (pb[1] - pa[1])
            sc = lab.score(cx, cy, w, h) + 8.0 * abs(t - 0.5)
            if best is None or sc < best[0]:
                best = (sc, cx, cy)
        _, x, y = best
        layers["hb"].append(f'<rect x="{x - w / 2:.1f}" y="{y - h / 2:.1f}" width="{w:.1f}" height="{h:.1f}" '
                            f'fill="#fff"/>')
        layers["text"].append(f'<text x="{x:.1f}" y="{y + _ST["fs_dist"] * 0.33:.1f}" font-size="{_ST["fs_dist"]:.0f}" '
                              f'text-anchor="middle" fill="{col}">{s}</text>')
        lab.add_box(x, y, w, h)

    lc = (sum(p[0] for p in PLp) / len(PLp), sum(p[1] for p in PLp) / len(PLp))
    for d in draws:
        if d.kind != "full":
            continue
        xy = [px(p) for p in d.xy()]
        cx, cy = sum(p[0] for p in xy) / len(xy), sum(p[1] for p in xy) / len(xy)
        fs = _ST["fs_res"]
        w, h = _tw(d.label, fs), fs * 0.78
        ext = max(max(abs(p[0] - cx) for p in xy), max(abs(p[1] - cy) for p in xy)) + 90
        others = np.array(PLp + [px(q) for o in draws if o is not d and o.kind != "lash" for q in o.xy()])
        own = np.array(xy)
        best = None
        for gx in np.arange(cx - ext - w / 2, cx + ext + w / 2 + 1, 12.0):
            for gy in np.arange(cy - ext, cy + ext + 1, 12.0):
                nearest = float(np.hypot(own[:, 0] - gx, own[:, 1] - gy).min())
                foreign = float(np.hypot(others[:, 0] - gx, others[:, 1] - gy).min())
                sc = lab.score(gx, gy, w + 14, h + 10) + 0.05 * nearest + 0.03 * math.hypot(gx - cx, gy - cy) \
                    - 0.004 * math.hypot(gx - lc[0], gy - lc[1]) + (12.0 if foreign < nearest else 0.0)
                if best is None or sc < best[0]:
                    best = (sc, gx, gy)
        _, gx, gy = best
        lab.add_box(gx, gy, w, h)
        layers["text"].append(f'<text x="{gx:.1f}" y="{gy + fs * 0.33:.1f}" font-size="{fs:.0f}" '
                              f'text-anchor="middle" fill="{_ST["c_reslab"]}">{_esc(d.label)}</text>')

    def atom_label(p, name, away, fs=None, col="#000"):
        fs = fs or _ST["fs_atom"]
        w, h = _tw(name, fs), fs * 0.8
        best = None
        for k in range(12):
            a = math.radians(30 * k)
            ux, uy = math.cos(a), math.sin(a)
            cx = p[0] + ux * (_ST["r_atom"] + 4 + w / 2 * abs(ux) + 2)
            cy = p[1] + uy * (_ST["r_atom"] + 4 + h / 2 * abs(uy) + 2)
            sc = lab.score(cx, cy, w, h) - 1.2 * (ux * away[0] + uy * away[1])
            if best is None or sc < best[0]:
                best = (sc, cx, cy)
        _, cx, cy = best
        lab.add_box(cx, cy, w, h)
        layers["text"].append(f'<text x="{cx:.1f}" y="{cy + fs * 0.33:.1f}" font-size="{fs:.0f}" '
                              f'text-anchor="middle" fill="{col}">{_esc(name)}</text>')

    def away_vec(i, pts, bonds):
        vx = vy = 0.0
        for a, b, _ in bonds:
            if a == i or b == i:
                o = pts[b if a == i else a]
                vx += pts[i][0] - o[0]
                vy += pts[i][1] - o[1]
        n = math.hypot(vx, vy)
        return (vx / n, vy / n) if n > 1e-6 else (0.0, -1.0)

    for d in draws:
        if d.kind == "atom":
            p = px(d.xy()[0])
            tg = [PLp[a] for _, a, _, _ in d.links]
            vx, vy = p[0] - sum(t[0] for t in tg) / len(tg), p[1] - sum(t[1] for t in tg) / len(tg)
            n = math.hypot(vx, vy) or 1.0
            atom_label(p, d.label, (vx / n, vy / n), fs=_ST["fs_lash"] - 4, col=_ST["c_reslab"])
    names = _ST["atom_names"]
    names = "all" if names is True else "none" if names in (False, None) else names
    lig_linked = {a for d in draws if d.kind != "lash" for _, a, _, _ in d.links}
    for i, a in enumerate(lig["atoms"]):
        if names == "all" or (names == "bonded" and i in lig_linked):
            atom_label(PLp[i], a["name"], away_vec(i, PLp, lig_bonds))
    for d in draws:
        if d.kind != "full" or names == "none":
            continue
        xy = [px(p) for p in d.xy()]
        linked = {j for j, _, _, _ in d.links}
        for k, a in enumerate(d.g["atoms"]):
            if names == "all" or k in linked:
                atom_label(xy[k], a["name"], away_vec(k, xy, d.bonds))
    if ligand_label:                      # the compound's name, in the nearest free spot beside the ligand
        fs = _ST["fs_res"]
        w, h = _tw(ligand_label, fs), fs * 0.8
        best = None
        for gx in np.arange(min(p[0] for p in PLp) - w, max(p[0] for p in PLp) + w + 1, 12.0):
            for gy in np.arange(min(p[1] for p in PLp) - 120, max(p[1] for p in PLp) + 121, 12.0):
                sc = lab.score(gx, gy, w + 14, h + 10) + 0.05 * min(math.hypot(gx - p[0], gy - p[1]) for p in PLp)
                if best is None or sc < best[0]:
                    best = (sc, gx, gy)
        _, gx, gy = best
        lab.add_box(gx, gy, w, h)
        layers["text"].append(f'<text x="{gx:.1f}" y="{gy + fs * 0.33:.1f}" font-size="{fs:.0f}" '
                              f'text-anchor="middle" fill="#000">{_esc(ligand_label)}</text>')

    # ---- canvas, legend, footer
    bx0 = min([x - r for x, _, r in lab.discs] + [b[0] for b in lab.boxes])
    bx1 = max([x + r for x, _, r in lab.discs] + [b[2] for b in lab.boxes])
    by0 = min([y - r for _, y, r in lab.discs] + [b[1] for b in lab.boxes])
    by1 = max([y + r for _, y, r in lab.discs] + [b[3] for b in lab.boxes])
    shift = (30.0 - bx0, top - by0)
    W = (bx1 - bx0) + 60.0
    Hd = (by1 - by0) + top
    extra = []
    y = Hd + 20
    if legend in ("elements", "both"):
        present = [e for e in ("C", "N", "O", "S", "P") if e in elems_drawn] + \
                  sorted(e for e in elems_drawn if e not in ("C", "N", "O", "S", "P"))
        x = 40.0
        for e in present:
            col = _C_WATER if e == "HOH" else _C_METALFILL if e in _METALS else _ELEM.get(e, "#808080")
            name = "water" if e == "HOH" else e.capitalize()
            extra.append(f'<rect x="{x:.0f}" y="{y:.0f}" width="26" height="26" fill="{col}" stroke="#000" '
                         f'stroke-width="1.5"/>')
            extra.append(f'<text x="{x + 36:.0f}" y="{y + 22:.0f}" font-size="28" fill="#000">{name}</text>')
            x += 36 + _tw(name, 28) + 34
        W = max(W, x)
        y += 44
        if legend == "both":             # one compact row for the symbols
            x, yc = 40.0, y + 12
            for col, text in ((_C_LIG, "ligand"), (_C_NON, "protein")):
                extra.append(f'<line x1="{x:.0f}" y1="{yc:.0f}" x2="{x + 46:.0f}" y2="{yc:.0f}" stroke="{col}" '
                             f'stroke-width="{_ST["bond_w"]}" stroke-linecap="round"/>')
                extra.append(f'<text x="{x + 56:.0f}" y="{yc + 8:.0f}" font-size="24" fill="#000">{text}</text>')
                x += 56 + _tw(text, 24) + 34
            extra.append(f'<line x1="{x:.0f}" y1="{yc:.0f}" x2="{x + 56:.0f}" y2="{yc:.0f}" stroke="{_ST["c_hb"]}" '
                         f'stroke-width="{_ST["hb_w"]}" stroke-dasharray="9,7"/>')
            text = "hydrogen bond (distance in Å)" if _ST["distances"] else "hydrogen bond"
            extra.append(f'<text x="{x + 66:.0f}" y="{yc + 8:.0f}" font-size="24" fill="#000">{text}</text>')
            x += 66 + _tw(text, 24) + 34
            if any(d.kind == "lash" for d in draws):
                pts = [(x + 24 + 22 * math.cos(math.radians(a)), yc + 14 + 22 * math.sin(math.radians(a)))
                       for a in range(-148, -31, 6)]
                extra.append('<path d="M ' + " L ".join(f"{a:.1f} {b:.1f}" for a, b in pts) +
                             f'" fill="none" stroke="{_C_HYD}" stroke-width="2.4"/>')
                for a in range(-142, -37, 15):
                    ca, sa = math.cos(math.radians(a)), math.sin(math.radians(a))
                    extra.append(f'<line x1="{x + 24 + 25 * ca:.1f}" y1="{yc + 14 + 25 * sa:.1f}" '
                                 f'x2="{x + 24 + 33 * ca:.1f}" y2="{yc + 14 + 33 * sa:.1f}" stroke="{_C_HYD}" '
                                 f'stroke-width="1.4"/>')
                text = "hydrophobic contact"
                extra.append(f'<text x="{x + 62:.0f}" y="{yc + 8:.0f}" font-size="24" fill="#000">{text}</text>')
                x += 62 + _tw(text, 24) + 34
            W = max(W, x)
            y += 46
    elif legend:
        W = max(W, 900.0)
        extra.append(f'<text x="34" y="{y + 26:.0f}" font-size="34" fill="#000">Legend</text>')
        y += 62

        def lg_atoms(xa, xb, yy, c1, c2):
            return (f'<circle cx="{xa}" cy="{yy}" r="9" fill="{c1}" stroke="#000"/>'
                    f'<circle cx="{xb}" cy="{yy}" r="9" fill="{c2}" stroke="#000"/>')
        rows = [("lig", "Ligand bond"), ("non", "Non-ligand bond"), ("hb", "Hydrogen bond and its length (Å)")]
        if any(it["type"] == "metal" for it in inter):
            rows.append(("metal", "Metal coordination and its length (Å)"))
        if any(it["type"] == "covalent" for it in inter):
            rows.append(("cov", "Covalent link to the protein"))
        y0 = y
        for kind, text in rows:
            if kind in ("lig", "non"):
                col = _C_LIG if kind == "lig" else _C_NON
                extra.append(f'<line x1="56" y1="{y}" x2="116" y2="{y}" stroke="{col}" stroke-width="6"/>')
                extra.append(lg_atoms(56, 116, y, _ELEM["N"], _ELEM["C"]))
            elif kind == "cov":
                extra.append(f'<line x1="56" y1="{y}" x2="116" y2="{y}" stroke="#444" stroke-width="3.2"/>')
            else:
                col = _C_HB if kind == "hb" else _C_METAL
                extra.append(f'<line x1="56" y1="{y}" x2="116" y2="{y}" stroke="{col}" stroke-width="3" '
                             f'stroke-dasharray="7,5"/>')
                extra.append(f'<rect x="74" y="{y - 8}" width="24" height="16" fill="#fff"/>')
                extra.append(f'<text x="86" y="{y + 4}" font-size="11" text-anchor="middle" fill="{col}">3.0</text>')
                extra.append(lg_atoms(56, 116, y, _ELEM["N"], _ELEM["O"] if kind == "hb" else _C_METALFILL))
            extra.append(f'<text x="140" y="{y + 7}" font-size="21" fill="#000">{text}</text>')
            y += 34
        yr = y0
        if any(d.kind == "lash" for d in draws):
            xr = max(520.0, W * 0.5)
            pts = [(xr + 30 + 26 * math.cos(math.radians(a)), yr + 16 + 26 * math.sin(math.radians(a)))
                   for a in range(-148, -31, 6)]
            extra.append('<path d="M ' + " L ".join(f"{a:.1f} {b:.1f}" for a, b in pts) +
                         f'" fill="none" stroke="{_C_HYD}" stroke-width="2.4"/>')
            for a in range(-142, -37, 13):
                ca, sa = math.cos(math.radians(a)), math.sin(math.radians(a))
                extra.append(f'<line x1="{xr + 30 + 29 * ca:.1f}" y1="{yr + 16 + 29 * sa:.1f}" '
                             f'x2="{xr + 30 + 37 * ca:.1f}" y2="{yr + 16 + 37 * sa:.1f}" stroke="{_C_HYD}" '
                             f'stroke-width="1.4"/>')
            extra.append(f'<text x="{xr + 30:.0f}" y="{yr + 16:.0f}" font-size="13" text-anchor="middle" '
                         f'fill="{_ST["c_reslab"]}">His53</text>')
            extra.append(f'<text x="{xr + 84:.0f}" y="{yr + 7:.0f}" font-size="21" fill="#000">Residue in '
                         f'hydrophobic contact with the ligand</text>')
            yr += 46
            extra.append(f'<circle cx="{xr + 30:.0f}" cy="{yr + 6:.0f}" r="9" fill="{_ELEM["C"]}" stroke="#000"/>')
            for a in range(-124, -55, 17):
                ca, sa = math.cos(math.radians(a)), math.sin(math.radians(a))
                extra.append(f'<line x1="{xr + 30 + 12 * ca:.1f}" y1="{yr + 6 + 12 * sa:.1f}" '
                             f'x2="{xr + 30 + 19 * ca:.1f}" y2="{yr + 6 + 19 * sa:.1f}" stroke="{_C_HYD}" '
                             f'stroke-width="1.4"/>')
            extra.append(f'<text x="{xr + 84:.0f}" y="{yr + 13:.0f}" font-size="21" fill="#000">Atom involved in '
                         f'a hydrophobic contact</text>')
            yr += 34
            W = max(W, xr + 84 + _tw("Residue in hydrophobic contact with the ligand", 21) + 30)
        y = max(y, yr) + 6
    for line in [caption, footer]:
        if line:
            extra.append(f'<text x="34" y="{y + 10:.0f}" font-size="13" fill="#555" '
                         f'font-family="Helvetica, Arial, sans-serif">{_esc(line)}</text>')
            y += 20
    H = y + 16
    head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.0f}" height="{H:.0f}" viewBox="0 0 {W:.0f} '
            f'{H:.0f}" font-family="{_ST["font"]}"><rect width="{W:.0f}" height="{H:.0f}" fill="#fff"/>')
    body = []
    if title:
        body.append(f'<text x="{W / 2:.0f}" y="44" font-size="30" text-anchor="middle" fill="#000">'
                    f'{_esc(title)}</text>')
    body.append(f'<g id="diagram" transform="translate({shift[0]:.1f},{shift[1]:.1f})">')
    for k, gid in (("hb", "interaction-lines"), ("bonds", "bonds"), ("spokes", "hydrophobic-spokes"),
                   ("atoms", "atoms"), ("lash", "eyelashes"), ("text", "labels")):
        body.append(f'<g id="{gid}">' + "".join(layers[k]) + "</g>")
    body.append("</g>")
    body.append('<g id="legend">' + "".join(extra) + "</g>")
    return head + "".join(body) + "</svg>\n", (W, H)


def svg_to_png(svg_path: str, png_path: str, width_px: int = 3000) -> dict:
    """Rasterise with whatever is on this machine (rsvg-convert → cairosvg → macOS sips). Flags if none."""
    import shutil
    import subprocess
    try:
        if shutil.which("rsvg-convert"):
            subprocess.run(["rsvg-convert", "-w", str(width_px), "-o", png_path, svg_path], check=True)
            return {"ok": True, "png": png_path, "via": "rsvg-convert"}
        try:
            import cairosvg
            cairosvg.svg2png(url=svg_path, write_to=png_path, output_width=width_px)
            return {"ok": True, "png": png_path, "via": "cairosvg"}
        except ImportError:
            pass
        if shutil.which("sips"):
            subprocess.run(["sips", "-s", "format", "png", "--resampleWidth", str(width_px), svg_path,
                            "--out", png_path], check=True, capture_output=True)
            return {"ok": os.path.exists(png_path), "png": png_path, "via": "sips"}
    except Exception as e:
        return {"ok": False, "error": f"{type(e).__name__}: {e}", "note": "flag"}
    return {"ok": False, "error": "no SVG rasteriser found (rsvg-convert / cairosvg / sips)", "note": "flag"}


# =========================== public entry ======================================
_DOC = """LigPlot+-style atom-level 2D interaction diagram → editable SVG (+ contact table TSV, optional PNG).

    structure_path : PDB / mmCIF of the complex (or of the receptor alone when `ligand_file` is given)
    ligand_resn    : residue name of the ligand in `structure_path` (chain / resi narrow it; first copy otherwise).
                     A modified residue of the chain (LLP, a Lys-PLP internal aldimine) is accepted: its peptide
                     bonds are drawn as wavy chain continuations and its backbone contacts are not listed.
    ligand_residues: several residues drawn as ONE ligand, each "chain/resn/resi" (or "resn/resi"), e.g.
                     ["A/PLP/401", "A/SAM/402"] for a cofactor plus substrate, or the residues of a peptide.
                     Parts that are not bonded to each other are placed side by side (their relative position
                     carries no meaning).
    ligand_file    : SDF/MOL of the ligand in the receptor frame (docking output) — bond orders come from it
    smiles         : ligand SMILES; gives the drawn bond orders and donor/acceptor roles for a PDB/CIF ligand
                     (several unbonded parts: join their SMILES with ".")
    neighbour_smiles: {residue name: SMILES} for a cofactor or modified residue NEXT to the ligand, so that its
                     bond orders are drawn and its N/O get real donor/acceptor roles (otherwise every N/O of a
                     non-protein neighbour may do both). A SMILES that does not match is reported and ignored.
    style          : "ligplot" (serif, atom names, distances, full legend)  |  "paper" (sans, one-letter residue
                     labels, no atom names, no distances, element key)  |  "combined" (the paper look with the
                     distances, the names of the hydrogen-bonded atoms, and a key for elements and symbols).
                     The four switches below override a preset.
    label_style    : "ligplot" → Thr195   |   "upper-dash" → THR-195   |   "one-letter" → T195
    atom_names     : "all" | "bonded" (only atoms that make a drawn hydrogen bond) | "none"  (True / False too)
    distances      : True / False            legend : "full" | "elements" | "both" | False
    ligand_label   : the compound's name, printed beside the ligand
    ligand_roles   : "chemistry" → donor/acceptor from the supplied SMILES/SDF as written (protonation matters:
                     a neutral pyridine N cannot donate) | "any" → every ligand N/O may donate or accept
    truncate_cofactors : a non-protein neighbour larger than `max_group_atoms` is cut down to the part within
                     3 bonds of its contacts (whole rings kept); each cut bond is drawn as a wavy line
    Switches accept true/false as booleans or as the strings "true"/"false"/"yes"/"no"/"1"/"0"; any other value is
    refused with ok=False rather than read as true.
    """


def _diagram(structure_path, ligand_resn, out_svg, ligand_chain, ligand_resi, *, ligand_file, smiles, hb_max,
             hb_angle, hyd_max, metal_max, waters, style, ligand_label, ligand_roles, truncate_cofactors,
             max_group_atoms, title, caption, footer, png, table, ligand_residues, neighbour_smiles):
    label_style, legend = _ST["label_style"], _ST["legend"]
    try:
        import gemmi  # noqa: F401
        import numpy as np
        import scipy  # noqa: F401
        from rdkit import Chem
    except Exception as e:
        return {"ok": False, "error": f"missing dependency ({e})", "note": "flag",
                "fix": "run with the repo venv (.venv/bin/python), or: pip install gemmi rdkit numpy scipy"}
    try:
        groups = _read_groups(structure_path)
    except Exception as e:
        return {"ok": False, "error": f"parse failed: {type(e).__name__}: {e}", "note": "flag"}

    notes = []
    if ligand_file:
        lig, ligmol = _mol_from_ligand_file(ligand_file)
        if lig is None:
            return {"ok": False, "error": f"could not read a 3D ligand from {ligand_file}", "note": "flag"}
        known = True
        groups.append(lig)
    elif ligand_residues:
        parts = []
        for spec in ligand_residues:
            f = [x.strip() for x in str(spec).split("/")]
            if len(f) == 2:
                f = [None] + f
            if len(f) != 3:
                return {"ok": False, "error": f"ligand_residues entry {spec!r} is not 'chain/resn/resi' or "
                                              f"'resn/resi'", "note": "flag"}
            hit = [g for g in groups if g["resn"] == f[1].upper() and g["resi"] == f[2]
                   and (not f[0] or g["chain"] == f[0])]
            if len(hit) != 1:
                return {"ok": False, "error": f"ligand_residues entry {spec!r} matches {len(hit)} residues "
                                              f"(need exactly 1; add the chain)", "note": "flag"}
            if any(hit[0] is q for q in parts):
                return {"ok": False, "error": f"ligand_residues entry {spec!r} is listed twice", "note": "flag"}
            parts.append(hit[0])
        lig = _merge_ligand(parts) if len(parts) > 1 else parts[0]
        ligmol, known, why = _group_mol(lig, smiles)
        if ligmol is None:
            return {"ok": False, "error": why, "note": "flag"}
        if why:
            notes.append(why)
        nfrag = len(Chem.GetMolFrags(ligmol))
        if nfrag > 1:
            notes.append(f"the ligand has {nfrag} parts that are not bonded to each other; they are drawn side by "
                         f"side and their relative position carries no meaning")
    else:
        want = (ligand_resn or "").strip().upper()
        cands = [g for g in groups if g["resn"] == want and (not ligand_chain or g["chain"] == ligand_chain)
                 and (ligand_resi is None or g["resi"] == str(ligand_resi))]
        if not cands:
            return {"ok": False, "error": f"ligand {want!r} (chain={ligand_chain}, resi={ligand_resi}) not found",
                    "note": "flag"}
        if len(cands) > 1:
            notes.append(f"{len(cands)} copies of {want}; drew the first ({cands[0]['chain']}/{cands[0]['resi']}). "
                         f"Others: " + ", ".join(f"{c['chain']}/{c['resi']}" for c in cands[1:6]))
        lig = cands[0]
        ligmol, known, why = _group_mol(lig, smiles)
        if ligmol is None:
            return {"ok": False, "error": why, "note": "flag"}
        if why:
            notes.append(why)
    if not known:
        notes.append("ligand bond orders UNKNOWN (no SMILES / SDF): every ligand bond is drawn single and every "
                     "ligand N/O may donate or accept. Pass smiles= to fix both.")

    if ligand_roles == "any" and known:
        notes.append("ligand_roles='any': every ligand N/O was allowed to donate or accept")
    inter, rejected, near, chain_links, clashes = _detect(
        lig, ligmol, known and ligand_roles != "any", groups, hb_max=hb_max, hb_angle=hb_angle, hyd_max=hyd_max,
        metal_max=metal_max, waters=waters, neighbour_smiles=neighbour_smiles, notes=notes)
    if not inter:
        return {"ok": False, "error": "no contacts inside the cutoffs — nothing to draw", "rejected": rejected,
                "near_misses": near, "clashes": clashes, "notes": notes, "note": "flag"}

    # ---- ligand depiction
    km = Chem.Mol(ligmol)
    try:
        Chem.Kekulize(km, clearAromaticFlags=True)
    except Exception:
        notes.append("ligand could not be kekulised; aromatic bonds drawn single")
    PL = _coords2d(ligmol)
    order = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}
    lig_bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), order.get(b.GetBondType(), 1) if known else 1)
                 for b in km.GetBonds()]

    # ---- neighbours → drawables
    by_g = {}
    for it in inter:
        by_g.setdefault(it["gi"], []).append(it)
    pc = [groups[gi]["chain"] for gi in by_g if groups[gi]["resn"] in _AA and groups[gi]["chain"]]
    home = max(set(pc), key=pc.count) if pc else None
    with_chain = False

    def _lab(g):
        return _res_label(g, label_style, g["resn"] in _AA and home is not None and g["chain"] != home)
    draws, truncated = [], []
    for gi, its in by_g.items():
        g = groups[gi]
        linking = [it for it in its if it["type"] in ("hbond", "metal", "covalent")]
        hyd = [it for it in its if it["type"] == "hydrophobic"]
        if linking:
            if len(g["atoms"]) == 1:
                Q, bonds, kind = np.zeros((1, 2)), [], "atom"
            else:
                gm, gk = _neighbour_mol(g, neighbour_smiles, notes)
                if gm is None:
                    notes.append(f"{g['resn']}{g['resi']}: could not be rebuilt; skipped")
                    continue
                Q = _coords2d(gm)
                Q = Q - Q.mean(axis=0)
                gkm = Chem.Mol(gm)
                try:
                    Chem.Kekulize(gkm, clearAromaticFlags=True)
                except Exception:
                    pass
                bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), order.get(b.GetBondType(), 1) if gk else 1)
                         for b in gkm.GetBonds()]
                kind = "full"
            remap, stubs = None, []
            if kind == "full" and truncate_cofactors and g["resn"] not in _AA and len(g["atoms"]) > max_group_atoms:
                tr = _truncate(g, gm, Q, bonds, {it["res_idx"] for it in its})
                if tr is not None:
                    notes.append(f"{g['resn']}{g['resi']}: {len(tr[0]['atoms'])} of {len(g['atoms'])} atoms drawn "
                                 f"(truncated at {len(tr[4])} bond(s), wavy lines)")
                    truncated.append({"group": f"{g['resn']}{g['resi']}", "atoms_drawn": len(tr[0]["atoms"]),
                                      "atoms_total": len(g["atoms"]), "bonds_cut": len(tr[4])})
                    g, Q, bonds, remap, stubs = tr
            if remap is not None:
                linking = [{**it, "res_idx": remap[it["res_idx"]]} for it in linking]
                hyd = [{**it, "res_idx": remap[it["res_idx"]]} for it in hyd]
            links, info = [], {}
            for it in sorted(linking, key=lambda t: t["distance"]):
                key = (it["res_idx"], it["lig_idx"])
                if key in info:
                    continue
                info[key] = it
                links.append((it["res_idx"], it["lig_idx"], 1.5 if it["type"] == "covalent" else _L_HB, 6.0))
            d = _Draw(kind, g, Q, bonds, links)
            d.link_info = info
            d.stubs = stubs
            for it in hyd:
                d.hyd_atoms.setdefault(it["res_idx"], []).append(it["lig_idx"])
            d.label = _lab(g)
        else:
            label = _lab(g)
            rho = max(_tw(label, _ST["fs_lash"]) / 2 + 10.0, 32.0) / _S
            la = sorted({it["lig_idx"]: it for it in sorted(hyd, key=lambda t: -t["distance"])}.values(),
                        key=lambda t: t["distance"])
            links = [(0, it["lig_idx"], rho + 1.55, 1.0) for it in la]
            d = _Draw("lash", g, np.zeros((1, 2)), [], links, rho=rho)
            d.label = label
        draws.append(d)

    # an in-chain ligand continues into the protein at its backbone N and C: one wavy stub each
    lig_stubs = []
    lnb = [[n.GetIdx() for n in a.GetNeighbors()] for a in ligmol.GetAtoms()]
    for i in sorted({c["lig_idx"] for c in chain_links}):
        v = PL[i] - (PL[lnb[i]].mean(axis=0) if lnb[i] else PL.mean(axis=0))
        lig_stubs.append((i, PL[i] + v / (np.linalg.norm(v) or 1.0) * 1.25))
    quality = _layout(PL, lig_bonds, draws, extra=[t for _, t in lig_stubs])

    n_hb = sum(1 for it in inter if it["type"] == "hbond")
    pdep = [it for it in inter if it["type"] == "hbond" and it.get("reason")]
    if pdep:
        notes.append(f"{len(pdep)} H-bond(s) drawn that depend on protonation (" + ", ".join(
            f"{it['resn']}{it['resi']} {it['res_atom']}···{it['lig_atom']} {it['distance']:.2f} Å" for it in pdep)
            + "): the ligand N is written without H; state the protonation you assume, or pass a SMILES that "
              "carries it")
    if home is not None and any(groups[gi]["resn"] in _AA and groups[gi]["chain"] != home for gi in by_g):
        notes.append(f"residues from a chain other than {home} carry their chain in parentheses")
    foot = None
    if footer:
        lig_id = f"{lig['resn']} {lig['chain']}/{lig['resi']}" if not ligand_file else os.path.basename(ligand_file)
        foot = (f"{os.path.basename(structure_path)} · ligand {lig_id} · H-bond N/O/S···N/O/S ≤ {hb_max:.2f} Å "
                f"(heavy atoms, angle ≥ {hb_angle:.0f}°) · hydrophobic C/S···C/S ≤ {hyd_max:.2f} Å · "
                f"ligplot2d v{__version__}")
    svg, size = _render(lig, PL, lig_bonds, draws, inter, style=label_style, with_chain=with_chain, legend=legend,
                        title=title, caption=caption, footer=foot, known=known, ligand_label=ligand_label,
                        lig_stubs=lig_stubs)
    try:
        with open(out_svg, "w", encoding="utf-8") as fh:
            fh.write(svg)
    except OSError as e:
        return {"ok": False, "error": f"write failed: {e}", "note": "flag"}

    out = {"ok": True, "svg": out_svg, "size_px": [round(size[0]), round(size[1])],
           "ligand": f"{lig['resn']}/{lig['chain']}{lig['resi']}", "ligand_heavy_atoms": len(lig["atoms"]),
           "bond_orders_known": known, "style": style,
           "n_hbonds": n_hb, "n_hydrophobic_contacts": sum(1 for it in inter if it["type"] == "hydrophobic"),
           "n_covalent_links": sum(1 for it in inter if it["type"] == "covalent"),
           "n_clashes": len(clashes),
           "clashes": [{k: v for k, v in it.items() if k not in ("gi", "lig_idx", "res_idx")} for it in clashes],
           "n_metal_contacts": sum(1 for it in inter if it["type"] == "metal"),
           "chain_links": sorted({f"{c['resn']}{c['resi']}" for c in chain_links}), "truncated": truncated,
           "residues_drawn_in_full": sorted(d.label for d in draws if d.kind == "full"),
           "single_atoms": sorted(d.label for d in draws if d.kind == "atom"),
           "residues_as_eyelash": sorted(d.label for d in draws if d.kind == "lash"),
           "interactions": [{k: v for k, v in it.items() if k not in ("gi", "lig_idx", "res_idx")} for it in inter],
           "rejected": [{k: v for k, v in it.items() if k not in ("gi", "lig_idx", "res_idx")} for it in rejected],
           "near_misses": [{k: v for k, v in it.items() if k not in ("gi", "lig_idx", "res_idx")} for it in near],
           "layout_quality": quality, "notes": notes,
           "note": "LigPlot-STYLE drawing by ligplot2d (not LigPlot+/HBPLUS output). Geometry-only, heavy atoms; "
                   "verify key contacts against the map / the literature before publishing."}
    if known:
        try:        # identity of the ligand AS MODELLED (stereo read from the coordinates), for an InChIKey check
            m3 = Chem.Mol(ligmol)
            if m3.GetNumConformers() and m3.GetConformer().Is3D():
                Chem.AssignStereochemistryFrom3D(m3)
                out["ligand_as_modelled"] = {"canonical_smiles": Chem.MolToSmiles(m3),
                                             "inchikey": Chem.MolToInchiKey(m3)}
        except Exception as e:
            notes.append(f"could not derive the modelled ligand's InChIKey ({type(e).__name__})")
    if table:
        tsv = os.path.splitext(out_svg)[0] + ".contacts.tsv"
        cols = ["status", "type", "chain", "resn", "resi", "res_atom", "lig_atom", "distance", "reason"]
        with open(tsv, "w", encoding="utf-8") as fh:
            fh.write("\t".join(cols) + "\n")
            for status, rows in (("drawn", inter), ("clash", clashes), ("rejected", rejected), ("near_miss", near)):
                for it in sorted(rows, key=lambda t: (t["type"], t["chain"], t["resi"], t["distance"])):
                    fh.write("\t".join(str({**it, "status": status}.get(c, "")) for c in cols) + "\n")
        out["table"] = tsv
    if png:
        out["png"] = svg_to_png(out_svg, os.path.splitext(out_svg)[0] + ".png")
    return out


def ligplot_diagram(structure_path: str, ligand_resn: str | None, out_svg: str, ligand_chain: str | None = None,
                    ligand_resi: str | None = None, *, ligand_file: str | None = None, smiles: str | None = None,
                    ligand_residues=None, neighbour_smiles: dict | None = None,
                    hb_max: float = 3.35, hb_angle: float = 90.0, hyd_max: float = 3.90, metal_max: float = 2.80,
                    waters=True, style: str = "ligplot", label_style: str | None = None,
                    atom_names=None, distances=None, legend=None,
                    ligand_label: str | None = None, ligand_roles: str = "chemistry",
                    truncate_cofactors=True, max_group_atoms: int = 20,
                    title: str | None = None, caption: str | None = None, footer=True,
                    png=False, table=True) -> dict:
    if style not in _STYLES:
        return {"ok": False, "error": f"style must be one of {sorted(_STYLES)}", "note": "flag"}
    st = dict(_STYLES[style])
    try:
        if label_style is not None:
            st["label_style"] = _as_choice(label_style, "label_style", {
                "ligplot": "ligplot", "upper-dash": "upper-dash", "one-letter": "one-letter"})
        if atom_names is not None:
            st["atom_names"] = _as_choice(atom_names, "atom_names", {
                True: "all", False: "none", "all": "all", "true": "all", "bonded": "bonded", "none": "none",
                "false": "none"})
        if distances is not None:
            st["distances"] = _as_bool(distances, "distances")
        if legend is not None:
            st["legend"] = _as_choice(legend, "legend", {
                True: "full", False: False, "full": "full", "true": "full", "elements": "elements", "both": "both",
                "none": False, "false": False})
        waters, footer, png, table = (_as_bool(waters, "waters"), _as_bool(footer, "footer"), _as_bool(png, "png"),
                                      _as_bool(table, "table"))
        truncate_cofactors = _as_bool(truncate_cofactors, "truncate_cofactors")
        ligand_roles = _as_choice(ligand_roles, "ligand_roles", {"chemistry": "chemistry", "any": "any"})
        if isinstance(ligand_residues, str):
            ligand_residues = [x for x in ligand_residues.replace(",", " ").split() if x]
        if neighbour_smiles is not None and not isinstance(neighbour_smiles, dict):
            raise ValueError("neighbour_smiles must be a mapping {residue name: SMILES}")
        neighbour_smiles = {str(k).strip().upper(): v for k, v in (neighbour_smiles or {}).items()}
        if sum(bool(x) for x in (ligand_file, ligand_residues, ligand_resn)) != 1:
            raise ValueError("give exactly one of ligand_resn, ligand_residues, ligand_file")
    except ValueError as e:
        return {"ok": False, "error": str(e), "note": "flag"}
    token = _STYLE.set(st)
    try:
        return _diagram(structure_path, ligand_resn, out_svg, ligand_chain, ligand_resi, ligand_file=ligand_file,
                        smiles=smiles, hb_max=float(hb_max), hb_angle=float(hb_angle), hyd_max=float(hyd_max),
                        metal_max=float(metal_max), waters=waters, style=style, ligand_label=ligand_label,
                        ligand_roles=ligand_roles, truncate_cofactors=truncate_cofactors,
                        max_group_atoms=int(max_group_atoms), title=title, caption=caption, footer=footer, png=png,
                        table=table, ligand_residues=ligand_residues, neighbour_smiles=neighbour_smiles)
    finally:
        _STYLE.reset(token)


ligplot_diagram.__doc__ = _DOC


def _main(argv=None):
    import argparse
    import json
    ap = argparse.ArgumentParser(description="LigPlot+-style 2D protein–ligand interaction diagram (local).")
    ap.add_argument("structure", help="complex PDB/mmCIF (or receptor alone with --ligand-file)")
    ap.add_argument("-l", "--ligand", help="ligand residue name in the structure, e.g. FOL")
    ap.add_argument("--chain")
    ap.add_argument("--resi")
    ap.add_argument("--ligand-residues", nargs="+", metavar="CHAIN/RESN/RESI",
                    help="several residues drawn as one ligand, e.g. A/PLP/401 A/SAM/402")
    ap.add_argument("--ligand-file", help="ligand SDF/MOL in the receptor frame (docked pose)")
    ap.add_argument("--neighbour-smiles", action="append", default=[], metavar="RESN=SMILES",
                    help="chemistry of a cofactor / modified residue next to the ligand (repeatable)")
    ap.add_argument("--smiles", help="ligand SMILES → bond orders + donor/acceptor roles")
    ap.add_argument("-o", "--out", required=True, help="output .svg")
    ap.add_argument("--html", help="optional standalone interactive HTML output path")
    ap.add_argument("--png", action="store_true")
    ap.add_argument("--hb-max", type=float, default=3.35)
    ap.add_argument("--hb-angle", type=float, default=90.0)
    ap.add_argument("--hyd-max", type=float, default=3.90)
    ap.add_argument("--metal-max", type=float, default=2.80)
    ap.add_argument("--no-waters", action="store_true")
    ap.add_argument("--style", choices=sorted(_STYLES), default="ligplot")
    ap.add_argument("--label-style", choices=("ligplot", "upper-dash", "one-letter"))
    ap.add_argument("--atom-names", choices=("all", "bonded", "none"))
    ap.add_argument("--distances", action=argparse.BooleanOptionalAction)
    ap.add_argument("--legend", choices=("full", "elements", "both", "none"))
    ap.add_argument("--ligand-label", help="compound name printed beside the ligand")
    ap.add_argument("--ligand-roles", choices=("chemistry", "any"), default="chemistry")
    ap.add_argument("--no-truncate", action="store_true", help="draw large cofactor neighbours in full")
    ap.add_argument("--no-footer", action="store_true")
    ap.add_argument("--title")
    ap.add_argument("--caption", help="provenance line, e.g. 'docked pose (Vina), no electron density'")
    a = ap.parse_args(argv)
    if not a.ligand and not a.ligand_file and not a.ligand_residues:
        ap.error("give --ligand RESN, --ligand-residues ..., or --ligand-file pose.sdf")
    nsm = {}
    for item in a.neighbour_smiles:
        if "=" not in item:
            ap.error(f"--neighbour-smiles wants RESN=SMILES, got {item!r}")
        k, v = item.split("=", 1)
        nsm[k] = v
    r = ligplot_diagram(a.structure, a.ligand, a.out, a.chain, a.resi, ligand_file=a.ligand_file, smiles=a.smiles,
                        ligand_residues=a.ligand_residues, neighbour_smiles=nsm or None,
                        hb_max=a.hb_max, hb_angle=a.hb_angle, hyd_max=a.hyd_max, metal_max=a.metal_max,
                        waters=not a.no_waters, style=a.style, label_style=a.label_style,
                        atom_names=a.atom_names, distances=a.distances,
                        legend=(False if a.legend == "none" else a.legend), ligand_label=a.ligand_label,
                        ligand_roles=a.ligand_roles, truncate_cofactors=not a.no_truncate,
                        title=a.title, caption=a.caption, footer=not a.no_footer, png=a.png)
    brief = {k: v for k, v in r.items() if k not in ("interactions", "rejected", "near_misses", "clashes")}
    brief["n_rejected"], brief["n_near_misses"] = len(r.get("rejected", [])), len(r.get("near_misses", []))
    if a.html and r.get("ok"):
        from pathlib import Path as _P
        from .html_report import parse_contacts_tsv, render_ligplot_html
        _svg = _P(a.out).read_text(encoding="utf-8")
        _tsv = _P(r["table"]).read_text(encoding="utf-8") if r.get("table") and _P(r["table"]).is_file() else ""
        _P(a.html).write_text(render_ligplot_html([{"id": a.ligand or "ligand", "label_en": a.ligand or "Ligand", "label_ja": a.ligand or "リガンド", "svg": _svg, "contacts": parse_contacts_tsv(_tsv)}], standalone=True), encoding="utf-8")
    print(json.dumps(brief, ensure_ascii=False, indent=1))
    return 0 if r.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(_main())
