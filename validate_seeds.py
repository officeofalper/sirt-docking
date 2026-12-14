"""Repeat the two pipeline-validation numbers of Section 2, with five seeds each.

Both were reported once. The companion project (hsp90-docking, Section 4.6) found
that a single-run control there was an outlier that had set its entire protocol,
so the single-run figures here are worth repeating. Neither of these two had a
script in the repository either; this file is that script.

Arm 1  Vina's own bundled example: imatinib re-docked into 1IEP. Reported 0.36 A.
Arm 2  This module re-docking SirReal2 into 4RMH from a regenerated conformer,
       which is the end-to-end check of the repository's own code. Reported 0.72 A.

Run:  python validate_seeds.py
"""
import json, os
import numpy as np
from rdkit import Chem

import docking as D
from redock_crossdock import reference_ligand

SEEDS = [1, 2, 3, 4, 5]
EXH = 16
OUT = os.path.join(D.FIG, "validate_seeds.json")
SMOKE = "/home/claude/tools/smoke"      # Vina's bundled example, if present


def _neutral(m):
    """Drop formal charges so a protonated docking ligand and the neutral
    crystal ligand present the same graph to CalcRMS."""
    m = Chem.RemoveHs(Chem.Mol(m))
    for a in m.GetAtoms():
        if a.GetFormalCharge():
            a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(False)
    Chem.SanitizeMol(m)
    return m


def rmsd_neutral(poses, crystal):
    """RMSD when the crystal ligand comes straight from a PDB HETATM record,
    which carries no bond orders: take them from the docked molecule, then drop
    formal charges so the protonated docking ligand matches the neutral crystal."""
    from rdkit.Chem import rdMolAlign, AllChem
    ref = AllChem.AssignBondOrdersFromTemplate(_neutral(poses), Chem.RemoveHs(Chem.Mol(crystal)))
    p, r = _neutral(poses), _neutral(ref)
    return [rdMolAlign.CalcRMS(p, r, prbId=i, refId=0)
            for i in range(p.GetNumConformers())]


def spread(name, rec_pdbqt, lig_pdbqt, cry_mol, centre, size, reported, exh=EXH, rmsd_fn=None):
    rows = []
    for s in SEEDS:
        out = os.path.join(D.WORK, f"val_{name}_s{s}.pdbqt")
        sc = D.dock(rec_pdbqt, lig_pdbqt, centre, size, out,
                    exhaustiveness=exh, n_modes=9, seed=s)
        rm = (rmsd_fn or D.rmsd_to_crystal)(D.poses_from_pdbqt(out), cry_mol)
        rows.append({"seed": s, "score": sc[0], "rmsd": round(rm[0], 2)})
        print(f"  seed {s}: {sc[0]:6.2f} kcal/mol, RMSD {rm[0]:5.2f} A", flush=True)
    v = np.array([r["rmsd"] for r in rows])
    print(f"  => reported {reported:.2f} A | median {np.median(v):.2f} | "
          f"range {v.min():.2f}-{v.max():.2f} | all under 2 A: {bool((v < 2).all())}\n",
          flush=True)
    return {"reported": reported, "runs": rows, "median": float(np.median(v)),
            "min": float(v.min()), "max": float(v.max()),
            "all_pass": bool((v < 2).all())}


def main():
    os.makedirs(D.FIG, exist_ok=True)
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}

    # --- arm 2 first: it is this repository's own code path
    if "sirreal2_4RMH" not in res:
        print("SirReal2 -> 4RMH (this module, regenerated conformer)", flush=True)
        cry = reference_ligand()
        centre, size = D.box_from_ligand(cry, padding=8.0)
        lig = D.prepare_ligand(cry, os.path.join(D.WORK, "sirreal2.pdbqt"), embed=True)
        rec = os.path.join(D.WORK, "rec_4RMH.pdbqt")
        res["sirreal2_4RMH"] = spread("sirreal2", rec, lig, cry, centre, size, 0.72)
        json.dump(res, open(OUT, "w"), indent=1)

    # --- arm 1: Vina's bundled example
    if "imatinib_1IEP" not in res:
        rec = os.path.join(D.WORK, "1IEP_receptor.pdbqt")
        cry_pdb = os.path.join(D.WORK, "1IEP_STI.pdb")
        lig = os.path.join(SMOKE, "ligand.pdbqt")
        if all(os.path.exists(p) for p in (rec, cry_pdb, lig)):
            print("imatinib -> 1IEP (Vina's bundled example: its ligand, its box)", flush=True)
            cry = D.ligand_from_pdb(cry_pdb)
            res["imatinib_1IEP"] = spread("imatinib", rec, lig, cry,
                                          (15.190, 53.903, 16.917), (20.0, 20.0, 20.0),
                                          0.36, rmsd_fn=rmsd_neutral)
            json.dump(res, open(OUT, "w"), indent=1)
        else:
            print("1IEP inputs missing; skipping arm 1", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
