#!/usr/bin/env python3
"""
Derive the canonical experimental <-> simulation residue mapping from the
solvated mutant structures, instead of trusting file names.

This resolves task EVB-7. Three incompatible mappings are currently in
circulation; one of them maps a leucine onto an asparagine. The coordinates
are the evidence, so read them.

    python3 campaign/00_mapping/derive_mapping.py \
        --wt   concerted/structures/mutations/LMRR_WT2_solvated.pdb \
        --muts concerted/structures/mutations \
        --out  campaign/00_mapping/mapping.csv

Every downstream script must read mapping.csv and nothing else.
"""
from __future__ import annotations

import csv
import glob
import os
import re
import sys
from collections import OrderedDict

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Q/OPLS protonation variants
    "HID": "H", "HIE": "H", "HIP": "H", "ASH": "D", "GLH": "E",
    "LYN": "K", "CYX": "C",
}


def read_sequence(pdb_path):
    """Return OrderedDict {(chain, resseq): resname} for amino-acid residues."""
    seq = OrderedDict()
    with open(pdb_path, "r", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            resname = line[17:20].strip().upper()
            if resname not in THREE_TO_ONE:
                continue
            chain = line[21].strip() or "_"
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            seq.setdefault((chain, resseq), resname)
    return seq


def diff_sequences(wt_seq, mut_seq):
    """Positions where the mutant differs from WT."""
    diffs = []
    for key, wt_res in wt_seq.items():
        mut_res = mut_seq.get(key)
        if mut_res is not None and mut_res != wt_res:
            chain, resseq = key
            diffs.append(
                {
                    "chain": chain,
                    "sim_resid": resseq,
                    "wt_residue": wt_res,
                    "mut_residue": mut_res,
                }
            )
    return diffs


def parse_label(filename):
    """LMRR_WT2_ILE15A_solvated.pdb -> 'ILE15A'."""
    base = os.path.basename(filename)
    m = re.search(r"LMRR_WT2_([A-Z]{3}\d+[A-Z])_solvated\.pdb$", base)
    return m.group(1) if m else None


def experimental_label(sim_label, offset):
    """ILE15A + offset 1 -> I16A. Returns None if it cannot be parsed."""
    m = re.match(r"([A-Z]{3})(\d+)([A-Z])$", sim_label or "")
    if not m:
        return None
    three, num, to_one = m.groups()
    one = THREE_TO_ONE.get(three)
    if one is None:
        return None
    return f"{one}{int(num) + offset}{to_one}"


# --- paths, relative to the repository root -------------------------------
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WT_PDB = os.path.join(REPO, "concerted/structures/LMRR_WT2_solvated.pdb")
MUT_DIR = os.path.join(REPO, "concerted/structures/mutations")
OUT_CSV = os.path.join(REPO, "campaign/mapping.csv")

# pAF is modelled outside the polypeptide, so simulation numbering runs one
# lower than experimental numbering from residue 15 upward.
OFFSET = 1
PIVOT = 15


def main():
    if not os.path.isfile(WT_PDB):
        sys.exit(f"WT reference not found: {WT_PDB}")

    wt_seq = read_sequence(WT_PDB)
    print(f"WT reference: {WT_PDB}  ({len(wt_seq)} amino-acid residues)")

    rows, problems = [], []
    pdbs = sorted(glob.glob(os.path.join(MUT_DIR, "LMRR_WT2_*_solvated.pdb")))
    if not pdbs:
        sys.exit(f"No mutant PDBs found in {MUT_DIR}")

    for pdb in pdbs:
        sim_label = parse_label(pdb)
        if sim_label is None:
            continue
        diffs = diff_sequences(wt_seq, read_sequence(pdb))

        if len(diffs) != 1:
            problems.append(
                f"{sim_label}: expected exactly 1 substitution, found {len(diffs)}"
                + (f" -> {diffs}" if diffs else "")
            )
            if not diffs:
                continue

        d = diffs[0]
        observed = (f"{d['wt_residue']}{d['sim_resid']}"
                    f"{THREE_TO_ONE.get(d['mut_residue'], '?')}")
        claimed_ok = sim_label.startswith(d["wt_residue"]) and \
            str(d["sim_resid"]) in sim_label

        exp_label = experimental_label(
            sim_label, OFFSET if d["sim_resid"] >= PIVOT else 0)

        rows.append({
            "experimental_label": exp_label or "",
            "sim_label": sim_label,
            "chain": d["chain"],
            "sim_resid": d["sim_resid"],
            "wt_residue": d["wt_residue"],
            "mut_residue": d["mut_residue"],
            "observed_substitution": observed,
            "filename_matches_coordinates": "yes" if claimed_ok else "NO",
            "source_pdb": os.path.basename(pdb),
        })
        if not claimed_ok:
            problems.append(
                f"{sim_label}: file name disagrees with coordinates "
                f"(coordinates say {observed})"
            )

    os.makedirs(os.path.dirname(OUT_CSV) or ".", exist_ok=True)
    fields = ["experimental_label", "sim_label", "chain", "sim_resid",
              "wt_residue", "mut_residue", "observed_substitution",
              "filename_matches_coordinates", "source_pdb"]
    with open(OUT_CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f"\nWrote {len(rows)} rows to {OUT_CSV}\n")
    for r in rows:
        flag = "" if r["filename_matches_coordinates"] == "yes" else "   <-- CHECK"
        print(f"  {r['sim_label']:>10}  chain {r['chain']}  "
              f"{r['observed_substitution']:>8}  -> experimental "
              f"{r['experimental_label'] or '?':>6}{flag}")

    if problems:
        print("\n" + "=" * 68)
        print("PROBLEMS -- resolve before using this mapping:")
        for p in problems:
            print("  - " + p)
        print("=" * 68)

    print("\nStill to check by hand:")
    print("  - A11L and A92E have no solvated structure (skipped: "
          "'incomplete sidechains') yet appear in the paper -- task EVB-2.")
    print("  - ASN14A has a structure but no barrier; ASN19A has a barrier but "
          "no structure -- task EVB-2.")
    print("  - LmrR is a homodimer: confirm whether the substitution was made "
          "in one chain or both, and which pAF the EVB model treats as "
          "catalytic (the handwritten 'two NH2 in the pocket' note).")


if __name__ == "__main__":
    main()
