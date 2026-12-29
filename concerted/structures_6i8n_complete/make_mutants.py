#!/usr/bin/env python3
"""Build the 18 concerted alanine mutants on 6i8n_complete.pdb.

Mutant names follow the concerted list (WT2 numbering: ARG10A ... VAL98A). Residue numbers in
6i8n_complete.pdb are shifted by +1 for WT2 residues >= 15 (the file has an extra ASN at 15 where
the raw 6i8n has an unresolved residue). Each mutation is mapped by residue identity and checked.
Mutation rule = prep_mutants.py: keep N, CA, C, O, CB and rename the residue to ALA.
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
WT = HERE / '6i8n_complete.pdb'
OUT = HERE / 'mutants'
MUTS = {'ARG10A': 10, 'ASN14A': 14, 'ASN18A': 18, 'ASN87A': 87, 'ASP99A': 99, 'GLU103A': 103, 'GLU7A': 7,
        'ILE15A': 15, 'LEU17A': 17, 'LEU9A': 9, 'LYS100A': 100, 'LYS21A': 21, 'MET88A': 88, 'PHE92A': 92,
        'SER94A': 94, 'SER96A': 96, 'TRP95A': 95, 'VAL98A': 98}
WT2_NAME = {'ARG10A': 'ARG', 'ASN14A': 'ASN', 'ASN18A': 'ASN', 'ASN87A': 'ASN', 'ASP99A': 'ASP', 'GLU103A': 'GLU',
            'GLU7A': 'GLU', 'ILE15A': 'ILE', 'LEU17A': 'LEU', 'LEU9A': 'LEU', 'LYS100A': 'LYS', 'LYS21A': 'LYS',
            'MET88A': 'MET', 'PHE92A': 'PHE', 'SER94A': 'SER', 'SER96A': 'SER', 'TRP95A': 'TRP', 'VAL98A': 'VAL'}
KEEP = {'N', 'CA', 'C', 'O', 'CB'}
# Non-alanine mutants from concerted (prep_mutants.py / nonalaninemutants.py). Same rule as prep_mutants.py:
# rename the residue and keep only the backbone plus the atoms the new residue needs. The original side chains are
# ALA (only CB), so these come out with backbone + CB only (incomplete), as in the concerted A11L/A91E files.
EXTRA = {'A11L': ('ALA', 'LEU', 11, {'N', 'CA', 'C', 'O', 'CB', 'CG', 'CD1', 'CD2'}),
         'A91E': ('ALA', 'GLU', 91, {'N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'OE1', 'OE2'})}

def complete_number(wt2_num):
    return wt2_num if wt2_num <= 14 else wt2_num + 1

ALL_JOBS = []
for mut, wt2 in MUTS.items():
    ALL_JOBS.append((mut, wt2, WT2_NAME[mut], 'ALA', KEEP))
for mut, (old, new, wt2, allowed) in EXTRA.items():
    ALL_JOBS.append((mut, wt2, old, new, allowed))

lines = WT.read_text().splitlines(keepends=True)
names = {}  # (chain, residue number) -> residue name
for l in lines:
    if l.startswith('ATOM'):
        names.setdefault((l[21], int(l[22:26])), l[17:20].strip())
CHAINS = sorted({c for c, _ in names})  # both monomers of the homodimer, as in prep_mutants.py

OUT.mkdir(exist_ok=True)
rows = []
for mut, wt2, old, new, allowed in ALL_JOBS:
    num = complete_number(wt2)
    found = {c: names.get((c, num)) for c in CHAINS}
    if any(v != old for v in found.values()):
        raise SystemExit(f'{mut}: complete residue {num} is {found}, expected {old}')
    out = []
    for l in lines:
        if l.startswith('ATOM') and int(l[22:26]) == num:
            # keep altloc ' ' or 'A' only (the complete file has duplicated atoms with altloc A/B)
            if l[12:16].strip() in allowed and l[16] in (' ', 'A'):
                out.append(l[:16] + ' ' + l[17:17] + new + l[20:])
        else:
            out.append(l)
    (OUT / f'{mut}.pdb').write_text(''.join(out))
    n_atoms = sum(1 for l in out if l.startswith('ATOM') and int(l[22:26]) == num)
    rows.append({'mutant': mut, 'wt2_residue': wt2, 'complete_residue': num, 'wt_resname': old, 'new_resname': new, 'chains_mutated': len(CHAINS), 'atoms_kept': n_atoms})
with open(HERE / 'mutant_map.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print(f'wrote {len(rows)} mutants to {OUT}')
