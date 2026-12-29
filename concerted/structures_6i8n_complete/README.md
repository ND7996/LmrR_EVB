# Concerted: 6i8n_complete starting structure and 18 alanine mutants

- `6i8n_complete.pdb`: wild type, copied from `D:\PhD_Thesis\LmrR_EVB\stepwise\structures\WT_LMRR_PAF\6i8n_complete.pdb`. Contains the HOX (pAF) HETATM on residue 15 of chain A.
- `make_mutants.py`: builds the mutants. Rule as in `concerted/structures/prep_mutants.py` (keep N, CA, C, O, CB; rename to ALA), applied to both chains.
- `mutants/<NAME>.pdb`: the 20 mutants present in concerted: 18 alanine mutants (ARG10A ... VAL98A, from `concerted/structures/mutations/`) plus A11L and A91E (from `concerted/structures/A11L_mutant.pdb` and `A91E_mutant.pdb`).
- `mutant_map.csv`: WT2 residue number (name used in the concerted list) vs the residue number in `6i8n_complete.pdb`.

## Numbering
The concerted names use WT2 numbering. In `6i8n_complete.pdb` every residue from 15 onward is one higher (WT2 15 ILE = complete 16 ILE). The complete file has an extra ASN at 15 where the raw `6i8n.pdb` has an unresolved residue (`?` in its sequence). Every mutant was checked to match the WT2 residue name at the mapped number.

## Open points
- ILE15A: complete residue 15 is the HOX (pAF) HETATM plus an ASN. This mutant is mapped to complete residue 16 (ILE). Confirm before using it.
- The wild-type file is used exactly as supplied, including its 46 alternate-location atom lines. Mutants change only the mutated residues; every other line is identical to the supplied file. Inside a mutated residue only altLoc A/blank atoms are kept, because a truncated residue needs one position per atom.
- A11L and A91E have incomplete side chains, the same as the concerted files: the residue is renamed to LEU/GLU but keeps only backbone + CB, because the original residue is ALA. Rebuild the side chains before use.
- Mutants are truncations with no side-chain rebuild or hydrogens, as in the earlier concerted set. They are not yet minimised, solvated or parameterised. No charges (see `stepwise/charge_audit.md`).
