# `concerted/` — the EVB calculations behind the paper

The concerted-mechanism EVB model: nucleophilic attack of 2-methylindole on
the pAF-derived iminium, treated as a single two-state transformation. This is
the model the manuscript reports.

> ⚠ **No production output is archived here.** There is no `qfep` output, no
> free-energy profile and no energy file. The 21 barriers in the paper exist
> only as a hard-coded list in `analysis/dotplot.py`. Recovering the cluster
> output is task **EVB-1** in `../campaign/README.md`, and it is urgent.

## Layout

| Path | Contents |
|---|---|
| `prep_structures/` | `prep_mutants.py` (scripted PyMOL mutagenesis from 6I8N), `create_pdb.py`, `check_distances.py` |
| `structures/` | `LMRR_WT2_solvated.pdb/.top` (WT reference) and `mutations/` — 18 solvated mutants. **`solvation_summary.txt` records that A11L and A92E were skipped** for incomplete sidechains, yet both appear in the paper. |
| `parameters/` | Q libraries and parameters: `IMI`, `IND`, `PAF`, `HO2`, `PRD`, `LMRR`, `qoplsaa*` |
| `input/fep/` | `.qmap` atom maps and four mutually inconsistent `.fep` files; `makeFEP.py`, `morse.py`, `add_charges.py` (Qtools 0.7.0) |
| `input/*.proc` | Relaxation and FEP procedures — **the source of the recovered MD protocol**, see `../campaign/MD_SETTINGS.md` |
| `prep_scripts/`, `cluster_scripts/` | Pipeline drivers and SLURM submission. `fep.sh` runs `--repeats 5`. |
| `analysis/` | ~25 plotting scripts and ~35 figures; `exact_fep_results.json` holds the WT PMF (ΔG‡ 20.8, ΔG₀ −26.443 kcal mol⁻¹) |
| `mechanism/` | ChemDraw sources for the concerted and stepwise schemes — use these for the vector figure the paper needs |

## Before running anything

```bash
python3 ../campaign/scripts/02_check_fep.py input/fep/LMRR_WT2.fep
```

Every `.fep` file here currently **fails**: none carries an integer total
charge in either state, `LMRR_WT2.fep` still has a literal `<FIX>` where H₁₂
belongs with an empty `[bond_types]`, and `fixed.fep` sets H₁₂ ≡ 0, which
means no barrier at all. See tasks **EVB-3** and **EVB-4**.

`analysis/dotplot.py` also contains a wrong residue mapping (`L18A → ASN18A`,
a leucine onto an asparagine). The corrected mapping is
`../campaign/mapping.csv`; see `../campaign/MAPPING_FINDINGS.md`.
