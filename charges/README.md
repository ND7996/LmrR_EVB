# `charges/` — QM / RESP charge derivation (exploratory, **not paper data**)

The aim was to replace the Maestro/`ffld_server` EVB charges with DFT-derived
RESP charges and to compute QM reference barriers. **It was never finished.**
Nothing here is usable in the manuscript as it stands — see
`../campaign/README.md`, tasks EVB-8 to EVB-10.

## What is actually complete

| | Status |
|---|---|
| GFN1/GFN2-xTB energetics | ✅ 14/15 structures (primary set), 48/75 (five-protocol stage 2) |
| DFT | ⚠️ **one** converged SCF (`../QM/vlx_20260731_35fc9548.h5`, B3LYP/def2-SVP, −1243.961681 Ha) on an *unoptimised* geometry |
| Hybrid functionals (PBE0, ωB97X-V, ωB97M-V, PBE0-DH, TPSSh, B3PW91) | ❌ inputs only — notebooks record `ORCA was NOT found`, `RUN_ORCA=False` |
| Transition states | ❌ **none verified.** Every TS in the primary xTB set has *zero* imaginary modes; stage-2 "one imaginary" cases are −5 to −13 cm⁻¹ (noise). No IRC. |
| RESP for EVB fragments (`imi`, `ind`, `paf`, `ho2`, `prd`) | ❌ none; `resp_charges.csv` is `False` in all 15 rows |

`METHODS.json` and the old README describe B3LYP-D3BJ/def2-SVP as "the
reference". That was a plan, not a result.

## Layout

| Path | Contents |
|---|---|
| `step_*.pdb` | 18 reaction-step geometries (RS/TS/PS × 6 steps). **Byte-identical to `../QM/`** — `../QM/` is the canonical copy; these are kept because the notebooks here read them by relative path. |
| `fast_lmrr_5QM/` | The main xTB campaign: `xtb_preparation/`, `stage2_five_xtb_protocols/`, `single_point_qm/` (inputs only), `evb_reference_summary/` |
| `fast_lmrr_evb_qm/` | Earlier xTB set plus the ORCA/Gaussian input generators that never ran |
| `qm_reference_for_evb/` | Six-method benchmark scaffold; **all 90 energy rows empty** |
| `substrates/`, `products/`, `smiles/` | Small fragment definitions |

## Scripts (prefer these over the notebooks)

`01`–`06_prepare_*.py` write inputs for one level of theory each;
`run_all_qm_benchmarks.py` drives them; `collect_qm_benchmark_energies.py`
harvests; `qm_reference_pipeline.py` is the shared library;
`fast_lmrr_evb_qm_workflow.py` is the xTB workflow.

The matching `.ipynb` files were removed where the `.py` was identical.

## Notebooks that remain, and why

| Notebook | Why kept |
|---|---|
| `LmrR_5QM_xTB_Gaussian_WORKFLOW_FIXED_2.ipynb` | the authoritative xTB results |
| `LmrR_SP_RESP_Barriers_Workflow.ipynb` | the SP/RESP scaffold |
| `HF_def2SVP_SP_and_RESP_step1_1.ipynb` | the *only* RESP output that exists (HF/def2-SVP, step 1.1, raw geometry) |
| `B3LYP_D_def2SVP_opt_isolated_pAF.ipynb` | B3LYP-D optimisation of isolated pAF |
| `fast_lmrr_evb_qm_workflow.ipynb` | holds more than its `.py` (1451 vs 749 lines) |
| `LmrR_EVB_H12_Delta_Fit.ipynb` | H₁₂ fitting — **fitted to the xTB numbers; do not use** |
| `TS_scan.ipynb`, `TS_CHECK.ipynb`, `AtomicCharges.ipynb`, `Optimize_QM_Charges.ipynb`, `QM_charges_optimise_barrier_modes.ipynb`, `Reaction_QM_Barriers_Modes_Charges_2.ipynb`, `Copy_of_new_veloxchem_installation.ipynb`, `fast_lmrr_evb_qm_workflow_ALL_HYBRIDS_FIXED.ipynb`, `Optimize_b3lyp.ipynb` | exploratory; several were saved mid-`NameError`. Not authoritative. |

## Known defects

- Outputs carry absolute Windows paths (`D:\PhD_Thesis\…`, `C:\Users\…`).
- Steps 2.2a and 2.2b are merged, so they are not computed separately.
- Hydrolysis (step 3) is not modelled at all.
- The step-1 clusters are neutral overall but hold gas-phase ion pairs that
  may collapse on optimisation — **review the models before spending DFT time**.

Environment: `../env/environment.yml`.
