# Q3: combined step 1 + step 2 profile, xTB charges

## Decisions (from the user, 29 Dec 2026)
- Calibration target: the highest point on the combined profile of step 1 (R -> I) and step 2 (I -> P). Full-reaction barrier 20 kcal/mol (user-supplied; not yet confirmed against the Roelfes paper).
- Charges: xTB charges only. No VeloxChem partial charges exist yet.

## Charge source per state
Source: `D:\PhD_Thesis\LmrR_EVB\charges\fast_lmrr_5QM\xtb_preparation\<step>\<state>_xtb_charges.csv`
(GFN2 protocol in `xtb_preparation/`; columns atom_index, atomic_number, element, covCN, charge, C6AA, alpha).

| Step | State | xTB status | Imaginary modes | Note |
|---|---|---|---|---|
| 1 | RS1_1 | ok | 0 | |
| 1 | TS1_2 | ok | 0 | |
| 1 | PS1_2 | ok | 0 | |
| 1 | RS1_2b | ok | 1 | not a true minimum; provisional |
| 1 | TS1_2b | ok | 0 | |
| 1 | PS1_3 | ok | 1 | not a true minimum; provisional |
| 2 | RS2_1 | ok | 0 | |
| 2 | TS2_1a | ok | 0 | |
| 2 | PS2_2 | FAILED | - | row corrupted in `xTB_all_15_structures.csv`; excluded until rerun |

## Status
- Not built: no OpenMM system, no SCAAS sphere, no FEP windows.
- Blocking for the build:
  1. Map xTB atom indices to atom names in `6i8n_complete.pdb` for every state.
  2. Step 1 reactive atom pairs (the thesis does not model step 1; p. 67).
  3. Step 2 pairs: thesis Fig. 3.12 (pp. 66-67) and Fig. 3.16 (p. 77), not yet read in full.
  4. Choose the 20 kcal/mol target basis for the combined profile.
- Barrier numbers from xTB are not in the summary tables (`barriers_fast_xtb.csv` is empty).
