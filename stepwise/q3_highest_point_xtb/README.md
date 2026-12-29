# Q3: combined step 1 + step 2 profile, xTB charges

## Decisions (from the user, 29 Dec 2026)
- Calibration target: the highest point on the combined profile of step 1 (R -> I) and step 2 (I -> P). Full-reaction barrier 20 kcal/mol (user-supplied; not yet confirmed against the Roelfes paper).
- Boundary: spherical droplet (SCAAS) only for every run. No periodic boxes.
- Charges: xTB charges only. No VeloxChem partial charges exist yet.

## Charge source per state
Source: `D:\PhD_Thesis\LmrR_EVB\charges\fast_lmrr_5QM\xtb_preparation\<step>\<state>_xtb_charges.csv`
(GFN2 protocol in `xtb_preparation/`; columns atom_index, atomic_number, element, covCN, charge, C6AA, alpha).

| Leg | Role | xTB status | Imaginary modes | Note |
|---|---|---|---|---|
| RS1_1_to_TS1_2 | RS / TS / PS | ok / ok / ok | 0 / 0 / 0 | |
| TS1_2_to_PS1_2b | RS / TS / PS | ok / ok / ok | 0 / 0 / 0 | |
| RS1_2b_to_PS1_3 | RS / TS / PS | ok / ok / ok | 1 / 0 / 1 | RS and PS not true minima; provisional |
| RS2_1_to_TS2_1a | RS / TS / PS | ok / ok / FAILED | 0 / 0 / - | PS row corrupted in `xTB_all_15_structures.csv`; excluded until rerun |
| TS2_1a_to_PS2_2 | RS / TS / PS | ok / ok / ok | 0 / 0 / 0 | |

## Status
- Not built: no OpenMM system, no SCAAS sphere, no FEP windows.
- Blocking for the build:
  1. Map xTB atom indices to atom names in `6i8n_complete.pdb` for every state.
  2. Step 1 reactive atom pairs (the thesis does not model step 1; p. 67).
  3. Step 2 pairs: thesis Fig. 3.12 (pp. 66-67) and Fig. 3.16 (p. 77), not yet read in full.
  4. Choose the 20 kcal/mol target basis for the combined profile.
- Barrier numbers from xTB are not in the summary tables (`barriers_fast_xtb.csv` is empty).
