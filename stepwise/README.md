# `stepwise/` — earlier stepwise formulation (superseded)

An earlier treatment of the same chemistry as a sequence of elementary steps
rather than one concerted transformation. **Superseded by `../concerted/`**,
which is what the manuscript reports. Kept so the mechanistic choice is
documented rather than silently made.

| Path | Contents |
|---|---|
| `structures/` | `Reactant/`, `Product/`, `Substrates/`, `WT_LMRR_PAF/`, and `pdb6i8n.ent`. The `Substrates/*.ffld14` files are the Maestro/`ffld_server` output the production charges came from. |
| `parameters/` | Its own Q libraries and parameters |
| `input/` | Four `.qmap` files (`1_1`, `1_2`, `2_1`, `3_1`) plus `qmaps_lmrr_5evb/` |
| `analysis/` | Energy-profile plotting scripts and figures |

Do not take numbers from here for the paper. If the stepwise model is revived,
it needs its own calibration per elementary step — see `../campaign/README.md`.
