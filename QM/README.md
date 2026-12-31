# `QM/` — reaction-step geometries and their audit

The canonical copies of the six-step reaction geometries used by the QM work
in `../charges/`, plus the documentation that came with them.

| Path | Contents |
|---|---|
| `step_*.pdb` | 18 geometries: RS/TS/PS for steps 1.1, 1.2, 1.3, 2.1, 2.2a, 2.2b. Step-1 clusters are 57 atoms (no indole), step-2 are 76 (indole present). Every cluster has total formal charge zero. |
| `audit/` | `MECHANISM_AUDIT.md` — what each step actually represents, chemically. **Read this first.** Also `CAP_GEOMETRY_AUDIT.md`, `atom_map_step1.csv`, `atom_map_step2.csv`, `geometry_distances.csv`, `asset_manifest.csv`. |
| `renders/` | 36 PNG renderings of the geometries (`png_atom_complete`, `png_clean_transparent`) — usable as figure starting points. |
| `vlx_20260731_35fc9548*.h5` | The single converged VeloxChem SCF: B3LYP/def2-SVP, 57 atoms, −1243.961681 Ha, on the raw `step_1_1_RS` geometry. |
| `qm_barrier_charges_normal_modes.ipynb` | Analysis notebook. |

These files were previously shipped as `output.zip`; it has been unpacked and
removed, since the PDBs were already extracted and the audit files were not.

> ⚠ **The `_TS.pdb` files are starting geometries, not transition states.**
> `MECHANISM_AUDIT.md` states it plainly: *"TS files are starting geometries
> only; a true transition state must be confirmed by optimization, one
> imaginary frequency along the intended coordinate, and preferably IRC
> connections to the corresponding minima."* None has been so confirmed.
