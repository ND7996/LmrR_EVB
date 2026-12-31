# EVB protocol

How to produce the barriers the paper needs, step by step.

```text
campaign/
  scripts/        the three Python scripts, numbered by step
  run_prepare.sh  steps 1-2 (local, quick)
  run_collect.sh  step 4   (local, quick)
  runs/           step 3 output: one directory per variant
  mapping.csv     experimental <-> simulation residue names   [step 1 output]
  yields.csv      experimental HPLC yields, mean and SEM       [already filled]
  barriers.csv    computed barriers                            [step 4 output]
  MD_SETTINGS.md  the recovered MD protocol, and what to change about it
  MAPPING_FINDINGS.md  what step 1 established, and why it matters
```

Scripts take no arguments: paths are fixed at the top of each file. Run them
from the repository root.

---

## Step 1 — residue mapping

```bash
python3 campaign/scripts/01_make_mapping.py
```

Reads the solvated WT and the 18 mutant PDBs, works out which residue each
mutant actually changed, writes `campaign/mapping.csv`.

Already done, and it mattered: the mapping in `concerted/analysis/dotplot.py`
put a leucine onto an asparagine. See `MAPPING_FINDINGS.md`. Re-run it after
building any new structure.

## Step 2 — check the FEP files

```bash
python3 campaign/scripts/02_check_fep.py                  # the four existing files
python3 campaign/scripts/02_check_fep.py path/to/new.fep  # a specific one
```

Checks three things an EVB FEP file must satisfy: integer total charge in each
state, a non-empty `[bond_types]`, and a real `[off_diagonals]` line.
Exit status 1 while anything fails.

**All four existing files fail today.** Until one passes, production runs are
not worth starting. What needs fixing:

- charges do not sum to an integer in either state
- `LMRR_WT2.fep` has a literal `<FIX>` where H₁₂ belongs, and an empty
  `[bond_types]`
- `fixed.fep` sets H₁₂ = 0, which means the two states are uncoupled and there
  is no barrier at all
- Morse entry 10, `prd.C10–prd.O3`, carries C–H parameters (*r*₀ = 1.09 Å) on
  a C–O bond

Steps 1 and 2 together:

```bash
bash campaign/run_prepare.sh
```

## Step 3 — production

This is the part that runs on the cluster, with Q6. Lay the output out as:

```text
campaign/runs/<SIM_LABEL>/replica<N>/qfep.out
```

using the simulation label from `mapping.csv` (`LEU17A`, not `L18A`); step 4
translates back.

**Read `MD_SETTINGS.md` first.** It has the recovered settings and three
things that need deciding before you spend cluster time:

1. production is currently ~2 ps per window, where 10–30 ps is usual
2. distance restraints are left on inside the reactive region during production
3. `random_seed 1234` is fixed in the general block, so check that the five
   replicas actually differ

Existing pipeline, for reference: `../concerted/prep_scripts/fep.sh` (qprep +
`q_genfeps.py --repeats 5 --frames 51`) and
`../concerted/cluster_scripts/run_qdyn_5.sh` (SLURM).

## Step 4 — collect

```bash
python3 campaign/scripts/04_collect_barriers.py   # writes campaign/barriers.csv
bash campaign/run_collect.sh                      # the same, then copies to the paper
```

Parses every `qfep` output under `runs/`, averages across replicas, joins to
`mapping.csv` and `yields.csv`, writes `barriers.csv`. Variants with fewer
than three profiles are flagged; variants with no output get empty fields.

Then:

```bash
cd ../Article_LmrR && make draft
```

which rebuilds the manuscript and prints what is still open.

---

## Which Q to build

Build from **[`qusers/Q`](https://github.com/qusers/Q)**, whose engine is in
`src/q6`. Not the standalone `qusers/Q6` repository — one release, untouched
since November 2023.

```bash
git clone https://github.com/qusers/Q && cd Q/src/q6
make all COMP=gcc      # serial  -> qdyn
make mpi COMP=gcc      # MPI     -> qdynp
```

Binaries: `qprep`, `qdyn`, `qdynp`, `qfep`, `qcalc`. The project recommends
gfortran 11.3.0; on a cluster, a matching toolchain such as
`OpenMPI/4.1.4-GCC-11.3.0`. On macOS arm64 use `brew install gcc` and the
serial target — MPI on macOS is not documented, so keep local runs serial.

**Speed.** The published campaign used serial `qdyn5_r8`, with an
`mpirun -np 6 Qdyn6p` line commented out, so switching to `qdynp` under MPI is
the first real gain and needs no new code. Q-GPU exists on the `feature/qgpu`
branch but is marked "integration pending" and the authors ask people not to
use it until their paper is out; no speedup figure is published.
`qusers/Q-engine` is a next-generation rewrite with no release and no stated
EVB support.

**On any engine change, re-run WT first and confirm it still gives
20.8 kcal mol⁻¹** before launching the panel — the whole comparison is
calibrated to that number.
