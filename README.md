# LmrR_EVB

Computational repository supporting the manuscript *"Relating Carbon–Carbon
Bond Formation Barriers to Mutational Effects in an Artificial Iminium
Enzyme"* (Das, Nguyen Trung, Villà-Freixa, Roelfes; target *ACS Catalysis*).
The manuscript itself lives in a separate repository, locally `../Article_LmrR`.

**System.** LmrR\_V15pAF — the *Lactococcus lactis* multidrug resistance
regulator with *para*-aminophenylalanine genetically encoded at position 15.
The pAF aniline forms an iminium ion with *trans*-hex-2-enal; 2-methylindole
then attacks it, giving a Friedel–Crafts alkylation product.

**What is computed.** Empirical Valence Bond (EVB, Q suite) activation free
energies for the C–C bond-forming step, for the parent enzyme and an alanine
scan of the binding pocket, compared against experimental HPLC endpoint yields.

**Starting structure.** PDB `6I8N` (1.79 Å, pAF-containing LmrR, Mayer *et al.* 2019).

---

## ⚠ Read this before using any number from this repository

Three things are currently true and all three block publication:

1. **No EVB production output is stored here.** There is not a single `qfep`
   output, energy file or free-energy profile in the repository. The 21
   barriers that appear in the manuscript exist only as a hard-coded Python
   literal in [`concerted/analysis/dotplot.py`](concerted/analysis/dotplot.py).
   The runs themselves were made on a cluster under `/home/hp/results/LMRR`
   and were never harvested.

2. **The FEP files here are unfinished templates.** `concerted/input/fep/LMRR_WT2.fep`
   has a literal `<FIX>` placeholder where the H₁₂ off-diagonal coupling
   belongs and an **empty `[bond_types]` section** — no Morse parameters at
   all. No version of the `.fep` file conserves charge (see below). Whatever
   was actually run to produce the barriers is not what is committed here.

3. ~~The residue mapping is inconsistent across three files.~~
   **RESOLVED.** Derived from the coordinates: `LEU17A` = `L18A`,
   `ASN18A` = `N19A`. `dotplot.py`'s mapping was wrong (a leucine onto an
   asparagine); correcting it moves the headline correlation from −0.320 to
   **−0.408**. See `campaign/MAPPING_FINDINGS.md`. Note that `dotplot.py`
   itself has not been patched — read `campaign/mapping.csv`.

4. **Production sampling is ~2 ps per window** and the reactive region is
   restrained during production. Both bias every barrier. See
   `campaign/MD_SETTINGS.md`.

Full detail and the fix order: [`campaign/README.md`](campaign/README.md).
How to run and collect: [`campaign/README.md`](campaign/README.md), which also
covers **which Q6 to build** and where the speedups actually are.

---

## Layout

```text
campaign/      ** START HERE ** — the numbered pipeline for producing and
               collecting new results, with the recovered MD protocol
concerted/     EVB production side — the mechanism the paper reports
stepwise/      Earlier stepwise formulation (superseded, kept for the record)
charges/       QM / DFT / RESP attempts — exploratory, not paper data
QM/            Reaction-step geometries, their audit, and renders
references/    Literature PDFs and internal reports
env/           Environment specifications (conda / venv / Docker)
```

Every directory has its own `README.md`.

This repository holds the **work and calculations**, including all PDF
literature. The manuscript repository holds only LaTeX sources and a single
`references.bib`; it carries no PDFs of papers.

### `concerted/` — the EVB calculations behind the paper

| Path | Contents |
|---|---|
| `prep_structures/prep_mutants.py` | PyMOL scripted single-point mutagenesis from `6I8N` |
| `structures/mutations/` | 18 solvated mutants (`.pdb`, `.top`, `.inp`, `.log`) |
| `structures/mutations/solvation_summary.txt` | **Records that `A11L` and `A91E` were skipped — "incomplete sidechains"** (`A91E` is simulation numbering for experimental **A92E**) — yet both appear in manuscript Table 1 |
| `parameters/` | Q libraries and parameters: `IMI`, `IND`, `PAF`, `HO2`, `PRD`, `LMRR`, `qoplsaa*` |
| `input/fep/*.qmap` | Atom maps: `FC_concerted`, `FC_step1`, `FC_step2`, `HYD_step1` |
| `input/fep/LMRR_WT{,2,3,4}.fep` | Four mutually inconsistent FEP files (see below) |
| `input/fep/makeFEP.py`, `morse.py`, `add_charges.py` | Qtools 0.7.0 FEP construction |
| `input/genrelax.proc`, `genfeps.proc` | Relaxation and FEP window procedures |
| `prep_scripts/fep.sh` | **Generates 5 replicas × 51 frames per variant** (`--repeats 5`) |
| `cluster_scripts/` | SLURM submission helpers (`run_qdyn_5.sh`, `run_replica.sh`, …) |
| `analysis/` | ~25 plotting scripts and ~35 PNG/PDF figures; `exact_fep_results.json` holds the WT PMF (ΔG‡ = 20.8, ΔG₀ = −26.443 kcal mol⁻¹) |
| `mechanism/` | ChemDraw sources for the concerted and stepwise schemes |

**The four FEP files, charge balance of the reactive region:**

| File | Atoms | Σq state 1 | Σq state 2 | Δ | Verdict |
|---|---|---|---|---|---|
| `LMRR_WT.fep`, `LMRR_WT2.fep`, `fixed.fep`, `LMRR_WT_fixed.fep` | 61 | +1.0009 | −0.0041 | −1.005 | Non-integer on both sides; also `<FIX>`/empty Morse in WT2 |
| `LMRR_WT3.fep` | 59 | +1.3550 | +1.3550 | 0.000 | Balanced but non-integer |
| `LMRR_WT4.fep` | 60 | +1.4700 | +1.4150 | −0.055 | Non-integer, unbalanced |

SI Table S3 of the manuscript transcribes a 60-atom set summing to **+0.5786
(reactant) / +0.6645 (product)**, which matches none of these. A reactive
region must carry an integer total charge in each state.

A further parameter error: in `LMRR_WT3.fep` / `LMRR_WT4.fep`, Morse entry 10
assigns `prd.C10–prd.O3` the values *D* = 106 kcal mol⁻¹, α = 1.8 Å⁻¹,
*r*₀ = **1.09 Å**. Those are C–H parameters applied to a C–O bond
(*r*₀ ≈ 1.43 Å).

### `stepwise/`

An earlier stepwise formulation of the same chemistry: its own
`parameters/`, `structures/` (Reactant / Product / Substrates, with
`.ffld14` files from Maestro) and four `.qmap` files. Superseded by
`concerted/`; retained so the mechanistic choice is documented.

### `charges/` and `QM/` — QM status

**Nothing in here is currently usable as published QM data.** The intent was
to replace the Maestro/`ffld_server` EVB charges with DFT-derived RESP charges
and to compute QM reference barriers. As it stands:

- The only **complete** energetics are GFN1/GFN2-xTB (14 of 15 structures in
  the primary set; 48 of 75 in the five-protocol stage 2).
- Exactly **one DFT SCF** converged: `QM/vlx_20260731_35fc9548.h5`,
  B3LYP/def2-SVP, 57 atoms, *E* = −1243.961681 Ha — on an *unoptimised*
  geometry.
- Every hybrid-functional job (PBE0, ωB97X-V, ωB97M-V, PBE0-DH, TPSSh,
  B3PW91, PBEh-3c) is **input-only**; the notebooks record `ORCA was NOT
  found`, `RUN_ORCA=False`. All 90 rows of
  `qm_reference_for_evb/qm_benchmark_energy_summary.csv` have empty energies.
- **No transition state is verified.** The `*_TS.pdb` files carry
  `REMARK 14 ... NOT VERIFIED SADDLE POINTS`. In the primary xTB set every TS
  has **zero** imaginary frequencies; the stage-2 "one imaginary" cases are
  −5 to −13 cm⁻¹, i.e. numerical noise, not reaction modes. No IRC was run.
- **No RESP charges exist for the EVB fragments** (`imi`, `ind`, `paf`,
  `ho2`, `prd`). `resp_charges.csv` is `False` in all 15 rows.
- Reaction steps modelled: `1_1`, `1_2`, `1_3`, `2_1`, and `2_2a`+`2_2b`
  merged (so 2.2a and 2.2b are not separated). Hydrolysis (step 3) is not
  modelled. Step-1 clusters are 57 atoms, step-2 clusters 76, all neutral.
- The folder holds **27 notebooks plus 4 `.bak` files** with no authoritative
  one. `Reaction_QM_Barriers_Modes_Charges.ipynb` is invalid JSON; several
  others were saved mid-`NameError`. The 18 `step_*.pdb` files are
  byte-identical to those in `QM/`.

Treat `charges/` as an unfinished exploratory branch. The manuscript's
statement that charges came from Maestro/`ffld_server` and not from a
documented QM calculation is, as of now, the accurate one.

### `references/`

All PDF literature and internal documents for the project live here, so the
manuscript repository can stay a clean LaTeX tree.

| Path | Contents |
|---|---|
| `references/literature/` | Published papers: Leveson-Gower 2021 (*ACS Catal.*, the iminium Friedel–Crafts precedent) and its SI, Leveson-Gower 2022 (*ChemCatChem*), a JCTC methods paper, and the LmrR\_pAF note |
| `references/internal/` | Project documents: the hydrazone-reaction report, `Mechanism_FC_alkylation.pdf`, `structure_details.pdf`, `P2_echem.pdf`, and QM / charge-preparation notes |
| `references/internal/coauthor_comments/` | **Annotated drafts from M. Nguyen Trung** (`SI_comments_MNT.pdf`, `Das_report_comments_MNT.pdf`) plus the author review notes. These comments have not yet been folded into the manuscript — see the working appendix of the article PDF |

Bibliographic entries for the published papers belong in
`../Article_LmrR/references.bib`; keep the two in step.

### `env/`

Environment specifications — see [`env/README.md`](env/README.md). A 230 MB
Linux conda environment was previously committed at `charges/.conda/`; it has
been removed from the working tree and the index, and `.gitignore` now blocks
`.conda/` and `.venv/`. **The blobs remain in git history** (`.git` is
385 MB) — rewriting that history is a task in `campaign/README.md` and
needs coordination with the repository owner before anyone force-pushes.

---

## Workflow (as designed)

1. **Mutate** — PyMOL scripted substitution from `6I8N` → `LmrR_MUT.pdb`
2. **Solvate** — `qprep5`, 25 Å SCAAS water sphere, 10 Å cutoffs, OPLS-AA
3. **Build FEP** — `makeFEP.py` + `.qmap` → `.fep` (two states, 60-atom reactive region)
4. **Relax** — `q_genrelax.py` → `minim/`, then `relax_012.re`
5. **Rebuild** — `qprep5 rx relax_012.re` → minimised PDB
6. **FEP windows** — `q_genfeps.py --repeats 5 --frames 51`
7. **Map and analyse** — `q_mapper.py`, `q_analysefeps.py` → ΔG‡, ΔG₀

Steps 1–6 are reproducible from this repository. **Step 7's output is not
here**, and recovering it is the first task in `campaign/README.md`.

## Provenance note

Paths throughout the scripts are absolute and machine-specific
(`/home/hp/nayanika/github/LmrR_EVB/…`, `/home/hp/results/LMRR/…`, and
`D:\PhD_Thesis\…` / `C:\Users\…` in the QM outputs). They will not run
unmodified anywhere else.
