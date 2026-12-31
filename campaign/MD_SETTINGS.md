# EVB production protocol — recovered, and what must change

Recovered from `concerted/input/genrelax.proc`, `concerted/input/genfeps.proc`
and `concerted/prep_scripts/fep.sh`. This closes most of task **MD-1** in the
manuscript (the "simulation protocol, none of which is currently recorded"
placeholder) — but it also surfaces three problems that must be fixed before
the barriers mean anything.

---

## ⚠ Three findings that change the plan

### 1. Production sampling is ~2 ps per window

`genfeps.proc`, `{FEP}` block: `steps 20000` at `stepsize 0.1` fs
= **2 ps per λ window**. Across 51 windows that is **102 ps per replica**.

Typical EVB production is 10–30 ps per window. At 2 ps the free-energy profile
is almost certainly not converged, and that alone could explain why barrier
differences of 0.3–0.6 kcal mol⁻¹ appear between variants.

**Action:** raise to at least 10 ps per window (`steps 100000` at 0.1 fs, or
move to `stepsize 1.0` with `shake_solvent on` and `steps 10000`). Re-run and
compare: if the barriers move, the published values were sampling noise.

### 2. Every production restraint sits inside the reactive region

The `{FEP}` block applies `[distance_restraints]` to eleven atom pairs. Each
pair was cross-checked against `[atoms]` and `[change_charges]` in
`LMRR_WT2.fep`. **All twenty-two atoms have charges that change between EVB
state 1 and state 2** — that is, without exception the restraints are applied
inside the region the EVB is supposed to be transforming.

| restraint | upper (Å) | k | Q-atoms | what it is |
|---|---|---|---|---|
| `224.C10–224.H12` | 1.09 | 10.0 | q12, q27 | iminium C–H |
| `224.C2–224.H7` | 1.09 | 10.0 | q4, q22 | aniline aromatic C–H |
| `224.C4–224.H8` | 1.09 | 10.0 | q6, q23 | aniline aromatic C–H |
| `224.C5–224.H9` | 1.09 | 10.0 | q7, q24 | aniline aromatic C–H |
| `224.C7–224.H10` | 1.09 | 10.0 | q9, q25 | aniline aromatic C–H |
| `224.C8–224.H11` | 1.09 | 10.0 | q10, q26 | aniline aromatic C–H |
| **`224.C10–224.N2`** | **1.34** | **10.0** | q12, q2 | **the iminium C=N** |
| `226.H22–226.O3` | 0.96 | 10.0 | q38, q36 | catalytic water O–H |
| `226.H23–226.O3` | 0.96 | 10.0 | q37, q36 | catalytic water O–H |
| `224.C13–224.H16` | 1.09 | 10.0 | q15, q30 | chain CH₂ C–H |
| **`226.O3–224.C10`** | **2.0** | **15.0** | q36, q12 | **water O held against the iminium C** |

Q's format is `atom_i atom_j low high fc type`, so `0.0 1.09 10.0 0` is a
flat-bottomed *upper* bound: it penalises stretching past the limit but not
compression. Nine of the eleven are X–H bonds held near their equilibrium
length, which is what one would do in place of SHAKE on the solute.

Two are not:

- **`imi.C10–imi.N2 ≤ 1.34 Å`.** This bond is itself a state-dependent Morse
  term in the EVB (`D = 160`, `α = 2.5`, `r₀ = 1.28`). The calculation is
  being asked to change the bond's character while a restraint holds its
  length.
- **`ho2.O3–imi.C10 ≤ 2.0 Å`, k = 15.** This pins the catalytic water's
  oxygen against the electrophilic iminium carbon — a pre-organised
  nucleophilic attack geometry, imposed rather than sampled. It acts directly
  on the energy gap.

The forming C–C bond (`prd.C12–prd.C3`, Morse `D = 88`, `α = 1.60`,
`r₀ = 1.54`) is **not** restrained, and no restraint touches the indole
(residue 225) at all.

The likely reason all of this is here: `LMRR_WT2.fep` has an **empty
`[bond_types]`** section and `<FIX>` where H₁₂ belongs, so the reactive region
has no bonded terms of its own. Together with the unusually short 0.1 fs
timestep, the picture is a stability workaround — without the restraints the
reactive fragment would come apart. If that is right, the restraints are not a
modelling choice to be justified but a symptom of the broken FEP file, and
fixing the FEP file removes the need for them.

**Action:** rebuild the FEP file with real `[bond_types]` and a real H₁₂, then
re-run without the production restraints and with SHAKE on solute X–H bonds
and a 1 fs timestep. Keep only restraints that survive that test, and report
any that do.

### 2b. Mutations are modelled in one monomer; the experiment mutates both

LmrR is a homodimer. The simulation model is a single continuous chain of 223
residues in which the two protomers are concatenated: chain A is residues
1–110, chain B is 111–223, with a constant offset of 109 (sim residue *n* in
chain B corresponds to chain A residue *n* − 109). The sequence repeat was
confirmed directly from the coordinates.

Comparing each of the eighteen mutant structures with the WT reference shows
**exactly one substitution each, always at a residue below 111 — i.e. always
in chain A only.** The equivalent position in chain B is left wild type.

A point mutation in the gene changes both protomers. Every variant in the
experiment is therefore a symmetric pair of substitutions; every variant in
the simulations is a heterodimer carrying one. For residues lining the shared
interface pocket this is not a small difference.

**Action:** decide whether the published barriers are to be reported as
single-protomer models — in which case the Methods must say so plainly — or
whether the set is to be rebuilt symmetrically. If rebuilt, WT must be re-run
first and checked against 20.8 kcal mol⁻¹.

### 2c. Only one pAF is present, and the starting structure clashes

Two findings from the same coordinates:

- **One aniline, not two.** The V15 position is absent from *both* protomers
  (sim residue 15 is Ile = experimental Ile16; the chain-B equivalent, residue
  124, is Ile as well). The single pAF-derived fragment is modelled outside
  the polypeptide as `IMI` 224. The experimental homodimer carries two pAF
  residues and so two aniline NH₂ groups in the one interface pocket; the
  model carries one.
- **The iminium overlaps Trp95′.** In `LMRR_WT2_solvated.pdb` the twenty
  shortest heavy-atom contacts between `IMI` and protein include
  `IMI.C13–TRP204.CH2` at **1.97 Å** and `IMI.C12–TRP204.CH2` at 2.15 Å
  (TRP204 = Trp95 of chain B), plus `IMI.O2–MET8.CE` at 2.04 Å and
  `IMI.C15–ALA11.CB` at 2.41 Å. A C···C van der Waals contact is ~3.4 Å;
  1.97 Å is shorter than a C–C single bond. This is the solvated input, before
  relaxation — but `genrelax.proc` restrains heavy atoms to these very
  coordinates at 50 kcal mol⁻¹ Å⁻², so the clash may never relax out.

The contacts also confirm the pocket is genuinely shared: the iminium touches
Met8, Ala11, Trp95 of chain A and Trp95′, Ala11′, Asn14′, Leu17′ of chain B at
comparable distances.

**Action:** check the relaxed structure — if one can be recovered — for
residual overlap, and if none can, re-minimise from the deposited structure
without positional restraints on the reactive fragment before any production
run.

### 3. `random_seed 1234` is fixed in the general block

`genfeps.proc` `{GENERAL}` sets `random_seed 1234`. The equilibration step
overrides it with `-1` (random), so replicas should diverge there — but this
must be **verified** before the five replicas are treated as independent.

**Action:** confirm the replicas actually differ (compare their energy
trajectories). If they do not, the SEMs from task EVB-5 are meaningless and
the runs must be repeated with distinct seeds.

---

## Recovered parameters

### Relaxation (`genrelax.proc`)

| Parameter | Value |
|---|---|
| Temperature | 0.01 K (minimisation-like) |
| Stepsize | 0.0001 ps |
| Bath coupling | 20.0 |
| `separate_scaling` | on |
| `lrf` | on |
| `shake_solvent` | on |
| Solute restraint | `$1.N$` to `$223.O$` |
| Distance restraints | 11 pairs at 50 kcal mol⁻¹ Å⁻² |
| Steps | 100, 100, 100, 200, 500, 10000, then 100, 500, 500, 1000, 1000, 10000 |

### FEP production (`genfeps.proc`)

| Parameter | Value |
|---|---|
| Temperature | 300 K |
| Stepsize | 0.1 fs |
| Bath coupling | 20.0 |
| Random seed | 1234 (general); `-1` in first equilibration step |
| `lrf` / `shake_solvent` / `polarisation` | on / on / on |
| Cut-offs (solute–solute, solute–solvent, solvent–solvent) | 10 / 10 / 10 Å |
| `q_atom` cut-off | 99 Å (i.e. no cut-off on the reactive region) |
| Shell radius / force | 18.0 Å / 10.0 |
| Non-bond update | every 25 steps |
| Energy / trajectory / output interval | 5 / 100 / 100 |
| Equilibration | 2000 @ 1 K → 3000 @ 100 K → 3000 → 5000 → 10000 → 10000 → 10000 steps, restraints tapered 20 → 15 → 10 |
| **Production** | **20000 steps = 2 ps per window** |
| Windows | 51 (`--frames 51`) |
| Replicas | 5 (`--repeats 5`) |

> **Sphere radius discrepancy.** The manuscript Methods state a **25 Å** SCAAS
> sphere. `shell_radius` here is **18.0 Å**. These are different quantities
> (the shell is the restrained outer layer, the sphere is set at `qprep`
> solvation), but the actual solvation radius must be read from the `qprep`
> input and the two numbers reconciled in the paper.

---

## Engine: you are moving to Q6

`concerted/cluster_scripts/run_qdyn_5.sh` calls **`qdyn5_r8`** — the serial
Q5 double-precision binary. An `mpirun -np 6 Qdyn6p` line is present but
commented out. So the published campaign was **serial Q5**.

See `campaign/README.md` for the Q6 build and for what to check when the
engine changes.

---

## What the manuscript Methods should now say

Everything in the tables above is reportable. What is still genuinely missing:

- `H₁₂` coupling (`A_ij`, `μ_ij`) and the state-energy shift `α` — the
  committed FEP file has `<FIX>` in their place (**EVB-4**)
- The provenance of the 20.8 kcal mol⁻¹ calibration target (**CAL-1**)
- Protonation-state assignments for titratable residues
- The actual solvation sphere radius from the `qprep` input
- Q and Qtools version strings
