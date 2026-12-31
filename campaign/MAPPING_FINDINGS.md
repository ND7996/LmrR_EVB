# Mapping derived from coordinates — task EVB-7 RESOLVED

Run: `python3 campaign/scripts/01_make_mapping.py`

All 18 mutant structures were checked against the WT coordinates. **Every file
name matches its coordinates** — no mislabelled structure. The mapping is now
settled, and `campaign/mapping.csv` is the canonical file.

## The verdict

The simulation chain is 223 residues and **has no residue at position 15**:
pAF is modelled outside the polypeptide as part of the `IMI` fragment
(residue 224). So simulation numbering runs **one lower** than experimental
numbering from position 15 upward, exactly as the Methods claim.

Simulation sequence from residue 9: `L R A Q T N I L L N V L K` …
Experimental: L9 R10 A11 Q12 T13 N14 **V15** I16 L17 L18 N19 V20 L21 K22 …

| Simulation | Experimental | Confirmed by |
|---|---|---|
| `LEU17A` | **L18A** | sim residue 17 is LEU |
| `ASN18A` | **N19A** | sim residue 18 is ASN |
| `ILE15A` | **I16A** | sim residue 15 is ILE |
| `ASN14A` | **N14A** | below the pivot, no offset |

## Consequences for the paper

**The ACS draft's SI Table S1 mapping was correct. The `latex_from_thesis`
mapping and `dotplot.py` were wrong.** `dotplot.py` maps `L18A → ASN18A`,
which is a leucine onto an asparagine; that error propagated into the thesis
CSV and into the correlation statistics.

Corrected assignments:

| Variant | Wrong (thesis/dotplot) | **Correct** |
|---|---|---|
| L18A | 19.385 | **18.328** (`LEU17A`) |
| N19A | 21.329 | **19.385** (`ASN18A`) |

Correlations across the 21 matched pairs therefore become:

| | Wrong mapping | **Correct mapping** |
|---|---|---|
| Pearson *r* | −0.320 | **−0.408** |
| Spearman *ρ* | −0.247 | **−0.386** |
| Pearson *r*, excluding WT | — | **−0.459** |

Use **−0.408 / −0.386**. The manuscript text must be rebuilt on these.

`ASN19A` (barrier 21.329 in `dotplot.py`) corresponds to **no structure and no
residue** — position 19 in simulation numbering is `ASN18A`, already assigned
to N19A. It is a phantom label and the value must be withdrawn, not reassigned.

## Two things still open

**1. A11L and A92E remain unexplained (EVB-2).** Neither has a solvated
structure — `solvation_summary.txt` records both as skipped for "incomplete
sidechains" — yet both carry barriers in the paper, and A11L's 18.125 is the
lowest value in the table and is named in the abstract. Rebuild and rerun.

**2. The homodimer question.** A handwritten note on the draft asks: *"then there are two
NH₂ in the pocket, no?"* The coordinates say:

- The system contains **both monomers** (223 residues: chain A ≈ 1–110,
  chain B ≈ 111–223, blank chain IDs, continuous numbering).
- **Both monomers are missing their position-15 residue**, but there is only
  **one** `IMI` fragment (residue 224), one `IND` (225) and one `HO2` (226).
- So one pAF is modelled as the reacting iminium, and the second monomer's
  pAF appears to be **absent altogether** rather than present as an
  unreacted aniline.

This needs checking before the paper can answer it. If the second site is
genuinely a gap in the chain, that is a model defect: the real enzyme has two
anilines at the dimer interface, and leaving one out changes the sterics and
the electrostatics of the pocket. Confirm against the topology, and either
justify the single-site model explicitly in the Methods or rebuild with both
anilines present.

Note also that each mutant carries **exactly one** substitution — i.e. the
mutation was made in **one monomer only**, not both. For a homodimeric enzyme
whose pocket is formed by both chains, that is a modelling choice that the
paper does not currently state. It should.
