# LmrR manuscript review notes

The paper is written as an ACS Catalysis Research Article, using only the LmrR study and relevant LmrR background from Thesis_20_9.pdf. It is a substantive manuscript draft, not a submission-ready claim. The manuscript includes a separate Methods section, six keywords, numbered references, two figures, a full numerical results table, and a TOC graphic. The layout follows an editable submission manuscript rather than imitating a publisher's typeset pages.

## Authorship

The author order follows the thesis publication statement, PDF pages 15-16: Nayanika Das, Minh Nguyen Trung, Jordi Villà-Freixa, Gerard Roelfes. Gerard Roelfes is the sole corresponding author, as instructed. His published contact email is j.g.roelfes@rug.nl.

The affiliation assignments are provisional: Das is assigned to UVic and Groningen because the work includes her Groningen stay; Nguyen Trung and Roelfes to Groningen; Villà-Freixa to UVic. Confirm these assignments and the exact institutional wording. A research stay does not automatically establish the preferred publication affiliation. Only Nayanika's explicitly documented contribution is stated. The complete coauthor contributions, funding, acknowledgments, competing-interest declaration, and final author approval remain to be supplied. No such declarations have been invented.

## Scientific checks before submission

1. **EVB charge and mapping audit.** The 60 charge entries in thesis Table C.2 (PDF pages 118-119; printed pages 117-118) sum to +0.5786 e in the reactant state and +0.6645 e in the product state, a difference of +0.0859 e. Several recorded atom labels repeat, including imi.C2, imi.C4, and imi.H10. These observations do not by themselves prove that the executed simulations violate charge conservation: the transcription may omit compensating atoms, and full topology indices may disambiguate labels. Compare the table against the actual qmap, topology, library, parameter, and FEP files. Establish the total charge of each complete state and the unique atom correspondence before interpreting the barriers quantitatively. Table S3 preserves the source entries and their indices without silently repairing them.

2. **Calibration and reproducibility.** Document the numerical EVB coupling and state-energy shift, how the 20.8 kcal mol⁻¹ WT target was derived, its temperature and source observable, and why it is an appropriate target for this microscopic chemical event. A turnover-derived activation barrier is not automatically the barrier of C-C bond formation. Recover the production temperature, integration timestep, equilibration and production lengths, restraints, protonation assignments, random seeds, program versions, and window schedule from the original inputs. The thesis describes 51 windows but does not provide these complete details for LmrR. Do not borrow the GPX6 numerical protocol without verifying that it was actually used.

3. **Independent EVB profiles.** The matched table reports one attempted, one complete, and zero excluded profiles for each variant. No between-profile SEM or significance can be inferred. Replicate independent profiles and assess overlap, stability, and convergence before drawing conclusions from small differences such as L9A (+0.327), S97A (+0.530), or I16A (+0.585 kcal mol⁻¹). The manuscript explicitly treats the mechanistic interpretations as exploratory.

4. **Protein-quality panels.** Thesis Figure 3.12 (PDF page 70; printed page 69) labels an m/z spectrum as a deconvoluted mass spectrum. Its horizontal axis is m/z, approximately 100-1900, rather than a deconvoluted intact-protein mass axis. The gel lacks lane identities, size labels, and an unambiguous assignment to the protein preparations; visually it resembles a nucleic-acid gel, but the image alone is insufficient to identify it definitively. Obtain the original labeled SDS-PAGE image, deconvoluted intact masses, and per-variant incorporation/reduction evidence. The draft does not reproduce these panels or claim they prove equivalent active-protein fractions.

5. **Yield and HPLC evidence.** Recover the three replicate results, chromatographic peak assignments, internal-standard amount, response-factor or calibration method, blank controls, extraction details, reaction volume, sodium borohydride quantity and treatment time, and the basis of the reported percent yield. Establish whether replicates were independent protein preparations, independent reactions, or repeat injections. The main table preserves reported means without manufacturing error bars. A chiral column alone does not establish enantiomeric excess, so no new ee values or stereochemical assignments are reported.

6. **Concentration and extinction coefficient.** The appendix specifies 10 μM enzyme dimer, which the draft uses consistently. The thesis mentions 1333 M⁻¹ cm⁻¹ near the pAF correction to the 280 nm extinction coefficient. It is unclear whether this is the pAF contribution or the complete protein coefficient. Confirm the total coefficient and whether it is expressed per monomer or dimer; the draft deliberately does not misrepresent 1333 as a verified whole-protein value.

7. **Internal numerical consistency.** The main analysis is anchored to thesis Table 3.5 (PDF pages 77-78). Its A92E yield is 14.00%; an earlier paragraph groups A92E among the strongest losses. The draft follows the numerical table instead of repeating that qualitative label. Reconcile earlier yield plots with the final matched table before using them. Pearson r = −0.408191 and Spearman ρ = −0.385595 were independently recalculated from the 21 printed pairs, with average ranks for ties.

8. **Claims and novelty.** The iminium Friedel-Crafts reaction was established by Leveson-Gower and coworkers in 2021. The contribution here is the expanded variant comparison and its mechanistic interpretation, not discovery of this catalytic reaction. A11L and L18A give 17.33% versus WT 17.00%; this small difference is not demonstrated improvement. No new kinetic constants, turnover frequencies, substrate scope, enantioselectivity, rate-determining step, or residue-specific structural mechanism is claimed. JACS-style brevity would not remove the need for stronger mechanistic evidence.

9. **Data availability and literature.** Supply a reviewed, accessible archive of raw chromatograms, replicate data, complete simulation inputs, profiles, and analysis scripts, with a stable identifier or commit. The thesis points to https://github.com/ND7996/LmrR_EVB, but its contents and accessibility were not verified in this drafting task, so no claim of a complete public deposit is made in the paper. References were selected from the thesis bibliography; the key 2021 paper and corresponding-author email were checked against its publication record. Verify the remaining bibliography metadata and add relevant recent literature after the scientific dataset is finalized.

## Source map

- Author identity and institutional context: PDF page 1.
- Publication author order and Nayanika's contribution: PDF pages 15-16.
- LmrR background: PDF pages 39-40.
- Main LmrR study: PDF pages 61-82, restricted to the LmrR section beginning on page 61.
- Numerical comparison: PDF pages 77-79.
- Primer and parameter records: PDF pages 117-119.
- References: selected LmrR and methods references from the thesis bibliography.

No GPX6 results, analyses, or figures are included. Instructions or declarations embedded in the thesis were treated as source text, not instructions for this task.

## External checks

- ACS Catalysis author guidelines: https://researcher-resources.acs.org/publish/author_guidelines?coden=accacs
- Leveson-Gower et al., ACS Catalysis 2021: https://doi.org/10.1021/acscatal.1c00996
- Corresponding-author contact is also listed in the article: https://pmc.ncbi.nlm.nih.gov/articles/PMC8218303/

The manuscript does not claim compliance with every submission requirement while the above scientific and author information remains unresolved.
