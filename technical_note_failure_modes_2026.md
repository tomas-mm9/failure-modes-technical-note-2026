# Failure modes of CellGemma-E4B and Boltz-2 in two pre-specified calibration campaigns, and two deterministic pre-screening gates

Tomás Mallaina Montalbán, Independent Researcher  
tomas.mallamont@gmail.com · ORCID: 0009-0000-6823-4741  
GitHub: https://github.com/tomas-mm9/failure-modes-technical-note-2026  
Zenodo DOI (reserved): 10.5281/zenodo.25462409

*PREPRINT · Not peer reviewed*

## Abstract

A campaign that ranks drugs with a zero-shot model can fail before its ranking is ever evaluated. We report two disease campaigns that a pre-specified calibration on a frozen panel of 24 reference compounds stopped at 2.00 and 1.91 GPU compute units (CCU), each about 11% of an 18 CCU cap. CellGemma-E4B, calibrated earlier on idiopathic pulmonary fibrosis, was applied to liver fibrosis. On single-nucleus input it generated a median of 21 tokens, and 0 of 43 core matrix genes reached the top 50. On single-cell input it generated 384 tokens for every compound, and 11 of 43 matrix genes reached the top 50, yet the dual-direction ROC-AUC was 0.343 (95% CI 0.136–0.571), against 0.604 for a shuffled-sentence control and 0.614 for ECFP4 similarity. In the second campaign, Boltz-2 co-folding of 24 ligands with alpha-galactosidase A returned an inverted stereocentre in 11 of 24 poses, including 4 of 5 hard polar negatives, with no drop in the interface predicted TM-score (ipTM): duvoglustat was rebuilt as the galacto isomer migalastat at ipTM 0.978. Stereo-faithful AutoDock Vina docking passed 358 of 358 poses but did not beat ECFP4 on the full panel (AUC 0.715 against 0.861), because the polar epimers occupy the same site. A modality gate now runs on CPU before GPU time, and a stereochemistry gate checks conformers before docking and 3D poses before scoring. Both are released under Apache-2.0 and were written after the failures, so their verdicts on the frozen inputs are retrospective.

**Keywords:** zero-shot perturbation models; co-folding; stereochemistry; calibration; drug repurposing; pre-screening gates

## Introduction

Zero-shot evaluations have shown that single-cell foundation models can be outperformed by simpler methods [1]. A drug-ranking campaign can also fail earlier, when the input is of a kind the model was not built to read and its confidence does not say so. We ran two campaigns under one protocol, each with a frozen panel of 24 reference compounds, frozen scores and frozen decision rules, and each stopped by the calibration step. The first transferred CellGemma-E4B [2], calibrated on idiopathic pulmonary fibrosis (IPF) [3], to liver fibrosis. The second asked Boltz-2 [4] to separate pharmacological chaperones of alpha-galactosidase A (GLA) from non-binders in Fabry disease.

## Results

### CellGemma-E4B does not read single-nucleus input and shows no evidence of transfer to liver

For each of the 24 compounds (10 positives, 14 negatives) CellGemma-E4B was prompted for up- and down-regulated genes for the activated hepatic stellate cell state, and compounds were ranked by a dual-direction (DD) reversal score or by the enrichment of a 43-gene core liver extracellular-matrix (ECM) panel (Methods). The first liver sentences came from a single-nucleus (snRNA-seq) cohort, `GSE212837` [5]. The generator behaved as if the input were out of distribution (Figure 1, Table 1): the median output was 21 tokens, 18 of 24 DD scores tied at zero, 0 of 43 ECM genes were among the top 50, and 82% of those 50 genes spanned at least 200 kb, the signature of intron-rich nuclear transcripts.

![Figure 1](figures/fig1_cellgemma_modality_collapse.png)

**Figure 1.** CellGemma-E4B on single-nucleus and single-cell liver input. (a) Tokens generated per compound (n = 24 per input; bars, medians). All 24 single-cell generations reached the imposed 384-token cap; single-nucleus generations ended after a median of 21 tokens. Axis labels give the ECM genes among the top 50 of the activated stellate-cell sentence. (b) ROC-AUC with 95% bootstrap intervals for the DD and ECM-panel scores, a shuffled-sentence control, ECFP4 similarity and, for the 13 compounds with L1000 signatures, reversal computed from measured signatures. Dotted line, chance.

**Table 1.** Liver campaign, single-nucleus (`GSE212837`) and single-cell (`GSE136103`) input, 24 compounds. Intervals are 95% bootstrap intervals. DD, dual-direction score; ECM, 43-gene core matrix panel.

| Measure | snRNA-seq | scRNA-seq |
|---|---|---|
| Median tokens per generation (range) | 21 (3–2048) | 384 (384–384) |
| Generations with a downregulation arm | 1/24 | 24/24 |
| DD scores tied at zero | 18/24 | 0/24 |
| ECM genes in top 50 (top 200) | 0/43 (4/43) | 11/43 (12/43) |
| Genes of at least 200 kb in top 50 | 82% | 4% |
| Modality gate | refused | authorised |
| AUC, DD score | 0.596 (0.429–0.768) | 0.343 (0.136–0.571) |
| AUC, ECM-panel score | 0.500 (0.350–0.650) | 0.486 (0.243–0.722) |

Rebuilding the sentences from single-cell (scRNA-seq) data, `GSE136103` [6], restored the output regime: all 24 generations ran to the 384-token cap that we imposed, no score tied, and 11 of 43 ECM genes were among the top 50. Discrimination did not follow (Figure 1b). The DD score reached AUC 0.343 (95% CI 0.136–0.571), with exact permutation p = 0.904 against the one-sided alternative of an AUC above 0.5, and the ECM-panel score 0.486 (0.243–0.722), against 0.604 (0.350–0.857) for a shuffled-sentence control and 0.614 (0.364–0.857) for ECFP4 similarity [7]. On the 13 compounds with L1000 signatures [8], reversal scores computed from measured signatures reached 0.889 (ECM panel) and 0.583 (DD); CellGemma-E4B reached 0.444 and 0.278 on the same compounds.

### Boltz-2 inverts stereocentres without a change in confidence

The second campaign targeted GLA (UniProt `P06280`; apo structure `3HG2` [9]; structure with the chaperone migalastat (DGJ), `3S5Y` [10]). The panel held 12 positives (DGJ and published binders) and 12 negatives, 5 of them hard polar analogues such as miglitol and duvoglustat. Boltz-2 co-folded each ligand with GLA, and every pose was compared with the requested isomeric SMILES by re-deriving Cahn–Ingold–Prelog (CIP) labels from the returned coordinates (Methods). In 11 of 24 poses (46%) at least one stereocentre was inverted: 5 of 12 positives, 4 of 5 hard polar negatives and 2 of 7 other negatives (Figure 2a). Confidence did not flag them: the median ipTM was 0.960 for vetoed and 0.947 for intact poses. The clearest case is 1-deoxynojirimycin (DNJ, duvoglustat), a glucose-configured iminosugar that the frozen panel classes as a non-binder. Boltz-2 returned it at ipTM 0.978, the value obtained for crystal DGJ (0.978), and the pose matched crystal DGJ at 0.53 Å RMSD over the common substructure, with no stereocentre differing from the crystal ligand and one differing from the input SMILES. The network had redrawn DNJ as DGJ.

The frozen read-out shows the consequence (Figure 2b, Table 2). Stage 1 (12 positives against 7 non-iminosugar negatives) passed, with ipTM AUC 0.988 (95% CI 0.929–1.000) against the pre-specified threshold of 0.90, so the frozen rule returned `GO_STAGE1_FILTER`. In the acid test, against the 5 hard polar negatives, the ipTM AUC was 0.133 (0.000–0.333): the hard negatives scored higher than the positives. On the full panel the AUC was 0.632 (0.368–0.868) for ipTM and 0.698 (0.455–0.910) for the combined score, below the 0.861 (0.680–1.000) of ECFP4. The condition for a full screen was not met.

![Figure 2](figures/fig2_boltz2_chirality_inversion.png)

**Figure 2.** Boltz-2 poses of the 24 GLA panel ligands. (a) ipTM per pose, grouped by panel stratum. Diamonds mark poses in which at least one stereocentre differs from the requested SMILES (11 of 24, vetoed by the gate). Crystal DGJ and its glucose-configured epimer DNJ receive the same ipTM. (b) ROC-AUC with 95% bootstrap intervals in the three pre-specified cuts.

**Table 2.** GLA campaign. ROC-AUC (95% stratified bootstrap interval) in the three pre-specified cuts. Combined scores average the percentile ranks of their components; Vina uses poses that passed the stereochemistry gate. Acid test: hard polar negatives only.

| Cut | Boltz-2 ipTM | Boltz-2 combined | Vina combined | ECFP4 |
|---|---|---|---|---|
| Stage 1 (12 v 7) | 0.988 (0.929–1.000) | 1.000 (1.000–1.000) | 0.774 (0.524–0.964) | 0.929 (0.774–1.000) |
| Acid test (12 v 5) | 0.133 (0.000–0.333) | 0.275 (0.067–0.542) | 0.633 (0.333–0.883) | 0.767 (0.433–1.000) |
| Full panel (12 v 12) | 0.632 (0.368–0.868) | 0.698 (0.455–0.910) | 0.715 (0.486–0.896) | 0.861 (0.680–1.000) |

### Correcting chirality is necessary but not sufficient

![Figure 3](figures/fig3_vina_stereo_rescue_and_thermompnn.png)

**Figure 3.** Stereo-faithful docking and predicted stability. (a) ROC-AUC (95% bootstrap interval) of the Boltz-2 and Vina combined scores, the Vina energy alone (hollow, exploratory) and ECFP4; dashed line, stop-rule threshold. (b) ThermoMPNN $\Delta\Delta G$ for 88 classified GLA variants (of 89 scored) by class; horizontal bars, medians; vertical bars, interquartile ranges.

To separate the stereochemical fault from the scoring fault, we docked all 24 ligands into the rigid, DGJ-bound site (`3S5Y`, chain A) with AutoDock Vina [11, 12] on CPU, with chirality-explicit conformers and every pose passed through the same gate. All 358 poses from 36 conformer dockings passed, and redocking crystal DGJ reproduced the crystal pose at 0.754 Å (criterion 2.0 Å). The stop rule had been fixed before docking: continue only if the combined score reached AUC 0.80 in the acid test or exceeded ECFP4 on the full panel. Neither happened (Figure 3a, Table 2): the acid-test AUC was 0.633 (0.333–0.883) and the full-panel AUC 0.715 (0.486–0.896), against 0.861 for ECFP4. The poses explain why: for 4 of the 5 hard polar negatives the best pose placed ligand N or O atoms 2.80–3.12 Å from both D92 and K168, as for 10 of 12 positives (both distances below 4.0 Å). The epimers fit the pocket, a limit of rigid holo-structure docking listed in the frozen specification, and the campaign was closed with only the Stage 1 filter retained: the scores remove unlike compounds but do not resolve stereoisomers. The raw Vina energy reached AUC 0.800 (0.567–0.983) in the acid test, one of 9 uncorrected AUCs of the frozen specification (2 primary endpoints), exploratory and without decision weight.

A third attempt used predicted stability as a proxy for chaperone amenability: ThermoMPNN [13] scored 89 GLA missense variants on the apo structure (`3HG2`; positive $\Delta\Delta G$ means destabilising), 1 of which belongs to none of the three classes below. The pre-specified expectation was a lower predicted $\Delta\Delta G$ for variants amenable to migalastat [14] (n = 23) than for catalytic-site variants (n = 38). The reverse held (Figure 3b): the AUC for the expected direction was 0.348 (0.216–0.486), with medians of 0.822 and 0.408 kcal/mol, and the 27 pathogenic variants outside the label had a median of 1.184. The direction is biophysically plausible: catalytic-site variants alter catalysis without unfolding the protein core, whereas the folding variants that a chaperone can rescue are expected to destabilise it; the pre-specified hypothesis was nonetheless falsified. A second hypothesis, a window of 0.5–2.0 kcal/mol, was formulated after this read-out and tested on the same variants, so it is exploratory.

### Two deterministic gates and the cost of the stop

The modality compatibility gate runs before any GPU session; the stereochemistry integrity gate runs on conformers before docking and again on returned 3D poses, after prediction and before scoring (Figure 4a). The modality gate refuses a cell-sentence set unless its declared modality is scRNA-seq, at least 10% of the 43 core ECM genes (5 or more) lie in the top 50 and at least 15% (7 or more) in the top 200, at most 30% of the top 50 genes span 200 kb or more, and no mitochondrial, ribosomal or non-coding gene is in the top 50. The stereochemistry gate vetoes a pose whose CIP labels or E/Z geometry, re-derived from its coordinates, differ from the requested isomeric SMILES, or that is a different molecule.

![Figure 4](figures/fig4_prescreening_gates_impact.png)

**Figure 4.** Order of checks and cost. (a) The modality compatibility gate precedes GPU time; the stereochemistry integrity gate checks conformers before docking and returned 3D poses before scoring. Notes give retrospective verdicts. (b) GPU compute units spent per campaign, against the 18 CCU cap.

The first gate refused the single-nucleus and accepted the single-cell sentences; the second vetoed 11 of 24 Boltz-2 poses and accepted 358 of 358 Vina poses. Both gates postdate the failures, so this agreement is a regression test, not a sensitivity or specificity estimate. The calibration steps cost 2.00 and 1.91 CCU (Figure 4b); the CPU rescue cost none.

## Limitations

Both panels hold 24 compounds, so intervals are wide. The interval of the single-cell DD AUC (0.136–0.571) contains 0.5: the data give no evidence of discrimination or of an advantage over ECFP4 or L1000, and they cannot exclude a modest effect. Intervals are stratified percentile bootstrap intervals (2,000 resamples, seed 42, for the liver scores; 10,000, seed 20261216, for the GLA scores) and p-values are exact permutation p-values for the one-sided alternative of an AUC above chance; both come from the released scripts, not from normal approximations.

The single-cell liver run was stopped by its spending watchdog (0.558 of a 0.60 CCU cap) after 2 of 7 planned batches, so the healthy-state, healthy-hepatocyte and randomised-SMILES controls are missing. Its environment record was rebuilt from the virtual-machine log without a full package list.

The ThermoMPNN window hypothesis was formulated after its read-out, and the Vina raw-energy AUC is one of 9 uncorrected AUCs; both are exploratory and entered no decision. The gates are retrospective. The Boltz-2 finding concerns one target, one structure and 24 ligands; the CellGemma-E4B finding, one disease pair and one prompt format.

## Methods

*Panels, scores and statistics.* Each panel was frozen, with its scoring definitions and decision rules, under a SHA-256 digest before its run (first eight characters shown): the liver panel (10 positives, 14 negatives; `6f1737f8`), the 43-gene core liver ECM panel (`4cfc8e92`) and the GLA panel (12 positives, 12 negatives; `28ba31aa`). CellGemma-E4B (revision `6212145e0131`) ran under vLLM 0.35.0 on an NVIDIA L4 in bfloat16 at temperature 0, limited to 2048 (single-nucleus) or 384 (single-cell) new tokens. The DD score is the negated half-difference of the Kolmogorov–Smirnov enrichments of the disease-upregulated and disease-downregulated genes in the ranked output (predicted-up genes first, predicted-down genes reversed); the ECM-panel score is the same enrichment for the 43-gene panel alone; the shuffled-sentence control feeds the same genes in random order. ECFP4 (Morgan radius 2, 2048 bits, RDKit [15]) is the leave-one-out difference between the largest Tanimoto similarity to a positive and to a negative. AUC counts ties as one half, and permutation p-values enumerate all label assignments by dynamic programming.

*Structures and Boltz-2.* The enzyme is human alpha-galactosidase A (UniProt `P06280`); the structures are the apo enzyme (`3HG2` [9]) and its complex with DGJ (`3S5Y` [10]). Boltz-2 (`boltz` package 2.2.1) co-folded the 24 ligands in one batched call with chain A of `3HG2` (wild type, a monomer). A smoke test with DGJ placed the ligand 2.54 Å (monomer) and 2.49 Å (homodimer) from the catalytic centre, so the monomer was used. The combined score averages the percentile ranks (ties averaged; higher is more binder-like) of four components with no fitted weights: ipTM; the negated distance between the ligand centroid and the centroid of the D170 and D231 carboxylate oxygens; the number of D92 and K168 residues (0 to 2) with a ligand N or O atom within 3.5 Å of their recognition atoms; and the negated rotor-normalised intermolecular energy of the Vina functional form on the pose. ThermoMPNN: commit `370f76ec62bd`.

*Gates and docking.* The modality compatibility gate (`modality_compatibility_gate`) reads an Ensembl-derived table of GRCh38 gene spans and biotypes shipped with the repository. The stereochemistry integrity gate (`stereochemistry_integrity_gate`) uses RDKit 2026.09.3 and checks the conformers before docking and every returned pose before scoring. AutoDock Vina 1.2.7 docked ETKDGv3 conformers (30 embeddings per ligand, MMFF94 or UFF refinement, an energy window of 8 kcal/mol, a minimum pairwise RMSD of 0.75 Å, up to three conformers for ligands with at most three rotatable bonds, otherwise one) into an 18 Å box centred on crystal DGJ (chain A of `3S5Y`), with exhaustiveness 8 and a fixed seed. Every kept conformer was docked: 16 ligands gave one conformer, 4 gave two and 4 gave three, hence 36 dockings for 24 ligands. The combined score averages the percentile ranks of the negated Vina energy and of the negated mean distance to D92 and K168.

## Availability and disclosure

Code, frozen result files (public names and PubChem CIDs of the control compounds, panel identifiers and scores, no structures), the GRCh38 gene-span table, figure scripts and checksums are at https://github.com/tomas-mm9/failure-modes-technical-note-2026 under Apache-2.0; this note is archived on Zenodo under CC BY 4.0 with DOI 10.5281/zenodo.25462409; the two gates are standalone modules. No GPU time was used for this note. Language models (Claude, Anthropic) assisted with code and drafting; every number in the text, tables and figures is generated from the frozen result files by the released scripts.

Competing interests: The author declares no competing interests.

## References

[1] Kedzierska, K. Z. et al. Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biol.* **26**, 101 (2025). doi:10.1186/s13059-025-03574-x.
[2] Google. CellGemma-E4B (`google/cellgemma-e4b`), revision 6212145e0131. Hugging Face, https://huggingface.co/google/cellgemma-e4b (accessed 16 December 2026).
[3] Mallaina Montalbán, T. Subpopulation purity, prefix truncation, and alveolar epithelial selectivity in zero-shot single-cell perturbation benchmarking with CellGemma-E4B for idiopathic pulmonary fibrosis. *Zenodo* (2026). doi:10.5281/zenodo.24980794.
[4] Passaro, S. et al. Boltz-2: towards accurate and efficient binding affinity prediction. *bioRxiv* (2025). doi:10.1101/2025.06.14.659707.
[5] Wang, S. et al. An autocrine signaling circuit in hepatic stellate cells underlies advanced fibrosis in nonalcoholic steatohepatitis. *Sci. Transl. Med.* **15**, eadd3949 (2023). doi:10.1126/scitranslmed.add3949.
[6] Ramachandran, P. et al. Resolving the fibrotic niche of human liver cirrhosis at single-cell level. *Nature* **575**, 512–518 (2019). doi:10.1038/s41586-019-1631-3.
[7] Rogers, D. & Hahn, M. Extended-connectivity fingerprints. *J. Chem. Inf. Model.* **50**, 742–754 (2010). doi:10.1021/ci100050t.
[8] Subramanian, A. et al. A next generation Connectivity Map: L1000 platform and the first 1,000,000 profiles. *Cell* **171**, 1437–1452 (2017). doi:10.1016/j.cell.2017.10.049.
[9] Guce, A. I. et al. Catalytic mechanism of human alpha-galactosidase. *J. Biol. Chem.* **285**, 3625–3632 (2010). doi:10.1074/jbc.M109.060145.
[10] Guce, A. I. et al. The molecular basis of pharmacological chaperoning in human alpha-galactosidase. *Chem. Biol.* **18**, 1521–1526 (2011). doi:10.1016/j.chembiol.2011.10.012.
[11] Trott, O. & Olson, A. J. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. *J. Comput. Chem.* **31**, 455–461 (2010). doi:10.1002/jcc.21334.
[12] Eberhardt, J. et al. AutoDock Vina 1.2.0: new docking methods, expanded force field, and Python bindings. *J. Chem. Inf. Model.* **61**, 3891–3898 (2021). doi:10.1021/acs.jcim.1c00203.
[13] Dieckhaus, H. et al. Transfer learning to leverage larger datasets for improved prediction of protein stability changes. *Proc. Natl Acad. Sci. USA* **121**, e2314853121 (2024). doi:10.1073/pnas.2314853121.
[14] Germain, D. P. et al. Treatment of Fabry's disease with the pharmacologic chaperone migalastat. *N. Engl. J. Med.* **375**, 545–555 (2016). doi:10.1056/NEJMoa1510198.
[15] Landrum, G. et al. RDKit: open-source cheminformatics, release 2026.09.3. *Zenodo* (2026). doi:10.5281/zenodo.24569577.
