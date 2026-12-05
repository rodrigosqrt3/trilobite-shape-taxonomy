# Trilobite cephala (TriloMorph) -- analysis notes

Data: `../trilomorph-main/` (TriloMorph). Scripts run in order 01 -> 06 (R 4.6, geomorph/StereoMorph installed).

| script | what it does |
|---|---|
| 01_load.R | reads yaml + landmarks, fits them to the template (16 LM + 72 semilandmarks) -> `ldks.rds` (277 cephala out of 334) |
| 03_pbdb_labels.R | looks up the order/family of each genus in the PBDB (genus names only) -> `pbdb_taxonomy.csv` (238/263 resolved) |
| 04_align.R | GPA with sliding semilandmarks, age (Ma, ICS midpoint), logCS in mm -> `aligned.rds` |
| 05_analysis.R | variance partitioning, order LDA (LOO + permutation), morphological clock (RF) |
| 06_figures.R | leave-reference-out robustness + `fig/` |

## Data facts
- 1 specimen per genus (263 genera in 277 cephala): genus-level classification and estimation of intrageneric variation are not possible.
- No family/order column in the yaml: labels come from the PBDB (independent of shape -> no circularity).
- Orders: Phacopida 115, Proetida 63, Olenida 43, Corynexochida 10, Odontopleurida 9, Asaphida 8, Lichida 4. 25 without an order.
- Environment (carbonate/siliciclastic) has 176 NA: unusable. Age: 274 ok. Lat/lon: 255 ok (these are CURRENT coordinates, not paleocoordinates).
- 11 cephala without scale (logCS NA).

## Results (round 1)
- Procrustes ANOVA: order R2=0.28; age R2=0.077 (only 0.020 beyond order); size 0.012.
- Order LDA (LOO, equal priors, k=25 PCs): acc 0.89, balanced 0.76 (0.83 with k=8); permutation null 0.16 (p<0.003).
- Morphological clock (RF, 20 PCs): R2 0.54 (random CV), 0.44 (leave-parent-out), 0.52 (leave-reference-out).
  Within order: Phacopida 0.27 (0.24 leave-ref), Proetida 0.36 (0.29), Olenida ~0 (range only 42 Ma).

## Caveats
- RF shrinks toward the mean: "anachronisms" (age-prediction residuals) are inflated at the extremes; correct for this before interpreting.
- Ages are stage midpoints (uncertainty of up to ~10-15 Ma); generic "Devonian" = NA.
- The horseshoe pattern in PC1 x PC2 may be an arch effect; check with another ordination (PCoA/UMAP).

## Round 2: taxodist + evolutionary trend (scripts `07_taxodist_test.R` to `11_trend_within.R`)
- taxodist sources for trilobites: NCBI 1/30 resolved (useless); Open Tree 21/30, only 3 distance values; Taxonomicon 224/237 but the lineage is flat below Trilobita (81% of pairs tie at 0.04); PBDB `all_parents` via `taxo_from_lineages()`: 233/237, order>suborder>superfamily>family. We use the PBDB.
- The Taxonomicon and the PBDB disagree (e.g. Olenus = Ptychopariidae vs Olenida/Olenidae) -> see `lineages.rds`.
- Mantel (245 spec.): shape~taxonomy r=0.44 (p=.001); shape~age r=0.18; shape~age | taxonomy r=0.004 (p=.45).
- Within order, the "trend" (age R2 4-7%) does NOT survive controlling for family: Phacopida age R2|family=0.007 (p=.35), Proetida 0.018 (p=.25); partial Mantel likewise. => no evidence of a directional trend within lineages; the age signal is the ordering of families in time.
- (Cosine between trend vectors Phacopida x Proetida 0.43, p=.048, different regions: glabella 31% vs 5%) -- irrelevant now, since the trend itself is not supported.
- Consequence: the "morphological clock" of round 1 is taxonomic, not temporal.

## Round 3: where a classifier is worthwhile (scripts `12_benchmark.R` to `16_learning_curve.R`)
- Benchmark (stratified 5-fold CV x3, LDA with k PCs chosen in inner CV; ridge, SVM, RF, kNN, ensemble; features PC30 / +size / regional / PC30+regional). bacc: ORDER 0.82 (6 classes), FAMILY 0.73 (12 classes), family|Phacopida 0.74 (7), family|Proetida 0.65 (3), PERIOD 0.67 (5).
- Simple LDA ~ ensemble; RF/SVM worse (small n); features within the spread between repetitions (0.02-0.06). Changing model/features is NOT the lever. (Picking the best of 4 feature sets x 6 models on the same CV gives ~+0.02 of optimism.)
- Selective classification (out-of-sample prob., ensemble): ORDER acc 0.92 -> 1.00 at 70% coverage; FAMILY acc 0.82 -> 0.94 (60% cov.) -> 0.97 (50%). Probabilities slightly UNDERconfident (acc > conf in the middle bins).
- Error severity (taxodist, PBDB lineages at family level): 67% of family errors fall in the SAME order vs 19% [8-31%] if errors were random; mean error distance 0.109 vs null 0.120 (p<.001). Within Phacopida it does not separate from the null (p=.08, expected: same order).
- Learning curve (LDA 12 PCs): order 0.74 (n=40) -> 0.83 (n=198); family 0.63 (n=35) -> 0.72 (n=174); still rising, not saturated.
- Pygidium: 168 in the metadata, 108 read, only 57 pass the template (42 without the 3 curves), only 21 with both cephalon AND pygidium -> combined classifier not feasible today (no family with >=6 paired specimens).
- Caveat: PBDB families were defined largely by cephalon characters; predicting family from cephalon shape recovers part of the taxonomic criterion (not circular with respect to shape, but not independent proof of the "reality" of the clade).

## Round 4: applications (scripts `00_models.R`, `17_applications.R` to `21_odonto_robustness.R`)
- `00_models.R`: shared functions (ensemble LDA+ridge+SVM+RF, OOF probabilities).
- OOF (5x5-fold, ensemble): order acc 0.927, family 0.816.
- **25 specimens without an order in the PBDB** -> `predictions_unlabeled.csv`. 16 with p_order>=0.8 and inside the distribution (Mahalanobis PC12 <= P95 of the labeled specimens). Almost all the "-ops" genera -> Phacopida; Russian Cambrian ones -> Olenida; Richterella, Priobole -> Proetida. Uncertain: Parakainella (0.34), Hunanolenus (0.46), Claycreekia (0.58); Nikarivshanus outside the distribution. The only possible classes are the 6 modeled orders (no Agnostida etc.): a prediction is only valid if the genus belongs to one of them.
- **Outliers** -> `family_outliers.csv` (OOF probability of the specimen's own family is low): Bouleia, Xiphogonium, Colombianaspis, Denemarkia, Ameura, Huntoniatonia... Small/heterogeneous families; these are candidates to check, NOT reclassifications.
- **Taxonomicon (taxodist)**: with within="Animalia", homonyms ended up as Orthoptera/Cingulata. Redone with within="Trilobita": 207 resolved (6 ambiguous, 24 unresolved); 96.4% of pairs tie at 0.04 (not 81%). It informs the order for only 63/237 genera and the family for 25. Agreement with the PBDB where it is informative: order 84%, family 84%. Main disagreement: 8 Odontopleurida (PBDB) = Lichida (Tax.): Leonaspis, Dudleyaspis, Radiaspis, Dicranurus, Primaspis, Ceratocephala, Koneprusia, Kettneraspis.
- **Arbitration by shape (Odontopleurida x Lichida): INCONCLUSIVE.** The naive test (means, ProcD R2=.24 p=.01, cohesion ratio p=.0015) is misleading: the 4 Lichida are heterogeneous. Hard test: the disputed genera are NOT closer to the Lichida than 8 random genera (p=.89; controlling for age 380-440 Ma p=.97) -> shape does not support "Odontopleurida within Lichida"; but Ceratarges and Ohleum have disputed genera as their nearest neighbors (partial mixing). n(Lichida)=4. The nearest neighbor of 7/8 disputed genera is a Cambrian Olenida (a hint of convergence, not tested).
- Figures: fig5_predictions, fig6_coverage_accuracy, fig7_odonto_lichida (title cut off, needs adjusting).

## Round 5: literature and data feasibility (script `23_region_signal.R`)
- **Closest literature:** Drage & Pates 2024, Commun. Biol. 7:1490 (doi:10.1038/s42003-024-07221-2; PMC11557869; data and code at osf.io/vz9a5): 983 cephalon outlines (Fourier), ~520 species, Cambrian-Permian; LDA with cross-validation; they conclude that, except for Harpida and Cambrian/Ordovician, order and period are NOT robustly predicted; no phylogenetic or taxonomic-distance information (taxonomy used only as a label). Read via partial abstract -- check the numbers in the paper.
- 2025 preprint from the (probably) same group: "Hierarchical importance of factors impacting trilobite cephalic disparity", bioRxiv 10.1101/2025.07.08.663686 -- I could NOT read it (403). It may overlap with the variance partitioning done here.
- **Tension with the results here** (order bacc 0.82): region test (LDA+ridge, regional PCs, 4x5-fold, sd~0.02): ORDER all 0.80; fixed points 0.70; glabella+suture 0.68; glabella 0.67; OUTLINE (ant.+post.) 0.63; suture alone 0.50. FAMILY all 0.66; glabella+suture 0.64; outline+LM 0.63; glabella 0.57; outline 0.52; suture 0.40. => internal structures (glabella, landmarks) carry as much signal as the outline or more; outline alone drops to 0.63/0.52. Consistent with D&P if the difference comes from the data type. Caveats: my "outline" = anterior + posterior margins (not a full Fourier outline), 6 orders here vs ~12 there, so the comparison is not identical.
- **PBDB (verified via API):** 4,135 Trilobita genus records; 14,085 taxa of all ranks under Trilobita in a single query (with parent_no -> full hierarchy); 57,063 occurrences with paleocoordinates (GPlates), order/family/genus, interval and Ma. Occurrences by period: Cambrian ~18.7 thousand; Ordovician ~24.8 thousand; Silurian ~5.2 thousand; Devonian ~6.3 thousand; Carboniferous+Permian ~2.1 thousand. Some genera link directly to the class (no order). TriloMorph covers 263 of ~4,135 genera (~6%).
- Other references found (snippets, to be checked): Krug & Patzkowsky (phylogenetic clustering of extinctions in brachiopods, taxonomy as a proxy; PMC4682825); Clarke & Warwick 1998; Clarke, Somerfield & Chapman 2006 (doi:10.1016/j.jembe.2005.12.017; PRIMER warns that Gamma+ depends on sampling effort); Bault et al. 2022 (disparity, Devonian of N. Africa); Suarez Perez & Esteve Serrano 2021; Cambrian provincialism (Paleobiology 2022); Avalonia/paleogeography with trilobites and brachiopods (Paleobiology).

## Next steps
1. Modularity/integration: glabella vs periphery (modularity.test) by order and by period.
2. "Mimicry/convergence": misclassified genera with high probability of another order (LOO posteriors in `classif.rds`).
3. Disparity (sum of variances) by period with rarefaction; relate to the directional trend within order (fig4).
4. Resolve by hand the 25 genera without an order in the PBDB, if it matters.

## Round 6 -- reading the PDFs, representativeness and selectivity (scripts `24_pbdb_download.R` to `30_selectivity_figures.R`)
- Drage & Pates 2024 (read): 983 outlines (386 from Suarez & Esteve 2021 + 597 new), EFA/Momocs, order from the Adrain 2011 classification, period from Jell & Adrain. **LDA and comparisons use only PC1-PC2** (62.5% + 24%; PC3=4.2% discarded as noise). The LDA "cross-validation" is not detailed. No phylogenetic information or taxonomic distance. They conclude: only Harpida is predicted; Lichida-Odontopleurida and Redlichiida-Olenida have nearly identical mean outlines.
- Test on TriloMorph (`29_few_pcs.R`): order bacc 0.47 with 2 PCs -> 0.84 with 10 PCs (chance 0.17). Explains a good part of the tension.
- Clarke et al. 2006 (read): Gamma+ = mean of the distances from each taxon to the CLOSEST RELATIVE in the other sample (not the mean of all pairs). Gamma+ reduces to Sorensen when the hierarchy is flat.
- Full PBDB (`24_pbdb_download.R`/`25_pbdb_prepare.R`): 14,005 valid taxa (4,102 genera), 55 thousand occurrences; 28.5 thousand with a single stage (tolerance 1 Ma; Pridoli inserted manually because the PBDB scale has no stages in it). 2,151 genera with FAD/LAD in stages.
- `27_representativeness_selectivity.R`: validation of my NRI against taxo_ses (2.87 = 2.87). A: TriloMorph is not representative in the Jiangshanian/Stage 10/Tremadocian (NRI +9/+10/+4). B: NRI of the victims p<0.01 in 9/28 boundaries (free) and 11/28 (cond. on order). Hirnantian, Frasnian, Stage 10 never clustered. C: morphological displacement only in the Famennian (z=5) and it disappears when conditioning on order (11 of 13 victims Phacopida; 7 survivors Proetida).
- `28_selectivity_robustness.R`: robustness. path and reciprocal only partly agree (reciprocal weights deep splits). >=3 occurrences: same pattern.
- Literature found by search: Krug & Patzkowsky 2015 (PLoS ONE 10(12): e0144354; read in full): brachiopod genera, RCL index with family (and superfamily) membership as a proxy for phylogeny, ~10 Myr bins; extinctions weakly clustered/random in the Ordovician (including the Late Ordovician mass extinction), strongly clustered in the Silurian-Devonian. Finnegan et al. (Paleobiology): LOME selective on geography/depth, not on taxon -- title/DOI NOT verified, not cited in the README. I did not find any work on taxonomic selectivity (NRI/Delta+) in trilobites; absence not proven.
- Pending: monographer/locality artifact for clustering below family; replicate with Drage & Pates data (MOESM4 in `bibliografia/`); biogeography (Gamma+); bioRxiv preprint 10.1101/2025.07.08.663686 not read and not confirmed.

## Round 7 -- Signor-Lipps correction with EDE (script `31_ede_correction.R`)
- EDE 0.3.0 (CRAN) has strauss1989() and sighting_data(); solow1996() only in the development version (0.5.0, D:\Projetos\EDE). Finds = distinct collection ages (interval <=5 Ma, midpoint), time = -Ma. Checked by hand: z=9,y=1,n=5 -> 11 and 17.92.
- Few genera with >=5 distinct horizons (224; 298 with >=4; 460 with >=3; of 1,782 with some well-dated horizon). Estimated extinction ~2.4-2.6 Ma after the last record; 64-73% change stage.
- Testable boundaries (>=8 victims and pool>=20): 4 (n>=5), 8 (n>=4), 12 (n>=3). Katian: NRI cond. on order obs 4.1 -> est 3.1-3.4 (p<=0.002). Hirnantian: -1.4 -> -0.9 (n>=3), never clustered. Sandbian: est 5.4/3.7/1.7. Correlation of observed x estimated NRI drops from 0.95 (4 boundaries) to 0.32 (12 boundaries). Neither confirms nor refutes clustering in the rest of the series (no power). Emsian: no observed victims in the well-dated subset (0), only 14-19 appear after the correction -> subset biased toward well-sampled genera.
- Pending: use solow1996() (dev version) to test whether the victims of a boundary share a common endpoint (pulse vs gradual); use Bayes (strauss1989_bayes) with prior_range.

## Round 8 -- Solow 1996 with EDE 0.5.0 (scripts `32_solow_pulse.R` and `33_solow_families.R`)
- EDE dev (0.5.0, D:\Projetos\EDE) installed locally via install.packages(repos=NULL, type="source"); the seymour_ammonites example runs (p=0.20).
- `32_solow_pulse.R`: victims by stage (observed LAD, >=3 horizons, >=5 victims): 23 stages, only the Darriwilian rejects (p=0.04); p~1 in half of them -> selection artifact (I grouped by the variable being tested). Simulation: size ~0.03-0.08 under a pulse; power vs gradual within the stage 0.9-1.0 in Guzhangian/Stage 10/Darriwilian/Sandbian/Katian, 0.57-0.76 in Drumian/Wuliuan/Paibian/Tremadocian/Hirnantian/Frasnian, <0.3 in the rest. Control with 3 neighboring stages rejects at 0.8-1.0 in the same stages. Do NOT use as evidence for a pulse.
- `33_solow_families.R`: a priori grouping by family (>=5 genera, >=3 horizons): 23/29 reject a common point (power>=0.8 in all). Do not reject: Alokistocaridae, Proasaphiscidae, Solenopleuridae, Ceratopygidae, Dimeropygidae, Cyclopygidae (power 0.07-0.92). Cyclopygidae (pelagic) and Dimeropygidae end near the Katian-Hirnantian; not related to the literature (Chatterton & Speyer) -- not verified.
- Valid idea pending: a clade with an a priori hypothesis of simultaneous extinction (e.g. pelagic/deep-water families in the Hirnantian) + strauss1989_bayes().
