# Cephalon shape and taxonomic classification in trilobites

Geometric morphometric analysis of trilobite cephala from the [TriloMorph](https://github.com/balsedie/trilomorph) database, combined with taxonomic distances computed with the R package [taxodist](https://github.com/rodrigosqrt3/taxodist) and, for extinction dates, the R package [EDE](https://CRAN.R-project.org/package=EDE). All analyses are implemented in R.

## Abstract

Landmark and semilandmark data of 277 trilobite cephala (263 genera) were used to evaluate (i) how well cephalon shape predicts taxonomic rank (order, family), (ii) whether prediction errors are structured by taxonomic relatedness, (iii) whether the TriloMorph sample is taxonomically representative of the trilobite fossil record in the Paleobiology Database (PBDB), and (iv) whether genus extinctions are selective with respect to taxonomy and shape. Taxonomic labels were obtained from the PBDB and are therefore independent of the shape variables. Cross-validated balanced accuracy was 0.82 for order (6 classes, chance 0.17) and 0.73 for family (12 classes, chance 0.08). Of the family misclassifications, 67% fell within the correct order (19% expected under random errors; 95% CI 8–31%). The sample is taxonomically representative from the Floian to the Frasnian but not for the late Cambrian and Tremadocian. Genus last occurrences are clustered in the taxonomic hierarchy at several stage boundaries, including after conditioning on order, whereas no morphological selectivity was detected beyond the taxonomic one. A directional shape trend within orders was not supported after controlling for family.

## 1. Objective

To determine what can be inferred from landmark and semilandmark data of approximately 280 trilobite cephala when the taxonomic labels are defined independently of the shape variables. This avoids circularity arising from grouping specimens by a set of variables and then classifying them with the same variables.

## 2. Data

- **TriloMorph** (Serra et al. 2023; CC BY 4.0): 16 landmarks and 4 curves of semilandmarks (glabella, facial suture, anterior margin, posterior margin) per cephalon. Of the 334 cephala in the database, 277 conform to the template (16 landmarks and 72 semilandmarks); 11 lack a scale.
- The database contains one specimen per genus (263 genera in 277 cephala) and no family or order information. Classification at genus level is therefore not possible, and labels from another source are required.
- **Labels (order, family):** [Paleobiology Database](https://paleobiodb.org) (PBDB; CC BY 4.0), queried through its API using genus names only. Of 263 genera, 238 resolved as Trilobita and 252 specimens have an order. Specimens per order: Phacopida 115, Proetida 63, Olenida 43, Corynexochida 10, Odontopleurida 9, Asaphida 8, Lichida 4.
- **Ages:** midpoints (Ma) of the stages reported in the database. Specimens dated only as "Devonian" have no age.

Each cephalon is digitized in half (right side, from the sagittal axis). The figures below are drawn from the coordinates only; the light-gray mirror image of the digitized half is shown for readability and is not used in the analyses.

![Landmark and curve template](analysis/fig/fig10_template.png)

![Mean cephalon by order](analysis/fig/fig11_order_means.png)

![Specimens displayed in morphospace](analysis/fig/fig12_morphospace_gallery.png)

![Cephalon morphospace by order and period](analysis/fig/fig1_morphospace.png)

The original TriloMorph photographs are reproductions from third-party publications and collections (the `ref.pic` metadata field gives each source) and are not included in this repository. After downloading the data, the landmarks can be overlaid on the photographs with [`35_landmarks_on_photos.R`](analysis/35_landmarks_on_photos.R); the output is written to `analysis/local/`, which is excluded from version control.

## 3. Methods

1. **Alignment.** Generalized Procrustes analysis (`geomorph::gpagen`) with sliding semilandmarks; curve endpoints were held fixed.
2. **Variables.** First 30 principal components (PCs) of shape; PCs computed separately by region (fixed landmarks, glabella, suture, margins); centroid size in mm.
3. **Classifiers.** Linear discriminant analysis (LDA; number of PCs selected by inner cross-validation), ridge multinomial regression, radial-kernel support vector machine, random forest, k-nearest neighbors, and an ensemble (mean of the LDA, ridge, SVM and random forest class probabilities). Performance was estimated by repeated stratified cross-validation, with class weights or priors to account for class imbalance. The main metric was balanced accuracy.
4. **Taxonomic distances.** `taxodist`, using PBDB lineages (the `all_parents` chain) converted with `taxo_from_lineages()`.

## 4. Results

### 4.1 Model comparison

Six models, up to four feature sets and five targets were compared (5-fold cross-validation repeated three times). Differences among models were small relative to the effect of sample size: LDA performed as well as the ensemble, random forest and SVM performed worse (small n), and differences among feature sets were within the variation between repetitions.

| Target | Classes | Best balanced accuracy | Chance |
|---|---|---|---|
| Order | 6 | 0.82 | 0.17 |
| Family (all) | 12 | 0.73 | 0.08 |
| Family within Phacopida | 7 | 0.74 | 0.14 |
| Family within Proetida | 3 | 0.65 | 0.33 |
| Period | 5 | 0.67 | 0.20 |

Selecting the best of up to 24 model and feature combinations within the same cross-validation introduces an optimistic bias estimated at about 0.02. Learning curves had not reached a plateau. With LDA, balanced accuracy increased from 0.74 (n = 40) to 0.83 (n = 198) for order, and from 0.63 (n = 35) to 0.72 (n = 174) for family.

![Confusion matrix for order](analysis/fig/fig3_confusion.png)

### 4.2 Classification with abstention

Ensemble probabilities were slightly underconfident. Restricting predictions to those with high confidence increases accuracy at the cost of coverage:

| Target | Coverage | Accuracy of accepted predictions |
|---|---|---|
| Order | 70% | 1.00 |
| Family | 50% | 0.97 |
| Family | 60% | 0.94 |

![Coverage and accuracy](analysis/fig/fig6_coverage_accuracy.png)

### 4.3 Structure of misclassifications

Taxonomic distances between families were computed with taxodist. Of the 39 family misclassifications, 67% were to a family of the same order, compared with 19% (95% CI 8–31%) expected if errors were random (mean distance 0.109 observed versus 0.120 under the null, p < 0.001). Within Phacopida, where all families belong to one order, the test did not differ from chance (p = 0.08).

### 4.4 Genera without a label in the PBDB

Twenty-five specimens have no order in the PBDB (synonyms or little-used names). The order classifier, trained on the remaining specimens, assigned most of them to Phacopida, the Cambrian Russian genera to Olenida, and *Richterella* and *Priobole* to Proetida. Sixteen predictions have probability ≥ 0.8 and lie within the training distribution. Predictions with low probability were *Parakainella* (p = 0.34), *Hunanolenus* (0.46) and *Claycreekia* (0.58); *Nikarivshanus* lies outside the training distribution. The full table is in [`analysis/predictions_unlabeled.csv`](analysis/predictions_unlabeled.csv). The classifier knows only the six orders present in the training set (e.g. Agnostida and Redlichiida are absent).

![Predictions for unlabeled genera](analysis/fig/fig5_predictions.png)

Genera with low out-of-sample probability for their own family were also listed (*Bouleia*, *Xiphogonium*, *Colombianaspis*, *Denemarkia*, *Ameura*, among others; [`family_outliers.csv`](analysis/family_outliers.csv)). These belong to small, heterogeneous families. The list identifies cases for inspection and is not a proposal for reclassification.

### 4.5 Odontopleurida and Olenida

For 8 of 9 odontopleurids, the nearest neighbor in shape space outside their own order is an Olenida (expected 1.6 under label permutation; p = 0.0001). The groups do not overlap in time: the youngest Olenida in the sample is 457 Ma and the oldest Odontopleurida 439 Ma (median ages 484 and 430 Ma). The similarity is concentrated in the fixed landmarks, glabella and posterior margin; for the suture and anterior margin the nearest order is Asaphida. This is an exploratory observation. The PBDB hierarchy is not a phylogeny and the result does not exclude common ancestry, and the spiny odontopleurid cephalon may have a particular influence on the semilandmark configuration.

### 4.6 Modularity

The glabella (semilandmarks 17–28) and the periphery (29–88) were tested as modules with `geomorph::modularity.test`. The covariance ratio (CR) was 0.85 in Phacopida (n = 115), 0.75 in Proetida (n = 63) and 0.76 in Olenida (n = 43), all with p ≤ 0.007. Differences among orders were not significant (p ≈ 0.2). Sliding semilandmarks along curves can inflate within-module covariation, and the estimates should be interpreted with this in mind.

### 4.7 Taxonomic representativeness of TriloMorph

TriloMorph covers about 6% of the 4,100 trilobite genera in the PBDB. To evaluate whether it is a taxonomically representative sample, the full hierarchy under *Trilobita* was downloaded from the PBDB (14,000 taxa; [`24_pbdb_download.R`](analysis/24_pbdb_download.R)), lineages were built for 3,692 genera, and distances were computed with taxodist (`taxo_from_lineages()` and `distance_matrix(metric = "path")`). Genera were assigned to International Commission on Stratigraphy (ICS) stages from their occurrences, using only occurrences that fit a single stage (28,500 of 47,000). For each stage, the mean pairwise taxonomic distance (MPD) of the TriloMorph genera was compared with that of random draws of the same size from the PBDB genera present in that stage, using the net relatedness index (NRI; Webb et al. 2002). The implementation was validated against `taxo_ses()` (NRI = 2.87 in both for a test stage).

- **Jiangshanian, Stage 10 and Tremadocian:** NRI = +8.9, +9.7 and +4.2, indicating a sample more clustered than the pool, with about 10% genus coverage and a different order composition (p = 0.001). Olenida dominate TriloMorph in this interval (15 of 17 genera in Stage 10; 16 of 25 in the Tremadocian). The sample is not suitable for generalizations about the late Cambrian.
- **Floian to Frasnian:** |NRI| < 2 in all stages, with coverage of 8–51% (26–51% from the Hirnantian to the Givetian). Taxonomic breadth is representative, but the order composition differs from the pool in some stages (Darriwilian–Katian, Emsian and Famennian; p ≤ 0.01), so order proportions in the sample do not reflect those of the fossil record.

### 4.8 Taxonomic and morphological selectivity of extinctions

Two questions were addressed with the same framework. (i) Are the genera whose last record falls in a given stage ("victims" of the following boundary) closer to each other in the taxonomic hierarchy than random draws from the genera present? Stages with at least 12 victims and 30 genera were included (28 boundaries). (ii) In TriloMorph, do victims differ in shape from survivors after controlling for taxonomy? In (ii), the victim label was permuted only within each order (or family), and the statistic was the distance between victim and survivor centroids in the space of the first 30 PCs, for boundaries with at least 6 victims (12 boundaries).

![Representativeness and selectivity](analysis/fig/fig8_selectivity.png)

**Taxonomic selectivity.** Nine of 28 boundaries had NRI > 0 with p < 0.01 against the unconditioned pool, and 11 did so when conditioning on order composition (Stage 3, Paibian, Tremadocian, Floian, Dapingian, Sandbian, Katian, Ludfordian, Emsian, Eifelian and Famennian). Because the values increase after conditioning on order, the clustering is not explained only by the loss of entire orders; smaller clades (below order, partly below family) disappear together. The Hirnantian, Frasnian and Stage 10 showed no clustering in any variant (all genera; only genera with ≥ 3 occurrences; conditioned on order); the NRI conditioned on order was −1.7, −1.6 and −0.7, respectively. The absence of clustering at the Hirnantian is compatible with the result of Krug and Patzkowsky (2015) for brachiopod genera, who found weak taxonomic clustering of extinctions within families in the Ordovician, including the Late Ordovician mass extinction, and strong clustering in the Silurian and Devonian. The comparison is qualitative. They used the RCL index with family membership as a proxy for phylogeny and time bins of about 10 Myr, whereas the present analysis uses the NRI with the `path` metric and stages; in addition, in the present trilobite data clustering is already present at several Ordovician boundaries.

**Morphological selectivity.** Across the 12 boundaries, the only large displacement of victims in shape space was at the Famennian (z = +5.0 against the unconditioned pool). It was not present after conditioning on order (z = −1.7): 11 of 13 victims are Phacopida and all 7 survivors are Proetida, orders that already differ in shape. Combining the 12 boundaries (Stouffer's method, z truncated at ±3.5) gave z = 2.26 (p = 0.01) unconditioned, 0.40 (p = 0.34) conditioned on order and 1.09 (p = 0.14) conditioned on family. Victims also did not cluster in shape space beyond expectation. With the available data, shape does not predict extinction beyond what taxonomy predicts. Statistical power is low (6 to 32 victims per boundary), so this result does not establish absence of selectivity.

**Caveats.**
(a) "Victim" is defined as the last record in a stage and is subject to the Signor–Lipps effect, pseudoextinction and stratigraphic resolution. Thirty-nine percent of occurrences were discarded for not fitting a single stage, and Cambrian stages are short and poorly resolved. The analysis was repeated with genera occurring in at least 2 stages and with at least 3 occurrences, and the general pattern was unchanged. The Signor–Lipps effect was also addressed with the [EDE](https://CRAN.R-project.org/package=EDE) package (Strauss and Sadler 1989 estimator, `strauss1989()`): for each genus, dated horizons (distinct ages, interval ≤ 5 Myr) were treated as sightings. The estimated extinction lies a median of 2.4 Myr after the last record (IQR 1.6–3.8), which changes the assigned stage for 64–73% of genera ([`31_ede_correction.R`](analysis/31_ede_correction.R)). The estimate requires at least 3 to 5 distinct horizons, which restricts the analysis to 222–460 genera and leaves 4 to 12 boundaries with enough victims. Where comparison was possible, the results did not change: the Katian remained clustered (conditioned on order, NRI = +3.1 to +3.4 with estimated extinctions, p ≤ 0.002) and the Hirnantian remained unclustered (NRI = −0.9 to −1.3). For the remaining boundaries power is insufficient, so the correction neither confirms nor refutes the sub-family clustering in the rest of the series. The estimator assumes sightings uniformly distributed over the stratigraphic range, whereas PBDB collections are concentrated in a few formations, and the typical shift (about 2.4 Myr) is about half a stage, limiting the gain in resolution.
(b) Clustering below family may reflect genera described by the same author or from the same locality ending together (a sampling or taxonomic artifact) and not only selective extinction. This was not tested.
(c) The result depends on the distance metric. With `reciprocal` (which weights deep splits more heavily) the results agree at some boundaries only (the Katian and Stage 3 persist; several others do not). The reported clustering therefore refers to shallow levels of the hierarchy, which is what `path` measures.
(d) Twenty-eight boundaries were tested. After Benjamini–Hochberg correction, Stage 3, Paibian, Tremadocian, Floian, Dapingian and Emsian remain at q ≈ 0.002 and the Katian at q ≈ 0.012.

### 4.9 Number of principal components and order prediction

Drage and Pates ([doi:10.1038/s42003-024-07221-2](https://doi.org/10.1038/s42003-024-07221-2)) analyzed 983 cephalon outlines with elliptical Fourier analysis and concluded that, except for Harpida, order cannot be robustly predicted. They retained only PC1 and PC2 (86.5% of variance) for discriminant analysis and comparisons. The order classification was repeated here while varying the number of PCs:

![Number of PCs and order accuracy](analysis/fig/fig9_npcs.png)

| PCs in the LDA | Whole shape (88 points) | Outline only (margins) |
|---|---|---|
| 2 | 0.47 | 0.40 |
| 3 | 0.64 | 0.60 |
| 5 | 0.73 | 0.62 |
| 10 | 0.84 | 0.64 |

Values are balanced accuracy for 6 orders (5-fold cross-validation repeated 4 times; chance 0.17). With 2 PCs the signal is weak, as in Drage and Pates; with 10 PCs it is considerably higher. The outline alone carries less information than the whole shape ([`23_region_signal.R`](analysis/23_region_signal.R); outline 0.63 versus all points 0.80). The comparison is qualitative: the samples differ (genera versus species; 6 orders versus about 12; PBDB classification versus Adrain 2011), and the cross-validation scheme of their LDA is not described in detail. It is not a replication.

## 5. Negative and inconclusive results

**Directional evolutionary trend.** Age appeared to explain 4–7% of shape variation within Phacopida and Proetida, and a morphological "clock" predicted age with R² of 0.27–0.36.

![Apparent trend within order](analysis/fig/fig4_trend_within_order.png)

After taxonomic control the signal disappeared. The partial Mantel test of shape and age given taxonomy (taxodist distances) gave r = 0.004 (p = 0.45), and within orders age explained less than 2% of shape after controlling for family (Phacopida p = 0.35; Proetida p = 0.25). The association with age reflects differences among families of different ages and not change within lineages. Shape is strongly associated with taxonomy (Mantel r = 0.44, p = 0.001).

**Odontopleurida and Lichida.** The Taxonomicon places 8 genera classified as Odontopleurida in the PBDB within Lichida (*Leonaspis*, *Dicranurus*, *Ceratocephala*, *Kettneraspis* and others). An initial test appeared to support the PBDB classification but was inflated by the heterogeneity of Lichida (n = 4). In a more stringent test, the 8 genera were not closer to Lichida than 8 random genera (p = 0.89; controlling for age, p = 0.97), which does not support placement of these genera within Lichida; however, two of the four Lichida (*Ceratarges*, *Ohleum*) have odontopleurids as nearest neighbors. The result is inconclusive.

![Odontopleurida and Lichida](analysis/fig/fig7_odonto_lichida.png)

**Pulse versus gradual extinction (Solow 1996 common end-point test; `EDE::solow1996()`, version ≥ 0.5.0).** The test was applied to determine whether genera ending at a boundary share a common end-point ([`32_solow_pulse.R`](analysis/32_solow_pulse.R), [`33_solow_families.R`](analysis/33_solow_families.R)). Grouped by stage, the test rejected in 1 of 23 stages (p ≈ 1.0 in most), and simulations indicate power of 0.9–1.0 against gradual extinction within some stages (Guzhangian, Stage 10, Darriwilian, Sandbian, Katian). These p-values should not be interpreted as evidence for a pulse: values near 1 are more extreme than expected under a pulse, because the groups were defined by the stage of the last record, which is the variable under test (selection on the response). Grouped a priori by PBDB family, the test rejected a common end-point in 23 of 29 families (≥ 5 genera with ≥ 3 dated horizons), with power ≥ 0.8 in all 23. Families persist for tens of millions of years and their genera end at different times (range of last records 11–90 Myr). The families that did not reject are small and almost all Cambro-Ordovician (Alokistocaridae, Proasaphiscidae, Solenopleuridae, Ceratopygidae, Dimeropygidae, Cyclopygidae), with low to moderate power (0.07–0.92; only Dimeropygidae reaches 0.92). With PBDB data, the test therefore does not distinguish pulse from gradual extinction at the level of stage boundaries. A valid application would require groupings defined independently of the dates, for example a clade with an a priori hypothesis of simultaneous extinction.

**Pygidium.** Of 108 pygidia read (168 are listed in the metadata), 57 conform to the three-curve template, and only 21 specimens have both a cephalon and a pygidium. No family has 6 paired specimens, and a combined classifier was not feasible.

## 6. Taxonomic sources in taxodist

The three taxonomic sources of the package were evaluated as a basis for trilobite distances, together with PBDB lineages:

| Source | Genus resolution | Hierarchy resolution |
|---|---|---|
| NCBI | 1 of 30 | not usable for trilobites |
| Open Tree | 21 of 30 | 3 distinct distance values |
| The Taxonomicon (`within = "Trilobita"`) | 207 of 237 (24 unresolved, 6 ambiguous) | 96% of pairs tied at 0.04 (common ancestor *Trilobita*) |
| PBDB via `taxo_from_lineages()` | 233 of 237 | order > suborder > superfamily > family |

PBDB lineages were used throughout. With `within = "Animalia"`, two genera resolved to insect and mammal homonyms (*Orthoptera*, *Cingulata*), so the search should be restricted to a clade for fossil groups. Where the Taxonomicon provides the order (63 genera), it agrees with the PBDB in 84% of cases; the main disagreement is the Odontopleurida case above.

## 7. Limitations

- One specimen per genus: intrageneric variation is not represented, and family is the lowest level with replicates.
- PBDB families were defined largely from cephalic characters. Predicting family from shape therefore recovers part of the taxonomic criterion; this is not circular with respect to the shape variables, but it does not demonstrate that the clades are natural groups.
- PBDB labels reflect the current classification in that database, which the classifier reproduces.
- Sampling among orders is uneven (Lichida n = 4), and targets in the family analyses are small.
- The PCA is computed on all specimens (unsupervised) before cross-validation, and selecting features and model within the same cross-validation introduces an optimistic bias of about 0.02.
- Extinction analyses (Section 4.8): TriloMorph covers the Ordovician to Devonian, with 6 to 32 victims per boundary; "victim" is the last PBDB record in a stage and is subject to sampling bias; the PBDB classification is not a phylogeny.
- Ages are stage midpoints (uncertainty up to about 10–15 Myr), and geographic coordinates are present-day, not paleocoordinates.

## 8. Reproducing the analyses

Requirements: R ≥ 4.1, internet access (PBDB, Taxonomicon and data download) and, for figures, a LaTeX installation with `pdflatex` (TeX Live, MiKTeX or [TinyTeX](https://yihui.org/tinytex/)).

```r
install.packages(c("geomorph", "StereoMorph", "data.table", "yaml", "MASS", "glmnet",
                   "e1071", "ranger", "randomForest", "vegan", "taxodist", "EDE", "jpeg", "png", "tikzDevice", "pdftools"))
# solow1996() (scripts 32-33) requires EDE >= 0.5.0; strauss1989() (script 31) works in 0.3.0
```

Scripts must be run from the repository root (`Rscript analysis/<script>.R`):

| Order | Script | Purpose |
|---|---|---|
| 1 | `00_download_data.R` | downloads TriloMorph, pinned to the commit of 2025-10-09 used here, to `trilomorph-main/` (about 350 MB) |
| 2 | `01_load.R` | reads metadata and landmarks, fits the template (about 5 min) |
| 3 | `03_pbdb_labels.R` | order and family of each genus from the PBDB API |
| 4 | `04_align.R` | Procrustes alignment with sliding semilandmarks, ages, size |
| 5 | `08_lineages.R` | Taxonomicon and PBDB lineages in taxodist |
| 6 | `17_applications.R` | predictions for unlabeled genera, family outliers |
| 7 | `12_benchmark.R` | comparison of models, feature sets and targets (about 20 min) |
| 8 | `14_selective_taxodist.R` | abstention and error structure |
| 9 | `19`–`22` | Odontopleurida and Lichida, robustness, convergence, modularity, figures |
| 10 | `24_pbdb_download.R`, `25_pbdb_prepare.R` | full PBDB hierarchy and trilobite occurrences; taxodist distances; presence by stage |
| 11 | `27`, `28`, `30`–`33` | representativeness, taxonomic and morphological selectivity of extinctions, robustness, figures 8–9 |
| 12 | `34_data_figures.R`, `35_landmarks_on_photos.R` | figures 10–12 (template, means, gallery); local overlay of landmarks on photographs (requires `jpeg` and `png`) |
| 13 | `23_region_signal.R`, `29_few_pcs.R` | cephalon region carrying the signal; accuracy as a function of the number of PCs |
| — | `05, 06, 10, 11, 16, 18` | complementary analyses (variance partitioning, trend, learning curve, Taxonomicon restricted to *Trilobita*) |
| — | `02, 07, 09, 13, 15` | exploration and diagnostics (metadata, taxodist test, other sources, pygidia) |

`00_models.R` contains the shared modelling functions and `00_figures.R` the TikZ figure functions (`fig_open()`, `fig_close()`, `label_repel()`). Results of each analysis round are recorded in [`analysis/NOTES.md`](analysis/NOTES.md). Scripts use fixed random seeds; PBDB and Taxonomicon queries reflect the state of those databases at the time of the run. The values reported here come from the PBDB download of 2026-12-04 (14,005 taxa; 55,024 occurrences). The TriloMorph database is under active development, and its `main` branch had changed by December 2026 (more specimens, modified files); the analyses were run on, and `00_download_data.R` retrieves, the snapshot of 2025-10-09, and later versions were not tested.

The complete pipeline (scripts 00 to 35, in numerical order) was re-run from a clean copy of the repository (no intermediate files, TriloMorph downloaded anew) on 2026-12-05, after a new PBDB download (14,010 taxa; 55,032 occurrences). Sample sizes, classification accuracies, the share of errors within the same order, modularity coefficients and the PC-number results were reproduced exactly. Quantities that depend on the live PBDB differed slightly, in the first decimal of the NRI, for example the Katian NRI conditioned on order in the EDE-corrected analysis (+2.9 to +3.2, p ≤ 0.004, versus +3.1 to +3.4, p ≤ 0.002 reported above) and the Stage 10 NRI (9.4 versus 9.7). The qualitative conclusions did not change.

All figures are produced from R with [tikzDevice](https://CRAN.R-project.org/package=tikzDevice). `analysis/fig/` contains the standalone TikZ source (`.tex`), the compiled `.pdf` and the `.png` displayed in this document. Scripts, comments, messages and notes are in English. A few internal R identifiers (e.g. `ordem`, `familia`, `estagio`) are in Portuguese because they are stored in the intermediate `.rds` files shared among scripts.

## 9. License

The code is released under the [GNU General Public License v3.0](LICENSE). The data are not redistributed: TriloMorph (CC BY 4.0) is downloaded by `00_download_data.R` and PBDB data (CC BY 4.0) are obtained through its API. The figures are derived from those data. Use of the data requires citation of the sources below.

## References

- Serra F, Balseiro D, Monnet C, et al. (2023). A dynamic and collaborative database for morphogeometric information of trilobites. *Scientific Data* 10: 841. doi:[10.1038/s41597-023-02724-9](https://doi.org/10.1038/s41597-023-02724-9). Stable release v1.0: doi:[10.5281/zenodo.8033445](https://doi.org/10.5281/zenodo.8033445). CC BY 4.0.
- Paleobiology Database, <https://paleobiodb.org> (CC BY 4.0).
- Drage HB, Pates S (2024). Distinct causes underlie double-peaked trilobite morphological disparity in cephalic shape. *Communications Biology* 7: 1490. doi:[10.1038/s42003-024-07221-2](https://doi.org/10.1038/s42003-024-07221-2). Data and code: <https://osf.io/vz9a5/>.
- Clarke KR, Somerfield PJ, Chapman MG (2006). On resemblance measures for ecological studies, including taxonomic dissimilarities and a zero-adjusted Bray–Curtis coefficient for denuded assemblages. *Journal of Experimental Marine Biology and Ecology* 330: 55–80. doi:[10.1016/j.jembe.2005.12.017](https://doi.org/10.1016/j.jembe.2005.12.017).
- Clarke KR, Warwick RM (1998). A taxonomic distinctness index and its statistical properties. *Journal of Applied Ecology* 35: 523–531. doi:[10.1046/j.1365-2664.1998.3540523.x](https://doi.org/10.1046/j.1365-2664.1998.3540523.x).
- Webb CO, Ackerly DD, McPeek MA, Donoghue MJ (2002). Phylogenies and community ecology. *Annual Review of Ecology and Systematics* 33: 475–505. doi:[10.1146/annurev.ecolsys.33.010802.150448](https://doi.org/10.1146/annurev.ecolsys.33.010802.150448).
- Strauss D, Sadler PM (1989). Classical confidence intervals and Bayesian probability estimates for ends of local taxon ranges. *Mathematical Geology* 21: 411–427. Implemented in the R package EDE (Extinction Date Estimation from Sighting Records; CRAN).
- Solow AR (1996). Tests and confidence intervals for a common upper endpoint in fossil taxa. *Paleobiology* 22(3): 406–410. Implemented as `solow1996()` in EDE.
- Krug AZ, Patzkowsky ME (2015). Phylogenetic clustering of origination and extinction across the Late Ordovician mass extinction. *PLoS ONE* 10(12): e0144354. doi:[10.1371/journal.pone.0144354](https://doi.org/10.1371/journal.pone.0144354).
- Brands SJ (1989–). Systema Naturae 2000 / The Taxonomicon. <http://taxonomicon.taxonomy.nl>.
- Adams DC, Otárola-Castillo E (2013). geomorph: an R package for the collection and analysis of geometric morphometric shape data. *Methods in Ecology and Evolution* 4: 393–399.
- Olsen AM, Westneat MW (2015). StereoMorph: an R package for the collection of 3D landmarks and curves using a stereo camera set-up. *Methods in Ecology and Evolution* 6: 351–356.
- taxodist: <https://github.com/rodrigosqrt3/taxodist>.
