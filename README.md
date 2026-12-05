# Trilobite cephalon shape as a taxonomic classifier

An exploration of geometric morphometrics of trilobite cephala using the [TriloMorph](https://github.com/balsedie/trilomorph) database and the R package [taxodist](https://github.com/rodrigosqrt3/taxodist) (taxonomic distances from lineages), with the [EDE](https://CRAN.R-project.org/package=EDE) package for extinction-date estimation. Everything is in R.

**Question:** what can be done with landmarks and semilandmarks of ~280 cephala when the taxonomic labels are *external* to the shape (to avoid the classic mistake of clustering and then classifying with the same variables)?

> **Figures.** All figures are drawn from R with [tikzDevice](https://CRAN.R-project.org/package=tikzDevice): `analysis/fig/` holds the standalone TikZ source (`.tex`, ready to `\input` into a LaTeX document), the compiled `.pdf` and the `.png` shown here (GitHub does not render PDF or TikZ inline).
>
> **Code language.** Scripts, comments, messages and notes are in English. A few internal R identifiers (variable and data-frame column names such as `ordem`, `familia`, `estagio`) were kept in Portuguese on purpose, because they are stored in the intermediate `.rds` files shared across scripts.

## Summary of results

| # | Finding | Key number |
|---|---|---|
| 1 | Cephalon shape predicts **order** and **family** | balanced accuracy 0.82 (6 orders; chance 0.17) and 0.73 (12 families; chance 0.08), cross-validated |
| 2 | With **abstention** (answer only when confident) the classifier becomes very precise | order: 100% correct on 70% of specimens; family: 97% on 50% and 94% on 60% |
| 3 | **Errors fall among relatives** (measured with taxodist) | 67% of family errors stay within the same order, versus 19% [95% CI 8–31%] for random errors |
| 4 | Order/family predictions for **25 genera unlabeled** in the PBDB | 16 with probability ≥ 0.8 and inside the training distribution |
| 5 | **Odontopleurida ≈ Olenida** in shape despite ~50 Myr apart | for 8 of 9 odontopleurids the nearest neighbor is an Olenida (chance: 1.6; p = 0.0001) |
| 6 | **Glabella and periphery** are morphological modules in the three largest orders | covariance ratio (CR) 0.75–0.85, p ≤ 0.007; no significant difference between orders |
| 7 | **No** directional trend within lineages | the "age" signal disappears once family is controlled (see below) |
| 8 | TriloMorph is **taxonomically representative** from the Floian to the Frasnian, but **not** of the late Cambrian and Tremadocian | NRI of +4 to +10 (strongly clustered sample, ~10% genus coverage) in those stages; \|NRI\| < 2 elsewhere |
| 9 | Genus extinctions **cluster in the taxonomic hierarchy** at several stage boundaries, **even within orders**, but **not** at the Hirnantian or Frasnian | 11 of 28 boundaries with NRI > 0 and p < 0.01 (conditioned on order); Hirnantian NRI = −1.7 |
| 10 | No **morphological** selectivity beyond taxonomic selectivity | shape displacement of victims: z = +5.0 in the Famennian, which becomes −1.7 when conditioning on order |
| 11 | The order signal in shape depends on **how many PCs** are kept | balanced accuracy for order: 0.47 with 2 PCs, 0.84 with 10 (chance 0.17) |

![Cephalon morphospace by order and period](analysis/fig/fig1_morphospace.png)

## Data

- **TriloMorph** (Serra et al. 2023; CC BY 4.0): 16 landmarks + 4 curves of semilandmarks (glabella, facial suture, anterior and posterior margins) per cephalon. Of the 334 cephala in the database, **277** fit the template (16 landmarks + 72 semilandmarks); 11 lack a scale.
- There is **one specimen per genus** (263 genera in 277 cephala) and the database has neither family nor order. This rules out classifying by genus and requires labels from another source.
- **Labels (order, family):** [Paleobiology Database](https://paleobiodb.org) (PBDB; CC BY 4.0), queried through the API with genus names only. 238 of 263 genera resolved as Trilobita; 252 specimens with an order. Orders: Phacopida 115, Proetida 63, Olenida 43, Corynexochida 10, Odontopleurida 9, Asaphida 8, Lichida 4.
- **Ages:** midpoint (Ma) of the stages given in the database; a generic "Devonian" has no age.

### What the data look like

Each cephalon is digitized in **half** (the right side, from the sagittal axis) with 16 landmarks and 4 curves of semilandmarks. The drawings below come from the coordinates only (the light-gray mirror image of the digitized half is shown just to aid reading; the analysis uses the half).

![Landmark and curve template](analysis/fig/fig10_template.png)

![Mean cephalon by order](analysis/fig/fig11_order_means.png)

![Gallery of shapes in morphospace](analysis/fig/fig12_morphospace_gallery.png)

The original TriloMorph photographs are figures from third-party publications and collections (the `ref.pic` metadata field gives each source), so they are **not included in this repository**. Anyone who downloads the data can overlay the landmarks on the photographs with [`35_landmarks_on_photos.R`](analysis/35_landmarks_on_photos.R) (local output in `analysis/local/`, outside git).

## Methods in brief

1. **Alignment:** generalized Procrustes analysis (`geomorph::gpagen`) with sliding semilandmarks (curve endpoints fixed).
2. **Features:** first 30 PCs of shape; PCs by region (fixed points, glabella, suture, margins); centroid size in mm.
3. **Classifiers:** LDA (number of PCs chosen by inner CV), ridge multinomial regression, radial SVM, random forest, kNN and an *ensemble* (mean of LDA + ridge + SVM + RF probabilities). Repeated stratified cross-validation with class weights/priors for imbalance; main metric: balanced accuracy.
4. **Taxonomic distances:** `taxodist` with PBDB lineages (`all_parents` chain) passed through `taxo_from_lineages()`.

## Results

### 1. Where to go for a good classifier

I compared 6 models × up to 4 feature sets × 5 targets (5-fold cross-validation repeated 3 times). The conclusion is that **sample size, not the model, is the limit**: plain LDA ties the ensemble, RF and SVM do worse (small n), and the feature sets fall within the spread between repetitions.

| Target | Classes | Best balanced accuracy | Chance |
|---|---|---|---|
| Order | 6 | 0.82 | 0.17 |
| Family (all) | 12 | 0.73 | 0.08 |
| Family within Phacopida | 7 | 0.74 | 0.14 |
| Family within Proetida | 3 | 0.65 | 0.33 |
| Period | 5 | 0.67 | 0.20 |

Picking the best of up to 24 combinations in the same CV adds ~0.02 of optimism. The learning curve **has not saturated**: with LDA, balanced accuracy goes from 0.74 (n = 40) to 0.83 (n = 198) for order, and from 0.63 (n = 35) to 0.72 (n = 174) for family. More data in TriloMorph should improve the result.

![Confusion matrix for order](analysis/fig/fig3_confusion.png)

### 2. Classification with abstention

The ensemble probabilities are well behaved (slightly underconfident). Answering only when confidence is high gives a very favorable coverage × accuracy curve:

![Coverage × accuracy](analysis/fig/fig6_coverage_accuracy.png)

### 3. Error severity with taxodist

Not all family errors are equal: confusing two families of the same order is less serious than confusing orders. With taxodist distances between families, **67% of errors stay within the same order**, versus 19% (95% CI 8–31%) if errors were random (39 errors; mean distance 0.109 vs. 0.120 under the null, p < 0.001). In other words, shape errs toward relatives. Within Phacopida (all families in the same order) the test does not separate from chance (p = 0.08), as expected.

### 4. Unlabeled genera

25 specimens have no order in the PBDB (synonyms or little-used names). The order classifier (trained on the rest) predicts: almost all "-ops" genera as Phacopida, the Russian Cambrian ones as Olenida, *Richterella* and *Priobole* as Proetida. Uncertain: *Parakainella* (p = 0.34), *Hunanolenus* (0.46), *Claycreekia* (0.58); *Nikarivshanus* falls outside the training distribution. Full table in [`analysis/predictions_unlabeled.csv`](analysis/predictions_unlabeled.csv). **Note:** the model only knows the 6 training orders (no Agnostida, Redlichiida, etc.).

![Predictions for unlabeled genera](analysis/fig/fig5_predictions.png)

I also listed the genera whose shape least resembles that of their own family (low out-of-sample probability): *Bouleia*, *Xiphogonium*, *Colombianaspis*, *Denemarkia*, *Ameura*… ([`family_outliers.csv`](analysis/family_outliers.csv)). These are small, heterogeneous families; it is a list to check, **not** a proposal for reclassification.

### 5. Odontopleurida looks like Olenida (convergence hypothesis)

For 8 of 9 odontopleurids, the nearest neighbor in shape space (outside their own order) is an Olenida (chance by label permutation: 1.6; p = 0.0001). The two groups never coexisted: the youngest Olenida is 457 Ma and the oldest Odontopleurida 439 Ma. The similarity is in the fixed landmarks, glabella and posterior margin; for the suture and anterior margin the closest is Asaphida. **This is a hypothesis**: the PBDB hierarchy is not a phylogeny, so it does not rule out relatedness, and the spiny odontopleurid cephalon may carry particular weights in the semilandmarks.

### 6. Modularity

Glabella (semilandmarks 17–28) and periphery (29–88) form modules (`geomorph::modularity.test`): CR = 0.85 in Phacopida (n = 115), 0.75 in Proetida (n = 63) and 0.76 in Olenida (n = 43), all with p ≤ 0.007; differences between orders are not significant (p ≈ 0.2). Sliding semilandmarks on curves can inflate covariation within modules, so the effect should be read with caution.

### 7. How representative is TriloMorph? (taxodist × PBDB)

TriloMorph covers ~6% of the 4,100 trilobite genera in the PBDB. To check whether this is a *taxonomically* representative sample, I downloaded the full hierarchy under *Trilobita* from the PBDB (14 thousand taxa, [`24_pbdb_download.R`](analysis/24_pbdb_download.R)), built lineages for 3,692 genera and computed distances with taxodist (`taxo_from_lineages()` + `distance_matrix(metric = "path")`). Genera were assigned to ICS stages from their occurrences (only those that fit a single stage: 28.5 thousand of 47 thousand). For each stage I compared the mean pairwise taxonomic distance (MPD) of the TriloMorph genera with that of same-sized random draws from the pool of PBDB genera present in that stage (the NRI of Webb et al. 2002; equivalent to `taxo_ses()`, validated: NRI = 2.87 in both for a test stage).

- **Jiangshanian, Stage 10 and Tremadocian:** NRI = +8.9, +9.7 and +4.2 (sample much more clustered than the pool; ~10% coverage) and a very different order composition (p = 0.001). TriloMorph is dominated by Olenida in this interval (15 of 17 genera in Stage 10; 16 of 25 in the Tremadocian) and **should not be used to generalize** about the late Cambrian.
- **Floian to Frasnian:** \|NRI\| < 2 in all stages, with coverage of 8 to 51% (26–51% from the Hirnantian to the Givetian). The taxonomic breadth is representative; the order *composition* still departs from the pool in some stages (Darriwilian–Katian, Emsian and Famennian, p ≤ 0.01), so order proportions should not be read as those of the record.

### 8. Extinctions: taxonomic and morphological selectivity

Two questions with the same framework. **(i)** Are the genera whose last record falls in a stage (the "victims" of that boundary) closer to each other in the hierarchy than random draws from the pool of genera present (stages with ≥ 12 victims and ≥ 30 genera: 28 boundaries)? **(ii)** In TriloMorph, do victims differ in shape from survivors **after controlling for taxonomy**? For (ii), the permutation shuffles the "victim" label only within each order (or family), and the statistic is the distance between the victim and survivor centroids in the space of the first 30 PCs, for boundaries with ≥ 6 victims (12 boundaries).

![Representativeness and selectivity](analysis/fig/fig8_selectivity.png)

**Taxonomy.** 9 of 28 boundaries have NRI > 0 with p < 0.01 against the free pool and 11 when conditioning on order composition (Stage 3, Paibian, Tremadocian, Floian, Dapingian, Sandbian, Katian, Ludfordian, Emsian, Eifelian and Famennian). Because the value *increases* when conditioning on order, the clustering is not just "a whole order was lost": smaller clades (below order, partly below family) disappear together. By contrast, the **Hirnantian (NRI = −1.7), Frasnian (−1.6) and Stage 10 (−0.8) never cluster**, in any variant (all genera, only those with ≥ 3 occurrences, conditioned on order). The Hirnantian is in line with what Krug & Patzkowsky found for brachiopods (Late Ordovician extinction weakly clustered phylogenetically, and strong clustering only from the Silurian on), although here the trilobite Ordovician and Devonian already show clustering at several boundaries.

**Shape.** Across 12 boundaries, the only strong morphological displacement is the Famennian (z = +5.0 against the free pool), but it **disappears** when conditioning on order (z = −1.7): 11 of the 13 victims are Phacopida and the 7 survivors are all Proetida, orders that already differ in shape. Combining the 12 boundaries (Stouffer, z truncated at ±3.5), the displacement is z = 2.26 (p = 0.01) free, 0.40 (p = 0.34) conditioned on order and 1.09 (p = 0.14) on family. Victims also do not cluster in shape space beyond expectation. **Reading:** with the available data, shape does not predict who dies beyond what taxonomy already predicts. Power is low (6 to 32 victims per boundary), so this is absence of evidence, not evidence of absence.

**Caveats.** (a) "Victim" here means *last record in the stage*, subject to the Signor-Lipps effect, pseudoextinction and stratigraphic resolution (39% of occurrences were discarded because they did not fit a single stage; in the Cambrian stages are short and poorly resolved). I repeated the analysis with genera that occur in ≥ 2 stages and with ≥ 3 occurrences: the general pattern holds. I also tried to correct the Signor-Lipps effect explicitly with the [EDE](https://CRAN.R-project.org/package=EDE) package (Strauss & Sadler 1989 estimator, `strauss1989()`): for each genus, the dated horizons (distinct ages, interval ≤ 5 Myr) are the "finds" and the estimated extinction lies, on median, 2.4 Myr beyond the last record (IQR 1.6–3.8), which changes the stage of 64–73% of genera ([`31_ede_correction.R`](analysis/31_ede_correction.R)). This is only possible for the 222 to 460 genera with ≥ 3 to 5 distinct horizons, leaving 4 to 12 boundaries with enough victims. **Where comparison is possible, the result does not change**: the Katian stays clustered (conditioned on order, NRI = +3.1 to +3.4 with the estimated extinction, p ≤ 0.002) and the Hirnantian stays unclustered (NRI = −0.9 to −1.3). The other boundaries lack power, so the correction **neither confirms nor refutes** the below-family clustering in the rest of the series. Caveats: the estimator assumes finds uniform over the range and PBDB collections concentrate in a few formations; the typical shift (~2.4 Myr) is about half a stage, so the gain in resolution is limited. (b) The clustering *below family* may reflect genera from the same monographer/locality ending together (a sampling and taxonomy artifact), not only selective extinction; **I did not test this**. (c) The metric matters: with `reciprocal` (which weights deep splits more) the results agree only at some boundaries (Katian and Stage 3 hold; several others do not), so "clustering in the hierarchy" means clustering at shallow levels, which is what `path` measures. (d) 28 boundaries were tested; with Benjamini-Hochberg correction, Stage 3, Paibian, Tremadocian, Floian, Dapingian and Emsian remain at q ≈ 0.002 and the Katian at q ≈ 0.012.

### 9. Why is order "not predictable" in Drage & Pates (2024)?

Drage & Pates ([doi:10.1038/s42003-024-07221-2](https://doi.org/10.1038/s42003-024-07221-2)) analyze 983 cephalon outlines with elliptical Fourier analysis and conclude that, except for Harpida, order cannot be robustly predicted. The two results do not contradict each other at face value: they keep **only PC1 and PC2** (86.5% of the variance; they discarded PC3 onward as noise) for the LDA and the comparisons. I redid the order classification in TriloMorph varying the number of PCs:

![Number of PCs × order accuracy](analysis/fig/fig9_npcs.png)

| PCs in the LDA | Whole shape (88 points) | Outline only (margins) |
|---|---|---|
| 2 | 0.47 | 0.40 |
| 3 | 0.64 | 0.60 |
| 5 | 0.73 | 0.62 |
| 10 | **0.84** | 0.64 |

(balanced accuracy, 6 orders, 5-fold × 4; chance = 0.17.) With 2 PCs the signal is weak, as in their study; with 10 PCs it is strong. In addition, the outline carries less than the whole shape (the glabella and fixed points help: [`23_region_signal.R`](analysis/23_region_signal.R); outline 0.63 vs. all 0.80). Caveats: the samples differ (genera vs. species; 6 orders vs. ~12; PBDB classification vs. Adrain 2011), and the paper does not detail the cross-validation scheme of its LDA, so the comparison is about *trend*, not a replication.

## What did not work (and why it is worth recording)

**Directional evolutionary trend.** The initial idea was to find a shape trend through time within orders. There seemed to be one: age explained 4–7% of shape within Phacopida and Proetida, and a "morphological clock" predicts age with R² of 0.27–0.36.

![Apparent trend within order](analysis/fig/fig4_trend_within_order.png)

But taxonomic control undoes the signal: partial Mantel shape × age | taxonomy (taxodist) gives r = 0.004 (p = 0.45), and within order age explains less than 2% of shape after controlling for family (Phacopida p = 0.35; Proetida p = 0.25). The age signal is **families of different ages**, not change within lineages. (Shape, in turn, strongly tracks taxonomy: Mantel r = 0.44, p = 0.001.)

**Arbitrating classifications with shape (Odontopleurida × Lichida).** The Taxonomicon places 8 genera that the PBDB classifies as Odontopleurida in Lichida (*Leonaspis*, *Dicranurus*, *Ceratocephala*, *Kettneraspis* and others). A naive test seemed to support the PBDB, but was inflated by the heterogeneity of the Lichida (n = 4). In the stricter test, the 8 genera are **not** closer to the Lichida than 8 random genera (p = 0.89; controlling for age, p = 0.97) — shape does not support "Odontopleurida within Lichida" —, but two of the four Lichida (*Ceratarges*, *Ohleum*) have odontopleurids as nearest neighbors. Verdict: **inconclusive**.

![Odontopleurida × Lichida dispute](analysis/fig/fig7_odonto_lichida.png)

**Pulse or gradual? (Solow 1996 common end-point test, `EDE::solow1996()`, version ≥ 0.5.0).** I tested whether the genera ending at a boundary share a common end-point ([`32_solow_pulse.R`](analysis/32_solow_pulse.R), [`33_solow_families.R`](analysis/33_solow_families.R)). By stage, the test almost never rejects (1 of 23 stages; p ≈ 1.0 in most), and simulations show it would have power of 0.9–1.0 against gradual extinction within some stages (Guzhangian, Stage 10, Darriwilian, Sandbian, Katian). **But this result is not evidence of a pulse**: p-values ≈ 1 are more extreme than expected under a pulse, because the "victims" were chosen by the stage of their own last record, which is the variable being tested (selection on the response). With an *a priori* grouping by PBDB family, the test rejects a common end-point in 23 of 29 families (≥ 5 genera with ≥ 3 dated horizons), with power ≥ 0.8 in all 23: families last tens of millions of years and their genera end staggered (spread of last records 11 to 90 Myr), as expected. The families that do **not** reject are small and almost all Cambro-Ordovician (Alokistocaridae, Proasaphiscidae, Solenopleuridae, Ceratopygidae, Dimeropygidae, Cyclopygidae), generally with low to moderate power (0.07–0.92); only Dimeropygidae reaches 0.92. **Conclusion:** with PBDB data, the Solow test does not distinguish pulse from gradual extinction at the level of stage boundaries; a valid use would require groupings defined independently of the dates (for example, a clade with an a priori hypothesis of simultaneous extinction).

**Pygidium.** Only 57 of the 108 pygidia read (168 are in the metadata) fit the 3-curve template, and only **21 specimens have both cephalon and pygidium**; no family reaches 6 paired specimens. A combined classifier is not yet feasible.

## On the taxonomic sources in taxodist

I tested the package's three sources as a basis for trilobite distances:

| Source | Genus resolution | Hierarchy resolution |
|---|---|---|
| NCBI | 1 of 30 | useless for trilobites |
| Open Tree | 21 of 30 | only 3 distinct distance values |
| The Taxonomicon (`within = "Trilobita"`) | 207 of 237 (24 unresolved, 6 ambiguous) | 96% of pairs tie at 0.04 (common ancestor = *Trilobita*) |
| PBDB via `taxo_from_lineages()` | 233 of 237 | order > suborder > superfamily > family |

I used the PBDB here. Two remarks: (i) with `within = "Animalia"` two genera resolved to insect and mammal homonyms (*Orthoptera*, *Cingulata*) — for fossil groups it is always worth restricting the clade; (ii) where the Taxonomicon gives the order (63 genera), it agrees with the PBDB in 84% of cases; the main disagreement is the Odontopleurida one above.

## Limitations

- One specimen per genus: no intrageneric variation; "family" is the smallest level with replicates.
- PBDB families were defined largely from cephalic characters; predicting family from shape recovers part of the taxonomic criterion (not circular with respect to the shape, but it does not prove the clade is "real").
- PBDB labels reflect the current classification in that database; the classifier reproduces that classification.
- Uneven sampling among orders (Lichida = 4) and small targets in the family analyses.
- The PCA is computed with all specimens (unsupervised) before cross-validation; choosing features/model in the same CV adds a small optimism (~0.02).
- Section 8: limited time span and power (TriloMorph covers the Ordovician–Devonian; 6 to 32 victims per boundary); "victim" = last record in the stage in the PBDB, with sampling bias; the PBDB classification is not a phylogeny.
- Ages are stage midpoints (uncertainty up to ~10–15 Myr); geographic coordinates are present-day, not paleocoordinates.

## How to reproduce

Requires R ≥ 4.1, internet access (PBDB, Taxonomicon and data download) and, for the figures, a LaTeX installation with `pdflatex` (TeX Live, MiKTeX or [TinyTeX](https://yihui.org/tinytex/)).

```r
install.packages(c("geomorph", "StereoMorph", "data.table", "yaml", "MASS", "glmnet",
                   "e1071", "ranger", "randomForest", "vegan", "taxodist", "EDE", "jpeg", "png", "tikzDevice", "pdftools"))
# solow1996() (scripts 32-33) needs EDE >= 0.5.0; strauss1989() (script 31) works in 0.3.0
```

Run the scripts **from the repository root** (`Rscript analysis/<script>.R`):

| Order | Script | What it does |
|---|---|---|
| 1 | `00_download_data.R` | downloads TriloMorph to `trilomorph-main/` (~350 MB) |
| 2 | `01_load.R` | reads metadata and landmarks, fits the template (~5 min) |
| 3 | `03_pbdb_labels.R` | order/family of each genus via the PBDB API |
| 4 | `04_align.R` | Procrustes with sliding, ages, size |
| 5 | `08_lineages.R` | Taxonomicon and PBDB lineages in taxodist |
| 6 | `17_applications.R` | predictions for unlabeled genera, outliers |
| 7 | `12_benchmark.R` | benchmark of models/features/targets (~20 min) |
| 8 | `14_selective_taxodist.R` | abstention and error severity |
| 9 | `19`–`22` | Odontopleurida × Lichida, robustness, convergence, modularity, figures |
| 10 | `24_pbdb_download.R`, `25_pbdb_prepare.R` | full hierarchy and trilobite occurrences in the PBDB; taxodist distances; presence by stage |
| 11 | `27`, `28`, `30`–`33` | representativeness, taxonomic and morphological selectivity of extinctions, robustness, figures 8–9 |
| 12 | `34_data_figures.R`, `35_landmarks_on_photos.R` | figures 10–12 (template, means, gallery) and local overlay of landmarks on photographs (needs `jpeg` and `png`) |
| 13 | `23_region_signal.R`, `29_few_pcs.R` | which cephalon region carries the signal; accuracy × number of PCs (comparison with Drage & Pates) |
| — | `05, 06, 10, 11, 16, 18` | complementary analyses (variance partitioning, trend, learning curve, Taxonomicon restricted to *Trilobita*) |
| — | `02, 07, 09, 13, 15` | exploration and diagnostics (metadata, taxodist test, other sources, pygidia) |

`00_models.R` holds the shared modelling functions and `00_figures.R` the TikZ figure helpers (`fig_open()` / `fig_close()`). Results and notes from each round are in [`analysis/NOTES.md`](analysis/NOTES.md). The scripts use fixed seeds, but queries to the PBDB and the Taxonomicon reflect the state of those databases on the day of the run (here: December 2026).

## License

The code is released under the [GNU General Public License v3.0](LICENSE). The data are **not** redistributed here: TriloMorph (CC BY 4.0) is downloaded by `00_download_data.R` and PBDB data (CC BY 4.0) are queried through its API; the figures are derived from those data. If you reuse them, cite the sources below.

## References and attributions

- Serra F, Balseiro D, Monnet C, et al. (2023). *A dynamic and collaborative database for morphogeometric information of trilobites.* Scientific Data 10: 841. doi:[10.1038/s41597-023-02724-9](https://doi.org/10.1038/s41597-023-02724-9). Stable release v1.0: doi:[10.5281/zenodo.8033445](https://doi.org/10.5281/zenodo.8033445). Data under CC BY 4.0.
- Paleobiology Database, <https://paleobiodb.org> (CC BY 4.0).
- Drage HB, Pates S (2024). Distinct causes underlie double-peaked trilobite morphological disparity in cephalic shape. *Communications Biology* 7: 1490. doi:[10.1038/s42003-024-07221-2](https://doi.org/10.1038/s42003-024-07221-2) (data and code: <https://osf.io/vz9a5/>).
- Clarke KR, Somerfield PJ, Chapman MG (2006). On resemblance measures for ecological studies, including taxonomic dissimilarities and a zero-adjusted Bray–Curtis coefficient for denuded assemblages. *J Exp Mar Biol Ecol* 330: 55–80. doi:[10.1016/j.jembe.2005.12.017](https://doi.org/10.1016/j.jembe.2005.12.017).
- Clarke KR, Warwick RM (1998). A taxonomic distinctness index and its statistical properties. *J Appl Ecol* 35: 523–531. doi:[10.1046/j.1365-2664.1998.3540523.x](https://doi.org/10.1046/j.1365-2664.1998.3540523.x).
- Webb CO, Ackerly DD, McPeek MA, Donoghue MJ (2002). Phylogenies and community ecology. *Annu Rev Ecol Syst* 33: 475–505. doi:[10.1146/annurev.ecolsys.33.010802.150448](https://doi.org/10.1146/annurev.ecolsys.33.010802.150448).
- Strauss D, Sadler PM (1989). Classical confidence intervals and Bayesian probability estimates for ends of local taxon ranges. *Mathematical Geology* 21: 411–427. Implemented in *EDE: Extinction Date Estimation from Sighting Records* (R package, CRAN).
- Krug AZ, Patzkowsky ME. *Phylogenetic clustering of origination and extinction across the Late Ordovician mass extinction.* PLoS ONE, [PMC4682825](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4682825/). (I read only the abstract.)
- Brands SJ (1989–). *Systema Naturae 2000 / The Taxonomicon.* <http://taxonomicon.taxonomy.nl>.
- Adams DC, Otárola-Castillo E (2013). geomorph. *Methods in Ecology and Evolution* 4: 393–399.
- Olsen AM, Westneat MW (2015). StereoMorph. *Methods in Ecology and Evolution* 6: 351–356.
- taxodist: <https://github.com/rodrigosqrt3/taxodist>.
