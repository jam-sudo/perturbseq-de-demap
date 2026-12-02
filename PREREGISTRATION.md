# Preregistration

- Date written: 2026-11-17
- Status: written and committed before any data for this project were downloaded.
- Confirmatory analyses: H1, H3. Exploratory analysis: H2.
- Random seed for every resampling step: 20261117.

## 0. Prior exposure to the data

I have worked with these datasets before, in other projects:

- K562 essential-scale: processed from raw reads in NGSpipeline and used in ALIVE.
- K562 genome-wide and RPE1: used in my Virtual Cell Challenge 2026 work.

In those projects I looked at guide assignment, model predictions and prediction error.
I have not run per-perturbation differential expression in R on these data, and I have
not joined any of them with DepMap dependency scores. Every threshold below was chosen
without looking at the quantities it applies to in this project.

## 1. Data

| Data | Use |
|---|---|
| `K562_gwps_raw_bulk_01.h5ad` (Replogle 2022, pseudobulk) | H1, H2 |
| `K562_essential_raw_singlecell_01.h5ad` | replicate-based DE, H3 |
| `rpe1_raw_singlecell_01.h5ad` | replicate-based DE, H3 |
| DepMap `CRISPRGeneEffect.csv`, `Model.csv` | H1, H2 |

- The DepMap release used is the current one on the download date. Release name, file
  sizes and download dates are recorded in `data/README_data.md`.
- K562 is DepMap model `ACH-000551`.
- RPE1 dependency: if a model derived from RPE1 has a row in `CRISPRGeneEffect.csv`,
  section 7.4 is run as an exploratory analysis. If not, section 7.4 is dropped and
  nothing replaces it.

## 2. Units

- The unit of analysis is the target gene.
- Essential-scale screens: if a gene has more than one perturbation (several
  transcription start sites), the cells of all its perturbations are pooled.
- Genome-wide pseudobulk: if a gene has more than one perturbation, the one with the
  most cells is kept. If cell counts are not in the file, the first one in file order
  is kept.
- Control: cells carrying non-targeting guides.

## 3. Replicates (essential-scale screens only)

- The batch (gemgroup) identifiers are sorted in ascending order and assigned to three
  replicate groups in rotation (1, 2, 3, 1, 2, 3, ...).
- For each target, raw counts are summed over its cells within each replicate group,
  giving three pseudobulk samples. Control cells are summed the same way.
- If a screen has fewer than three batches, the analysis stops and the design is
  revised under section 10 before any expression values are examined.

Reason: batches are the only replicate structure in these data. Rotation over sorted
identifiers is fixed in advance and does not depend on any outcome.

## 4. Inclusion filters

| Filter | Value | Reason |
|---|---|---|
| Cells per replicate (essential-scale) | at least 10 in each of the 3 replicates | Ten is the default minimum in muscat's pseudobulk test (`pbDS(min_cells = 10)`). It is a convention; I found no study that derives it. The paper reports a median above 100 cells per perturbation, so about 33 per replicate is typical and most targets should pass. |
| Cells per target (genome-wide) | at least 25 | Same reasoning without replicates. Applied only if cell counts are available in the file. |
| Knockdown fraction | at least 0.5 | No published threshold was found. 0.5 is my own cut-off, set well below the paper's median knockdown (85.5% in K562, 91.6% in RPE1) so that only clear failures are removed. Because it is arbitrary, H1 and H3 are repeated with cut-offs of 0.3 and 0.7 and all three results are reported. |
| Target expression too low to measure knockdown | target kept and flagged | Removing them would bias toward highly expressed targets. They are excluded only from analyses that use knockdown as a covariate. |

- Knockdown fraction = 1 − CPM(target gene, perturbed) / CPM(target gene, control),
  computed on counts pooled over replicates.
- "Too low to measure" means the target gene fails the gene filter below.
- Gene filter: `edgeR::filterByExpr` with default arguments, run once per cell line on
  all pseudobulk samples with the target as the group. Every perturbation in a cell
  line then uses the same gene set.
- The number of targets removed by each filter is reported.

## 5. Differential expression (essential-scale screens only)

- edgeR quasi-likelihood pipeline: `DGEList`, `normLibSizes`, `estimateDisp`,
  `glmQLFit`, `glmQLFTest`.
- One model per target: its three samples against the three control samples, design
  `~ replicate + condition`.
- Multiple testing: Benjamini-Hochberg within each target, FDR < 0.05.
- The target gene itself is excluded from every response metric.

## 6. Response metrics

**Expressed set.** Genes with CPM ≥ 10 in the pooled control profile of that screen.

**Primary metric (all analyses): effect norm.** For each target, counts are pooled over
its cells and converted to log2 CPM with a prior count of 2 (`edgeR::cpm(log = TRUE,
prior.count = 2)`). The log2 fold change against the pooled control is taken for every
gene in the expressed set except the target. The metric is the Euclidean norm of that
vector.

**Secondary metric (essential-scale only): DE gene count.** The number of genes with
FDR < 0.05 in section 5, target excluded.

**Noise floor.** 200 pseudo-perturbations are drawn from control cells. Each has as
many cells as the median target in that screen, drawn without replacement, and goes
through the same replicate rule, DE model and metrics. The remaining control cells
serve as the control for that draw.

Reason for one primary metric: the genome-wide data have no replicates, so a DE gene
count cannot be computed there. Fixing the effect norm as primary also removes the
option of choosing the better-looking metric afterwards.

Known weakness: with fewer cells the fold changes are noisier and the norm is larger.
Strongly dependent genes lose cells, so this noise alone could produce the correlation
predicted by H1. The decision rule for H1 therefore requires the partial correlation
as well.

## 7. Hypotheses and decision rules

### 7.1 H1 (confirmatory): response size tracks dependency

- Data: K562 genome-wide targets that pass section 4 and have a DepMap gene effect.
- Test A: Spearman correlation between the effect norm and the K562 gene effect.
- Test B: partial Spearman correlation controlling for cell count, baseline expression
  of the target (log2 CPM in control) and knockdown fraction. Targets flagged in
  section 4 are excluded from Test B.
- Confidence intervals: percentile bootstrap over targets, 2,000 resamples, 95%.
- **H1 is supported if** the upper bound of the interval is below 0 in both Test A and
  Test B. More negative gene effect means stronger dependency, so the predicted sign
  is negative.
- If cell counts per target are not available for the genome-wide data, Test B is run
  without that covariate and this is recorded in section 10 as a weakening of H1.
- The paper's value (rho = −0.51 against CRISPRi growth phenotypes) is shown next to
  the result for comparison. Matching its size is not part of the decision rule,
  because knockout and knockdown measure different things.

### 7.2 H2 (exploratory): discordant targets

- Group 1: top quartile of dependency (most negative gene effect) and bottom quartile
  of effect norm.
- Group 2: bottom quartile of dependency and top quartile of effect norm.
- Over-representation test: `fgsea::fora`, background = all targets in the H1 set.
- Gene sets: MSigDB Hallmark and GO Biological Process, sets with 10 to 500 genes.
- All sets with BH-adjusted p < 0.05 are reported. No decision rule; this analysis
  describes the groups and does not test a prediction.

### 7.3 H3 (confirmatory): responses are conserved between K562 and RPE1

- Targets: those passing section 4 in both screens and whose effect norm is above the
  95th percentile of the noise floor in both screens.
- Genes: the intersection of the two expressed sets, target excluded.
- Conservation score: Pearson correlation between the K562 and RPE1 log2 fold change
  vectors (as defined in section 6) for the same target.
- Null distribution: 10,000 random pairs of a K562 target with a different RPE1
  target, drawn from the same target set.
- **H3 is supported if** the median conservation score is above the 95th percentile
  of the null distribution, and at least half of the targets are individually above
  that percentile.
- Sensitivity analysis: the same test on targets with knockdown ≥ 0.8 in both screens.
- Follow-up (exploratory): over-representation test on the bottom decile of
  conservation scores, same gene sets and background rule as H2.

Reason for the noise-floor restriction: a target with no detectable response has two
noise vectors, and their correlation is near zero for reasons unrelated to cell type.

### 7.4 RPE1 dependency (exploratory, only if the data exist)

Spearman correlation between the conservation score and the absolute difference in
gene effect between K562 and the RPE1-derived model. Reported with a bootstrap
interval. No decision rule.

## 8. Positive and negative controls

These are checked after step 5 of the runbook. Steps 6 and 7 do not start until all
of them pass.

| Control | Pass rule |
|---|---|
| Negative: pseudo-perturbations | At least 95% of the 200 draws have 10 or fewer DE genes. |
| Knockdown matches the paper | Before the knockdown filter is applied, the median knockdown fraction is within 10 percentage points of the published medians: 85.5% for K562 and 91.6% for RPE1. The definitions are not identical, which is why a margin is allowed. |
| Proteasome subunits (PSMA1 to PSMA7, PSMB1 to PSMB7 present in the library) | The median pairwise correlation of their fold change vectors is above the 95th percentile of 10,000 random target pairs. |
| HSPA5 knockdown | The Hallmark unfolded protein response set has a positive enrichment score with BH-adjusted p < 0.05 (`fgsea`, genes ranked by the signed test statistic). |

- If HSPA5 is not in the library or fails section 4, that row is skipped and recorded.
  No substitute gene is chosen after the fact.
- If a control fails, the cause is found and fixed in steps 2 to 5 and recorded in
  section 10. Thresholds in this section are not changed to make a control pass.

## 9. Reporting commitments

- H1, H2 and H3 are reported whatever the outcome.
- Any analysis not described in this file is labelled post hoc in the README.
- The README states the number of targets at each filtering step.

## 10. Deviations

2026-12-01. The genome-wide file stores mean counts per filtered cell. For 71 of
585 non-targeting profiles, the filtered cell count was missing. To retain all
controls in the pooled reference, I recovered the unique integer denominator
between one and the recorded unfiltered cell count that reproduced the profile.
Every reconstructed gene count divided by that denominator reproduced the
released mean at its stored precision. All targeting profiles had recorded cell
counts. The essential-screen DE results were available when I inspected these
inputs. I had not examined DepMap effects or changed the H1 covariates.

2026-12-01. Section 7.4 anticipated one RPE1-derived model. The 26Q3 model
metadata identify six RPE1 subclones and five have gene-effect rows. After
checking the model IDs and before computing their correlations, I chose to
report the specified exploratory test separately for every available subclone.
