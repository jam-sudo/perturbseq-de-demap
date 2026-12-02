# Perturb-seq responses and genetic dependency

The Replogle screens measure transcriptional responses to gene knockdown. The [preregistration](PREREGISTRATION.md) defines the comparisons with K562 dependency (H1), discordant targets (H2), and conservation between K562 and RPE1 (H3).

## Reproduce the analysis

Place the two [raw single-cell files](data/README_data.md) in `data/raw/`. The analysis used R 4.6.1 with edgeR 4.10.7 and Python 3.12.14 with NumPy 2.5.5 and h5py 3.16.0. Run from the project root. Choose a fresh run directory. The optional final R argument sets the number of workers (default 1).

```sh
Rscript -e 'renv::restore(prompt = FALSE)'
run=data/derived/reproduction
python python/pseudobulk.py data/raw/K562_essential_raw_singlecell_01.h5ad "$run/counts/K562"
python python/pseudobulk.py data/raw/rpe1_raw_singlecell_01.h5ad "$run/counts/RPE1"
OPENBLAS_NUM_THREADS=1 Rscript R/pseudobulk_de.R "$run/counts/K562" "$run/de/K562" 4
OPENBLAS_NUM_THREADS=1 Rscript R/pseudobulk_de.R "$run/counts/RPE1" "$run/de/RPE1" 4
```

Each screen has three replicate groups defined by rotating through sorted GEM batches. Cells are pooled by target Ensembl ID across guides and transcripts. The Python step writes the batch assignment, sample cell counts, gene annotations and a sample-by-gene matrix of little-endian 32-bit raw counts in sample and gene table order.

Three RPE1 targets (`NEDD8-MDP1`, `PRSS50`, `RBM14-RBM4`) have a missing Ensembl ID in the source and no matching expression gene. Their original symbols identify them in the output. Each is evaluated separately under the preregistered low-expression rule.

## Results

| Screen | Cells | GEM batches | Input targets | Removed for cell counts | Removed for knockdown | Targets tested | Genes per test |
|---|---:|---:|---:|---:|---:|---:|---:|
| [K562](results/tables/K562/targets.tsv) | 310,385 | 48 | 2,057 | 137 | 152 | 1,768 | 8,563 |
| [RPE1](results/tables/RPE1/targets.tsv) | 247,914 | 56 | 2,393 | 553 | 76 | 1,764 | 8,749 |

The cell totals include non-targeting controls. Target counts exclude controls. Of the tested targets, 176 in K562 and 249 in RPE1 had unmeasurable knockdown and were retained under section 4.

Under `results/tables/<screen>/`, `targets.tsv` gives replicate cell counts, inclusion flags, knockdown and the number of other genes with FDR < 0.05. Missing DE counts mean the target was excluded. Missing knockdown means the target gene was absent from the expression matrix or failed the screen-wide expression filter. These targets remain eligible if their cell counts pass.

`genes.tsv` records the screen-wide `filterByExpr` decision for each Ensembl ID. For every included target, `readRDS("results/tables/<screen>/by_target/<target_id>.rds")` returns one row per tested gene with its Ensembl ID as the row name. Positive logFC means higher expression in perturbed cells. FDR is adjusted within each target across all tested genes, including the target itself. The gene-level RDS files are generated locally.

Run `python tests/test_pseudobulk.py` to check both commands on a small fixture, including a direct comparison with edgeR.

## Controls and conservation

Both essential screens passed the applicable section 8 controls. The negative control draws used 121 cells in K562 and 72 in RPE1, the median across input targets. Each draw used the remaining non-targeting cells as its reference. The knockdown medians use measurable targets that passed the cell-count filter.

| Control | K562 | RPE1 |
|---|---:|---:|
| Draws with ≤10 DE genes | 200/200 (maximum 7) | 200/200 (maximum 9) |
| Median knockdown (published median) | 82.6% (85.5%) | 90.8% (91.6%) |
| Median proteasome correlation (random-pair 95th percentile) | 0.443 (0.177) | 0.741 (0.487) |
| HSPA5 unfolded protein response | Skipped, knockdown 45.5% | ES 0.734, adjusted p = 6.78 × 10⁻¹³ |

For the proteasome control, fold changes use section 6 and omit both paired targets. Six K562 and seven RPE1 subunits passed the filters. The HSPA5 test ranks genes by signed square root of the edgeR F statistic and adjusts across the Hallmark collection. The [control tables](results/controls/) include individual draws and the RPE1 enrichment results.

**H3 was not supported.** The screens shared 2,055 target IDs. Of these, 1,490 had at least 10 cells in each replicate of both screens. At the primary knockdown cutoff, 1,343 remained and 638 exceeded both noise floors (effect norm 19.72 for K562 and 29.34 for RPE1). Their median same-target correlation was 0.174, below the random-pair 95th percentile of 0.240. Only 225 of 638 targets exceeded that percentile. No Hallmark or GO Biological Process set was enriched in the bottom decile at BH-adjusted p < 0.05.

| Knockdown cutoff | After cell and knockdown filters | Above both noise floors | Median correlation | Null 95th percentile | Targets above null |
|---|---:|---:|---:|---:|---:|
| 0.5 (primary) | 1,343 | 638 | 0.174 | 0.240 | 35.3% |
| 0.3 | 1,427 | 667 | 0.176 | 0.233 | 37.6% |
| 0.7 | 1,141 | 517 | 0.162 | 0.213 | 38.1% |
| 0.8, measurable in both screens | 708 | 330 | 0.148 | 0.201 | 37.0% |

The [conservation tables](results/conservation/) contain the per-target correlations, effect norms, and noise draws. Each noise draw uses the screen-wide expressed set and a disjoint control pool. All random draws use seed 20261117. Enrichment uses MSigDB human 2026.1.

## Genome-wide screen

The K562 genome-wide file contains 10,673 targeting profiles and 585 non-targeting profiles. Keeping the largest profile per target left 9,866 targets. The 25-cell minimum removed 136. The primary knockdown filter removed another 975, leaving 8,755 eligible before matching to DepMap. This includes 2,161 with unmeasurable knockdown. The 0.3 and 0.7 cutoffs retained 9,214 and 7,826 targets respectively. See the [genome-wide target table](results/genome_wide/targets.tsv).

**H1 was supported.** Of the 8,755 eligible targets, 8,476 had a K562 gene effect in DepMap Public 26Q3. Test B used the 6,457 with measurable knockdown. Both bootstrap intervals were below zero at all three knockdown cutoffs. The published comparison was ρ = −0.51 against CRISPRi growth phenotypes. Here the outcome is the DepMap knockout gene effect.

| Knockdown cutoff | Test A, n | Spearman ρ (95% CI) | Test B, n | Partial Spearman ρ (95% CI) |
|---|---:|---|---:|---|
| 0.5 (primary) | 8,476 | −0.200 (−0.221, −0.177) | 6,457 | −0.358 (−0.378, −0.337) |
| 0.3 | 8,912 | −0.206 (−0.226, −0.184) | 6,893 | −0.353 (−0.370, −0.334) |
| 0.7 | 7,573 | −0.165 (−0.187, −0.141) | 5,554 | −0.351 (−0.371, −0.329) |

Test B controls for cell count, baseline target expression and knockdown. The [H1 table](results/dependency/H1.tsv) gives the percentile intervals from 2,000 bootstrap resamples.

**H2 (exploratory).** Among the 407 targets with strong dependency and small transcriptional responses, seven gene sets were enriched. Double-strand break repair and recombinational repair both had BH-adjusted p = 0.0061. Among the 376 targets with weak dependency and large responses, no set passed the 0.05 threshold. The [group 1](results/dependency/H2_group1.tsv) and [group 2](results/dependency/H2_group2.tsv) tables give all significant sets against the primary H1 background.

**RPE1 dependency (exploratory).** Five of six annotated RPE1 subclones had gene-effect rows. Each comparison used 614 targets from the primary H3 set. The correlation between conservation and the absolute K562–RPE1 difference in gene effect ranged from −0.093 to 0.132. The [per-model estimates and bootstrap intervals](results/dependency/RPE1_dependency.tsv) and [model inventory](results/dependency/RPE1_models.tsv) include the model IDs.

## Reproduce controls and hypothesis tests

Use the count and DE directories from the commands above. Place the genome-wide file, the [HGNC table](data/README_data.md), and the two DepMap CSVs in `data/raw/`. The join uses HGNC Ensembl-to-Entrez IDs, with an exact DepMap symbol match for unmapped targets. The analysis commands take a fresh output directory or file. The first enrichment run downloads the human gene sets used by msigdbr.

```sh
for screen in K562 RPE1; do
  case "$screen" in
    K562) raw=data/raw/K562_essential_raw_singlecell_01.h5ad ;;
    RPE1) raw=data/raw/rpe1_raw_singlecell_01.h5ad ;;
  esac
  python python/control_draws.py "$raw" "$run/counts/$screen" "$run/draws/$screen/draws.i32"
  OPENBLAS_NUM_THREADS=1 Rscript R/controls.R "$screen" "$run/counts/$screen" "$run/de/$screen" "$run/draws/$screen/draws.i32" "$run/controls/$screen" 4
done
Rscript R/conservation.R "$run/counts" "$run/de" "$run/draws" "$run/controls" "$run/conservation"
python python/genome_wide.py data/raw/K562_gwps_raw_bulk_01.h5ad "$run/gwps"
Rscript R/genome_wide.R "$run/gwps" "$run/controls" "$run/genome_wide/targets.tsv"
Rscript R/dependency.R "$run/genome_wide/targets.tsv" data/raw/Model.csv data/raw/CRISPRGeneEffect.csv "$run/conservation/scores_0.5.tsv" "$run/controls" "$run/dependency"
Rscript tests/check_analysis.R
```
