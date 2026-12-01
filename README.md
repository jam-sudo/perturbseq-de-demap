# Perturb-seq pseudobulk differential expression

This step compares each target gene with non-targeting controls in the Replogle K562 and RPE1 essential-gene screens. The replicate assignment, inclusion filters and edgeR model follow sections 3–5 of the [preregistration](PREREGISTRATION.md).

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

`genes.tsv` records the screen-wide `filterByExpr` decision for each Ensembl ID. For every included target, `readRDS("results/tables/<screen>/by_target/<target_id>.rds")` returns one row per tested gene with its Ensembl ID as the row name. Positive logFC means higher expression in perturbed cells. FDR is adjusted within each target across all tested genes, including the target itself. The gene-level RDS files are generated locally. The positive and negative controls in section 8 are pending.

Run `python tests/test_pseudobulk.py` to check both commands on a small fixture, including a direct comparison with edgeR.
