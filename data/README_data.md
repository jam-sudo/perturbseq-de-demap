# Data sources

Source release v1 of [Replogle et al., Genome-scale Perturb-seq](https://doi.org/10.25452/figshare.plus.20029387.v1). Both files were verified against the release MD5 on 2026-12-01. K562 was available locally and linked into this project on that date. RPE1 was downloaded on that date.

| File | Bytes | MD5 |
|---|---:|---|
| [K562_essential_raw_singlecell_01.h5ad](https://ndownloader.figshare.com/files/35773219) | 10,661,879,995 | `4f1122ce1c7f13299a68df6459a266d3` |
| [rpe1_raw_singlecell_01.h5ad](https://ndownloader.figshare.com/files/35775606) | 8,700,873,216 | `6a2a9d0d2bf4ec147f4d1104043b268c` |

The [K562 genome-wide raw pseudobulk file](https://ndownloader.figshare.com/files/35774443) comes from the same release. Downloaded 2026-12-01, 374,587,922 bytes, release MD5 `4570b53c9d62ff6df281e622f0350060` verified. Each profile stores a per-cell mean. Multiplying by the filtered cell count recovers the pooled counts. For 71 non-targeting profiles the filtered cell count is missing. In each case exactly one integer up to the unfiltered count reproduces the means. The preparation script checks that dividing every recovered count by its cell count reproduces the released float exactly.

Human Hallmark and GO Biological Process sets are from MSigDB 2026.1.Hs via msigdbr 26.1.1. The R package versions are in `renv.lock`.

The [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt?generation=1796135915113316) supplies Ensembl and Entrez gene IDs for the DepMap join. Save it as `data/raw/hgnc_complete_set.txt`. Downloaded 2026-12-01, 17,062,111 bytes, MD5 `85dc565196c99c0326337db6a590c6e0`.

[DepMap Public 26Q3](https://depmap.org/portal/data_page/?tab=allData&release=DepMap+Public+26Q3) was released on 2026-09-30. Both files were downloaded on 2026-12-01 and verified against the MD5 values in the portal's download catalog.

| File | Bytes | MD5 |
|---|---:|---|
| `CRISPRGeneEffect.csv` | 497,139,964 | `a0a87b48137996f620437604b8c2eb79` |
| `Model.csv` | 789,805 | `a7423dbf345fcf5a822ab5fc7e854e5c` |
