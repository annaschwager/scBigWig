
# scBigWig

scBigWig is a small R package that exports pseudobulk BigWig tracks directly from Signac/Seurat objects.

It supports:

- Export from a single metadata column
- Export from multiple metadata columns in one pass
- CPM and per-cell normalization
- Objects assembled from multiple fragment files
- Efficient one-pass fragment dispatching

## Installation

```r
remotes::install_github("annaschwager/scBigWig")

OR 

remotes::install_github(
  "annaschwager/scBigWig",
  INSTALL_opts = c("--no-multiarch", "--with-keep.source")
)
```

## Quick start

```r
library(scBigWig)

export_group_bigwigs(
  object = seu,
  assay = "bin_50k_h3k4me1",
  groupBy = "cell_type",
  genome = "mm10",
  outdir = "my_path/bigwigs",
  tmpdir = "my_path/bigwig_tmp",
  normMethod = "cpm",
  tileSize = 200,
  group_prefix = "h3k4me1"
  threads = 8
)


export_multi_group_bigwigs(
  object = seurat,
  assay = "bin_50k_h3k27me3",
  group_cols = c(
    "cell_type",
    "treatment"),
  genome = "hg38",
  outdir = "my_path/bigwigs",
  tmpdir = "my_path/bigwig_tmp",
  normMethod = "cpm",
  tileSize = 200,
  group_prefix = "h3k27me3",
  threads = 12
)

```

## Available normalization methods

- `ncells`: average signal per cell
- `cpm`: counts per million fragments
- `cp10k`: counts per 10,000 fragments
- `none`: raw coverage
<br>
<br>

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](...)
