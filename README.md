# snp_finder

R functions for (i) selecting a restricted set of SNPs able to discriminate a panel of varieties and (ii) identifying wheat lines/varieties from KASP/Biomark genotyping results by comparison with a reference SNP matrix.

These functions accompany the article:

> **Metelli, G., Bonarrigo, M., Sestili, F., Blasi, E., & Masci, S. (2027)**. A new high-throughput SNP-based KASP-powered approach for food traceability: Durum wheat application at the beginning of the pasta supply chain. Food Control, 195, 112881. https://doi.org/10.1016/j.foodcont.2026.112881


## Requirements

- R ≥ 4.4.0 (developed and tested with R 4.4.3)
- The following R packages:
  - [`tidyverse`](https://www.tidyverse.org/) ≥ 2.0.0 (provides `dplyr` ≥ 1.0.0 and `purrr` ≥ 1.0.0, both required)
  - [`readxl`](https://readxl.tidyverse.org/)

Install them once with:

```r
install.packages(c("tidyverse", "readxl"))
```

## Usage

Download or clone this repository, then start R (or RStudio) **from the repository folder** and load the functions:

```r
source("snp_finder.R")
```

`source()` attaches `tidyverse` and `readxl` automatically (via `library()`), so no further setup is needed.

## Functions

| Function | Description |
|---|---|
| `snp_finder(dataset)` | Iteratively selects the SNPs that split the varieties in the most balanced way until all varieties are discriminated. Returns the vector of selected probes. |
| `wheat_line_finder(out_biomark, reference)` | Compares Biomark genotypes of one or more samples with a reference matrix and returns the compatible varieties. |
| `import_biomark_results(path)` | Reads a Biomark `.xlsx` export and removes `Invalid`, `No Call` and `NTC` calls. |
| `cal_maf(dataset)` | Computes minor allele frequency, alleles and number of observations for each probe. |
| `rm_het(dataset)` | Removes the probes (columns) with at least one heterozygous call (IUPAC codes K, R, W, S, M, Y). |
| `halve_snpdf(dataset)` | Internal helper of `snp_finder()`: splits a dataset (or a list of datasets) using the probe with the highest MAF. |
| `homozigosity(x)`, `invalid_ratio(x)`, `paste_results(x, result)` | Internal helpers of `wheat_line_finder()`. |

## Input formats

**`snp_finder()`**: a `data.frame` with varieties in the row names and probes (SNPs) in the columns. Cells contain the called base (e.g. `A`, `C`, `G`, `T`) or `NA` for missing data. Heterozygous calls can be removed beforehand with `rm_het()`.

**`wheat_line_finder()`**

- `out_biomark`: the output of `import_biomark_results()` on the Biomark X9 Excel export (columns `Name`, `Assay` and `Final` are used). Allowed calls are `XX`, `YY` (homozygous) and `XY` (heterozygous). Duplicated sample names are not allowed.
- `reference`: a `data.frame` with reference varieties in the row names and probes in the columns, containing `XX`, `YY` or `NA`. `NA` is treated as compatible with any allele.

## Test

The folder `cursa_genotyping/` contains example data. From the repository folder, run:

```r
source("snp_finder.R")

# 1. Selection of a minimal SNP set discriminating the varieties
df <- read.csv("test_data/genotyping_data.txt",
               row.names = 1, sep = ",", check.names = FALSE)
selected_snps <- snp_finder(df)
selected_snps

# 2. Identification of lines from Biomark results
ref <- read.table("test_data/reference.txt", check.names = FALSE)
res <- import_biomark_results("test_data/example_biomark.xlsx")
wlf <- wheat_line_finder(res, ref)
wlf
```

`snp_finder()` prints progress messages of the form `Discriminated N varieties using M variants`, and returns the selected probes. If the remaining varieties cannot be separated by any other SNP, it reports how many varieties are left undiscriminated.

### Output of `wheat_line_finder()`

A `data.frame` with one row per sample:

| Column | Content |
|---|---|
| `Sample` | Sample name |
| `Varieties` | Reference varieties compatible with the sample genotype (comma-separated) |
| `Hom_SNPs` | Homozygous probes used to filter the reference |
| `Het_SNPs` | Heterozygous probes (recorded, not used for filtering) |
| `Invalid_SNPs` | Reference probes without a valid call in the sample |
| `Homozigosity` | Homozygous calls / (homozygous + heterozygous calls) |
| `Invalid_SNPs_ratio` | Invalid probes / all probes |

Results can be saved with:

```r
write.csv(wlf, "line_finder_results.csv", row.names = FALSE)
```

## Repository content

```
snp_finder.R          # functions
test_data/     # example data used in the test above
README.md
LICENSE
```

## Citation

If you use these functions, please cite the article above.

## License

Distributed under the GPL-3.0 license. See `LICENSE` for details.
