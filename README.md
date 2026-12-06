# From RNA-seq to reporter metabolites: integrative analysis in practice

A hands-on workshop (about 3 hours) for the Systems Biology module (7BBG1004) and the MSc Microbiome in Health and
Disease, King's College London. This morning's lecture showed two routes from omics data to biology: data-driven
(statistics and networks) and model-driven (reading the data through a genome-scale metabolic model). In this
workshop you take both routes, in R, on real tumour RNA-seq data: differential expression, gene set analysis with
PIANO, reporter metabolites on a human GEM, and co-expression modules.

It follows on from last week's constraint-based modelling workshop.

## What you need

- `Integrative_workshop.Rmd`: the R Markdown notebook you work in (open it in RStudio)
- `Integrative_workshop_student.R`: the same workshop as a plain R script, if you prefer scripts to notebooks.
  Run it line by line with *Ctrl/Cmd + Enter*. Both versions have a **hint and a small runnable example** for
  every TODO, and the questions to answer on the worksheet
- `worksheet/worksheet.md` (or the printable `worksheet/worksheet.html` / `worksheet.pdf`): the tasks and questions,
  with space for your answers. Fill it in as you go: the report at the end is built from it.
- `slides/`: the short deck shown at the start of each part
- `data/`: the data (TCGA liver cancer RNA-seq, GO gene sets, the human GEM): about 19 MB, nothing to download
- `R/workshop_functions.R`: helper functions, including the reporter-metabolite algorithm (worth reading)
- R 4.2 or newer and RStudio, with the packages below

## Set up (once, before the session: about 15 minutes)

Install R (https://cran.r-project.org) and RStudio (https://posit.co/download/rstudio-desktop/). Download this
repository (green **Code** button → *Download ZIP*, or `git clone`) and unzip it. Open RStudio, then in the console:

```r
source("install_packages.R")     # after setwd() to this folder, or open the file and click Source
```

It installs DESeq2 and piano (Bioconductor) and igraph, ggplot2 and rmarkdown (CRAN). Then open
`Integrative_workshop.Rmd` from this folder (*File → Open File*) and run the first code chunk. If it prints the
package versions, `17995 genes x 50 tumours` and 25 Early / 25 Late, you are ready.

**Working directory.** RStudio runs the chunks of an `.Rmd` in the folder of the file, so the paths `data/...` and
`R/...` work as long as you opened the notebook from this folder. If you see *cannot open file 'data/...'*, use
*Session → Set Working Directory → To Source File Location*.

## Contents

| Part | Question | Method | Time |
|---|---|---|---|
| A | Which genes change between early and late tumours? | DESeq2 | 35 min |
| B | Which processes change, and in which direction? | gene set analysis with PIANO | 30 min |
| – | break | | 15 min |
| C | Around which metabolites is the change concentrated? | reporter metabolites | 45 min |
| D | Which genes change together, and does that agree with C? | co-expression network, modules | 35 min |
| – | report | | 20 min |

## How to work

- Run each chunk with the green arrow (or *Ctrl/Cmd + Shift + Enter*), from the top.
- Chunks marked **TODO** are yours to complete: replace each `...` with your code. Until you do, that chunk (and
  sometimes a later chunk that uses its result) shows an error. This is expected.
- Stuck? Open the blue **Hint and example** box above the TODO (in the R script: the `# HINT` lines). The example
  shows the function on toy data, and only creates objects called `toy_*`, so it is safe to run.
- Questions marked **Q** (in the orange boxes) are on the worksheet, word for word. Write short answers: a number
  and one or two sentences of explanation.
- Before each part, write down your **prediction** on the worksheet first, then run the code. Being wrong is the
  useful part.
- If R gets into a strange state: *Session → Restart R*, then *Run → Run All Chunks Above*.

Common pitfalls: the sample order of the metadata must match the columns of the count matrix; DESeq2 compares
against the *first* factor level, so set `Early` first; use adjusted p-values (`padj`), not `pvalue`, to call genes
significant; the GEM uses Ensembl IDs and the gene sets use gene symbols; a reporter metabolite with a huge or a tiny
neighbourhood needs a second look.

Solutions are released after the session.

## Credits

Cheng Zhang, King's College London. Adapted from the integrative analysis workshop materials by Rui Benfeitas
(TCGA liver cancer data set, gene sets and reference model). Uses DESeq2 (Love et al., *Genome Biol* 2014), piano
(Väremo et al., *Nucleic Acids Res* 2013), the reporter-metabolite algorithm (Patil and Nielsen, *PNAS* 2005), the
human metabolic model HMR2 (Mardinoglu et al., *Nat Commun* 2014), MSigDB GO gene sets (Subramanian et al., *PNAS*
2005) and igraph (Csárdi and Nepusz, 2006). Data: The Cancer Genome Atlas (TCGA-LIHC).

The material may be freely reused for teaching, with attribution.
