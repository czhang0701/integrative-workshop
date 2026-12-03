# Worksheet: from RNA-seq to reporter metabolites

**Systems Biology hands-on workshop · King's College London**

Name: ______________________________ &nbsp;&nbsp; Partner: ______________________________

Work through the notebook `Integrative_workshop.Rmd` and fill in this sheet as you go. For every part:

1. **Predict** first, on paper, before you run any code. A guess with a reason is enough.
2. **Run** the notebook and complete the **TODO** chunks.
3. **Record** the numbers in the tables.
4. **Explain** in the answer boxes: a number plus one or two sentences.

Your short report (about 250 words, end of the sheet) summarises these answers. The comparison throughout is
**late-stage versus early-stage** liver tumours (25 each): "up" means higher in late-stage tumours.

---

## Part A · Which genes change? Differential expression with DESeq2 (35 min)

**✏️ Predict.** Out of about 18,000 genes, how many do you expect to differ between early and late tumours at
FDR < 0.05: tens, hundreds or thousands? More up or more down?

> &nbsp;
>
> &nbsp;

**Task A1–A2.** Build the DESeq2 data set, run DESeq2 and count the significant genes.

| Threshold | Significant | Up in late | Down in late |
|---|---|---|---|
| FDR < 0.05 | | | |
| FDR < 0.01 | | | |
| FDR < 0.05 and \|log2FC\| > 1 | | | |

Genes kept after filtering: ________ &nbsp;&nbsp; Top three genes (symbol, direction): ______________________________

**Q A1.** How do the numbers change with the stricter thresholds? Which threshold would you use, and why?

> &nbsp;
>
> &nbsp;

**Q A2.** In the volcano plot, some genes have a large fold change but are not significant. Pick one and explain
why (look at `baseMean` and `lfcSE`).

> &nbsp;
>
> &nbsp;

**Q A3.** What does FDR < 0.05 promise about your list of genes?

> &nbsp;
>
> &nbsp;

---

## Part B · Which processes change, and in which direction? PIANO (30 min)

**✏️ Predict.** Late tumours are less differentiated than early ones. Which kinds of processes do you expect to go
up, and which down?

> &nbsp;
>
> &nbsp;

**Task B1–B2.** Run PIANO and count the gene sets with an adjusted p-value below 0.05.

| Class | Gene sets with p adj < 0.05 |
|---|---|
| distinct-directional, up | |
| distinct-directional, down | |
| non-directional | |
| mixed-directional, up | |
| mixed-directional, down | |

Distinct-directional sets at the smallest possible p-value (1/1001): up ______ &nbsp;&nbsp; down ______

Three processes that go up: ______________________________________________________________

Three processes that go down: ____________________________________________________________

**Q B1.** Explain the difference between distinct-directional and mixed-directional with one of your own gene sets.

> &nbsp;
>
> &nbsp;

**Q B2.** Which metabolic processes change, and in which direction?

> &nbsp;
>
> &nbsp;

**Q B3.** Many sets have the smallest possible p-value, yet none is significantly *up* at FDR < 0.05. Why can
1,000 permutations not give an adjusted p-value below 0.05 here, and what would you change?

> &nbsp;
>
> &nbsp;

**Q B4.** A highly significant gene from Part A may not appear in any significant process. Give two reasons.

> &nbsp;
>
> &nbsp;

---

## Part C · Around which metabolites is the change concentrated? Reporter metabolites (45 min)

**✏️ Predict.** Name two metabolites you expect to be reporters in late tumours, given your answers to Part B.

> &nbsp;
>
> &nbsp;

**Task C1.** One metabolite by hand: cytosolic citrulline (`M_m01588c`).

| Metabolite | Neighbouring genes k | Z (naive) | p (naive) | background mean μ | background sd σ | Z corrected | p corrected |
|---|---|---|---|---|---|---|---|
| citrulline [c] | | | | | | | |

**Q C1.** Why are the random scores not centred on zero in this data set, and what does the correction do to the
answer?

> &nbsp;
>
> &nbsp;

**Task C2–C3.** Significant metabolites (p < 0.05): all genes ______ &nbsp; up ______ &nbsp; down ______

| Test | Top reporter metabolites (name [compartment], number of genes) |
|---|---|
| all genes | |
| only up | |
| only down | |
| only down, 5–100 genes | |
| significant in both up and down | |

**Q C2.** What story do the top reporter metabolites tell about late-stage tumours? Think of what a healthy
hepatocyte does.

> &nbsp;
>
> &nbsp;
>
> &nbsp;

**Q C3.** Why can a metabolite be significant in both the up and the down test? Use one of your examples.

> &nbsp;
>
> &nbsp;

**Q C4.** Where do the reporter metabolites agree with Part B, and what does the model add?

> &nbsp;
>
> &nbsp;

---

## Part D · Which genes change together? Co-expression modules (35 min)

**✏️ Predict.** If you correlate the 500 most variable DE genes across 50 tumours, how many big modules do you
expect, and will a module mix up- and down-regulated genes?

> &nbsp;
>
> &nbsp;

**Task D1–D2.**

Correlation cut-off (90th percentile): ______ &nbsp; Genes / edges in the network: ______ / ______ &nbsp; Modularity: ______

| Module | Genes | Up / down in late | Hub genes | Top processes |
|---|---|---|---|---|
| | | | | |
| | | | | |
| | | | | |

**Task D3.** Neighbours of your top five reporter metabolites (down test, 5–100 genes) in the network:

| Metabolite | In network | Module(s) |
|---|---|---|
| | | |
| | | |
| | | |

**Q D1.** Is there a clear module structure? Use your modularity value.

> &nbsp;
>
> &nbsp;

**Q D2.** Do the modules agree with Parts B and C? Which module carries the lost liver functions?

> &nbsp;
>
> &nbsp;

**Q D3.** Why keep only the top 10% of correlations, and why only positive ones here?

> &nbsp;
>
> &nbsp;

---

## Report (about 250 words)

One or two sentences per part, using your numbers: **A** how many genes change and in which direction; **B** which
processes go up and down; **C** your top reporter metabolites, with the pitfalls in mind; **D** the module structure
and whether it agrees with C; **Next step** how you would test one finding (a context-specific model, metabolomics or
an experiment). Include one figure.

> &nbsp;
>
> &nbsp;
>
> &nbsp;
>
> &nbsp;
>
> &nbsp;
>
> &nbsp;
>
> &nbsp;
>
> &nbsp;
