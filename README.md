# Transcriptomic Analysis of an 8-Week Ketogenic Diet in Human Whole Blood (GSE351605)

An end-to-end, reproducible paired differential expression and pathway enrichment pipeline analyzing human whole-blood Tag-RNA-Seq data before and after an 8-week ketogenic diet intervention (`GSE351605`).

## Key Findings

- **Asymmetric transcriptional response:** Paired analysis across 20 subjects (40 matched pre/post samples) identified **182 significantly downregulated** and **33 significantly upregulated** genes (`FDR < 0.05`, `|log2FC| > 0.5`).
- **Top differential genes:** Downregulated genes include `HBD`, `SLC6A8`, `AHSP`, `TSPO2`, and `HMGB3`; upregulated genes include `ERCC5`, `NFYC-AS1`, and `MIR186`.
- **Enriched pathways (downregulated genes):**
  - **Erythrocyte differentiation & development** (`GO:0030218`, `GO:0045648`, `GO:0048821`)
  - **Myeloid cell differentiation & development** (`GO:0045639`, `GO:0030099`, `GO:0061515`), consistent with suppressed myeloid/inflammatory signatures reported in the original study
  - **Mitophagy, autophagy, protein ubiquitination, and mRNA stabilization** (`Mitophagy`, `GO:0010508`, `GO:0016567`, `GO:0048255`)

## Visualizations

### Volcano Plot (Post vs. Pre)
![Volcano Plot](figures/GSE351605_volcano.png)

### Top 10 Enriched Pathways (Downregulated Genes)
![Enrichment Bar Plot](figures/GSE351605_enrichment_bar.png)

## Dataset & Methods

- **Source:** NCBI GEO accession **`GSE351605`** (whole blood, Tag-RNA-Seq, normalized counts; 20 subjects / 40 paired pre- and post-intervention samples).
- **Workflow:**
  1. **Metadata Alignment (`scripts/01_inspect_and_align.py`):** Parsed `series_matrix.txt` and matched 40 annotated paired samples against `normalized_counts.txt`, excluding 8 unannotated extraneous samples.
  2. **Low-Expression Filtering (`scripts/02_filter_low_counts.py`):** Retained genes with normalized expression `> 1` in at least 10 samples, reducing 61,897 features to ~15,000 expressed genes.
  3. **Paired Differential Expression (`scripts/03_paired_deg.py`):** Computed paired `log2` fold changes (Post vs. Pre), paired two-sided t-tests (`scipy`), and Benjamini–Hochberg FDR correction. Significance thresholds: `FDR < 0.05` and `|log2FC| > 0.5`.
  4. **Visualization (`scripts/04_volcano_plot.py`):** Generated the labeled volcano plot with `matplotlib`.
  5. **Pathway Enrichment (`scripts/05_enrichment.py`):** Ran Enrichr over-representation analysis via `gseapy` against `GO_Biological_Process_2023` and `KEGG_2021_Human` on the 182 downregulated genes.

## Limitations

Because `GSE351605` is bulk whole-blood RNA-seq, transcriptional changes in erythrocyte- and myeloid-related pathways cannot distinguish intrinsic intracellular regulation from shifts in blood cell-type proportions. Cell-type deconvolution or single-cell RNA-seq would be required to separate these effects.

## How to Reproduce

1. **Install dependencies:**
   ```bash
   pip install -r requirements.txt