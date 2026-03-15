= GSEA =

; Objective: Perform GSEA preranked analysis using the mesenchymal vs immuno rank file, genesets from the baderlab collection from 2025/09/01 containing GOBP with no IEA and pathways, using a max geneset size of 200, a min size of 15, and geneset permutation

Time expected: 1h; taken ; data started: 2026/03/15; date completed: 2026/03/15

== Progress ==
Going to baderlab index, we can find the desired geneset file at /EM_Genesets/September_01_2025/Human/symbol/Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt

I downloaded the file with the following R script: 

```R
gmt_url = "https://download.baderlab.org/EM_Genesets/September_01_2025/Human/symbol/Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt"

dest_file = file.path(getwd(), "Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt")

if(!file.exists(dest_file)){
  download.file(
    gmt_url,
    destfile=dest_file
  )
}

```

Then I load the rank file and the genesets with the GSEA software GUI and run the analysis with GSEAPreRanked, setting max size to 200 and keeping min size at 15, setting number of permutations to 1000, and setting Collapse/Remap to gene symbols to No_Collapse, since the rank file already uses gene symbols.

= Interpretation questions = 

; 1. Explain the reasons for using each of the above parameters.
* Since we're running a preranked analysis, we need to use a ranked gene list like MesenvsImmuno_RNASeq_ranks.rnk, in which genes are already assigned ranks according to significance and direction of the difference in their expression between conditions (mesenchymal vs immunoreactive expression type tumour), and arranged according to the ranks. 
* We use the genesets from the baderlab collection including GO biological process genesets not IEA and all pathway genesets since this provides us with a broader collection of genesets than using any single annotation source, and filters out terms inferred from electronic annotation, which are less reliable than manually annotated terms. 
* We set geneset size between 15 and 200 to filter out very small genesets, which provide less stability for statistical calculations and are thus more likely to show enrichment by chance, and large gene sets which encompass many loosely related pathways and are too broad to provide valuable information.
* We set number of permutations to 1000 to establish a statistically sound null distribution against which to measure the signal of our data. By randomly shuffling the terms 1000 times, GSEA estimates the qualities of the data when there is no real relationship between condition and term enrichment, and then determines the significance of the enrichment of the terms in the data by their divergence from these results.

; 2. What is the top gene set returned for the Mesenchymal sub type? What is the top gene set returned for the Immunoreactive subtype? For each of the genesets answer the questions: What is its pvalue, ES, NES and FDR associated with it; How many genes in its leading edge; What is the top gene associated with this geneset.
* The top gene set returned for the Mesenchymal subtype is named HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION, from the MSigDB hallmark database. Its p value is 0.0, its ES is 0.86283517, its NES is 2.569435, its FDR q-value is 0.0. There are 85 genes in its leading edge. The top gene in this geneset is FBN1 (fibrillin-1).
* The top geneset returned for the Immunoreactive subtype is named HALLMARK_INTERFERON_ALPHA_RESPONSE, from the MSigDB hallmark database. Its p value is 0.0, its ES is -0.8528943, its NES is -2.936175, and its FDR q-value is 0.0. There are 59 genes in its leading edge. The top gene in this geneset is GBP4 (guanylate binding  protein 4).

