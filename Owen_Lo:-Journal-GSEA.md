= GSEA =

; Objective: Perform GSEA preranked analysis using the mesenchymal vs immuno rank file, genesets from the baderlab collection from 2025/09/01 containing GOBP with no IEA and pathways, using a max geneset size of 200, a min size of 15, and geneset permutation

Time expected: 1h; taken ; data started: 2026/03/15; date completed: 2026/03/15

== Progress ==
Going to baderlab index, we can find the desired geneset file at /EM_Genesets/September_01_2025/Human/symbol/Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt

I downloaded the file with the following R script: 

gmt_url = "https://download.baderlab.org/EM_Genesets/September_01_2025/Human/symbol/Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt"

dest_file = file.path(getwd(), "Human_GOBP_AllPathways_withPFOCR_no_GO_iea_September_01_2025_symbol.gmt")

if(!file.exists(dest_file)){
  download.file(
    gmt_url,
    destfile=dest_file
  )
}