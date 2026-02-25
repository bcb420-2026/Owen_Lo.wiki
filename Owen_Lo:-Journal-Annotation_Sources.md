= 6. Annotation Sources =

== 6.1 Finding an Annotation Data Set ==
: Objective
; Choose an annotation data set for human genes and find out information about it

Time expected: 1h; Taken 1h; Date started 2026-02-24; Completed 2026-02-24

=== GENCODE ===

: What sort of data is it? What sort of information does it offer us?
(GENCODE)[https://www.gencodegenes.org/] is a database of gene annotations based on the function of the different associated transcripts. GENCODE provides functional classification, setting gene biotypes based on transcript functions, as well as tags offering specific functional insights into some gene models, including susceptibility of sequences to particular phenomena such as stop-codon readthrough. 

: When and where was it published? 
GENCODE was originally published in 2006 in the Genome Research journal, [https://doi.org/10.1186/gb-2006-7-s1-s4]. It was initially developed as part of the pilot phase of the ENCODE project, which seeks to build a comprehensive list of functional elements in the human genome.

: Is this annotation set updated regularly or is it a static source?
The human GENCODE gene set is updated regularly, with human release 49 frozen in the February of 2025. 

: Where can I find this data?
GENCODE human releases can be downloaded from their (FTP site)[https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/], or from their main (website)[https://www.gencodegenes.org/human/]. The current version of GENCODE is also the default gene set in the Ensembl genome browser.

: How is the data formatted and released? Does it exist in some sort of standard file format?
The data is released in GTF and GFF3 files, with TAB-separated columns for various gene location associated characteristics, such as chromosome name and genomic start and end locations, and a column of key-value pairs with functional information and metadata.

: What identifiers are associated with these annotations?
Annotations are always mapped to Ensembl gene identifiers, and may also be mapped to HAVANA gene and transcript identifiers, CCDS gene identifiers, Ensembl protein identifiers, HGNC identifiers and MGI identifiers.

