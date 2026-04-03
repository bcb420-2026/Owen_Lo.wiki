= Assignment 1 =

__TOC__

<a href="https://github.com/bcb420-2026/Owen_Lo/blob/main/A1_Owen_Lo.Rmd">A1_Owen_Lo</a>

== 3.1 Dataset Selection ==

; Objective
: Select an interesting expression dataset suitable for use for the rest of the assignment and subsequent assignments. Looking for datasets that: 
* have good coverage
* are recent (not much older than 10y)
* have sufficient numbers of replicates 
* are collected under interesting conditions
* contain at least 2 classes or conditions (to enable diff. expression calculation)
* are mapped to unique human gene identifiers

Time estimated: 6h; taken 9h; date started: 2026-01-31; date completed: 2026-02-01

=== Progress ===
; Browsing datasets with GEOmetadb

Began with broad query to GEOmetadb for series within the last 10 years on H. sapiens using high-throughput sequencing, with filters to exclude gene atlases and single-cell datasets.
```R
library(GEOmetadb)
library(DBI)
library(RSQLite)

con <- dbConnect(SQLite(), "GEOmetadb.sqlite")

broad_q <- paste(
  "SELECT DISTINCT gse.title, gse.gse, gse.type, gse.summary, gpl.title, gpl.technology, gse.submission_date, gse.supplementary_file",
  "FROM gse JOIN gse_gpl ON gse_gpl.gse = gse.gse",
  "JOIN gpl ON gse_gpl.gpl = gpl.gpl",
  "WHERE gse.submission_date > '2016-01-01' AND",
  "gpl.organism LIKE '%Homo sapiens%' AND",
  "gpl.technology LIKE '%high-throughput sequencing%' AND",
  "gse.summary NOT LIKE '%tumor%' AND",
  "gse.title NOT LIKE '%atlas%' AND",
  "gse.title NOT LIKE '%single-cell%'"
)
candidates <- dbGetQuery(con, broad_q)
dim(candidates)
```
The response included 6407 series, too many to initially parse. 

I narrowed it down further by filtering for series with supplementary files that seemed to contain counts, then used those filtered series to query the database for associated samples and sample sources. I filtered for datasets with between 50 and 70 different samples to ensure a high, but not unwieldy, number of replicates and at least 2 different sample sources to ensure that samples are taken from different experimental conditions.
```R
library(dplyr)

series_of_interest <- candidates$gse[grep("count|cnt", candidates$supplementary_file, ignore.case = TRUE)]

sample_source_q <- paste(
  "SELECT DISTINCT gse.gse, gsm.source_name_ch1",
  "FROM gse JOIN gse_gsm ON gse_gsm.gse = gse.gse",
  "JOIN gsm ON gse_gsm.gsm = gsm.gsm",
  "WHERE gse.gse IN (",
  paste0("'", paste(series_of_interest, collapse = "','"), "'"),
  ")"
)
soi_with_sources <- dbGetQuery(con, sample_source_q)

samples_q <- paste(
  "SELECT DISTINCT gse.gse, gsm.gsm",
  "FROM gse JOIN gse_gsm ON gse_gsm.gse = gse.gse",
  "JOIN gsm ON gse_gsm.gsm = gsm.gsm",
  "WHERE gse.gse IN (",
  paste0("'", paste(series_of_interest, collapse = "','"), "'"),
  ")"
)
soi_with_gsm <- dbGetQuery(con, samples_q)

many_sources <- soi_with_sources %>% 
  group_by(gse) %>%
  filter(n() >= 5) %>%
  ungroup()
series_many_sources <- unique(many_sources$gse)

many_samples <- soi_with_gsm %>% 
  group_by(gse) %>% 
  filter(n() >= 100) %>% 
  ungroup()
series_many_samples <- unique(many_samples$gse)

high_cov <- intersect(series_many_sources, series_many_samples)
length(high_cov)
```
This gave me 49 series which I could browse manually, looking for datasets collected under interesting conditions and mapped to unique human gene identifiers.

I picked out series GSE110487, published Dec 03 2018, entitled ''Whole blood transcriptome analysis of Septic shock patients according to early therapy response''.
In this study, transcriptome reads were taken of blood samples extracted from 17 septic shock patients who responded positively to early supportive hemodynamic therapy and 14 patients who responded negatively, at two time points after ICU admission. 

The conditions in this dataset are interesting because both groups are afflicted by the same infection and both receive the same treatment, but differ in their response to the treatment. 

=== Conclusion and Outlook ===
When singling out items from a large database, it's useful to employ parsing heuristics, such as my specifications against inclusions of certain keywords within the titles and summaries of series to rule out many series with characteristics I wasn't interested in. Your filters do not necessarily have to be watertight if they help narrow your search down to items of interest.

Now that I've chosen a dataset, I'll need to pull the data and begin gene identifier mapping.

== 3.2 Identifier Mapping and Cleaning ==

; Objective 
: Download the data associated with GSE110487, assess map genes to HUGO gene symbols and clean.

Time estimated: 4h; taken 8h; date started: 2026-01-03; date completed: 2026-01-09

=== Progress ===
; Downloading data

I started off by fetching metadata associated with GSE110487 and its supplementary file. There is only one supplementary file associated with the series, a table of raw counts, so I wrote my script to check whether that file already exists locally before downloading it if it does not.

The data uses ENSG identifiers, so those should map without too much trouble to hgnc symbols.

The sample names in the raw counts file are not coded according to treatment response, so I extracted the title and source attribute for all the GSM identifiers in the series and put that information in a dataframe.

; Assessing data quality

The main thing is to make sure that data quality doesn't vary significantly across experimental conditions.

It looks like mean and standard deviation of library size, as well as proportions of zero expression and low expression genes, are very close across samples from responder and nonresponder patients, and samples taken at time points 1 and 2. There are probably no discrepancies in data quality to worry about.

; Mapping genes
After mapping ENSG IDs to HGNC symbols, there are 1980 rows without HGNC symbols, 17455 rows that share an HGNC symbol with at least one other row, and two rows that share an ENSG ID. 

After tryinhg again using an ensembl version from close to the date of my data, I actually got 875 rows without HGNC symbols, 20206 rows sharing HGNC symbols and 8 rows sharing ENSG IDs. It's good to have less unmapped rows, but the number of cases of multiple ENSG IDs mapping to the same HGNC symbol is even more problematic. Since these are a significant proportion of the data, they'll need to be dealt with sensibly.

Turns out that I was incorrectly filtering for unmapped rows. I was only fitering rows where there was no hgnc_symbol value, but I needed to also filter rows where the hgnc_symbol value was the empty string. So there are 20178 unmapped rows, 28 rows sharing HGNC symbols and 8 rows sharing ENSG IDs. So rows sharing identifiers won't be an issue, but unmapped rows will. 

I'll sum together rows with different ENSG IDs sharing a HUGO symbol. There's a good chance they're splice variants of the same gene, since the study doesn't use any probing, so combining counts together should give a good reflection of that gene's expression. I'll keep duplicates of rows that map to multiple HUGO symbols, they're most likely transcripts that map to multiple genes. Since this is a minuscule proportion of the data, the skewing of library sizes won't really matter. Since this data is more than 7 years old, unmapped rows are probably deprecated ORFs or have outdated ENSG IDs. I'll just filter them out for now and come back to them.

I'll filter out low expression genes earlier in the workflow, so that I can filter mapped and unmapped genes, and compare how both categories get reduced.

After removing low expression genes from the unmapped rows, there are only 1907 left, which is less than a tenth. Removing low expression genes from the mapped rows leaves 13673, which is more than a third. So in general the unmapped rows were much lower in expression, and few of them would have made it into the analysis anyways. They account for less than a seventh of the total rows with significant expression. It still hurts to throw them away, but it won't reduce the information in the data by as much as I'd feared.

; Cleaning data

I want to proceed with the DESeq2 package, so need to convert data to DESeqDataSet format. DESeqDataSetFromMatrix requires a matrix of counts and a dataframe with column metadata. 
The count matrix can be taken from the raw_counts_by_hgnc dataframe, and the sample_conditions dataframe I made to contain sample metadata earlier can be used as the dataframe if I use the sample column as the rownames instead of the GSM identifiers. Specifying the design model as ~ response + time_point, so I can get DE results between response and time point groups.

It looks like DESeq doesn't have any built in functions for cleaning out low expression values, so I'll actually do that before collating my counts to a DESeqDataSet object. That way, I can also use cleaning results to assess my earlier decision to filter out unmapped rows.

=== Conclusion and Outlook ===
Filtering low expression genes can actually give you a good evaluation of different groups in your dataset. By comparing the subset of unmapped rows in my data before and after filtering out low expression genes, I discovered that it was not nearly as significant a proportion as I had initially thought. Unfortunately, it still was a loss, and goes to show how it can be difficult to derive information that holds up to contemporary standards from older datasets.

I've determined that the quality of the data is quite constant across sample groups. Next, I'll normalize counts and get an idea of sample clustering and the overall consistency of the data.

== 3.3 Normalization ==
; Objective
: Normalize the counts in my data and create visualizations of the effects of normalization

Time estimated: 3h; taken: 2h; date started: 2026-01-09; date completed: 2026-01-09

=== Progress ===
; Normalization

The study identifies most genes as not being differentially expressed, so RLE normalization should be good for this data. 

DESeq2's differential expression analysis is meant to work on raw counts, so I'll store the normalized counts separately. That way, I can compare them with the un-normalized counts, too.

; MDS plots

MDS plots using the un-normalized and normalized counts will let me visualize the effects of normalization. 

I'll use edgeR's function for generating MDS plots from SummarizedExperiment objects, since it seems easier to feed in the sample metadata that way. 

I created two SummarizedExperiment objects from my sample data and my un-normalized and normalized count data, respectively, and created MDS plots of each of them with edgeR. The plot created with the un-normalized data and the plot created with the normalized data are nearly identical. 

The clustering of samples in the same response group or time point is noticeable, although not greatly pronounced. Does that suggest there won't be huge differences in expression? Not sure right now how to visualize based on both response and time at once.

After changing my model design to be based on the interaction of response and time point, I was able to colour code the plot based on which combined response and time group the samples belonged to and observe that samples clustered according to their set of both conditions.

=== Conclusion and Outlook ===
Normalization, and the characteristics of the data before and after normalization, helped evaluate the data's consistency. Since sample distances didn't change much with normalization, biological variation probably has a much stronger effect than technical variation in the data. 

Next, I'll assay for differential expression between my sample groups.

== 3.4 Differential Gene Expression ==
; Objective
: Assess and visualize differential gene expression

Time estimated: 4h, taken: ; date started: 2026-01-09; date completed: 

=== Progress ===

; Calculating differential expression

I've run DESeq's DE calculation on my data, but it seems like I can only get DE between the two response groups, or between the two time groups, not between combinations of response and time groups. 

I think it's an issue with my model design: response + time_point only gives the effect of response group averaged across time points or of time points averaged across response.

; Changing model and recalculating differential expression

I've gone back to the start of the workbook and added a column to my sample metadata produced by the interaction of response and time_point, so each sample maps to a combination of both conditions. I'll use that interaction column as my model design so that I can compare between different combination groups. 

After calculating DE again, I can look at DE results between any two combinations of response and time point.

DESeq gives Wald test p-values and FDR corrected p-values for the genes. I don't really see a reason to use the Wald p-vals, the adjusted ones are gonna be way more accurate for RNA seq. I'll take adjusted p-value < 0.05 as my threshold for DE genes.

There are no DE genes between responder and non-responder groups at time point 2, 67 DE genes between responder and non-responder groups at time point 2, 846 DE genes between time point 1 and 2 in non-responders, and 1613 DE genes between time point 1 and 2 in responders. 

I'll focus on the difference between responder and non-responder groups at time point 2, since I'm interested in how the two patient groups' epigenetic responses differ. Since there were no significantly DE genes at time point 1, analyzing the DE genes at time point 2 will tell me which genes were regulated differently between responders and non-responders over the 48 hours between the time points as a result of the same conditions. 

; Visualizing differential expression

I'll make a volcano plot of the genes based on DE in R vs NR at T2, and I'll make a heatmap of the top DE hits for R vs NR at T2.

I annotated the samples in the heatmap according to combination of response and time groups, I thought it would be confusing to have annotations for both response and time separately.

In the heatmap, R and NR samples are mutually separate at T2, but not T1, and T1 and T2 are mutually separate for R, but not NR. This is as expected, since the genes being plotted are differentially expressed between R and NR at T2, while no genes are differentially expressed between R and NR at T1, meaning they're genes that change in expression from T1 to T2, and change differentially between R and NR groups. The fact that R samples cluster apart from each other at T1 and T2, but not NR samples, indicates that many of the changes in expression that occur over time as a result of hemodynamic therapy and differentiate responders and non-responders occur in responders, which checks out with intuition on the effects of the treatment.

=== Conclusion and Outlook ===

There are no significant differences in gene expression between patients who respond to hemodynamic therapy and patients who do not before the treatment is applied, but after the treatment is applied, responders seem to experience greater regulatory effects, and undergo greater changes in gene expression than non non-responders. 

To elaborate on these observation, it would be useful to compare sets of genes that are differentially expressed between T1 and T2 in responders and between T1 and T2 in non-responders. Are the genes that undergo expression changes in non-responders a subset of those that undergo expression changes in responders? Or are they largely disparate? Or are they the same, but downregulated rather than upregulated or vice versa?
