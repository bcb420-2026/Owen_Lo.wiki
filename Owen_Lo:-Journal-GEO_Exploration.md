= GEO Exploration = 

== 2.1 GEO Exploration Exercises ==

; Objective
: Add GEO expression exercises bookdown to my repo and complete exercises 

Time estimated: 3 h; taken 4h; date started: 2026-01-21; date completed: 2026-01-25

=== Progress ===

; Pulling and rendering bookdown repo

Bookdown repo added to Owen_Lo repo as a subtree with: 

: git remote add external https://github.com/bcb420-2026/Exercise_Finding_Expression_data.git

: git subtree add --prefix=in_class_exercises/using_geometadb external main --squash

And pushed to remote repository.

docker container run with /home/rstudio/projects in the container volume mapped to the in_class_exercises directory and working directory in the Rstudio console set to projects

Attempt 1 to render using_geometadb
: bookdown::render_book(".")
gets an Error. 

Attempt again after setting the working directory to using_geometadb gets no Error (but takes an hour and a half). 
Clicking_geometadb/docs/index.html takes me to the rendered book in the browser.

; GEOmetadb tutorial

'''Chapter 3. Setting up GEOmetadb'''

When the book was rendered it seems that the code inside of it was run. Results for code blocks are already rendered and files are installed.
: file.info('GEOmetadb.sqlite')
shows that the SQLite mirror of GEO metadata has already been downloaded.

After connecting to the database with 
: library(DBI)
: library(RSQLite)
: con <- dbConnect(SQLite(), 'GEOmetadb.sqlite')
the expected tables and fields can be presented.

'''Chapter 4. Exploring Platforms (GPL)'''

```R
num_platforms <- dbGetQuery(con, 'select count(*) as n from gpl')
num_platforms
```
shows that there are 25880 platforms

```R
uniq_tech <- dbGetQuery(con, 'select distinct technology from gpl')
NROW(uniq_tech)
```
shows that there are 18 distinct technologies used by the platforms.

```R
num_uniq_tech <- dbGetQuery(con, 'select technology, count(*) as Num_Platforms from gpl group by technology')
# Quick plot
library(ggplot2)
plot_df <- subset(num_uniq_tech, !is.na(technology))
 ggplot(plot_df, aes(x = technology, y = Num_Platforms)) +
   geom_col() + coord_flip()
```
produces a bar plot showing the number of platforms employing each unique technology; high-throughput sequencing and in-situ oligonucleotide are the most used.

Restricting to human,
```R
num_uniq_tech_human <- dbGetQuery(con, "select technology, count(*) as Num_Platforms from gpl where organism = 'Homo sapiens' group by technology order by Num_Platforms desc")
num_uniq_tech_contain_human <- dbGetQuery(con, "select technology, count(*) as Num_Platforms from gpl where organism like '%Homo sapiens%' group by technology order by Num_Platforms desc")

library(dplyr)

uniq_tech_all <- bind_rows(
  transform(num_uniq_tech_human, type = 'human only'),
  transform(num_uniq_tech_contain_human, type = 'contains human'),
  transform(num_uniq_tech, type = 'All species')
)

ggplot(uniq_tech_all, aes(technology, Num_Platforms, fill = type)) +
  geom_col(position = 'dodge') + coord_flip() +
  theme(legend.position = 'bottom') +
  ggtitle('Platforms that contain human vs human only')
```
produces a plot that shows, for each unique technology, the number of platforms employing it that have all species data, that contain human data, and that have human only data. Although over 10,000 platforms use high-throughput sequencing, very few of them contain human data. 

; Exercises: Inspect Specific GEO Series

R script to extract metadata pertaining to each of the specific GEO series from the SQLite database:
```R
library(GEOmetadb)
library(RSQLite)
library(dplyr)
library(dbplyr)
library(tidyr)

con <- dbConnect(SQLite(), "GEOmetadb.sqlite")

#create vector of gse ids 
gse_ids <- c("GSE201427", "GSE166530", "GSE162183", "GSE186458", "GSE264108")

# extract series (gse) metadata from the SQLite database
series_info <- tbl(con, "gse") %>%
  filter(gse %in% gse_ids) %>%
  select(gse, title, summary, type, pubmed_id, contact, web_link) %>%
  collect()
View(series_info)

# extract platform (gpl) metadata
platform_info <- tbl(con, "gse_gpl") %>%
  filter(gse %in% gse_ids) %>%
  left_join(tbl(con, "gpl"), by = "gpl") %>%
  select(gse, gpl, title, technology, distribution, organism) %>%
  distinct() %>%
  collect()
View(platform_info)

# extract sample (gsm) metadata
samples_info <- tbl(con, "gse_gsm") %>%
  filter(gse %in% gse_ids) %>%
  left_join(tbl(con, "gsm"), by = "gsm") %>%
  select(gse, gsm, title, 
         source_name_ch1, organism_ch1, characteristics_ch1,
         molecule_ch1, treatment_protocol_ch1, extract_protocol_ch1, label_protocol_ch1,
         description, type) %>%
  collect()
View(samples_info)

samples_info %>% count(gse)
```

'''GSE201427'''
# Expression  profiling by high throughput sequencing
# Uses human pancreatic ductal adenocarcinoma cells
# 8 samples with associated SRA total RNA data
# 5 control samples, 3 treated with siRNA targeting splicing factor 3b subunit 1

'''GSE166530'''
# Expression profiling by high throughput sequencing
# Uses human cells obtained by nasopharyngeal and oropharyngeal swabs from patients negative vs positive for COVID-19
# 41 samples associated with SRA total RNA data
# 5 negative control samples, 36 COVID-19 positive

'''GSE162183'''
# Expression profiling by high throughput sequencing
# Uses skin cells from the lesion region of human psoriasis patients vs skin cells from a similar region from humans negative for psoriasis
# 6 samples associated with SRA total RNA data
# 3 healthy control samples, 3 positive for psoriasis

'''GSE186458'''
# Methylation profiling by high throughput sequencing
# Uses human cells of 39 different types from healthy tissue samples
# 253 samples associated with SRA genomic DNA data
# All samples were from healthy tissue. There were o control and experimental groups, as no differential analysis was performed.

5. I couldn't find any information about GSE264108 in the GEOmetadb SQLite database. This is because the database was created before GSE264108 was uploaded to GEO. The database is from 2024-03-06 and GSE264108 was added 2024-04-16.

=== Conclusion and Outlook ===
Bookdown files can be easily added to a repo and rendered in Docker. Rendering a bookdown runs all the code inside of it, so in some cases, such as in this exercise, when the book contained code to download the GEOmetadb SQLite file, rendering a book may take a long time.

Raw metadata concerning series of interest can be easily extracted from the SQLite database with dplyr piping. However, I am still having trouble obtaining platform data. Be aware of the date of your GEOmetadb SQLite file; the file used here is from 2 years ago. 

To do: figure out why I was unable to extract platform data, and the columns in the table I created were left unfilled. 
