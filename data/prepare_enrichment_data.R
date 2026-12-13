# -----------------------------------------------------------------------------
# One-off preparation for 03_enrichment.Rmd  (run this BEFORE the course)
#
# Creates two small files in data/ so that the enrichment exercise runs offline
# (no g:Profiler server needed in class):
#   data/xtr_gene_map.csv   Pelobates gene_id -> Xenopus gene ID + label
#   data/xtr_genesets.csv   GO and Reactome gene sets for X. tropicalis,
#                           restricted to genes that occur in our data
#
# We link our genes to g:Profiler via the *Xenopus gene symbols* in
# data/annotations.csv. (The Xenopus peptide IDs in that file come from a
# different Ensembl release than g:Profiler uses, so many of them fail to
# convert or convert to the wrong gene. Symbols are much more stable.)
# Run from the exercises/ folder (paths are relative to it). Restart R first,
# so that no other packages mask tidyverse functions.
# -----------------------------------------------------------------------------

# install.packages(c("tidyverse", "gprofiler2"))
library(tidyverse)
library(gprofiler2)

# use the current g:Profiler release for both the ID conversion and the gene sets
gprofiler_url <- "https://biit.cs.ut.ee/gprofiler_archive3/e105_eg52_p16/"
set_base_url(gprofiler_url)

# 1. Map Xenopus gene symbols -> Xenopus Ensembl gene IDs (ENSXETG...) --------
annotations <- read_csv("../data/annotations.csv") |>
  filter(!is.na(xen_gene_symbol)) |>
  # some symbols look like "XB990656 [provisional:adam9]": keep the first word
  mutate(xen_label = word(xen_gene_symbol, 1))

sym2gene <- gconvert(query = unique(annotations$xen_label),
                     organism = "xtropicalis",
                     target = "ENSG",
                     mthreshold = 1,        # keep one gene per symbol
                     filter_na = TRUE) |>
  as_tibble() |>
  dplyr::select(xen_label = input, xen_gene_id = target)

gene_map <- annotations |>
  dplyr::select(gene_id, xen_label) |>
  inner_join(sym2gene, by = "xen_label") |>
  distinct(gene_id, .keep_all = TRUE)

write_csv(gene_map, "../data/xtr_gene_map.csv")

# 2. Download the g:Profiler gene sets (GMT file) for X. tropicalis -----------
# If this URL fails, open https://biit.cs.ut.ee/gprofiler/gost in a browser,
# choose Xenopus tropicalis, click "Data sources" and download the full GMT file
# with Ensembl gene IDs ("ENSG"). Save it as data/gprofiler_full_xtropicalis.ENSG.gmt.
gmt_file <- "../data/gprofiler_full_xtropicalis.ENSG.gmt"
download.file(paste0(gprofiler_url, "/static/gprofiler_full_xtropicalis.ENSG.gmt"),
              destfile = gmt_file)   # overwrites any older copy

# A GMT file has one gene set per line: ID <tab> name <tab> gene <tab> gene ...
gmt <- read_lines(gmt_file) |>
  str_split("\t")

genesets <- tibble(term_id   = purrr::map_chr(gmt, 1),
                   term_name = purrr::map_chr(gmt, 2),
                   xen_gene_id = purrr::map(gmt, \(x) x[-(1:2)])) |>
  unnest(xen_gene_id) |>
  mutate(source = str_extract(term_id, "^[A-Z]+")) |>   # GO, REAC, KEGG, TF, MIRNA, HP, ...
  filter(source %in% c("GO", "REAC")) |>
  # translate to our plot labels and keep only genes that occur in our data
  inner_join(distinct(gene_map, xen_gene_id, xen_label), by = "xen_gene_id",
             relationship = "many-to-many") |>
  distinct(term_id, term_name, source, gene = xen_label)

write_csv(genesets, "../data/xtr_genesets.csv")

# Quick checks
message(nrow(gene_map), " Pelobates genes mapped to a Xenopus gene")
message(n_distinct(genesets$term_id), " GO and Reactome terms written")
