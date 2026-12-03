############################################################
## 11A_build_NHP_MSigDB_C7C8.R
##
## RUN LOCALLY - INTERNET REQUIRED
##
## Purpose:
##   1. Download human MSigDB C7 and C8
##   2. Retrieve human -> Macaca fascicularis orthologues
##      from Ensembl BioMart
##   3. Preserve orthology provenance
##   4. Generate NHP-adapted C7/C8 gene sets
##   5. Export a simple human <-> NHP lookup table
##
## The resulting directory is transferred to the HPC.
############################################################

install.packages('msigdbr')

suppressPackageStartupMessages({
  library(msigdbr)
  library(biomaRt)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

options(timeout = 1200)

output_dir <- "MSigDB_NHP_mapping"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


## =========================================================
## 1. Download MSigDB C7 and C8
## =========================================================

message("Downloading MSigDB C7...")

c7 <- msigdbr(
  species = "Homo sapiens",
  collection = "C7"
)

message("Downloading MSigDB C8...")

c8 <- msigdbr(
  species = "Homo sapiens",
  collection = "C8"
)


## Identify current gene-symbol field

symbol_candidates <- c(
  "gene_symbol",
  "human_gene_symbol"
)

symbol_col <- symbol_candidates[
  symbol_candidates %in% colnames(c7)
][1]

if (is.na(symbol_col)) {
  stop("Could not identify gene-symbol column in msigdbr.")
}


c7_clean <- c7 |>
  transmute(
    collection = "C7",
    pathway = gs_name,
    human_symbol = .data[[symbol_col]]
  ) |>
  filter(
    !is.na(human_symbol),
    human_symbol != ""
  ) |>
  distinct()


c8_clean <- c8 |>
  transmute(
    collection = "C8",
    pathway = gs_name,
    human_symbol = .data[[symbol_col]]
  ) |>
  filter(
    !is.na(human_symbol),
    human_symbol != ""
  ) |>
  distinct()


msig <- bind_rows(
  c7_clean,
  c8_clean
)


human_genes <- sort(
  unique(msig$human_symbol)
)


message(
  "Unique human C7/C8 genes: ",
  length(human_genes)
)


## =========================================================
## 2. Connect to current Ensembl
## =========================================================

message("Connecting to Ensembl BioMart...")

human_mart <- useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl"
)

## =========================================================
## 2–6. Retrieve NHP Orthologues via msigdbr (Macaca mulatta)
## =========================================================

message("Downloading NHP (Macaca mulatta) C7/C8 gene sets...")

# Download Macaca mulatta C7 and C8
c7_nhp_raw <- msigdbr(
  species = "Macaca mulatta",
  collection = "C7"
)

c8_nhp_raw <- msigdbr(
  species = "Macaca mulatta",
  collection = "C8"
)

# Combine C7 and C8 NHP gene sets
msig_nhp_raw <- bind_rows(
  c7_nhp_raw |> mutate(collection = "C7"),
  c8_nhp_raw |> mutate(collection = "C8")
)

# Detect Human vs NHP symbol columns dynamically across msigdbr versions
human_sym_col <- intersect(c("human_gene_symbol", "gene_symbol"), colnames(msig_nhp_raw))[1]
human_ens_col <- intersect(c("human_ensembl_gene", "ensembl_gene"), colnames(msig_nhp_raw))[1]

# Extract Human-to-NHP ortholog mapping table
mapping <- msig_nhp_raw |>
  transmute(
    human_symbol = .data[[human_sym_col]],
    nhp_symbol = gene_symbol,
    human_ensembl_id = .data[[human_ens_col]],
    nhp_ensembl_id = ensembl_gene
  ) |>
  filter(
    !is.na(human_symbol), human_symbol != "",
    !is.na(nhp_symbol), nhp_symbol != ""
  ) |>
  distinct()

## =========================================================
## 7 & 8. Retain Usable Orthologues
## =========================================================

mapping <- mapping |>
  mutate(
    human_symbol = trimws(human_symbol),
    nhp_symbol = trimws(nhp_symbol)
  ) |>
  filter(
    !is.na(human_symbol), human_symbol != "",
    !is.na(nhp_symbol), nhp_symbol != ""
  ) |>
  distinct()

message("\nUsable human-NHP orthology rows: ", nrow(mapping))
message("Human genes with >=1 NHP orthologue: ", n_distinct(mapping$human_symbol))


## =========================================================
## 9. Determine Mapping Multiplicity
## =========================================================

multiplicity <- mapping |>
  group_by(human_symbol) |>
  summarise(
    n_nhp_orthologues = n_distinct(nhp_symbol),
    .groups = "drop"
  )

mapping <- mapping |>
  left_join(multiplicity, by = "human_symbol") |>
  mutate(
    mapping_class = case_when(
      n_nhp_orthologues == 1 ~ "single_NHP_orthologue",
      n_nhp_orthologues > 1 ~ "multiple_NHP_orthologues",
      TRUE ~ "unknown"
    )
  )


## =========================================================
## 10. Full Mapping Table
## =========================================================

write.csv(
  mapping,
  file.path(output_dir, "02_C7_C8_human_to_NHP_orthologues_full.csv"),
  row.names = FALSE
)


## =========================================================
## 11. Simple Two-Column Lookup
## =========================================================

simple_lookup <- mapping |>
  select(human_symbol, nhp_symbol) |>
  distinct() |>
  arrange(human_symbol, nhp_symbol)

write.csv(
  simple_lookup,
  file.path(output_dir, "03_C7_C8_human_to_NHP_orthologues_2column.csv"),
  row.names = FALSE
)


## =========================================================
## 12. Human Genes Without an NHP Mapping
## =========================================================

unmapped <- tibble(human_symbol = human_genes) |>
  anti_join(simple_lookup, by = "human_symbol")

write.csv(
  unmapped,
  file.path(output_dir, "04_human_genes_without_NHP_orthologue.csv"),
  row.names = FALSE
)


## =========================================================
## 13. Join Orthologues Back Onto MSigDB
## =========================================================

# Avoid duplicate column clashes during join
msig_join_prep <- msig |> select(collection, pathway, human_symbol)

msig_nhp <- msig_join_prep |>
  left_join(mapping, by = "human_symbol", relationship = "many-to-many")

write.csv(
  msig_nhp,
  file.path(output_dir, "05_C7_C8_pathway_gene_mapping_full.csv"),
  row.names = FALSE
)


## =========================================================
## 14. NHP-Adapted Pathway Membership (RDS Gene Lists)
## =========================================================

msig_nhp_mapped <- msig_nhp |>
  filter(!is.na(nhp_symbol), nhp_symbol != "") |>
  distinct(collection, pathway, nhp_symbol, .keep_all = TRUE)

# Option A: Idiomatic dplyr + tidyr approach (Recommended)
C7_NHP <- msig_nhp_mapped |>
  filter(collection == "C7") |>
  group_by(pathway) |>
  summarise(symbols = list(unique(nhp_symbol)), .groups = "drop") |>
  deframe()

C8_NHP <- msig_nhp_mapped |>
  filter(collection == "C8") |>
  group_by(pathway) |>
  summarise(symbols = list(unique(nhp_symbol)), .groups = "drop") |>
  deframe()

# Option B: Base R split fix (if you prefer split/lapply)
# C7_NHP <- msig_nhp_mapped |>
#   filter(collection == "C7") |>
#   split(~ pathway) |>
#   lapply(function(df) unique(df$nhp_symbol))

saveRDS(C7_NHP, file.path(output_dir, "06_C7_NHP_gene_sets.rds"))
saveRDS(C8_NHP, file.path(output_dir, "07_C8_NHP_gene_sets.rds"))
## =========================================================
## 15. Global Mapping QC
## =========================================================

global_qc <- tibble(
  metric = c(
    "Unique human C7/C8 genes",
    "Human genes with NHP orthologue",
    "Human genes without NHP orthologue",
    "Human genes with multiple NHP orthologues",
    "Unique NHP orthologue symbols",
    "C7 NHP pathways",
    "C8 NHP pathways"
  ),
  value = c(
    length(human_genes),
    n_distinct(mapping$human_symbol),
    nrow(unmapped),
    sum(multiplicity$n_nhp_orthologues > 1),
    n_distinct(mapping$nhp_symbol),
    length(C7_NHP),
    length(C8_NHP)
  )
)

write.csv(
  global_qc,
  file.path(output_dir, "08_global_mapping_QC.csv"),
  row.names = FALSE
)


## =========================================================
## 16. Pathway-Level Mapping QC
## =========================================================

human_sizes <- msig |>
  group_by(collection, pathway) |>
  summarise(human_gene_count = n_distinct(human_symbol), .groups = "drop")

nhp_sizes <- msig_nhp_mapped |>
  group_by(collection, pathway) |>
  summarise(nhp_orthologue_count = n_distinct(nhp_symbol), .groups = "drop")

pathway_qc <- human_sizes |>
  left_join(nhp_sizes, by = c("collection", "pathway")) |>
  mutate(
    nhp_orthologue_count = replace_na(nhp_orthologue_count, 0L),
    mapping_percent = 100 * nhp_orthologue_count / human_gene_count
  )

write.csv(
  pathway_qc,
  file.path(output_dir, "09_pathway_mapping_QC.csv"),
  row.names = FALSE
)


## =========================================================
## 17–19. Export Original Membership, Session Info & Summary
## =========================================================

write.csv(
  msig,
  file.path(output_dir, "10_original_human_C7_C8_membership.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "11_sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\n==============================================\n")
cat("MSigDB -> NHP MAPPING COMPLETE\n")
cat("==============================================\n\n")
print(global_qc)
cat("\nOutput directory:\n  ", normalizePath(output_dir), "\n", sep = "")
cat("\n==============================================\n")

#-----Stop here----#

## =========================================================
## 3. Discover Macaca fascicularis homology attributes
##
## This avoids assuming that BioMart uses the same
## attribute names across releases.
## =========================================================

# attrs <- listAttributes(
#   human_mart
# )
# 
# 
# macaque_attrs <- attrs |>
#   filter(
#     grepl(
#       "fascicularis|crab.eating|maca",
#       description,
#       ignore.case = TRUE
#     ) |
#       grepl(
#         "mfascicularis",
#         name,
#         ignore.case = TRUE
#       )
#   )
# 
# 
# write.csv(
#   macaque_attrs,
#   file.path(
#     output_dir,
#     "00_Ensembl_Macaca_attributes.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# message("\nPotential Macaca fascicularis attributes:")
# 
# print(
#   macaque_attrs[, c("name", "description")]
# )
# 
# 
# ## =========================================================
# ## 4. Identify required BioMart attributes
# ## =========================================================
# 
# find_attribute <- function(patterns, table) {
#   
#   for (p in patterns) {
#     
#     hits <- table |>
#       filter(
#         grepl(
#           p,
#           description,
#           ignore.case = TRUE
#         )
#       )
#     
#     if (nrow(hits) > 0) {
#       return(hits$name[1])
#     }
#   }
#   
#   NA_character_
# }
# 
# 
# nhp_gene_id_attr <- find_attribute(
#   c(
#     "Macaca fascicularis gene stable ID",
#     "Crab-eating macaque gene stable ID"
#   ),
#   macaque_attrs
# )
# 
# 
# nhp_symbol_attr <- find_attribute(
#   c(
#     "Macaca fascicularis gene name",
#     "Crab-eating macaque gene name",
#     "associated gene name"
#   ),
#   macaque_attrs
# )
# 
# 
# orthology_attr <- find_attribute(
#   c(
#     "orthology type",
#     "homology type"
#   ),
#   macaque_attrs
# )
# 
# 
# human_identity_attr <- find_attribute(
#   c(
#     "%id.*query",
#     "query.*%id"
#   ),
#   macaque_attrs
# )
# 
# 
# nhp_identity_attr <- find_attribute(
#   c(
#     "%id.*target",
#     "target.*%id"
#   ),
#   macaque_attrs
# )
# 
# 
# cat(
#   "\nDetected attributes:\n",
#   "NHP Ensembl ID: ", nhp_gene_id_attr, "\n",
#   "NHP symbol:     ", nhp_symbol_attr, "\n",
#   "Orthology type: ", orthology_attr, "\n",
#   "Human %ID:      ", human_identity_attr, "\n",
#   "NHP %ID:        ", nhp_identity_attr, "\n",
#   sep = ""
# )
# 
# 
# if (
#   is.na(nhp_gene_id_attr) ||
#   is.na(nhp_symbol_attr)
# ) {
#   
#   stop(
#     paste0(
#       "\nCould not automatically identify the required ",
#       "Macaca fascicularis BioMart attributes.\n\n",
#       "Inspect:\n",
#       file.path(
#         output_dir,
#         "00_Ensembl_Macaca_attributes.csv"
#       )
#     )
#   )
# }
# 
# 
# ## =========================================================
# ## 5. Assemble query attributes
# ## =========================================================
# 
# query_attributes <- c(
#   "hgnc_symbol",
#   "ensembl_gene_id",
#   nhp_gene_id_attr,
#   nhp_symbol_attr
# )
# 
# 
# optional_attrs <- c(
#   orthology_attr,
#   human_identity_attr,
#   nhp_identity_attr
# )
# 
# 
# query_attributes <- unique(
#   c(
#     query_attributes,
#     optional_attrs[
#       !is.na(optional_attrs)
#     ]
#   )
# )
# 
# 
# ## =========================================================
# ## 6. Query in batches
# ##
# ## More robust than sending the entire MSigDB collection
# ## in a single BioMart request.
# ## =========================================================
# 
# batch_size <- 500
# 
# batches <- split(
#   human_genes,
#   ceiling(
#     seq_along(human_genes) /
#       batch_size
#   )
# )
# 
# 
# message(
#   "\nBioMart batches: ",
#   length(batches)
# )
# 
# 
# mapping_list <- vector(
#   "list",
#   length(batches)
# )
# 
# 
# for (i in seq_along(batches)) {
#   
#   message(
#     "Querying batch ",
#     i,
#     "/",
#     length(batches),
#     " (",
#     length(batches[[i]]),
#     " genes)"
#   )
#   
#   
#   mapping_list[[i]] <- getBM(
#     attributes = query_attributes,
#     filters = "hgnc_symbol",
#     values = batches[[i]],
#     mart = human_mart
#   )
#   
#   
#   Sys.sleep(0.5)
# }
# 
# 
# orthology_raw <- bind_rows(
#   mapping_list
# )
# 
# 
# write.csv(
#   orthology_raw,
#   file.path(
#     output_dir,
#     "01_Ensembl_orthology_raw.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 7. Standardize column names
# ## =========================================================
# 
# rename_if_present <- function(df, old, new) {
#   
#   if (
#     !is.na(old) &&
#     old %in% colnames(df)
#   ) {
#     names(df)[names(df) == old] <- new
#   }
#   
#   df
# }
# 
# 
# mapping <- orthology_raw
# 
# 
# names(mapping)[
#   names(mapping) == "hgnc_symbol"
# ] <- "human_symbol"
# 
# 
# names(mapping)[
#   names(mapping) == "ensembl_gene_id"
# ] <- "human_ensembl_id"
# 
# 
# mapping <- rename_if_present(
#   mapping,
#   nhp_gene_id_attr,
#   "nhp_ensembl_id"
# )
# 
# 
# mapping <- rename_if_present(
#   mapping,
#   nhp_symbol_attr,
#   "nhp_symbol"
# )
# 
# 
# mapping <- rename_if_present(
#   mapping,
#   orthology_attr,
#   "orthology_type"
# )
# 
# 
# mapping <- rename_if_present(
#   mapping,
#   human_identity_attr,
#   "human_identity"
# )
# 
# 
# mapping <- rename_if_present(
#   mapping,
#   nhp_identity_attr,
#   "nhp_identity"
# )
# 
# 
# ## =========================================================
# ## 8. Retain usable orthologues
# ## =========================================================
# 
# mapping <- mapping |>
#   mutate(
#     human_symbol = trimws(human_symbol),
#     nhp_symbol = trimws(nhp_symbol)
#   ) |>
#   filter(
#     human_symbol != "",
#     nhp_symbol != ""
#   ) |>
#   distinct()
# 
# 
# message(
#   "\nUsable human-NHP orthology rows: ",
#   nrow(mapping)
# )
# 
# 
# message(
#   "Human genes with >=1 NHP orthologue: ",
#   n_distinct(mapping$human_symbol)
# )
# 
# 
# ## =========================================================
# ## 9. Determine mapping multiplicity
# ## =========================================================
# 
# multiplicity <- mapping |>
#   group_by(
#     human_symbol
#   ) |>
#   summarise(
#     n_nhp_orthologues =
#       n_distinct(nhp_symbol),
#     .groups = "drop"
#   )
# 
# 
# mapping <- mapping |>
#   left_join(
#     multiplicity,
#     by = "human_symbol"
#   ) |>
#   mutate(
#     mapping_class =
#       case_when(
#         n_nhp_orthologues == 1 ~
#           "single_NHP_orthologue",
#         n_nhp_orthologues > 1 ~
#           "multiple_NHP_orthologues",
#         TRUE ~
#           "unknown"
#       )
#   )
# 
# 
# ## =========================================================
# ## 10. Full mapping table
# ## =========================================================
# 
# write.csv(
#   mapping,
#   file.path(
#     output_dir,
#     "02_C7_C8_human_to_NHP_orthologues_full.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 11. Simple two-column lookup
# ## =========================================================
# 
# simple_lookup <- mapping |>
#   select(
#     human_symbol,
#     nhp_symbol
#   ) |>
#   distinct() |>
#   arrange(
#     human_symbol,
#     nhp_symbol
#   )
# 
# 
# write.csv(
#   simple_lookup,
#   file.path(
#     output_dir,
#     "03_C7_C8_human_to_NHP_orthologues_2column.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 12. Human genes without an NHP mapping
# ## =========================================================
# 
# unmapped <- tibble(
#   human_symbol = human_genes
# ) |>
#   anti_join(
#     simple_lookup,
#     by = "human_symbol"
#   )
# 
# 
# write.csv(
#   unmapped,
#   file.path(
#     output_dir,
#     "04_human_genes_without_NHP_orthologue.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 13. Join orthologues back onto MSigDB
# ## =========================================================
# 
# msig_nhp <- msig |>
#   left_join(
#     mapping,
#     by = "human_symbol"
#   )
# 
# 
# write.csv(
#   msig_nhp,
#   file.path(
#     output_dir,
#     "05_C7_C8_pathway_gene_mapping_full.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 14. NHP-adapted pathway membership
# ##
# ## IMPORTANT:
# ## One-to-many orthologues are retained here.
# ## They remain explicitly documented in the full mapping.
# ## =========================================================
# 
# msig_nhp_mapped <- msig_nhp |>
#   filter(
#     !is.na(nhp_symbol),
#     nhp_symbol != ""
#   ) |>
#   distinct(
#     collection,
#     pathway,
#     nhp_symbol,
#     .keep_all = TRUE
#   )
# 
# 
# c7_nhp_table <- msig_nhp_mapped |>
#   filter(
#     collection == "C7"
#   ) |>
#   select(
#     pathway,
#     nhp_symbol
#   ) |>
#   distinct()
# 
# 
# c8_nhp_table <- msig_nhp_mapped |>
#   filter(
#     collection == "C8"
#   ) |>
#   select(
#     pathway,
#     nhp_symbol
#   ) |>
#   distinct()
# 
# 
# C7_NHP <- split(
#   c7_nhp_table$nhp_symbol,
#   c7_nhp_table$pathway
# )
# 
# 
# C8_NHP <- split(
#   c8_nhp_table$nhp_symbol,
#   c8_nhp_table$pathway
# )
# 
# 
# C7_NHP <- lapply(
#   C7_NHP,
#   unique
# )
# 
# 
# C8_NHP <- lapply(
#   C8_NHP,
#   unique
# )
# 
# 
# saveRDS(
#   C7_NHP,
#   file.path(
#     output_dir,
#     "06_C7_NHP_gene_sets.rds"
#   )
# )
# 
# 
# saveRDS(
#   C8_NHP,
#   file.path(
#     output_dir,
#     "07_C8_NHP_gene_sets.rds"
#   )
# )
# 
# 
# ## =========================================================
# ## 15. Global mapping QC
# ## =========================================================
# 
# global_qc <- tibble(
#   
#   metric = c(
#     "Unique human C7/C8 genes",
#     "Human genes with NHP orthologue",
#     "Human genes without NHP orthologue",
#     "Human genes with multiple NHP orthologues",
#     "Unique NHP orthologue symbols",
#     "C7 NHP pathways",
#     "C8 NHP pathways"
#   ),
#   
#   value = c(
#     length(human_genes),
#     n_distinct(mapping$human_symbol),
#     nrow(unmapped),
#     sum(multiplicity$n_nhp_orthologues > 1),
#     n_distinct(mapping$nhp_symbol),
#     length(C7_NHP),
#     length(C8_NHP)
#   )
# )
# 
# 
# write.csv(
#   global_qc,
#   file.path(
#     output_dir,
#     "08_global_mapping_QC.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 16. Pathway-level mapping QC
# ## =========================================================
# 
# human_sizes <- msig |>
#   group_by(
#     collection,
#     pathway
#   ) |>
#   summarise(
#     human_gene_count =
#       n_distinct(human_symbol),
#     .groups = "drop"
#   )
# 
# 
# nhp_sizes <- msig_nhp_mapped |>
#   group_by(
#     collection,
#     pathway
#   ) |>
#   summarise(
#     nhp_orthologue_count =
#       n_distinct(nhp_symbol),
#     .groups = "drop"
#   )
# 
# 
# pathway_qc <- human_sizes |>
#   left_join(
#     nhp_sizes,
#     by = c(
#       "collection",
#       "pathway"
#     )
#   ) |>
#   mutate(
#     nhp_orthologue_count =
#       replace_na(
#         nhp_orthologue_count,
#         0L
#       ),
#     mapping_percent =
#       100 *
#       nhp_orthologue_count /
#       human_gene_count
#   )
# 
# 
# write.csv(
#   pathway_qc,
#   file.path(
#     output_dir,
#     "09_pathway_mapping_QC.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 17. Save original human pathway membership
# ## =========================================================
# 
# write.csv(
#   msig,
#   file.path(
#     output_dir,
#     "10_original_human_C7_C8_membership.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# ## =========================================================
# ## 18. Session information
# ## =========================================================
# 
# sink(
#   file.path(
#     output_dir,
#     "11_sessionInfo.txt"
#   )
# )
# 
# print(
#   sessionInfo()
# )
# 
# sink()
# 
# 
# ## =========================================================
# ## 19. Report
# ## =========================================================
# 
# cat(
#   "\n==============================================\n"
# )
# 
# cat(
#   "MSigDB -> MACACA FASCICULARIS MAPPING COMPLETE\n"
# )
# 
# cat(
#   "==============================================\n\n"
# )
# 
# print(
#   global_qc
# )
# 
# cat(
#   "\nOutput directory:\n  ",
#   normalizePath(output_dir),
#   "\n",
#   sep = ""
# )
# 
# cat(
#   "\n==============================================\n"
# )