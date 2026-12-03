
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(tidyr)
})

# ============================================================
# Stage 13: Combine lymphoid edgeR differential expression
# results for downstream GSEA
# ============================================================

root <- "/scratch/mskmoe003/Sc-rnaseq/projects/nhp_work"

input_dir <- file.path(
  root, "output", "pseudobulk", "edgeR_min10"
)

out_dir <- file.path(
  root, "output", "lymphoid_DE_summary", "tables"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(dir.exists(input_dir))

# ============================================================
# 1. Identify full DE tables only
# ============================================================

files <- list.files(
  input_dir,
  pattern = "^DE_.*\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

files <- files[
  !grepl("_FDR05\\.csv$", basename(files))
]

files <- sort(files)

if (length(files) == 0) {
  stop("No full differential expression files found.")
}

cat("Full DE files discovered:", length(files), "\n")

# ============================================================
# 2. Import each DE table with consistent data types
# ============================================================

read_de <- function(f) {
  
  x <- read_csv(
    f,
    col_types = cols(.default = col_character()),
    show_col_types = FALSE,
    name_repair = "minimal"
  )
  
  # Standardise gene column name
  if (!"gene" %in% names(x)) {
    
    alternatives <- c(
      "Gene", "genes", "gene_id",
      "GeneID", "symbol", "SYMBOL",
      "X", "...1", ""
    )
    
    found <- alternatives[
      alternatives %in% names(x)
    ]
    
    if (length(found) == 0) {
      stop(
        "Gene column not found in: ", f,
        "\nColumns: ",
        paste(names(x), collapse = ", ")
      )
    }
    
    names(x)[match(found[1], names(x))] <- "gene"
  }
  
  # Check required edgeR columns
  required <- c(
    "gene", "logFC", "F", "PValue"
  )
  
  missing <- setdiff(required, names(x))
  
  if (length(missing) > 0) {
    stop(
      "Missing required columns in: ", f,
      "\n", paste(missing, collapse = ", ")
    )
  }
  
  # Convert numeric columns consistently
  numeric_cols <- intersect(
    c("logFC", "logCPM", "F", "PValue", "FDR"),
    names(x)
  )
  
  for (nm in numeric_cols) {
    x[[nm]] <- suppressWarnings(
      as.numeric(x[[nm]])
    )
  }
  
  # Calculate FDR if absent
  if (!"FDR" %in% names(x)) {
    x$FDR <- p.adjust(
      x$PValue,
      method = "BH"
    )
  }
  
  # Identify lymphoid population
  population <- basename(dirname(f))
  
  # Extract biological contrast from filename
  contrast <- sub(
    "^DE_(.*)\\.csv$",
    "\\1",
    basename(f)
  )
  
  # Extract numerator and denominator
  groups <- strsplit(
    contrast,
    "_vs_",
    fixed = TRUE
  )[[1]]
  
  numerator <- if (length(groups) == 2) {
    groups[1]
  } else {
    NA_character_
  }
  
  denominator <- if (length(groups) == 2) {
    groups[2]
  } else {
    NA_character_
  }
  
  phase <- if (
    grepl("postInf", contrast, fixed = TRUE)
  ) {
    "postinfection"
  } else if (
    grepl("postVac", contrast, fixed = TRUE)
  ) {
    "postvaccination"
  } else {
    "unknown"
  }
  
  # Standard metadata
  x$population <- population
  x$cluster <- population
  x$contrast <- contrast
  x$numerator <- numerator
  x$denominator <- denominator
  x$phase <- phase
  
  x$source_file <- file.path(
    population, basename(f)
  )
  
  # Standardize columns for downstream analysis
  x %>%
    select(
      gene,
      cluster,
      population,
      phase,
      contrast,
      numerator,
      denominator,
      logFC,
      any_of("logCPM"),
      F,
      PValue,
      FDR,
      source_file,
      everything()
    )
}

# ============================================================
# 3. Combine all DE tables
# ============================================================

combined <- map_dfr(
  files,
  read_de
)

# ============================================================
# 4. Validate combined results
# ============================================================

combined <- combined %>%
  mutate(
    gene = trimws(as.character(gene))
  )

# Detect duplicated gene entries
duplicates <- combined %>%
  count(
    population,
    contrast,
    gene,
    name = "n"
  ) %>%
  filter(n > 1)

write_csv(
  duplicates,
  file.path(
    out_dir,
    "02_duplicate_gene_checks.csv"
  )
)

if (nrow(duplicates) > 0) {
  stop(
    "Duplicate population-contrast-gene records detected. ",
    "Review 02_duplicate_gene_checks.csv."
  )
}

# ============================================================
# 5. Generate QC summary
# ============================================================

qc <- combined %>%
  group_by(
    population,
    contrast,
    numerator,
    denominator,
    phase
  ) %>%
  summarise(
    n_genes = n_distinct(gene),
    n_valid_rank_genes = sum(
      !is.na(gene) &
        gene != "" &
        is.finite(logFC) &
        is.finite(F) &
        F >= 0
    ),
    n_FDR05 = sum(
      FDR < 0.05,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(population, contrast)

# ============================================================
# 6. Export results
# ============================================================

combined_file <- file.path(
  out_dir,
  "01_all_edgeR_results_combined.csv"
)

qc_file <- file.path(
  out_dir,
  "03_lymphoid_DE_combination_QC.csv"
)

write_csv(
  combined,
  combined_file
)

write_csv(
  qc,
  qc_file
)

# ============================================================
# 7. Report
# ============================================================

cat("\n========================================\n")
cat("LYMPHOID DE CONSOLIDATION COMPLETE\n")
cat("========================================\n")

cat("Full DE files:", length(files), "\n")
cat("Combined rows:", nrow(combined), "\n")
cat(
  "Lymphoid populations:",
  n_distinct(combined$population), "\n"
)
cat(
  "Unique contrasts:",
  n_distinct(combined$contrast), "\n"
)
cat(
  "Population-contrast tests:",
  nrow(qc), "\n\n"
)

print(qc, n = Inf)

cat("\nCombined DE file:\n", combined_file, "\n")
cat("QC summary:\n", qc_file, "\n")
