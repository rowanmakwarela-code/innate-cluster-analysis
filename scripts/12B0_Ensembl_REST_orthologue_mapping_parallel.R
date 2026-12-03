#!/usr/bin/env Rscript
# Stage 12B.0: resumable Macaca fascicularis -> Homo sapiens Ensembl REST mapping
# Run from the NHP project root. Requires httr, jsonlite and SeuratObject (for Seurat RDS).
options(stringsAsFactors = FALSE, timeout = 120)
suppressPackageStartupMessages({library(httr); library(jsonlite)})

input_rds <- Sys.getenv('NICHE_INPUT_RDS', 'output/NicheNet/Stage12A_postInf/objects/12A_combined_postInf_lymphoid_myeloid_RNA.rds')
out_dir <- Sys.getenv('NICHE_MAPPING_DIR', 'output/NicheNet/Stage12B1_postInf/tables')
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
cache_dir <- file.path(out_dir, 'rest_cache'); dir.create(cache_dir, showWarnings=FALSE)
raw_file <- file.path(out_dir, '02_ensembl_raw_orthologues.csv')
status_file <- file.path(out_dir, '02_rest_query_status.csv')
base <- 'https://rest.ensembl.org'
max_tries <- 5L
pause <- as.numeric(Sys.getenv('ENSEMBL_PAUSE_SECONDS', '0.25'))
if (!is.finite(pause) || pause < 0.1) pause <- 0.25

# Read only feature names; no assay normalization or expression matrix conversion.
if (!file.exists(input_rds)) stop('Missing input RDS: ', input_rds)
obj <- readRDS(input_rds)
if (inherits(obj, 'Seurat')) {
  if (!requireNamespace('SeuratObject', quietly=TRUE)) stop('Install SeuratObject to read Seurat feature names')
  features <- rownames(obj[['RNA']])
} else if (is.list(obj) && !is.null(obj$counts)) {
  features <- rownames(obj$counts)
} else if (inherits(obj, 'Matrix') || is.matrix(obj)) {
  features <- rownames(obj)
} else stop('Unknown RDS structure. Supply a Seurat object, counts matrix or list(counts=...).')
rm(obj); gc(verbose=FALSE)
features <- sort(unique(trimws(features[!is.na(features) & nzchar(features)])))
if (!length(features)) stop('No features found')
cat('Features to query:', length(features), '\n')

# A separate small RDS per feature is a durable checkpoint even if a job is interrupted.
feature_path <- function(feature) {
  # feature name encoded as hexadecimal UTF-8 bytes: collision-free and filesystem-safe
  hex <- paste(sprintf('%02x', as.integer(charToRaw(enc2utf8(feature)))), collapse='')
  file.path(cache_dir, paste0('gene_', hex, '.rds'))
}

request_json <- function(url, method='GET', body=NULL) {
  for (attempt in seq_len(max_tries)) {
    if (attempt > 1L) Sys.sleep(min(60, 2^(attempt-1L)))
    Sys.sleep(pause)
    resp <- tryCatch({
      if (identical(method, 'POST')) POST(url, body=body, encode='json', add_headers(Accept='application/json'), timeout(90))
      else GET(url, add_headers(Accept='application/json'), timeout(90))
    }, error=function(e) e)
    if (inherits(resp, 'error')) {
      if (attempt == max_tries) return(list(ok=FALSE, error=conditionMessage(resp)))
      next
    }
    status <- status_code(resp)
    if (status == 200L) {
      parsed <- tryCatch(fromJSON(content(resp, 'text', encoding='UTF-8'), simplifyVector=FALSE), error=function(e) e)
      if (!inherits(parsed, 'error')) return(list(ok=TRUE, data=parsed))
      if (attempt == max_tries) return(list(ok=FALSE, error=conditionMessage(parsed)))
    } else if (status == 404L) {
      return(list(ok=FALSE, error='HTTP 404 (feature not found)', not_found=TRUE))
    } else if (!(status %in% c(429L, 500L, 502L, 503L, 504L))) {
      return(list(ok=FALSE, error=paste('HTTP', status, substr(content(resp,'text',encoding='UTF-8'),1,160))))
    }
    if (attempt == max_tries) return(list(ok=FALSE, error=paste('HTTP', status, 'after retries')))
  }
}

extract_rows <- function(feature, payload) {
  if (is.null(payload$data) || !length(payload$data)) return(list())
  rows <- list()
  for (d in payload$data) {
    if (is.null(d$homologies) || !length(d$homologies)) next
    for (h in d$homologies) {
      if (!identical(h$target$species, 'homo_sapiens')) next
      rows[[length(rows)+1L]] <- list(
        input_feature=feature,
        ensembl_gene_id=as.character(d$id %||% h$source$id %||% NA_character_),
        hsapiens_homolog_ensembl_gene=as.character(h$target$id %||% NA_character_),
        hsapiens_homolog_orthology_type=as.character(h$type %||% NA_character_),
        hsapiens_homolog_perc_id=as.numeric(h$target$perc_id %||% NA_real_),
        hsapiens_homolog_orthology_confidence=NA_integer_
      )
    }
  }
  rows
}
`%||%` <- function(x,y) if (is.null(x) || length(x)==0) y else x

# Use the validated GET /homology/id/:species/:id or /homology/symbol/:species/:symbol.
# IMPORTANT: feature names may be macaque symbols OR macaque Ensembl IDs.
# Parallelise network-bound requests conservatively. Each feature has a unique cache path.
workers <- as.integer(Sys.getenv('ENSEMBL_WORKERS', '4'))
if (is.na(workers) || workers < 1L) workers <- 1L
workers <- min(workers, 4L)  # conservative cap for a shared public API
pending <- features[!vapply(features, function(x) file.exists(feature_path(x)), logical(1))]
cat('Cached:', length(features) - length(pending), '| Pending:', length(pending),
    '| Workers:', workers, '\n')
query_one <- function(feature) {
  path <- feature_path(feature)
  if (file.exists(path)) return(TRUE)
  is_id <- grepl('^ENSMFAG[0-9]+(\\.[0-9]+)?$', feature)
  query_feature <- if (is_id) sub('\\.[0-9]+$', '', feature) else feature
  route <- if (is_id) 'id' else 'symbol'
  url <- paste0(base, '/homology/', route, '/macaca_fascicularis/', URLencode(query_feature, reserved=TRUE),
                '?target_species=homo_sapiens&type=orthologues&sequence=none')
  result <- request_json(url)
  entry <- list(feature=feature, ok=isTRUE(result$ok), error=result$error %||% NA_character_,
                rows=if (isTRUE(result$ok)) extract_rows(feature, result$data) else list())
  tmp <- paste0(path, '.tmp')
  saveRDS(entry, tmp)
  if (!file.rename(tmp, path)) stop('Cannot write cache: ', path)
  isTRUE(result$ok)
}
# Use small chunks to keep memory use low and print regular progress updates.
if (length(pending)) for (start in seq(1L, length(pending), by=100L)) {
  batch <- pending[start:min(start+99L, length(pending))]
  if (workers > 1L && .Platform$OS.type == 'unix') {
    ok <- unlist(parallel::mclapply(batch, query_one, mc.cores=workers,
                                    mc.preschedule=FALSE), use.names=FALSE)
  } else {
    ok <- vapply(batch, query_one, logical(1))
  }
  cat(sprintf('Completed %d / %d pending features; batch successes: %d/%d at %s\n',
              min(start+99L, length(pending)), length(pending), sum(ok), length(ok), format(Sys.time())))
  flush.console()
}

entries <- lapply(features, function(x) readRDS(feature_path(x)))
statuses <- do.call(rbind, lapply(entries, function(e) data.frame(input_feature=e$feature, query_ok=e$ok,
  n_orthologues=length(e$rows), error=e$error, stringsAsFactors=FALSE)))
write.csv(statuses, status_file, row.names=FALSE, na='')
rows <- unlist(lapply(entries, `[[`, 'rows'), recursive=FALSE)
if (!length(rows)) stop('No homologies found. Inspect ', status_file)
map <- do.call(rbind, lapply(rows, function(x) as.data.frame(x, stringsAsFactors=FALSE)))

# Resolve HUMAN Ensembl IDs -> human gene symbols using the documented batch lookup/id endpoint.
human_ids <- sort(unique(map$hsapiens_homolog_ensembl_gene))
human_ids <- human_ids[!is.na(human_ids) & nzchar(human_ids)]
human_cache <- file.path(cache_dir, 'human_symbols.rds')
symbols <- if (file.exists(human_cache)) readRDS(human_cache) else setNames(character(),character())
missing_ids <- setdiff(human_ids, names(symbols))
cat('Human IDs:',length(human_ids),' | symbol lookups needed:',length(missing_ids),'\n')
for (start in if (length(missing_ids)) seq(1L, length(missing_ids), by=100L) else integer()) {
  batch <- missing_ids[start:min(start+99L,length(missing_ids))]
  result <- request_json(paste0(base, '/lookup/id'), method='POST', body=list(ids=unname(batch)))
  if (!isTRUE(result$ok)) {
    warning('Human lookup failed for batch beginning ', start, ': ', result$error)
    next
  }
  for (id in batch) {
    rec <- result$data[[id]]
    symbols[id] <- if (!is.null(rec) && !is.null(rec$display_name)) as.character(rec$display_name) else NA_character_
  }
  saveRDS(symbols, human_cache)
}
map$hsapiens_homolog_associated_gene_name <- unname(symbols[map$hsapiens_homolog_ensembl_gene])
# This is a REST-derived dataset; the BioMart confidence field is genuinely unavailable.
map$external_gene_name <- ifelse(grepl('^ENSMFAG', map$input_feature), NA_character_, map$input_feature)
map <- map[,c('input_feature','ensembl_gene_id','external_gene_name',
             'hsapiens_homolog_ensembl_gene','hsapiens_homolog_associated_gene_name',
             'hsapiens_homolog_orthology_type','hsapiens_homolog_orthology_confidence',
             'hsapiens_homolog_perc_id')]
map <- unique(map)
write.csv(map, raw_file, row.names=FALSE, na='')
cat('Wrote:', raw_file, '\nRows:',nrow(map),'\nOne-to-one:',sum(map$hsapiens_homolog_orthology_type=='ortholog_one2one',na.rm=TRUE),
    '\nMissing human symbols:',sum(is.na(map$hsapiens_homolog_associated_gene_name)),'\n')
cat('Failed feature requests:',sum(!statuses$query_ok),'\n')
writeLines(c(paste('Date:',Sys.time()),paste('Input:',normalizePath(input_rds)),
  paste('Features:',length(features)),paste('REST base:',base),
  'Orthology confidence: NA (not returned by REST homology endpoint)',
  'Retain only unambiguous one-to-one orthologues for downstream primary analysis.'),
  file.path(out_dir,'02_rest_mapping_provenance.txt'))
