# Source from the repository root. No analysis runs on import.
source("R/fetch_fasta.R")
source("R/fetch_motifs.R")
source("R/run_fimo.R")
source("R/build_html_report.R")

run_tfbs_pipeline <- function(gene_symbol, species, tf_names, tf_species = species,
                              upstream_bp = 1000L, downstream_bp = 100L,
                              work_dir = "results", threshold = 1e-4) {
  stopifnot(length(gene_symbol) == 1, length(species) == 1,
            all(grepl("^[A-Za-z0-9_.-]+$", c(gene_symbol, species))),
            length(tf_names) > 0, !anyDuplicated(tf_names),
            all(grepl("^[A-Za-z0-9_.:-]+$", tf_names)),
            upstream_bp >= 0, downstream_bp >= 1,
            upstream_bp == floor(upstream_bp), downstream_bp == floor(downstream_bp),
            threshold > 0, threshold <= 1)
  if (!nzchar(Sys.which("fimo"))) stop("Put FIMO on PATH before running.")
  if (file.exists(work_dir)) stop("Choose a new output directory for each run.")
  stopifnot(dir.create(work_dir, recursive = TRUE))
  fasta <- file.path(work_dir, "region.fa")
  region <- fetch_promoter_fasta(gene_symbol, species, upstream_bp, downstream_bp, fasta)
  paths <- setNames(file.path(work_dir, sprintf("matrix-%03d.meme", seq_along(tf_names))), tf_names)
  ids <- vapply(tf_names, function(tf) {
    fetch_jaspar_motif(tf, tf_species, paths[[tf]])
  }, character(1))
  manifest <- list(region = region, motif_species = tf_species, threshold = threshold,
                   matrices = as.list(ids), time_utc = format(Sys.time(), tz = "UTC"),
                   fimo = system2("fimo", "--version", stdout = TRUE), R = R.version.string)
  jsonlite::write_json(manifest, file.path(work_dir, "run.json"), pretty = TRUE, auto_unbox = TRUE)
  hits <- run_fimo_for_tfs(fasta, paths, work_dir, threshold)
  build_html_report(fasta, hits, file.path(work_dir, "report.html"), gene_symbol)
}
