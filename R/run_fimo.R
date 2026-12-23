# One scan per matrix. Each q-value belongs to that scan.
run_fimo_for_tfs <- function(fasta_path, motif_paths, output_dir, thresh = 1e-4) {
  paths <- setNames(character(length(motif_paths)), names(motif_paths))
  for (i in seq_along(motif_paths)) {
    dest <- file.path(output_dir, sprintf("scan-%03d", i))
    args <- c("--thresh", as.character(thresh), "--o", shQuote(dest),
              shQuote(motif_paths[[i]]), shQuote(fasta_path))
    status <- system2("fimo", args)
    paths[i] <- file.path(dest, "fimo.tsv")
    if (status != 0 || !file.exists(paths[i])) stop("Scan failed for ", names(paths)[i])
  }
  paths
}
