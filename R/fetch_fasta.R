library(httr)
library(jsonlite)
fetch_promoter_fasta <- function(gene_symbol, species,
                                  upstream_bp = 4000, downstream_bp = 100,
                                  output_fasta) {

  server <- "https://rest.ensembl.org"
  lookup_url <- paste0(
    server, "/lookup/symbol/", species, "/", gene_symbol,
    "?content-type=application/json"
  )
  resp <- GET(lookup_url)

  if (status_code(resp) == 400 || status_code(resp) == 404) {
    stop(
      "Gene '", gene_symbol, "' not found in species '", species, "'.\n",
      "Check the spelling, or confirm the species name matches Ensembl's ",
      "naming (try 'homo_sapiens' instead of 'human' if the short name fails)."
    )
  }
  if (status_code(resp) != 200) {
    stop("Ensembl lookup failed (HTTP ", status_code(resp), ") for gene '",
         gene_symbol, "'. The Ensembl REST API may be temporarily down.")
  }

  gene_info <- fromJSON(content(resp, "text", encoding = "UTF-8"))

  if (!is.null(gene_info$object_type) && gene_info$object_type != "Gene") {
    warning("'", gene_symbol, "' resolved to a ", gene_info$object_type,
            ", not a Gene. Coordinates may not be what you expect.")
  }

  chrom      <- gene_info$seq_region_name
  strand     <- gene_info$strand        # 1 = forward, -1 = reverse
  gene_start <- gene_info$start
  gene_end   <- gene_info$end
  if (strand == 1) {
    tss          <- gene_start
    region_start <- tss - upstream_bp
    region_end   <- tss + downstream_bp - 1
  } else {
    tss          <- gene_end
    region_start <- tss - downstream_bp + 1
    region_end   <- tss + upstream_bp
  }
  region_start <- max(1, region_start)  # guard against running off chromosome start

  region_str <- paste0(chrom, ":", region_start, "-", region_end, ":", strand)
  seq_url <- paste0(
    server, "/sequence/region/", species, "/", region_str,
    "?content-type=text/x-fasta"
  )
  seq_resp <- GET(seq_url)

  if (status_code(seq_resp) != 200) {
    stop("Sequence fetch failed (HTTP ", status_code(seq_resp), ") for region ",
         region_str, ". The region may be invalid (e.g. off the end of the chromosome).")
  }

  fasta_text <- content(seq_resp, "text", encoding = "UTF-8")
  lines      <- strsplit(fasta_text, "\n")[[1]]
  seq_lines  <- lines[!grepl("^>", lines)]
  header <- paste0(
    ">", gene_symbol, "_", species, "_promoter chr",
    chrom, ":", region_start, "-", region_end
  )

  stopifnot(sum(nchar(seq_lines)) == region_end - region_start + 1)
  writeLines(c(header, seq_lines), output_fasta)

  tss_relative_pos <- if (strand == 1) tss - region_start + 1 else region_end - tss + 1

  cat("Fetched", gene_symbol, "(", species, ") promoter region:", region_str, "\n")
  cat("  Length:", sum(nchar(seq_lines)), "bp | TSS at relative position",
      tss_relative_pos, "\n")
  cat("  Saved to:", output_fasta, "\n")

  invisible(list(
    gene_symbol      = gene_symbol,
    species           = species,
    chrom             = chrom,
    region_start      = region_start,
    region_end        = region_end,
    strand            = strand,
    tss_relative_pos  = tss_relative_pos
  ))
}
