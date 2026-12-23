library(httr)
library(jsonlite)
.TAX_ID_LOOKUP <- c(
  human = 9606,
  homo_sapiens = 9606,
  mouse = 10090,
  mus_musculus = 10090,
  rat = 10116,
  rattus_norvegicus = 10116,
  zebrafish = 7955,
  danio_rerio = 7955
)
resolve_tax_id <- function(species) {
  if (is.numeric(species)) return(species)
  key <- tolower(gsub(" ", "_", species))
  if (!key %in% names(.TAX_ID_LOOKUP)) {
    stop(
      "Don't have a tax_id mapping for species '", species, "'.\n",
      "Either pass a numeric NCBI tax_id directly, or add it to ",
      ".TAX_ID_LOOKUP in fetch_motifs.R. Look up tax_ids at ",
      "https://www.ncbi.nlm.nih.gov/taxonomy"
    )
  }
  .TAX_ID_LOOKUP[[key]]
}
fetch_jaspar_motif <- function(tf_name, species, output_meme) {

  server  <- "https://jaspar.elixir.no/api/v1"
  tax_id  <- resolve_tax_id(species)

  search_url <- paste0(
    server, "/matrix/?search=", URLencode(tf_name, reserved = TRUE),
    "&tax_id=", tax_id, "&collection=CORE&page_size=20"
  )
  resp <- GET(search_url)

  if (status_code(resp) != 200) {
    stop("JASPAR search failed (HTTP ", status_code(resp), ") for TF '",
         tf_name, "'.")
  }

  parsed  <- fromJSON(content(resp, "text", encoding = "UTF-8"))
  results <- parsed$results

  if (is.null(results) || (is.data.frame(results) && nrow(results) == 0) ||
      length(results) == 0) {
    stop(
      "No JASPAR CORE motif found for TF '", tf_name, "' with tax_id ", tax_id,
      ".\nTry: (1) checking spelling/capitalization, (2) searching ",
      "https://jaspar.elixir.no manually to confirm the exact TF name JASPAR uses, ",
      "(3) some TFs are only annotated in human even if you need mouse -- ",
      "consider using the human motif as a proxy (binding motifs are usually ",
      "highly conserved across mammals)."
    )
  }
  exact  <- results[tolower(results$name) == tolower(tf_name), , drop = FALSE]
  if (nrow(exact) != 1 || parsed$count > nrow(results)) {
    stop("No unique exact match in a complete JASPAR result set for ", tf_name)
  }
  chosen <- exact[1, ]
  matrix_id <- chosen$matrix_id
  meme_url  <- paste0(server, "/matrix/", matrix_id, "/?format=meme")
  meme_resp <- GET(meme_url)

  if (status_code(meme_resp) != 200) {
    stop("Failed to download MEME-format matrix for ", matrix_id,
         " (HTTP ", status_code(meme_resp), ")")
  }

  motif <- content(meme_resp, "text", encoding = "UTF-8")
  if (!grepl("MEME version", motif) || !grepl("letter-probability matrix", motif))
    stop("Unexpected motif format")
  writeLines(motif, output_meme)

  cat("Fetched motif for '", tf_name, "' -> ", matrix_id, " (", chosen$name,
      ") saved to ", output_meme, "\n", sep = "")

  invisible(matrix_id)
}
