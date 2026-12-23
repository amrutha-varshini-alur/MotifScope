# Coordinates are one-based and inclusive in the oriented FASTA.
build_html_report <- function(fasta_file, fimo_files, output_html, report_title = "Region") {
  lines <- readLines(fasta_file)
  stopifnot(startsWith(lines[1], ">"), sum(startsWith(lines, ">")) == 1,
            length(fimo_files) > 0, !is.null(names(fimo_files)),
            all(grepl("^[A-Za-z0-9_.:-]+$", names(fimo_files))),
            grepl("^[A-Za-z0-9_. -]+$", report_title))
  seq <- toupper(paste(lines[-1], collapse = ""))
  stopifnot(grepl("^[ACGTN]+$", seq))
  hits <- lapply(seq_along(fimo_files), function(i) {
    x <- read.delim(fimo_files[[i]], comment.char = "#", quote = "", stringsAsFactors = FALSE)
    stopifnot(all(c("start","stop","strand","score","p.value","q.value") %in% names(x)))
    if (!nrow(x)) return(NULL)
    stopifnot(all(x$start >= 1 & x$stop <= nchar(seq) & x$start <= x$stop),
              all(x$strand %in% c("+","-")), all(is.finite(x$score)),
              all(x$p.value >= 0 & x$p.value <= 1), all(x$q.value >= 0 & x$q.value <= 1))
    data.frame(label = names(fimo_files)[i], start = x$start, end = x$stop,
               strand = x$strand, score = x$score, p = x$p.value, q = x$q.value)
  })
  data <- do.call(rbind, hits)
  if (is.null(data)) data <- list()
  payload <- jsonlite::toJSON(list(title = report_title, sequence = seq, hits = data),
                              auto_unbox = TRUE, digits = NA)
  page <- readLines("R/report.html", encoding = "UTF-8")
  page[page == "DATA_SLOT"] <- as.character(payload)
  writeLines(page, output_html, useBytes = TRUE)
  invisible(output_html)
}
