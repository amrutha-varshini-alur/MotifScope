source("run_pipeline.R")
fixture <- jsonlite::read_json("examples/fixture.json", simplifyVector = TRUE)
region <- tempfile()
writeLines(c(">demo", fixture$sequence), region)
tabs <- split(fixture$hits, fixture$hits$label)
paths <- lapply(tabs, function(x) {
  path <- tempfile()
  write.table(data.frame(start=x$start, stop=x$end, strand=x$strand,
                         score=x$score, p.value=x$p, q.value=x$q),
              path, sep="\t", row.names=FALSE, quote=FALSE)
  path
})
out <- tempfile()
build_html_report(region, paths, out, fixture$title)
read_payload <- function() {
  page <- readLines(out)
  jsonlite::fromJSON(page[grep('id="data"',page)+1])
}
stopifnot(nrow(read_payload()$hits) == nrow(fixture$hits),
          identical(read_payload()$sequence, fixture$sequence))
writeLines("start\tstop\tstrand\tscore\tp-value\tq-value",paths[[1]])
build_html_report(region, paths[1], out)
stopifnot(length(read_payload()$hits)==0)
writeLines(c(readLines(paths[[1]]),"1\t99999\t+\t2\t0.02\t0.08"),paths[[1]])
stopifnot(inherits(try(build_html_report(region, paths[1], out),silent=TRUE),"try-error"))
