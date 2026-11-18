# check_xref.R -- are the figure, table and section numbers of the rendered
# documents the numbers that R/xref.R (xref_labels()) computes from their
# sources? si() and mt() (paper/_analysis.R) cite by the computed numbers, so
# this is the check that they cite what the reader sees.
#
# Not a pipeline unit. Run from the project root after rendering both
# documents (tar_make() renders the manuscript; the supplementary material is
# rendered with quarto render paper/supplementary_1.qmd):
#
#   Rscript analysis/scripts/check_xref.R
#
# For each document the rendered .docx is converted to Markdown with Quarto's
# pandoc, and three sequences are compared with the source:
#   * the figure captions ("Fig. 1:", "Fig. S1:") in order of appearance;
#   * the table captions ("Table 1:", "Table S1:");
#   * every numbered heading: its number (1, 2.1, ... in the manuscript, set by
#     number-sections; S1, S1.1, ... in the supplementary material, set by
#     templates/si-section-numbering.lua) and its text.
# Any difference stops the script with an error.
#
# Input : paper/manuscript.qmd, paper/supplementary_1.qmd and their .docx
# Output: none (a report on the console)
# Seed  : none

source("analysis/scripts/setup.R")

DOCS <- list(
  list(name = "manuscript", qmd = "paper/manuscript.qmd", docx = "paper/manuscript.docx", prefix = ""),
  list(name = "supplementary_1", qmd = "paper/supplementary_1.qmd",
       docx = "paper/supplementary_1.docx", prefix = "S"))

docx_markdown <- function(docx) {
  out <- tempfile(fileext = ".md")
  st <- system2(quarto::quarto_path(), c("pandoc", shQuote(normalizePath(docx)), "-t", "markdown",
                                         "--wrap=none", "-o", shQuote(out)), stdout = FALSE, stderr = FALSE)
  if (!identical(as.integer(st), 0L) || !file.exists(out)) stop("pandoc could not read ", docx, call. = FALSE)
  readLines(out, encoding = "UTF-8", warn = FALSE)
}

# heading text without Markdown markup, typographic quotes or attributes
norm_title <- function(x) {
  x <- gsub("\\{[^{}]*\\}\\s*$", "", x)
  x <- gsub("[‘’]", "'", x)
  x <- gsub("[“”]", "\"", x)
  x <- gsub("\\\\", "", x)
  x <- gsub("[*_]", "", x)
  trimws(gsub("\\s+", " ", x))
}

report <- list()
problems <- character(0)
for (d in DOCS) {
  if (!file.exists(d$docx)) stop(d$docx, " not found: render the document first", call. = FALSE)
  if (file.mtime(d$docx) < file.mtime(d$qmd))
    problems <- c(problems, sprintf("%s: the .docx is older than the .qmd; render it again", d$name))
  src <- xref_labels(d$qmd, all = TRUE)
  md <- docx_markdown(d$docx)

  # captions, in order of appearance (an in-text reference has no colon after the number)
  cap <- regmatches(md, gregexpr("(?<![A-Za-z])(Table|Fig\\.)[  ](S?[0-9]+):", md, perl = TRUE))
  cap <- unlist(cap)
  cap_type <- ifelse(startsWith(cap, "Table"), "tbl", "fig")
  cap_num <- sub("^(Table|Fig\\.)[  ](S?[0-9]+):$", "\\2", cap)
  for (ty in c("fig", "tbl")) {
    got <- cap_num[cap_type == ty]
    want <- paste0(d$prefix, src$number[src$type == ty])
    n <- max(length(got), length(want))
    tab <- data.frame(document = d$name, kind = ty, position = seq_len(n),
                      label = c(src$label[src$type == ty], rep(NA, n - length(want))),
                      computed = c(want, rep(NA, n - length(want))),
                      rendered = c(got, rep(NA, n - length(got))), stringsAsFactors = FALSE)
    tab$ok <- !is.na(tab$computed) & !is.na(tab$rendered) & tab$computed == tab$rendered
    report[[length(report) + 1L]] <- tab
  }

  # numbered headings: number and text
  h <- regmatches(md, regexec("^(#{1,6})\\s+(.*)$", md))
  h <- h[lengths(h) > 0]
  htxt <- norm_title(vapply(h, `[`, "", 3))
  num_re <- if (nzchar(d$prefix)) "^(S[0-9]+(\\.[0-9]+)*)\\s+(.*)$" else "^([0-9]+(\\.[0-9]+)*)\\.?\\s+(.*)$"
  hm <- regmatches(htxt, regexec(num_re, htxt))
  hm <- hm[lengths(hm) > 0]
  got_num <- vapply(hm, `[`, "", 2)
  got_title <- vapply(hm, `[`, "", 4)
  s <- src[src$type == "sec", ]
  want_num <- paste0(d$prefix, s$number)
  want_title <- norm_title(s$title)
  n <- max(length(got_num), length(want_num))
  pad <- function(x) c(x, rep(NA, n - length(x)))
  tab <- data.frame(document = d$name, kind = "sec", position = seq_len(n), label = pad(s$label),
                    computed = pad(want_num), rendered = pad(got_num),
                    title_computed = pad(want_title), title_rendered = pad(got_title), stringsAsFactors = FALSE)
  tab$ok <- !is.na(tab$computed) & !is.na(tab$rendered) & tab$computed == tab$rendered &
            tab$title_computed == tab$title_rendered
  report[[length(report) + 1L]] <- tab
}

rep_all <- dplyr::bind_rows(report)
summ <- do.call(rbind, lapply(split(rep_all, list(rep_all$document, rep_all$kind), drop = TRUE), function(t)
  data.frame(document = t$document[1], kind = t$kind[1], n_computed = sum(!is.na(t$computed)),
             n_rendered = sum(!is.na(t$rendered)), n_mismatch = sum(!t$ok))))
rownames(summ) <- NULL
print(summ, row.names = FALSE)
lab <- rep_all[!is.na(rep_all$label), c("document", "kind", "label", "computed", "rendered", "ok")]
cat(sprintf("\n%d labels checked (every label of both sources); %d numbered headings in all\n",
            nrow(lab), sum(rep_all$kind == "sec" & !is.na(rep_all$computed))))
bad <- rep_all[!rep_all$ok, ]
if (nrow(bad)) {
  print(bad, row.names = FALSE)
  problems <- c(problems, sprintf("%d figure, table or section number(s) differ between source and render", nrow(bad)))
}
if (length(problems)) stop(paste(problems, collapse = "\n"), call. = FALSE)
cat("check_xref: every caption and section number matches the source\n")
