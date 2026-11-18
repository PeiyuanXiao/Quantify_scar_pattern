# xref.R -- the numbers Quarto gives the figures, tables and sections of a
# document, read from its source, so that the manuscript and the supplementary
# material can cite each other without hand-written numbers (si(), mt() in
# paper/_analysis.R; checked against the rendered documents by
# analysis/scripts/check_xref.R).

#' Figure, table and section labels of a Quarto source, with their numbers.
#'
#' Collected in order of appearance:
#'   * figures and tables: the chunk option `#| label: fig-...` / `tbl-...`
#'     (or a label in the chunk header, ```{r fig-...}), and the Markdown
#'     attributes `{#fig-...}` / `{#tbl-...}`. Figures and tables are each
#'     numbered 1, 2, 3, ... in order.
#'   * sections: every heading, numbered by level as number-sections numbers
#'     it (1, 1.1, 1.2, 2, ...: a level restarts when a shallower one
#'     advances). Headings with the class `unnumbered` (or `-`) get no number
#'     and do not advance the count. Only headings with a `{#sec-...}` label
#'     are returned.
#' The YAML header, the contents of code chunks (other than their labels) and
#' HTML comments are skipped.
#'
#' @param path  a .qmd file
#' @param all   also return the numbered headings without a label (label NA),
#'   for checking every section number of a rendered document
#' @return data.frame(label, type = "fig" / "tbl" / "sec", number (character),
#'   line, title (the heading text, sections only)), in order of appearance
xref_labels <- function(path, all = FALSE) {
  x <- readLines(path, encoding = "UTF-8", warn = FALSE)
  x <- sub("\r$", "", x)
  n <- length(x)
  out <- list()
  add <- function(label, type, number, line, title = NA_character_)
    out[[length(out) + 1L]] <<- data.frame(label = label, type = type, number = number,
                                           line = line, title = title, stringsAsFactors = FALSE)
  n_fig <- 0L; n_tbl <- 0L
  sec <- integer(6)
  i <- 1L
  if (n && grepl("^---\\s*$", x[1])) {                 # YAML header
    i <- 2L
    while (i <= n && !grepl("^(---|\\.\\.\\.)\\s*$", x[i])) i <- i + 1L
    i <- i + 1L
  }
  fence <- NULL                                        # the fence of the open chunk
  in_comment <- FALSE
  float <- function(lab, line) {
    type <- sub("-.*$", "", lab)
    if (type == "fig") { n_fig <<- n_fig + 1L; add(lab, "fig", as.character(n_fig), line) }
    if (type == "tbl") { n_tbl <<- n_tbl + 1L; add(lab, "tbl", as.character(n_tbl), line) }
  }
  while (i <= n) {
    s <- x[i]
    if (!is.null(fence)) {                             # inside a code chunk
      if (grepl(paste0("^\\s*", fence, "+\\s*$"), s) &&
          nchar(trimws(s)) >= nchar(fence)) {
        fence <- NULL
      } else {
        m <- regmatches(s, regexec("^\\s*#\\|\\s*label:\\s*[\"']?((fig|tbl)-[A-Za-z0-9_-]+)", s))[[1]]
        if (length(m)) float(m[2], i)
      }
      i <- i + 1L
      next
    }
    if (in_comment) {
      if (!grepl("-->", s, fixed = TRUE)) { i <- i + 1L; next }
      s <- sub("^.*?-->", "", s, perl = TRUE)
      in_comment <- FALSE
    }
    s <- gsub("<!--.*?-->", "", s, perl = TRUE)        # comments within the line
    if (grepl("<!--", s, fixed = TRUE)) {
      s <- sub("<!--.*$", "", s)
      in_comment <- TRUE
    }
    f <- regmatches(s, regexec("^\\s*(`{3,}|~{3,})", s))[[1]]
    if (length(f)) {                                   # a chunk opens
      fence <- f[2]
      m <- regmatches(s, regexec("^\\s*[`~]{3,}\\s*\\{[a-zA-Z]+[ ,]+((fig|tbl)-[A-Za-z0-9_-]+)", s))[[1]]
      if (length(m)) float(m[2], i)
      i <- i + 1L
      next
    }
    h <- regmatches(s, regexec("^(#{1,6})\\s+(.*?)\\s*$", s, perl = TRUE))[[1]]
    if (length(h)) {                                   # a heading
      lev <- nchar(h[2])
      attr_txt <- regmatches(h[3], regexec("\\{([^{}]*)\\}\\s*$", h[3]))[[1]]
      attrs <- if (length(attr_txt)) strsplit(trimws(attr_txt[2]), "\\s+")[[1]] else character(0)
      if (!any(attrs %in% c(".unnumbered", "-"))) {
        sec[lev] <- sec[lev] + 1L
        if (lev < 6L) sec[(lev + 1L):6] <- 0L
        lab <- sub("^#", "", attrs[startsWith(attrs, "#sec-")])
        title <- trimws(sub("\\{[^{}]*\\}\\s*$", "", h[3]))
        if (length(lab) || all)
          add(if (length(lab)) lab[1] else NA_character_, "sec",
              paste(sec[seq_len(lev)], collapse = "."), i, title)
      }
      i <- i + 1L
      next
    }
    for (lab in regmatches(s, gregexpr("\\{#((fig|tbl)-[A-Za-z0-9_-]+)", s))[[1]])
      float(sub("^\\{#", "", lab), i)
    i <- i + 1L
  }
  res <- if (length(out)) do.call(rbind, out)
         else data.frame(label = character(0), type = character(0), number = character(0),
                         line = integer(0), title = character(0), stringsAsFactors = FALSE)
  dup <- unique(res$label[duplicated(res$label) & !is.na(res$label)])
  if (length(dup)) stop(basename(path), ": duplicated labels: ", paste(dup, collapse = ", "),
                        call. = FALSE)
  res
}

.xref_cache <- new.env(parent = emptyenv())   # one parse per file version

#' The row of xref_labels() for one label of a document; stops (and so stops
#' a render) when the label does not exist.
xref_lookup <- function(path, label) {
  key <- paste(normalizePath(path, winslash = "/", mustWork = TRUE), file.mtime(path),
               file.size(path))
  if (is.null(.xref_cache[[key]])) .xref_cache[[key]] <- xref_labels(path)
  tab <- .xref_cache[[key]]
  k <- match(label, tab$label)
  if (length(label) != 1L || is.na(k))
    stop(sprintf("cross-reference label '%s' not found in %s", paste(label, collapse = ", "),
                 basename(path)), call. = FALSE)
  tab[k, ]
}

# the word each type is cited with
XREF_WORD <- c(fig = "Fig.", tbl = "Table", sec = "Section")
