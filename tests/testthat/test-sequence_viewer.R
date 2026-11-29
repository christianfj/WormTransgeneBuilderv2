# generate_sequence_viewer() writes the sequence display as plain HTML and CSS (no JavaScript library). Each highlighted stretch is a
# <span class="wtb-seq-run"> with data-start (0-based), data-end (exclusive), data-bg, data-underline and a title (the hover text).
# These tests read those spans and the legend back out of the generated HTML.

viewer_html <- function(...) as.character(generate_sequence_viewer("v", ...))

coverage_entries <- function(html) {
  m <- regmatches(html, gregexpr('<span class="wtb-seq-run[^>]*>', html))[[1]]
  attr <- function(name) sub(paste0('.*', name, '="([^"]*)".*'), "\\1", m)
  e <- data.frame(
    start = as.integer(attr("data-start")),
    end = as.integer(attr("data-end")),
    bgcolor = attr("data-bg"),
    underscore = attr("data-underline") == "true",
    tooltip = ifelse(grepl(' title="', m, fixed = TRUE), attr("title"), NA_character_),
    stringsAsFactors = FALSE
  )
  unique(e)    # a stretch that crosses the end of a line is drawn in several pieces, all with the same attributes
}
legend_entries <- function(html) {
  m <- regmatches(html, gregexpr('<span class="wtb-seq-key"><span class="wtb-seq-dot[^"]*"[^>]*></span>[^<]*</span>', html))[[1]]
  data.frame(name = sub('.*</span>([^<]*)</span>$', "\\1", m), underscore = grepl("wtb-seq-dot-ul", m, fixed = TRUE), stringsAsFactors = FALSE)
}
# The text of the displayed bases, without the spaces between the groups of 10, the line numbers and the markup.
displayed_bases <- function(html) {
  lines <- regmatches(html, gregexpr('<span class="wtb-seq-text">.*?</span></div>', html))[[1]]
  lines <- gsub('<span class="wtb-seq-text">|</div>', "", lines)
  lines <- gsub("<[^>]*>", "", lines)
  paste(gsub(" ", "", lines), collapse = "")
}

seq20 <- strrep("ACGT", 5)

test_that("empty sequences give NULL", {
  expect_null(generate_sequence_viewer("v", ""))
  expect_null(generate_sequence_viewer("v", NULL))
})

test_that("without underline arguments nothing is underlined", {
  html <- viewer_html(seq20, 1, 3, "#a9dfbf", "Start")
  e <- coverage_entries(html)
  expect_equal(nrow(e), 1)
  expect_false(any(e$underscore))
  expect_false(grepl("Non-optimal", html, fixed = TRUE))
})

test_that("an underline on its own becomes one underlined block with a legend entry", {
  html <- viewer_html(seq20, underline_starts = 4, underline_ends = 6)
  e <- coverage_entries(html)
  expect_equal(nrow(e), 1)
  expect_equal(e$start, 3)
  expect_equal(e$end, 6)
  expect_true(e$underscore)
  expect_equal(e$tooltip, "Non-optimal codon")
  leg <- legend_entries(html)
  expect_true(any(leg$name == "Non-optimal codon" & leg$underscore))
})

test_that("neighbouring underlined codons are merged into a single block", {
  html <- viewer_html(seq20, underline_starts = c(4, 7), underline_ends = c(6, 9))
  e <- coverage_entries(html)
  expect_equal(nrow(e), 1)
  expect_equal(c(e$start, e$end), c(3, 9))
})

test_that("separate underlined codons stay separate", {
  html <- viewer_html(seq20, underline_starts = c(4, 13), underline_ends = c(6, 15))
  e <- coverage_entries(html)
  expect_equal(nrow(e), 2)
  expect_true(all(e$underscore))
})

test_that("an underline over a coloured feature keeps that feature's colour", {
  # Feature covers bases 1-9; underline covers 4-6. The feature is split into
  # three blocks and only the middle one is underlined.
  html <- viewer_html(seq20, 1, 9, "#d2b4de", "Tag", underline_starts = 4, underline_ends = 6)
  e <- coverage_entries(html)
  expect_equal(nrow(e), 3)
  expect_equal(e$bgcolor, rep("#d2b4de", 3))
  expect_equal(e$underscore, c(FALSE, TRUE, FALSE))
  expect_equal(e$tooltip, rep("Tag", 3))
  expect_equal(c(e$start[2], e$end[2]), c(3, 6))
})

test_that("an underline that partly overlaps a feature covers both correctly", {
  html <- viewer_html(seq20, 1, 5, "#d2b4de", "Tag", underline_starts = 4, underline_ends = 8)
  e <- coverage_entries(html)
  expect_equal(e$underscore, c(FALSE, TRUE, TRUE))
  expect_equal(e$bgcolor, c("#d2b4de", "#d2b4de", "transparent"))
})

test_that("underlined bases outside the sequence are ignored", {
  html <- viewer_html(seq20, underline_starts = c(19, 30), underline_ends = c(25, 35))
  e <- coverage_entries(html)
  expect_equal(nrow(e), 1)
  expect_equal(c(e$start, e$end), c(18, 20))
})

test_that("features and underlines together keep the normal legend as well", {
  html <- viewer_html(seq20, 1, 3, "#a9dfbf", "Start", underline_starts = 7, underline_ends = 9)
  leg <- legend_entries(html)
  expect_equal(nrow(leg), 2)
  expect_true(any(leg$name == "Start" & !leg$underscore))
  expect_true(any(leg$name == "Non-optimal codon" & leg$underscore))
})

test_that("the underline label can be changed", {
  html <- viewer_html(seq20, underline_starts = 1, underline_ends = 3, underline_label = "Not best codon")
  expect_equal(coverage_entries(html)$tooltip, "Not best codon")
})

# ---- what is drawn ------------------------------------------------------------------------------------------------------

test_that("every base is shown once, in order, whatever the highlights are", {
  set.seed(1)
  s <- paste(sample(c("A", "C", "G", "T"), 653, TRUE), collapse = "")
  html <- viewer_html(s, c(1, 95, 98, 150, 400), c(12, 105, 230, 160, 653), c("#a", "#b", "#c", "#d", "#e"), c("p", "q", "r", "s", "t"),
                      underline_starts = c(100, 103, 299), underline_ends = c(102, 105, 301))
  expect_identical(displayed_bases(html), s)
  expect_identical(viewer_sequence(html), s)
})

test_that("lines hold 100 bases in groups of 10, and the line numbers are 1, 101, 201 ...", {
  s <- strrep("ACGTACGTAC", 25)                       # 250 bases: three lines
  html <- viewer_html(s)
  nums <- sub('.*>', "", regmatches(html, gregexpr('<span class="wtb-seq-num">[0-9]+', html))[[1]])
  expect_equal(nums, c("1", "101", "201"))
  first_line <- regmatches(html, regexpr('<span class="wtb-seq-text">[^<]*</span>', html))
  first_line <- sub('<span class="wtb-seq-text">([^<]*)</span>', "\\1", first_line)
  expect_equal(strsplit(first_line, " ", fixed = TRUE)[[1]], rep("ACGTACGTAC", 10))
})

test_that("a highlight that crosses the end of a line is drawn on both lines", {
  s <- strrep("A", 250)
  html <- viewer_html(s, 95, 105, "#a9dfbf", "Start")
  pieces <- regmatches(html, gregexpr('<span class="wtb-seq-run[^>]*>', html))[[1]]
  expect_length(pieces, 2)
  expect_equal(nrow(coverage_entries(html)), 1)
  expect_equal(coverage_entries(html)$start, 94)
  expect_equal(coverage_entries(html)$end, 105)
})

test_that("hover text, titles and the sequence are escaped, so odd characters cannot break the page", {
  html <- viewer_html("ACGT", 1, 2, '#a9dfbf', 'Site "X" <b>&</b>', seq_title = "A <i>title</i>")
  expect_false(grepl("<b>", html, fixed = TRUE))
  expect_false(grepl("<i>", html, fixed = TRUE))
  expect_true(grepl("&lt;b&gt;&amp;&lt;/b&gt;", html, fixed = TRUE))
  expect_true(grepl("&quot;X&quot;", html, fixed = TRUE))
})

test_that("the display contains no script and nothing loaded from the internet", {
  html <- viewer_html(strrep("ACGT", 40), 1, 20, "#a9dfbf", "Start", underline_starts = 30, underline_ends = 35)
  expect_false(grepl("<script", html, fixed = TRUE))
  expect_false(grepl("https?://", html))
  expect_false(grepl("src=", html, fixed = TRUE))
})

test_that("protein sequences are drawn the same way", {
  html <- viewer_html("MAKGLSEPTVNQIYWRK", seq_title = "Protein Sequence")
  expect_identical(displayed_bases(html), "MAKGLSEPTVNQIYWRK")
  expect_true(grepl("Protein Sequence", html, fixed = TRUE))
})
