#' Generate the Sequence Display (plain HTML and CSS)
#'
#' Draws a sequence as lines of 100 bases (groups of 10, with line numbers), with coloured
#' highlights, underlines, hover text and a legend. It is written by the server as plain HTML and
#' CSS: there is no JavaScript library and nothing is loaded from the internet, so it works offline
#' and cannot change under an archived release. (Versions up to 2.0.0 used the `sequence-viewer`
#' library of the SIB Swiss Institute of Bioinformatics, loaded from the internet.) It maps
#' annotation coordinates (starts/ends) to specific colors and tooltips.
#'
#' Each highlighted stretch is a `<span class="wtb-seq-run">` with the attributes `data-start` (0-based) and
#' `data-end` (exclusive) of the whole stretch (a stretch that crosses the end of a line is drawn in
#' one piece per line, each with the same attributes), `data-bg`, `data-underline` and a `title` (the
#' hover text). The whole sequence is also kept in the `data-sequence` attribute of the container.
#'
#' @param div_id Character string; the unique HTML ID for the container `div`.
#' @param sequence Character string; the primary DNA or Protein sequence to display.
#' @param starts Numeric vector; the start coordinates for all annotations (1-based).
#' @param ends Numeric vector; the end coordinates for all annotations (1-based).
#' @param colors Character vector; hex color codes corresponding to each annotation.
#' @param tooltips Character vector; hover text strings for each annotation.
#' @param seq_title Character string; the title displayed above the sequence (e.g., "DNA Sequence").
#' @param underline_starts,underline_ends Numeric vectors; 1-based start and end coordinates of
#'   regions to underline (for example codons that are not the best codon). An underline is drawn
#'   on top of any colour annotation in the same place, so both remain visible.
#' @param underline_label Character string; legend and hover text for the underlined regions.
#' @return A `shiny::HTML` object containing the container `div` and a `<style>` block, or `NULL` for an empty sequence.
#' @export
generate_sequence_viewer <- function(div_id, sequence, starts = c(), ends = c(), colors = c(), tooltips = c(), seq_title = "DNA Sequence",
                                     underline_starts = c(), underline_ends = c(), underline_label = "Non-optimal codon") {
  if (is.null(sequence) || sequence == "") return(NULL)

  sequence_length <- nchar(sequence)

  matches_df <- data.frame(start = integer(), end = integer(), color = character(), tooltip = character(), underline = logical())
  unique_legends <- data.frame(name = character(), color = character(), underscore = logical())

  if (length(starts) > 0 || length(underline_starts) > 0) {
    color_map <- rep(NA, sequence_length)
    tooltip_map <- rep(NA, sequence_length)
    underline_map <- rep(FALSE, sequence_length)

    for (i in seq_along(starts)) {
      for (k in starts[i]:ends[i]) {
        if (k > 0 && k <= sequence_length) {
          if (is.na(color_map[k])) {
            color_map[k] <- colors[i]
            tooltip_map[k] <- tooltips[i]
          } else {
            if (!grepl(tooltips[i], tooltip_map[k], fixed = TRUE)) {
              tooltip_map[k] <- paste0(tooltip_map[k], " + ", tooltips[i])
              color_map[k] <- "#ccd1d1"
            }
          }
        }
      }
    }

    # Underlines are stored separately from the colour so that an underlined base
    # keeps the colour and hover text of any annotation that covers it.
    for (i in seq_along(underline_starts)) {
      ks <- underline_starts[i]:underline_ends[i]
      underline_map[ks[ks > 0 & ks <= sequence_length]] <- TRUE
    }
    tooltip_map[underline_map & is.na(tooltip_map)] <- underline_label

    matches_df <- data.frame(start=integer(), end=integer(), color=character(), tooltip=character(), underline=logical())
    current_color <- NA
    current_tooltip <- NA
    current_underline <- FALSE
    block_start <- NA

    for (pos in 1:sequence_length) {
      col <- color_map[pos]
      tip <- tooltip_map[pos]
      ul <- underline_map[pos]

      if (!identical(col, current_color) || !identical(tip, current_tooltip) || !identical(ul, current_underline)) {
        if (!is.na(current_color) || current_underline) {
          matches_df <- rbind(matches_df, data.frame(
            start = block_start - 1,
            end = pos - 1,
            color = current_color,
            tooltip = current_tooltip,
            underline = current_underline
          ))
        }
        current_color <- col
        current_tooltip <- tip
        current_underline <- ul
        block_start <- pos
      }
    }

    if (!is.na(current_color) || current_underline) {
      matches_df <- rbind(matches_df, data.frame(
        start = block_start - 1,
        end = sequence_length,
        color = current_color,
        tooltip = current_tooltip,
        underline = current_underline
      ))
    }

    if ("#ccd1d1" %in% color_map) {
      colors <- c(colors, "#ccd1d1")
      tooltips <- c(tooltips, "Multiple Annotations")
    }

    legend_df <- data.frame(name = as.character(tooltips), color = as.character(colors), underscore = rep(FALSE, length(tooltips)))
    if (any(underline_map)) {
      legend_df <- rbind(legend_df, data.frame(name = underline_label, color = "#ffffff", underscore = TRUE))
    }
    unique_legends <- unique(legend_df)
  }

  esc <- function(x) {
    x <- as.character(x); x[is.na(x)] <- ""
    x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE); gsub("\"", "&quot;", x, fixed = TRUE)
  }
  chars_per_line <- 100L
  group_size <- 10L

  # The stretches of the sequence in order: the highlighted runs and the plain stretches between them.
  seg_start <- integer(0); seg_end <- integer(0); seg_run <- integer(0)   # seg_run: row of matches_df, or 0 for plain
  prev_end <- 0L
  for (i in seq_len(nrow(matches_df))) {
    if (matches_df$start[i] > prev_end) { seg_start <- c(seg_start, prev_end); seg_end <- c(seg_end, matches_df$start[i]); seg_run <- c(seg_run, 0L) }
    seg_start <- c(seg_start, matches_df$start[i]); seg_end <- c(seg_end, matches_df$end[i]); seg_run <- c(seg_run, i)
    prev_end <- matches_df$end[i]
  }
  if (prev_end < sequence_length) { seg_start <- c(seg_start, prev_end); seg_end <- c(seg_end, sequence_length); seg_run <- c(seg_run, 0L) }

  # The text of the bases ps+1 .. pe (0-based start, exclusive end), in groups of 10 counted from the start of the line.
  group_text <- function(ps, pe) {
    first <- ps + (group_size - ps %% group_size)
    inner <- if (first < pe) seq(first, pe - 1L, by = group_size) else integer(0)
    cuts <- c(ps, inner, pe)
    esc(paste(substring(sequence, cuts[-length(cuts)] + 1L, cuts[-1]), collapse = " "))
  }

  n_lines <- (sequence_length - 1L) %/% chars_per_line + 1L
  line_html <- rep("", n_lines)
  for (k in seq_along(seg_start)) {
    s0 <- seg_start[k]; e0 <- seg_end[k]
    inner <- if ((s0 %/% chars_per_line + 1L) * chars_per_line < e0) seq((s0 %/% chars_per_line + 1L) * chars_per_line, e0 - 1L, by = chars_per_line) else integer(0)
    ps_all <- c(s0, inner); pe_all <- c(inner, e0)
    for (j in seq_along(ps_all)) {
      ps <- ps_all[j]; pe <- pe_all[j]
      txt <- group_text(ps, pe)
      if (seg_run[k] > 0L) {
        m <- matches_df[seg_run[k], ]
        bg <- if (is.na(m$color)) "transparent" else m$color
        txt <- paste0('<span class="wtb-seq-run', if (isTRUE(m$underline)) " wtb-seq-ul" else "", '" data-start="', m$start, '" data-end="', m$end,
                      '" data-bg="', esc(bg), '" data-underline="', tolower(isTRUE(m$underline)), '"',
                      if (!is.na(m$tooltip)) paste0(' title="', esc(m$tooltip), '"') else "",
                      ' style="background-color:', esc(bg), ';">', txt, "</span>")
      }
      # the space between two groups of 10 belongs to no highlight when a highlight ends exactly at a group boundary
      if (pe %% group_size == 0L && pe %% chars_per_line != 0L && pe < sequence_length) txt <- paste0(txt, " ")
      line_html[ps %/% chars_per_line + 1L] <- paste0(line_html[ps %/% chars_per_line + 1L], txt)
    }
  }

  line_numbers <- (seq_len(n_lines) - 1L) * chars_per_line + 1L
  lines_html <- paste0('<div class="wtb-seq-line"><span class="wtb-seq-num">', line_numbers, '</span><span class="wtb-seq-text">', line_html, "</span></div>", collapse = "\n")

  legend_html <- ""
  if (nrow(unique_legends) > 0) {
    keys <- paste0('<span class="wtb-seq-key"><span class="wtb-seq-dot', ifelse(unique_legends$underscore, " wtb-seq-dot-ul", ""),
                   '" style="background-color:', esc(unique_legends$color), ';"></span>', esc(unique_legends$name), "</span>", collapse = "")
    legend_html <- paste0('<div class="wtb-seq-legend">', keys, "</div>")
  }

  css <- paste0(
    "<style>",
    ".wtb-seq{margin:0 0 8px 0;}",
    ".wtb-seq-title{font-weight:600;font-size:1.05em;margin:8px 0 6px 0;}",
    ".wtb-seq-box{max-height:400px;overflow:auto;border-top:1px solid #ddd;padding-top:8px;}",
    ".wtb-seq-line{white-space:pre;font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,'Liberation Mono',monospace;font-size:13px;line-height:1.4;}",
    ".wtb-seq-num{display:inline-block;box-sizing:content-box;min-width:var(--wtb-num-w,4ch);padding-right:0.6em;margin-right:0.5em;text-align:right;color:#444;border-right:1px solid #ddd;user-select:none;-webkit-user-select:none;}",
    ".wtb-seq-run{color:#000;}.wtb-seq-ul{text-decoration:underline;}",
    ".wtb-seq-legend{display:flex;flex-wrap:wrap;gap:6px 14px;margin:10px 0 0 3.2em;font-size:12px;font-weight:600;font-style:italic;color:#333;}",
    ".wtb-seq-key{display:inline-flex;align-items:center;gap:6px;}",
    ".wtb-seq-dot{display:inline-block;width:18px;height:18px;border-radius:50%;}",
    ".wtb-seq-dot-ul{border:1px solid #333;box-sizing:border-box;background-image:linear-gradient(#222,#222);background-repeat:no-repeat;background-position:center 62%;background-size:9px 1.5px;}",
    "</style>")

  html_code <- paste0(
    css,
    '<div id="', esc(div_id), '" class="wtb-seq" style="--wtb-num-w:', nchar(max(line_numbers)), 'ch;" data-sequence="', esc(sequence), '">',
    '<div class="wtb-seq-title">', esc(seq_title), "</div>",
    '<div class="wtb-seq-box">', lines_html, "</div>",
    legend_html,
    "</div>"
  )

  return(shiny::HTML(html_code))
}

#' Find Codons That Are Not the Best Codon
#'
#' For the "High expression" (CAI1) method every codon is recoded to the best codon
#' for its amino acid, so the only codons that are not best are those that had to be
#' changed afterwards (to remove a restriction site or a piRNA match). This finds
#' them and converts their positions to coordinates in the final sequence, which also
#' contains any promoter, UTRs, tags and introns. A codon counts as best when its
#' `CAI1` weight is 1; stop codons all have weight 1 there, so they are never reported.
#'
#' @param cds Character string; the optimized coding sequence, before introns were inserted.
#' @param cds_start Integer; position in the final sequence of the first base of `cds`.
#' @param intron_insertions Numeric vector; bases of `cds` after which each intron was inserted.
#' @param intron_lengths Numeric vector; the length of each inserted intron.
#' @param best_column Character string; the codon-table column that is 1 for best codons.
#' @return A data frame with 1-based `start` and `end` columns (final-sequence
#'   coordinates), one row per codon that is not the best codon.
#' @noRd
non_optimal_codon_ranges <- function(cds, cds_start = 1, intron_insertions = numeric(0),
                                     intron_lengths = numeric(0), best_column = "CAI1") {
  empty <- data.frame(start = integer(0), end = integer(0))
  cds <- toupper(cds)
  usable <- nchar(cds) - nchar(cds) %% 3
  if (usable < 3) return(empty)

  codon_starts <- seq(1, usable - 2, by = 3)
  codons <- substring(cds, codon_starts, codon_starts + 2)
  cf <- WormTransgeneBuilder::codon_freqs
  idx <- match(codons, toupper(cf$Codon))
  non_best <- !is.na(idx) & cf[[best_column]][idx] != 1
  if (!any(non_best)) return(empty)

  s <- codon_starts[non_best]
  # Every intron inserted before a base pushes it further along the final sequence.
  shift <- function(pos) vapply(pos, function(b) sum(intron_lengths[intron_insertions < b]), numeric(1))
  data.frame(start = s + shift(s) + cds_start - 1,
             end = s + 2 + shift(s + 2) + cds_start - 1)
}
