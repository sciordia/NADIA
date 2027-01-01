# =============================================================================
# The abundance profile of one protein
# =============================================================================
#
# One protein, every sample: a point per sample, or a box per condition with
# its points, marking the values imputation filled in. It is the profile NADIA
# IRIS shows next to its volcano plot, and the definitions
# below follow that viewer so that the code it generates draws the same chart.
#
# The file is in two layers. The data layer (.pa_*) extracts and computes
# everything the chart shows -- values, imputed cells, box statistics, point
# positions, significance brackets -- and is tested on its own. The drawing
# layer only turns those numbers into Highcharts series.
#
# Copyright 2025 Sergio Ciordia
# License: GPL-3
# =============================================================================


# =============================================================================
# Data layer
# =============================================================================

#' Find one protein by identifier or, failing that, by gene name
#'
#' The identifier is matched exactly against the row names of the analysis
#' (the `Protein.IDs`). If nothing matches, the gene names are tried, whole or
#' as one of their `;`-separated parts, since that is how people think of a
#' protein; a gene shared by several protein groups is an error that lists
#' them, rather than a silent choice.
#'
#' @param se The `SummarizedExperiment` of the analysis.
#' @param protein A single character string.
#' @return The row name of the protein.
#' @keywords internal
#' @noRd
.pa_find_protein <- function(se, protein) {
  if (!is.character(protein) || length(protein) != 1L || is.na(protein) ||
      !nzchar(protein)) {
    stop("`protein` must be a single protein identifier or gene name.",
         call. = FALSE)
  }
  ids <- rownames(se)
  if (protein %in% ids) return(protein)

  genes <- as.character(SummarizedExperiment::rowData(se)$Gene.Names)
  hit <- which(!is.na(genes) & (genes == protein |
    vapply(strsplit(genes, ";", fixed = TRUE),
           function(g) protein %in% trimws(g), logical(1))))
  if (length(hit) == 1L) return(ids[hit])
  if (length(hit) > 1L) {
    stop("Gene '", protein, "' belongs to ", length(hit), " protein groups: ",
         paste(ids[hit], collapse = ", "),
         ". Pass one of them as `protein`.", call. = FALSE)
  }
  stop("Protein '", protein, "' is not among the ", length(ids),
       " proteins of the analysis, as an identifier or as a gene name. ",
       "Proteins filtered out before normalization are not part of it.",
       call. = FALSE)
}

#' A short name for a protein group
#'
#' Splits on `;`, trims the entries and drops the empty ones. One entry is
#' returned as is; `n > 1` give the first, a space and `+<n - 1>`
#' (`"P1;P2;P3"` -> `"P1 +2"`). Text with no entry is returned unchanged.
#'
#' @param x A single string: accessions or gene names of one group.
#' @return A single string.
#' @keywords internal
#' @noRd
.pa_group_label <- function(x) {
  parts <- trimws(strsplit(as.character(x), ";", fixed = TRUE)[[1]])
  parts <- parts[!is.na(parts) & nzchar(parts)]
  if (!length(parts)) return(as.character(x))
  if (length(parts) == 1L) parts else paste0(parts[1], " +", length(parts) - 1L)
}

#' The two conditions of a comparison
#'
#' NADIA writes a comparison as `"<numerator>-<reference>"`. Rather than split
#' on `-`, each ordered pair of known conditions is tried, so a comparison is
#' recognized only when both sides are conditions of the experiment. Anything
#' else -- a contrast between averages, say -- gives `NULL`: it is neither
#' shaded nor bracketed.
#'
#' @param comparison A comparison name, or `NULL`.
#' @param conditions The conditions it may refer to.
#' @return `c(numerator = , reference = )`, or `NULL`.
#' @keywords internal
#' @noRd
.pa_comparison_pair <- function(comparison, conditions) {
  if (is.null(comparison) || length(comparison) != 1L || is.na(comparison)) {
    return(NULL)
  }
  conditions <- unique(as.character(conditions))
  for (num in conditions) {
    for (ref in conditions) {
      if (num != ref && identical(paste0(num, "-", ref), comparison)) {
        return(c(numerator = num, reference = ref))
      }
    }
  }
  NULL
}

#' Everything the chart shows about one protein
#'
#' @param x A `proteomics_result` or a `nadia_db`.
#' @param protein Protein identifier or gene name (see `.pa_find_protein()`).
#' @param assay `"imputed"`, `"norm"`, `"corrected"` or `"observed"`.
#' @param scale `"log2"` or `"linear"` (`2^value`).
#' @param condition_order Conditions to show, in order; `NULL` for all, in the
#'   order of the condition factor.
#' @return A list:
#'   * `protein`, `gene`, `label` (the gene if there is one, else the
#'     identifier; what `{protein}` stood for before 1.1.4, kept for
#'     compatibility);
#'   * `protein_label` and `gene_label`: the group's accessions and genes
#'     shortened by `.pa_group_label()`, what `{protein}` and `{gene}` stand
#'     for in a title (`gene_label` is `protein_label` when there is no
#'     gene);
#'   * `assay` (the argument), `assay_name` (the assay in the object) and
#'     `measure` (`"Observed"`, `"Normalized"`, `"Corrected"` or
#'     `"Imputed"`), and `corrected` (whether the analysis was
#'     batch-corrected);
#'   * `samples`: one row per sample in drawing order, with `Sample`,
#'     `Condition`, `Replicate`, `Value` (on the requested scale, `NA` when
#'     missing) and `Imputed`;
#'   * `conditions`: the conditions shown, in order;
#'   * `comparisons`: the protein's rows of `DEPs_results` (`Comparison`,
#'     `logFC`, `P.Value`, `adj.P.Val`) with the `Numerator` and `Reference`
#'     of each, `NA` when not recognized.
#' @keywords internal
#' @noRd
.pa_data <- function(x, protein,
                     assay = c("imputed", "norm", "corrected", "observed"),
                     scale = c("log2", "linear"), condition_order = NULL) {
  assay <- match.arg(assay)
  scale <- match.arg(scale)
  res   <- .as_result(x)
  se    <- res$se_proc
  roles <- .assay_roles(res)

  id <- .pa_find_protein(se, protein)

  assay_name <- switch(assay,
    imputed   = roles$imputed,
    norm      = roles$norm,
    corrected = roles$corrected,
    observed  = "log2")
  if (assay == "corrected" && is.na(assay_name)) {
    stop("The analysis has no batch correction: use assay = \"norm\".",
         call. = FALSE)
  }
  if (is.na(assay_name) ||
      !assay_name %in% SummarizedExperiment::assayNames(se)) {
    stop("The analysis has no ", assay, " assay.", call. = FALSE)
  }

  values <- SummarizedExperiment::assay(se, assay_name)[id, ]
  values[!is.finite(values)] <- NA_real_

  # Imputed cells: missing where imputation started, present in its output.
  # Computed rather than read from `imputed_values`, so that it also holds for
  # a model-based method stored whole (limpa) and after batch correction.
  imputed <- rep(FALSE, length(values))
  if (assay == "imputed") {
    start   <- SummarizedExperiment::assay(se, roles$input)[id, ]
    imputed <- !is.finite(start) & !is.na(values)
  }

  if (scale == "linear") values <- 2^values

  cd   <- SummarizedExperiment::colData(se)
  cond <- cd$Condition
  all_conditions <- if (is.factor(cond)) {
    levels(droplevels(cond))
  } else {
    unique(as.character(cond))
  }
  cond <- as.character(cond)

  if (is.null(condition_order)) {
    condition_order <- all_conditions
  } else {
    condition_order <- unique(as.character(condition_order))
    unknown <- setdiff(condition_order, all_conditions)
    if (length(unknown) > 0) {
      stop("Unknown condition(s) in `condition_order`: ",
           paste(unknown, collapse = ", "), ". The analysis has: ",
           paste(all_conditions, collapse = ", "), ".", call. = FALSE)
    }
  }

  samples <- data.frame(
    Sample    = colnames(se),
    Condition = cond,
    Replicate = cd$Replicate,
    Value     = unname(values),
    Imputed   = unname(imputed),
    stringsAsFactors = FALSE)
  # By condition, then in the column order of the analysis (stable).
  samples <- samples[samples$Condition %in% condition_order, , drop = FALSE]
  samples <- samples[order(match(samples$Condition, condition_order)), ,
                     drop = FALSE]
  rownames(samples) <- NULL

  de <- res$DEPs_results
  de <- de[!is.na(de$Protein.IDs) & de$Protein.IDs == id,
           intersect(c("Comparison", "logFC", "P.Value", "adj.P.Val"),
                     names(de)), drop = FALSE]
  de$Comparison <- as.character(de$Comparison)
  pairs <- lapply(de$Comparison, .pa_comparison_pair,
                  conditions = all_conditions)
  de$Numerator <- vapply(pairs, function(p) if (is.null(p)) NA_character_
                         else p[["numerator"]], character(1))
  de$Reference <- vapply(pairs, function(p) if (is.null(p)) NA_character_
                         else p[["reference"]], character(1))
  rownames(de) <- NULL

  gene <- as.character(SummarizedExperiment::rowData(se)[id, "Gene.Names"])
  if (length(gene) == 0L || is.na(gene) || !nzchar(gene)) gene <- NA_character_

  protein_label <- .pa_group_label(id)

  list(protein       = id,
       gene          = gene,
       label         = if (is.na(gene)) id else gene,
       protein_label = protein_label,
       gene_label    = if (is.na(gene)) protein_label
                       else .pa_group_label(gene),
       assay         = assay,
       assay_name    = assay_name,
       measure       = c(imputed = "Imputed", norm = "Normalized",
                         corrected = "Corrected",
                         observed = "Observed")[[assay]],
       corrected     = !is.na(roles$corrected),
       scale         = scale,
       samples       = samples,
       conditions    = condition_order,
       comparisons   = de)
}

#' Box statistics of one condition
#'
#' Quartiles of type 7 (R's default `quantile()`) and whiskers from the minimum
#' to the maximum, with no outliers: with three or four replicates per
#' condition, Tukey's fences would single out points for no good reason.
#'
#' @param values Values of the condition; non-finite ones are ignored.
#' @return `c(low, q1, median, q3, high, n)`, or `NULL` with fewer than two
#'   finite values (the condition is then shown by its points alone).
#' @keywords internal
#' @noRd
.pa_box_stats <- function(values) {
  v <- values[is.finite(values)]
  if (length(v) < 2L) return(NULL)
  q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  c(low = min(v), q1 = q[1], median = q[2], q3 = q[3], high = max(v),
    n = length(v))
}

#' Horizontal positions of the points of a boxplot
#'
#' Spread without randomness, so the chart is the same every time: the `i`-th
#' of the `n` samples of a condition (counting those without a value, which
#' keep their slot) sits at `x + 0.32 * (i / (n - 1) - 0.5)`, `i` from 0.
#'
#' @param conditions Condition of each sample, in drawing order.
#' @param levels The conditions on the axis, in order (position 0, 1, ...).
#' @return Numeric vector of x positions, one per sample.
#' @keywords internal
#' @noRd
.pa_positions <- function(conditions, levels) {
  x <- match(conditions, levels) - 1
  out <- numeric(length(conditions))
  for (k in unique(x)) {
    idx <- which(x == k)
    n   <- length(idx)
    out[idx] <- if (n > 1L) k + 0.32 * ((seq_len(n) - 1) / (n - 1) - 0.5) else k
  }
  out
}

#' Asterisks for a p-value, as GraphPad Prism writes them
#'
#' `****` p <= 1e-4, `***` p <= 0.001, `**` p <= 0.01, `*` p <= 0.05, `ns`
#' otherwise. Thresholds are inclusive, as in Prism.
#'
#' @param p Numeric vector.
#' @return Character vector.
#' @keywords internal
#' @noRd
.pa_stars <- function(p) {
  ifelse(p <= 1e-4, "****",
  ifelse(p <= 1e-3, "***",
  ifelse(p <= 0.01, "**",
  ifelse(p <= 0.05, "*", "ns"))))
}

#' Significance brackets between conditions
#'
#' One bracket per comparison NADIA made between two conditions on the axis,
#' stacked above the data: the shortest first (then by left end), each on the
#' lowest level where it does not overlap another. Two brackets overlap when
#' `a$from < b$to && b$from < a$to`, so two that only share an end can sit on
#' the same level.
#'
#' @param data Output of `.pa_data()`.
#' @param p_col `"adj.P.Val"` or `"P.Value"`.
#' @param scope `"all"` comparisons of the protein, or only `"current"`.
#' @param comparison The current comparison (for `scope = "current"`).
#' @param show_ns Keep the non-significant ones.
#' @return `NULL` if there is nothing to draw, otherwise a list with `brackets`
#'   (one row each: `Comparison`, `p`, `text`, `from`, `to`, `level`, `y`,
#'   `tick`, `left`, `right`) and `top`, the height the y axis must reach.
#' @keywords internal
#' @noRd
.pa_brackets <- function(data, p_col = c("adj.P.Val", "P.Value"),
                         scope = c("all", "current"), comparison = NULL,
                         show_ns = FALSE) {
  p_col <- match.arg(p_col)
  scope <- match.arg(scope)

  de <- data$comparisons
  if (scope == "current") {
    de <- de[de$Comparison %in% comparison, , drop = FALSE]
  }
  if (!p_col %in% names(de)) return(NULL)
  de <- de[!is.na(de$Numerator) & !is.na(de$Reference) &
           de$Numerator %in% data$conditions &
           de$Reference %in% data$conditions &
           is.finite(de[[p_col]]), , drop = FALSE]
  if (nrow(de) == 0L) return(NULL)

  de$text <- .pa_stars(de[[p_col]])
  if (!show_ns) de <- de[de$text != "ns", , drop = FALSE]

  finite <- data$samples$Value[is.finite(data$samples$Value)]
  if (nrow(de) == 0L || length(finite) == 0L) return(NULL)

  a <- match(de$Numerator, data$conditions) - 1
  b <- match(de$Reference, data$conditions) - 1
  br <- data.frame(Comparison = de$Comparison, p = de[[p_col]], text = de$text,
                   from = pmin(a, b), to = pmax(a, b),
                   stringsAsFactors = FALSE)
  br <- br[order(br$to - br$from, br$from), , drop = FALSE]

  hi   <- max(finite)
  lo   <- min(finite)
  span <- hi - lo
  step <- 0.12 * (if (span != 0) span else if (hi != 0) abs(hi) else 1)
  tick <- 0.3 * step

  levels_used <- list()
  br$level <- integer(nrow(br))
  for (i in seq_len(nrow(br))) {
    lev <- 1L
    while (lev <= length(levels_used) &&
           any(br$from[i] < levels_used[[lev]][, 2] &
               levels_used[[lev]][, 1] < br$to[i])) {
      lev <- lev + 1L
    }
    if (lev > length(levels_used)) {
      levels_used[[lev]] <- matrix(numeric(0), 0, 2)
    }
    levels_used[[lev]] <- rbind(levels_used[[lev]], c(br$from[i], br$to[i]))
    br$level[i] <- lev - 1L
  }

  br$y     <- hi + step * (br$level + 1)
  br$tick  <- tick
  br$left  <- br$from + 0.04
  br$right <- br$to - 0.04
  rownames(br) <- NULL

  list(brackets = br, top = hi + step * (length(levels_used) + 0.8))
}


# =============================================================================
# Drawing layer
# =============================================================================

# Colours of the two shaded conditions, as in the volcano: red for the
# numerator (positive log2 FC), blue for the reference.
.PA_NUMERATOR_TEXT <- "#C2433A"
.PA_REFERENCE_TEXT <- "#2F62C0"
.PA_OTHER_TEXT     <- "#56647C"
.PA_INK            <- "#57667F"
.PA_GRID           <- "#E5E9F1"
.PA_SYMBOLS        <- c("diamond", "circle", "square", "triangle",
                        "triangle-down")

#' Escape text for the HTML of labels and tooltips
#' @keywords internal
#' @noRd
.pa_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "\u2014"
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

#' Any R colour as `#RRGGBB`, so it can be given an opacity
#' @keywords internal
#' @noRd
.pa_hex <- function(col) {
  rgb <- grDevices::col2rgb(col)
  grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ], maxColorValue = 255)
}

#' Check the style arguments, so a typo fails here and not in the browser
#' @keywords internal
#' @noRd
.pa_check_style <- function(colours, numbers, flags) {
  for (nm in names(colours)) {
    v <- colours[[nm]]
    ok <- is.character(v) && length(v) == 1L && !is.na(v) &&
      !inherits(tryCatch(grDevices::col2rgb(v), error = function(e) e), "error")
    if (!ok) stop("`", nm, "` must be a single colour.", call. = FALSE)
  }
  for (nm in names(numbers)) {
    v <- numbers[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
      stop("`", nm, "` must be a single non-negative number.", call. = FALSE)
    }
  }
  for (nm in names(flags)) {
    v <- flags[[nm]]
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      stop("`", nm, "` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Tooltip of the profile: points, boxes and brackets
#'
#' One formatter for the three kinds of series, told apart by what the point
#' carries. Values are shown with up to seven significant digits.
#' @keywords internal
#' @noRd
.pa_tooltip_js <- function() {
  highcharter::JS(
    "function () {",
    "  var p = this.point, c = p.custom || {};",
    "  var num = function (v) { return Number(v.toPrecision(7)).toString(); };",
    "  if (c.significance) {",
    "    return '<b>' + c.comparison + '</b><br>' + c.p_name + ': ' +",
    "      c.p.toExponential(2) + ' (' + c.text + ')<br>' +",
    "      '<span style=\"font-size: 11px\">' +",
    "      '* \\u2264 0.05 \\u00b7 ** \\u2264 0.01' +",
    "      ' \\u00b7 *** \\u2264 0.001 \\u00b7 **** \\u2264 0.0001</span>';",
    "  }",
    "  if (this.series.type === 'boxplot') {",
    "    return '<b>' + c.condition + '</b><br>Maximum: ' + num(p.high) +",
    "      '<br>Q3: ' + num(p.q3) + '<br>Median: ' + num(p.median) +",
    "      '<br>Q1: ' + num(p.q1) + '<br>Minimum: ' + num(p.low) +",
    "      '<br>Samples with a value: ' + c.n;",
    "  }",
    "  return '<b>' + c.sample + '</b><br>Condition: ' + c.condition +",
    "    '<br>Replicate: ' + c.replicate + '<br>' + this.series.name + ': ' +",
    "    num(p.y);",
    "}")
}

#' Interactive abundance profile of one protein
#'
#' @description
#' Draws the intensities of one protein in every sample, marking the values
#' that imputation filled in. Two views:
#'
#' * `view = "samples"`: one point per sample, grouped by condition in shaded
#'   bands.
#' * `view = "boxplot"`: one box per condition with its samples on top and,
#'   optionally, significance brackets between the conditions NADIA compared,
#'   with asterisks as GraphPad Prism writes them.
#'
#' It is the "Abundance profile" of the NADIA IRIS viewer, which generates
#' calls to this function to reproduce its charts in R.
#'
#' @param x The result of [process_proteomics()], or a `.nadia` file read with
#'   [read_nadia()]. Both give the same chart.
#' @param protein The protein, as its identifier (`Protein.IDs`, e.g.
#'   `"A0A140T897;P02769"`) or its gene name (`"ALB"`). A gene name shared by
#'   several protein groups is an error that lists them. Proteins removed by
#'   the filtering before normalization are not part of the analysis.
#' @param assay Values shown: `"imputed"` (default), the matrix the
#'   differential analysis was run on; `"norm"`, the normalized matrix with its
#'   gaps; `"corrected"`, the batch-corrected matrix imputation started from
#'   (only after batch correction), with its gaps; or `"observed"`, the log2 of
#'   the raw intensities.
#' @param view `"samples"` (one point per sample) or `"boxplot"` (one box per
#'   condition).
#' @param scale `"log2"`, the values as stored, or `"linear"`, `2^value`.
#' @param comparison A comparison of the analysis, such as `"B-A"`. Its two
#'   conditions are shaded: the numerator (positive log2 fold change) in red
#'   and the reference in blue. `NULL` shades nothing.
#' @param condition_order Conditions to show, in order. `NULL` shows them all,
#'   in the order of the analysis.
#' @param palette Colours of the conditions in the boxplot: `NULL` for
#'   `grDevices::hcl.colors(n, "Dark 3")`; `"pkg::name"` (paletteer);
#'   `"brewer:Name"` or a bare RColorBrewer name; or a vector of colours,
#'   unnamed or named after the conditions.
#' @param point_size Radius of the points.
#' @param point_color Colour of the points in the sample view. In the boxplot
#'   they take the colour of their condition.
#' @param imputed_symbol Marker of the imputed values: `"diamond"`,
#'   `"circle"`, `"square"`, `"triangle"` or `"triangle-down"`.
#' @param imputed_color,imputed_size Colour and radius of the imputed values.
#' @param imputed_line_width,imputed_line_color Border of the imputed values,
#'   drawn in the boxplot only, where they sit among points of other colours.
#' @param box_fill_opacity Opacity of the fill of the boxes, between 0 and 1.
#' @param show_comparison_shading Shade the two conditions of `comparison`.
#' @param numerator_fill,reference_fill Fill of the numerator and reference
#'   conditions.
#' @param separator_color Colour of the lines between conditions in the
#'   sample view.
#' @param show_significance Draw significance brackets (boxplot only).
#' @param p_col p-value of the brackets: `"adj.P.Val"` or `"P.Value"`. They
#'   are NADIA's own (limma, or limpa), not recomputed.
#' @param significance_scope `"all"` the comparisons of the analysis, or only
#'   the `"current"` one, `comparison`.
#' @param show_ns Also draw brackets for non-significant comparisons, as `ns`.
#' @param significance_color,significance_width Colour and width of the
#'   brackets.
#' @param significance_size,significance_bold Size in pixels and weight of the
#'   asterisks (`ns` is drawn at 80% of the size).
#' @param title Chart title; `NULL` for none. `{protein}` is replaced by the
#'   accession (`Protein.IDs`), `{gene}` by the gene name (the accession if
#'   there is none) and `{comparison}` by `comparison`. A group is shortened
#'   to its first member and the count of the others, so `"P1;P2;P3"` reads
#'   `"P1 +2"`; `{protein}` and `{gene}` count their own members.
#' @param x_title,y_title Axis titles; `NULL` for `"Sample"` or `"Condition"`
#'   and `"<Imputed|Normalized|Corrected|Observed> intensity (log2)"`.
#' @param height Chart height in pixels; `NULL` for the default.
#'
#' @details
#' **Imputed values** are the cells that were missing in the matrix imputation
#' started from (the normalized one, or the batch-corrected one when batch
#' correction was used) and have a value in the imputed matrix. They are
#' marked in the `"imputed"` view only; the others have none. The measured
#' points are labelled `"Corrected"` in the imputed view of a batch-corrected
#' analysis, since they are then the corrected values. Missing
#' values are not drawn, but in the sample view the sample keeps its place.
#'
#' **Boxes** are drawn for conditions with at least two values, imputed ones
#' included in the imputed view. Quartiles are those of [stats::quantile()]
#' (type 7) and the **whiskers run from the minimum to the maximum**, with no
#' outliers: with a handful of replicates per condition, Tukey's fences would
#' single out points for no good reason. This differs from
#' [boxplot_highchart_list()]. The points are spread across the box in a fixed
#' order, without random jitter, so the chart is the same every time.
#'
#' **Significance brackets** join the two conditions of each comparison:
#' `****` p <= 0.0001, `***` p <= 0.001, `**` p <= 0.01, `*` p <= 0.05, `ns`
#' otherwise. Comparisons that are not between two conditions shown on the
#' axis are skipped. Brackets are stacked from the shortest up, each on the
#' lowest level where it overlaps no other.
#'
#' Common styling (fonts, title and axis sizes, background) is left to the
#' usual `highcharter::hc_*()` functions.
#'
#' @return A `highchart` object.
#'
#' @seealso [volcano_highchart_list()] to pick a protein,
#'   [boxplot_highchart_list()] for the distribution of every sample.
#'
#' @examples
#' if (requireNamespace("highcharter", quietly = TRUE)) {
#'   data(nadia_dia)
#'   res <- process_proteomics(nadia_dia, verbose = FALSE)
#'
#'   # One point per sample, with the comparison B-A shaded
#'   protein_abundance_highchart(res, "ALB", comparison = "B-A")
#'
#'   # One box per condition, with the significance of the three comparisons
#'   protein_abundance_highchart(res, "ALB", view = "boxplot",
#'                               comparison = "B-A",
#'                               show_significance = TRUE)
#' }
#'
#' @export
protein_abundance_highchart <- function(
    x,
    protein,
    assay = c("imputed", "norm", "corrected", "observed"),
    view = c("samples", "boxplot"),
    scale = c("log2", "linear"),
    comparison = NULL,
    condition_order = NULL,
    palette = NULL,
    point_size = 5,
    point_color = "#6252C7",
    imputed_symbol = c("diamond", "circle", "square", "triangle",
                       "triangle-down"),
    imputed_color = "#AC5500",
    imputed_size = 6,
    imputed_line_width = 1,
    imputed_line_color = "#1F2633",
    box_fill_opacity = 0.18,
    show_comparison_shading = TRUE,
    numerator_fill = "#FDE6E4",
    reference_fill = "#E3ECFC",
    separator_color = "#D5DAE4",
    show_significance = FALSE,
    p_col = c("adj.P.Val", "P.Value"),
    significance_scope = c("all", "current"),
    show_ns = FALSE,
    significance_color = "#1F2633",
    significance_width = 1,
    significance_size = 14,
    significance_bold = FALSE,
    title = NULL,
    x_title = NULL,
    y_title = NULL,
    height = NULL) {
  .check_suggests("highcharter", "protein_abundance_highchart()")

  assay              <- match.arg(assay)
  view               <- match.arg(view)
  scale              <- match.arg(scale)
  imputed_symbol     <- match.arg(imputed_symbol)
  p_col              <- match.arg(p_col)
  significance_scope <- match.arg(significance_scope)
  .pa_check_style(
    colours = list(point_color = point_color, imputed_color = imputed_color,
                   imputed_line_color = imputed_line_color,
                   numerator_fill = numerator_fill,
                   reference_fill = reference_fill,
                   separator_color = separator_color,
                   significance_color = significance_color),
    numbers = list(point_size = point_size, imputed_size = imputed_size,
                   imputed_line_width = imputed_line_width,
                   box_fill_opacity = box_fill_opacity,
                   significance_width = significance_width,
                   significance_size = significance_size),
    flags   = list(show_comparison_shading = show_comparison_shading,
                   show_significance = show_significance, show_ns = show_ns,
                   significance_bold = significance_bold))
  if (box_fill_opacity > 1) {
    stop("`box_fill_opacity` must be between 0 and 1.", call. = FALSE)
  }

  d <- .pa_data(x, protein, assay = assay, scale = scale,
                condition_order = condition_order)
  s <- d$samples

  if (!is.null(comparison)) {
    if (!is.character(comparison) || length(comparison) != 1L ||
        !comparison %in% d$comparisons$Comparison) {
      stop("Unknown comparison ", paste(deparse(comparison), collapse = ""),
           ". The analysis has: ",
           paste(unique(d$comparisons$Comparison), collapse = ", "), ".",
           call. = FALSE)
    }
  }
  pair <- if (show_comparison_shading) {
    .pa_comparison_pair(comparison, d$conditions)
  } else {
    NULL
  }
  role_of <- function(cond) {
    if (is.null(pair)) return(rep(NA_character_, length(cond)))
    ifelse(cond == pair[["numerator"]], "numerator",
           ifelse(cond == pair[["reference"]], "reference", NA_character_))
  }
  fill_of <- c(numerator = numerator_fill, reference = reference_fill)

  boxplot <- view == "boxplot"
  conds   <- d$conditions
  cols    <- .resolve_palette(
    palette, n = length(conds), levels = conds,
    default = function(n) grDevices::hcl.colors(n, "Dark 3"))
  cols    <- stats::setNames(.pa_hex(cols), conds)

  # --- Points ---------------------------------------------------------------
  xpos <- if (boxplot) {
    .pa_positions(s$Condition, conds)
  } else {
    seq_len(nrow(s)) - 1
  }
  point <- function(i, coloured) {
    p <- list(x = xpos[i], y = s$Value[i],
              custom = list(sample = .pa_escape(s$Sample[i]),
                            condition = .pa_escape(s$Condition[i]),
                            replicate = .pa_escape(s$Replicate[i])))
    if (coloured) p$color <- unname(cols[s$Condition[i]])
    p
  }
  drawn    <- which(!is.na(s$Value))
  regular  <- lapply(drawn[!s$Imputed[drawn]], point, coloured = boxplot)
  imputed  <- lapply(drawn[s$Imputed[drawn]], point, coloured = FALSE)

  series <- list()

  # --- Boxes ----------------------------------------------------------------
  if (boxplot) {
    boxes <- list()
    for (k in seq_along(conds)) {
      st <- .pa_box_stats(s$Value[s$Condition == conds[k]])
      if (is.null(st)) next
      col <- unname(cols[conds[k]])
      boxes[[length(boxes) + 1L]] <- list(
        x = k - 1, low = st[["low"]], q1 = st[["q1"]], median = st[["median"]],
        q3 = st[["q3"]], high = st[["high"]], color = col,
        fillColor = .hex_to_rgba(col, box_fill_opacity), medianColor = col,
        custom = list(condition = .pa_escape(conds[k]), n = st[["n"]]))
    }
    if (length(boxes) > 0) {
      series[[length(series) + 1L]] <- list(
        type = "boxplot", name = "Distribution", data = boxes,
        showInLegend = FALSE, medianWidth = 2, whiskerLength = "48%")
    }
  }

  # The name of the measured (not imputed) points: in the imputed view they
  # come from the matrix imputation started from, the corrected one after
  # batch correction.
  measure_name <- switch(assay,
    observed  = "Observed",
    corrected = "Corrected",
    norm      = "Normalized",
    imputed   = if (d$corrected) "Corrected" else "Normalized")
  if (length(regular) > 0) {
    series[[length(series) + 1L]] <- list(
      type = "scatter", name = measure_name, data = regular,
      color = point_color, showInLegend = !boxplot,
      marker = list(symbol = "circle", radius = point_size))
  }
  if (length(imputed) > 0) {
    marker <- list(symbol = imputed_symbol, radius = imputed_size)
    if (boxplot) {
      marker$lineColor <- imputed_line_color
      marker$lineWidth <- imputed_line_width
    }
    series[[length(series) + 1L]] <- list(
      type = "scatter", name = "Imputed", data = imputed,
      color = imputed_color, marker = marker)
  }

  # --- Significance brackets -------------------------------------------------
  brackets <- NULL
  if (boxplot && show_significance) {
    brackets <- .pa_brackets(d, p_col = p_col, scope = significance_scope,
                             comparison = comparison, show_ns = show_ns)
  }
  if (!is.null(brackets)) {
    p_name <- c(adj.P.Val = "FDR", P.Value = "P-value")[[p_col]]
    br <- brackets$brackets
    for (i in seq_len(nrow(br))) {
      b <- br[i, ]
      custom <- list(significance = TRUE, comparison = .pa_escape(b$Comparison),
                     p = b$p, text = b$text, p_name = p_name)
      ns <- b$text == "ns"
      label <- list(
        enabled = TRUE, format = b$text, y = if (ns) -2 else 2,
        style = list(
          fontSize = paste0(if (ns) round(significance_size * 0.8)
                            else significance_size, "px"),
          fontWeight = if (significance_bold) "bold" else "normal",
          color = significance_color, textOutline = "none"))
      series[[length(series) + 1L]] <- list(
        type = "line", name = paste("Significance", b$Comparison),
        showInLegend = FALSE, color = significance_color,
        lineWidth = significance_width, zIndex = 6, stickyTracking = FALSE,
        findNearestPointBy = "xy",
        marker = list(enabled = FALSE,
                      states = list(hover = list(enabled = FALSE))),
        states = list(hover = list(lineWidthPlus = 0),
                      inactive = list(opacity = 1)),
        data = list(
          list(x = b$left, y = b$y - b$tick, custom = custom),
          list(x = b$left, y = b$y, custom = custom),
          list(x = (b$left + b$right) / 2, y = b$y, custom = custom,
               dataLabels = label),
          list(x = b$right, y = b$y, custom = custom),
          list(x = b$right, y = b$y - b$tick, custom = custom)))
    }
  }

  # --- Condition bands -------------------------------------------------------
  if (boxplot) {
    categories <- .pa_escape(conds)
    roles <- role_of(conds)
    plot_bands <- lapply(which(!is.na(roles)), function(k) {
      list(from = k - 1.5, to = k - 0.5, color = fill_of[[roles[k]]])
    })
    plot_lines <- list()
  } else {
    categories <- .pa_escape(s$Sample)
    runs  <- rle(s$Condition)
    ends  <- cumsum(runs$lengths)
    starts <- ends - runs$lengths
    roles <- role_of(runs$values)
    plot_bands <- lapply(seq_along(runs$values), function(k) {
      role <- roles[k]
      list(from = starts[k] - 0.5, to = ends[k] - 0.5,
           color = if (is.na(role)) "transparent" else fill_of[[role]],
           label = list(
             text = .pa_escape(runs$values[k]),
             style = list(
               color = if (is.na(role)) .PA_OTHER_TEXT
                       else if (role == "numerator") .PA_NUMERATOR_TEXT
                       else .PA_REFERENCE_TEXT,
               fontWeight = if (is.na(role)) "normal" else "bold",
               fontSize = "12px")))
    })
    plot_lines <- lapply(starts[-1], function(v) {
      list(value = v - 0.5, width = 1, color = separator_color, zIndex = 1)
    })
  }

  # --- Texts -----------------------------------------------------------------
  if (is.null(x_title)) x_title <- if (boxplot) "Condition" else "Sample"
  if (is.null(y_title)) {
    y_title <- paste(d$measure, "intensity")
    if (scale == "log2") y_title <- paste0(y_title, " (log\u2082)")
  }
  if (!is.null(title)) {
    title <- gsub("{protein}", d$protein_label, as.character(title),
                  fixed = TRUE)
    title <- gsub("{gene}", d$gene_label, title, fixed = TRUE)
    title <- gsub("{comparison}", comparison %||% "", title, fixed = TRUE)
  }

  axis_style <- list(
    labels = list(style = list(color = .PA_INK, fontSize = "12px")),
    title  = list(style = list(color = .PA_INK, fontSize = "13px",
                               fontWeight = 500)),
    gridLineColor = .PA_GRID, lineColor = .PA_GRID, tickLength = 0)

  x_axis <- utils::modifyList(axis_style, list(
    categories = as.list(categories), min = 0,
    max = length(categories) - 1, title = list(text = x_title),
    plotBands = plot_bands, plotLines = plot_lines))
  y_axis <- utils::modifyList(axis_style, list(title = list(text = y_title)))
  if (!is.null(brackets)) y_axis$softMax <- brackets$top

  hc <- highcharter::highchart() |>
    highcharter::hc_chart(type = "scatter", animation = FALSE,
                          backgroundColor = "#FFFFFF", height = height,
                          spacing = list(10, 14, 10, 9)) |>
    highcharter::hc_title(text = title) |>
    highcharter::hc_legend(enabled = length(imputed) > 0) |>
    highcharter::hc_credits(enabled = FALSE) |>
    highcharter::hc_tooltip(formatter = .pa_tooltip_js(), hideDelay = 50,
                            backgroundColor = "#FFFFFF",
                            style = list(color = .PA_INK)) |>
    highcharter::hc_plotOptions(series = list(
      animation = FALSE, turboThreshold = 0,
      states = list(inactive = list(opacity = 1)))) |>
    highcharter::hc_exporting(
      enabled = TRUE,
      buttons = list(contextButton = list(
        menuItems = c("downloadPNG", "downloadSVG", "downloadPDF"))))

  hc$x$hc_opts$xAxis  <- x_axis
  hc$x$hc_opts$yAxis  <- y_axis
  hc$x$hc_opts$series <- series
  hc
}
