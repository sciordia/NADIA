# =============================================================================
# Venn diagram and UpSet chart of the differential proteins
# =============================================================================
#
# The two charts of the "Intersections" tab of NADIA IRIS, drawn from
# deps_intersections(): an area-proportional Venn diagram (R/Venn_Layout.R
# places its circles) and an UpSet chart. The options follow
# `frontend/intersections-chart.js`, so that the R code IRIS generates draws
# the chart it shows. Styles common to every chart (title, fonts, background,
# dark mode) are not arguments: add them with the usual highcharter::hc_*()
# functions.
#
# Copyright 2025 Sergio Ciordia
# License: GPL-3
# =============================================================================


# =============================================================================
# Shared helpers
# =============================================================================

.IX_INK  <- "#57667F"
.IX_GRID <- "#E5E9F1"

#' A count with a thousands separator, as `Intl.NumberFormat("en-US")`
#' @keywords internal
#' @noRd
.ix_count <- function(n) formatC(n, format = "d", big.mark = ",")

#' A percentage with one decimal, as `Intl.NumberFormat("en-US")`
#'
#' JavaScript rounds the exact value half away from zero; `sprintf()` rounds
#' exact ties to even. They differ only on exact ties such as 12.25, found from
#' the exact decimal expansion of the double.
#' @keywords internal
#' @noRd
.ix_percent <- function(v) {
  out <- sprintf("%.1f", v)
  exact <- sprintf("%.60f", v)
  tail_digits <- sub("^[^.]*\\.[0-9]", "", exact)
  tie <- grepl("^50*$", tail_digits)
  out[tie] <- sprintf("%.1f", (floor(abs(v[tie]) * 10) + 1) / 10 * sign(v[tie]))
  paste0(out, "%")
}

#' A colour with an opacity, as NADIA IRIS writes it
#' @keywords internal
#' @noRd
.ix_rgba <- function(col, alpha) {
  rgb <- grDevices::col2rgb(col)
  sprintf("rgba(%d, %d, %d, %s)", rgb[1, ], rgb[2, ], rgb[3, ],
          format(min(1, max(0, alpha)), digits = 15))
}

#' Colours of the sets, by position
#' @keywords internal
#' @noRd
.ix_colors <- function(palette, set_names) {
  dark3 <- function(n) grDevices::hcl.colors(n, "Dark 3")
  cols <- .resolve_palette(palette, length(set_names), levels = set_names,
                           default = dark3)
  stats::setNames(.pa_hex(cols), set_names)
}

#' Default height: that of the cards of NADIA IRIS
#' @keywords internal
#' @noRd
.ix_height <- function(n) max(440, min(640, 360 + 22 * n))

#' Exporting menu and the options every chart of the tab shares
#' @keywords internal
#' @noRd
.ix_chart <- function(height, title, events = NULL) {
  hc <- highcharter::highchart() |>
    highcharter::hc_chart(animation = FALSE, backgroundColor = "#FFFFFF",
                          height = height, spacing = list(10, 14, 10, 9),
                          events = events) |>
    highcharter::hc_title(text = title) |>
    highcharter::hc_credits(enabled = FALSE) |>
    highcharter::hc_exporting(
      enabled = TRUE,
      buttons = list(contextButton = list(
        menuItems = c("downloadPNG", "downloadSVG", "downloadPDF"))))
  hc
}

#' Tooltip that shows the text a point carries, and nothing elsewhere
#' @keywords internal
#' @noRd
.ix_tooltip_js <- function() {
  highcharter::JS(
    "function () {",
    "  var c = this.point && this.point.custom;",
    "  return c && c.tooltip ? c.tooltip : false;",
    "}")
}


# =============================================================================
# Venn diagram
# =============================================================================

#' Where the name of each set goes
#'
#' Just outside its circle, at `gap` from the border: of 24 directions, the one
#' outside the other circles and farthest from the names already placed,
#' preferring the side away from the middle of the drawing. Larger circles
#' choose first.
#'
#' @param shown A data frame of the drawn circles, with `x`, `y`, `r` and the
#'   set index `i`.
#' @return A data frame with `i`, `x`, `y`, `align` and `verticalAlign`.
#' @keywords internal
#' @noRd
.venn_set_label_points <- function(shown, gap) {
  max_r <- max(shown$r)
  placed_x <- placed_y <- numeric(0)
  out <- list()
  for (k in order(-shown$r, shown$i)) {
    c <- shown[k, ]
    dx <- c$x
    dy <- c$y
    d <- .venn_hypot(dx, dy)
    if (d < 1e-6 * c$r) {
      dx <- 0
      dy <- 1
    }
    preferred <- atan2(dy, dx)
    best <- NULL
    for (step in 0:23) {
      angle <- preferred + step * pi / 12
      ux <- cos(angle)
      uy <- sin(angle)
      px <- c$x + ux * (c$r + gap)
      py <- c$y + uy * (c$r + gap)
      others <- shown[-k, , drop = FALSE]
      outside <- if (nrow(others))
        min(.venn_hypot(px - others$x, py - others$y) - others$r) else Inf
      apart <- if (length(placed_x))
        min(2 * max_r, .venn_hypot(px - placed_x, py - placed_y)) else 2 * max_r
      score <- 4 * min(outside, 0) + 0.8 * min(apart, max_r) +
        0.25 * max_r * cos(angle - preferred)
      if (is.null(best) || score > best$score + 1e-12) {
        best <- list(score = score, x = px, y = py, ux = ux, uy = uy)
      }
    }
    placed_x <- c(placed_x, best$x)
    placed_y <- c(placed_y, best$y)
    out[[length(out) + 1L]] <- data.frame(
      i = c$i, x = best$x, y = best$y,
      align = if (best$ux > 0.35) "left" else if (best$ux < -0.35) "right"
              else "center",
      verticalAlign = if (best$uy > 0.35) "bottom"
                      else if (best$uy < -0.35) "top" else "middle",
      stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, out)
  out[order(out$i), , drop = FALSE]
}

#' The chart events of the Venn diagram
#'
#' On load and on every redraw: the legend symbols take the fill and border of
#' their circles, and the extremes of the hidden axes are set so that the
#' circles stay round (the same scale on both axes) and the names of the sets
#' fit. That depends on the size of the chart on screen, so it cannot be
#' computed in R.
#' @keywords internal
#' @noRd
.venn_events_js <- function(circles, labels) {
  geometry <- jsonlite::toJSON(list(circles = circles, labels = labels),
                               dataframe = "rows", digits = NA,
                               auto_unbox = TRUE)
  body <- c(
    "function () {",
    paste0("  var geometry = ", geometry, ";"),
    "  var chart = this;",
    "  chart.series.forEach(function (s) {",
    "    var look = s.options.custom && s.options.custom.legend;",
    "    var symbol = (s.legendItem && s.legendItem.symbol) || s.legendSymbol;",
    "    if (look && symbol) symbol.attr(look);",
    "  });",
    "  var xAxis = chart.xAxis[0], yAxis = chart.yAxis[0];",
    "  var w = chart.plotWidth, h = chart.plotHeight;",
    "  if (!(w > 0 && h > 0)) return;",
    "  var pad = 6, k = 0, box, c = geometry.circles, l = geometry.labels;",
    "  for (var pass = 0; pass < 8; pass++) {",
    "    var ends = function (f) {",
    "      return c.map(function (o) { return f(o); });",
    "    };",
    "    box = {",
    "      x0: Math.min.apply(null, ends(function (o) { return o.x - o.r; })),",
    "      x1: Math.max.apply(null, ends(function (o) { return o.x + o.r; })),",
    "      y0: Math.min.apply(null, ends(function (o) { return o.y - o.r; })),",
    "      y1: Math.max.apply(null, ends(function (o) { return o.y + o.r; }))",
    "    };",
    "    if (k > 0) {",
    "      l.forEach(function (o) {",
    "        var lw = o.width / k, lh = o.height / k;",
    "        var left = o.align === 'left' ? o.x :",
    "          o.align === 'right' ? o.x - lw : o.x - lw / 2;",
    "        var bottom = o.verticalAlign === 'bottom' ? o.y :",
    "          o.verticalAlign === 'top' ? o.y - lh : o.y - lh / 2;",
    "        box.x0 = Math.min(box.x0, left - pad / k);",
    "        box.x1 = Math.max(box.x1, left + lw + pad / k);",
    "        box.y0 = Math.min(box.y0, bottom - pad / k);",
    "        box.y1 = Math.max(box.y1, bottom + lh + pad / k);",
    "      });",
    "    }",
    "    var next = Math.min(w / (box.x1 - box.x0), h / (box.y1 - box.y0));",
    "    if (k > 0 && Math.abs(next - k) <= 1e-6 * k) break;",
    "    k = next;",
    "  }",
    "  k = Math.min(w / (box.x1 - box.x0), h / (box.y1 - box.y0));",
    "  var cx = (box.x0 + box.x1) / 2, cy = (box.y0 + box.y1) / 2;",
    "  var hx = w / k / 2, hy = h / k / 2;",
    "  var close = function (a, b) {",
    "    return Math.abs(a - b) <= 1e-9 * (hx + hy);",
    "  };",
    "  if (close(xAxis.min, cx - hx) && close(xAxis.max, cx + hx) &&",
    "      close(yAxis.min, cy - hy) && close(yAxis.max, cy + hy)) return;",
    "  xAxis.setExtremes(cx - hx, cx + hx, false, false);",
    "  yAxis.setExtremes(cy - hy, cy + hy, false, false);",
    "  chart.redraw(false);",
    "}")
  do.call(highcharter::JS, as.list(body))
}

#' Area-proportional Venn diagram of the differential proteins
#'
#' Draws the sets of [deps_intersections()] as circles whose areas are the
#' numbers of proteins, placed so that the areas they share follow the sizes of
#' the intersections, with the number of proteins of each exclusive region
#' written in it. The layout is that of NADIA IRIS: DeepVenn's pairwise
#' distances (Hulsen, 2022), refined against every region; it is deterministic.
#'
#' @inheritParams deps_intersections
#' @param refine Fit every exclusive region after the pairwise layout (from
#'   three sets). `FALSE` is faster and fits only the pairs.
#' @param numbers What each region shows: `"count"` (proteins), `"percent"`
#'   (of all the proteins in the sets) or `"both"`.
#' @param palette Colours of the sets, by position: `NULL` for
#'   `grDevices::hcl.colors(n, "Dark 3")`; a vector of colours in the order of
#'   the sets; `"pkg::name"` (paletteer) or an RColorBrewer name.
#' @param fill_opacity,line_width Opacity of the fill of the circles (0 to 1)
#'   and width of their border.
#' @param legend_set_sizes Show the size of each set in the legend.
#' @param show_set_labels Write the name of each set next to its circle.
#' @param show_set_sizes Add the size of the set to those names.
#' @param set_label_size,set_label_weight Size in pixels and weight of the
#'   names.
#' @param set_label_own_color Draw each name in the colour of its set; if
#'   `FALSE`, in `set_label_color`.
#' @param set_label_color Colour of the names when `set_label_own_color` is
#'   `FALSE`.
#' @param number_size,number_weight,number_color Size in pixels, weight and
#'   colour of the numbers of the regions.
#' @param title Chart title; `NULL` for none.
#' @param height Chart height in pixels; `NULL` for one that grows with the
#'   number of sets.
#'
#' @return A `highchart` object (highcharter).
#'
#' @details
#' Between two and six sets can be drawn; for more, use
#' [deps_upset_highchart()]. With five or six, circles may leave some regions
#' without room: a message names them, and their proteins are still in
#' [deps_intersections()] and in the UpSet chart. Empty sets get no circle.
#'
#' The circles have exactly the areas of their sets, and the counts are exact;
#' only the areas of the regions are approximate. Their largest error, eulerr's
#' `diagError` (Wilkinson, 2012), is attached as the attribute `"diagError"`
#' (0 to 1).
#'
#' Hovering a number shows the sets of the region and its proteins. A click on
#' the legend hides nothing. Styles common to every chart (title, fonts, legend
#' position) can be changed with the usual `highcharter::hc_*()` functions.
#'
#' @seealso [deps_intersections()] for the proteins of each region,
#'   [deps_upset_highchart()] for any number of sets.
#' @export
#'
#' @examples
#' data(nadia_dia)
#' res <- process_proteomics(nadia_dia, verbose = FALSE)
#'
#' if (requireNamespace("highcharter", quietly = TRUE)) {
#'   deps_venn_highchart(res)
#'
#'   # Up and down apart, with percentages
#'   deps_venn_highchart(res, comparisons = c("B-A", "D-A"), split = TRUE,
#'                       numbers = "both")
#' }
deps_venn_highchart <- function(
    x,
    comparisons = NULL,
    split = FALSE,
    p_col = c("adj.P.Val", "P.Value"),
    alpha = NULL,
    lfc_thr = NULL,
    refine = TRUE,
    numbers = c("count", "percent", "both"),
    palette = NULL,
    fill_opacity = 0.35,
    line_width = 1.5,
    legend_set_sizes = TRUE,
    show_set_labels = FALSE,
    show_set_sizes = TRUE,
    set_label_size = 13,
    set_label_weight = 600,
    set_label_own_color = TRUE,
    set_label_color = "#1D3557",
    number_size = 13,
    number_weight = 600,
    number_color = "#1D3557",
    title = NULL,
    height = NULL) {
  .check_suggests("highcharter", "deps_venn_highchart()")
  numbers <- match.arg(numbers)
  .pa_check_style(
    colours = list(set_label_color = set_label_color,
                   number_color = number_color),
    numbers = list(fill_opacity = fill_opacity, line_width = line_width,
                   set_label_size = set_label_size,
                   set_label_weight = set_label_weight,
                   number_size = number_size, number_weight = number_weight),
    flags   = list(refine = refine, legend_set_sizes = legend_set_sizes,
                   show_set_labels = show_set_labels,
                   show_set_sizes = show_set_sizes,
                   set_label_own_color = set_label_own_color))
  if (fill_opacity > 1) {
    stop("`fill_opacity` must be between 0 and 1.", call. = FALSE)
  }

  ix <- .ix_build(x, comparisons = comparisons, split = split, p_col = p_col,
                  alpha = alpha, lfc_thr = lfc_thr)
  n <- length(ix$sets)
  if (n > 6) {
    stop("A Venn diagram can show at most 6 sets; ", n, " were asked for. ",
         "Use deps_upset_highchart() for more.", call. = FALSE)
  }
  if (ix$total == 0) {
    stop("None of the chosen comparisons has a differential protein.",
         call. = FALSE)
  }
  if (n >= 5) {
    message("With ", n, " sets the circles may leave some regions without ",
            "room; their proteins are in deps_intersections().")
  }

  set_names <- names(ix$sets)
  sizes <- lengths(ix$sets)
  colors <- .ix_colors(palette, set_names)
  regions <- ix$regions
  layout <- .venn_layout(sizes, regions[, c("mask", "size")], refine = refine)
  circles <- layout$circles
  drawable <- setdiff(regions$mask, layout$missing)
  labels <- .venn_labels(circles, drawable)

  if (length(layout$missing) > 0) {
    miss <- regions[match(layout$missing, regions$mask), ]
    message("No room in the diagram for ", nrow(miss), " region(s): ",
            paste0(miss$sets, " (", miss$size, ")", collapse = "; "),
            ". Their proteins are in deps_intersections() and in the UpSet ",
            "chart.")
  }

  shown <- data.frame(i = which(!is.na(circles$r)))
  shown$x <- circles$x[shown$i]
  shown$y <- circles$y[shown$i]
  shown$r <- circles$r[shown$i]
  max_r <- max(shown$r)

  # --- Circles ---------------------------------------------------------------
  steps <- 180
  angle <- 2 * pi * (seq_len(steps) - 1) / steps
  set_text <- function(i, with_size) {
    if (with_size) paste0(set_names[i], " (", .ix_count(sizes[i]), ")")
    else set_names[i]
  }
  series <- lapply(seq_len(nrow(shown)), function(k) {
    i <- shown$i[k]
    col <- colors[[i]]
    fill <- .ix_rgba(col, fill_opacity)
    list(
      type = "polygon",
      name = .pa_escape(set_text(i, legend_set_sizes)),
      data = lapply(seq_len(steps), function(s) {
        c(shown$x[k] + shown$r[k] * cos(angle[s]),
          shown$y[k] + shown$r[k] * sin(angle[s]))
      }),
      color = fill,
      lineWidth = line_width,
      lineColor = col,
      enableMouseTracking = FALSE,
      marker = list(enabled = FALSE),
      states = list(inactive = list(opacity = 1)),
      custom = list(legend = list(fill = fill, stroke = col,
                                  `stroke-width` = min(line_width, 2))))
  })

  # --- Numbers of the regions ------------------------------------------------
  number_style <- list(fontSize = paste0(number_size, "px"),
                       fontWeight = as.character(number_weight),
                       color = number_color, textOutline = "none")
  size_of <- regions$size[match(labels$mask, regions$mask)]
  name_of <- regions$sets[match(labels$mask, regions$mask)]
  share <- .ix_percent(100 * size_of / ix$total)
  text <- switch(numbers,
    count   = .ix_count(size_of),
    percent = share,
    both    = paste0(.ix_count(size_of),
                     "<br/><span style=\"font-size:0.8em;",
                     "font-weight:normal\">", share, "</span>"))
  series[[length(series) + 1L]] <- list(
    type = "scatter",
    name = "regions",
    showInLegend = FALSE,
    marker = list(enabled = TRUE, radius = max(8, number_size * 0.9),
                  fillColor = "rgba(0,0,0,0)", lineWidth = 0,
                  states = list(hover = list(enabled = FALSE))),
    states = list(inactive = list(opacity = 1)),
    data = lapply(seq_len(nrow(labels)), function(k) {
      list(x = labels$x[k], y = labels$y[k],
           custom = list(
             mask = labels$mask[k], size = size_of[k], text = text[k],
             tooltip = paste0("<b>Only in: ", .pa_escape(name_of[k]),
                              "</b><br/>Proteins: <b>", .ix_count(size_of[k]),
                              "</b> (", share[k], ")")))
    }),
    dataLabels = list(
      enabled = TRUE, useHTML = FALSE, allowOverlap = TRUE, crop = FALSE,
      overflow = "allow", align = "center", verticalAlign = "middle", y = 0,
      padding = 2, style = number_style,
      formatter = highcharter::JS(
        "function () { return this.point.custom.text; }")))

  # --- Names next to the circles ---------------------------------------------
  label_boxes <- data.frame(x = numeric(0), y = numeric(0),
                            align = character(0),
                            verticalAlign = character(0),
                            width = numeric(0), height = numeric(0))
  if (show_set_labels) {
    places <- .venn_set_label_points(shown, 0.06 * max_r)
    texts <- vapply(places$i, set_text, character(1),
                    with_size = show_set_sizes)
    label_boxes <- data.frame(
      x = places$x, y = places$y, align = places$align,
      verticalAlign = places$verticalAlign,
      width = nchar(texts) * set_label_size * 0.6,
      height = set_label_size * 1.3, stringsAsFactors = FALSE)
    series[[length(series) + 1L]] <- list(
      type = "scatter",
      name = "sets",
      showInLegend = FALSE,
      enableMouseTracking = FALSE,
      marker = list(enabled = FALSE),
      states = list(inactive = list(opacity = 1)),
      data = lapply(seq_len(nrow(places)), function(k) {
        list(x = places$x[k], y = places$y[k],
             dataLabels = list(
               enabled = TRUE, align = places$align[k],
               verticalAlign = places$verticalAlign[k], allowOverlap = TRUE,
               crop = FALSE, overflow = "allow", x = 0, y = 0,
               format = .pa_escape(texts[k]),
               style = list(
                 fontSize = paste0(set_label_size, "px"),
                 fontWeight = as.character(set_label_weight),
                 color = if (set_label_own_color) colors[[places$i[k]]]
                         else set_label_color,
                 textOutline = "none")))
      }))
  }

  # --- Chart -----------------------------------------------------------------
  box <- c(min(shown$x - shown$r), max(shown$x + shown$r),
           min(shown$y - shown$r), max(shown$y + shown$r))
  hidden <- list(visible = FALSE, startOnTick = FALSE, endOnTick = FALSE,
                 minPadding = 0, maxPadding = 0, gridLineWidth = 0,
                 title = list(text = NULL))
  events_js <- .venn_events_js(shown[, c("x", "y", "r")], label_boxes)
  legend_item <- list(fontSize = "12px", fontWeight = "normal",
                      color = .IX_INK, cursor = "default")

  hc <- .ix_chart(height %||% .ix_height(n), title,
                  events = list(load = events_js, redraw = events_js)) |>
    highcharter::hc_legend(enabled = TRUE, layout = "horizontal",
                           align = "center", verticalAlign = "bottom",
                           itemStyle = legend_item,
                           itemHoverStyle = legend_item) |>
    highcharter::hc_tooltip(formatter = .ix_tooltip_js(), useHTML = TRUE,
                            animation = FALSE, hideDelay = 50,
                            backgroundColor = "#FFFFFF",
                            style = list(color = .IX_INK)) |>
    highcharter::hc_plotOptions(series = list(
      animation = FALSE, turboThreshold = 0, stickyTracking = FALSE,
      states = list(inactive = list(opacity = 1)),
      # A click on the legend hides nothing: the numbers would not follow.
      events = list(legendItemClick = highcharter::JS(
        "function () { return false; }"))))

  hc$x$hc_opts$xAxis  <- utils::modifyList(hidden, list(min = box[1],
                                                        max = box[2]))
  hc$x$hc_opts$yAxis  <- utils::modifyList(hidden, list(min = box[3],
                                                        max = box[4]))
  hc$x$hc_opts$series <- series
  attr(hc, "diagError") <- layout$diagError
  hc
}
