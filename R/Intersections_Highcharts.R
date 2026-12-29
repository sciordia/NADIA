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
#' @keywords internal
#' @noRd
.ix_percent <- function(v) paste0(.ix_fixed1(v), "%")

#' One decimal, as JavaScript's `toFixed(1)`
#'
#' JavaScript rounds the exact value half away from zero; `sprintf()` rounds
#' exact ties to even. They differ only on exact ties such as 12.25, found from
#' the exact decimal expansion of the double.
#' @keywords internal
#' @noRd
.ix_fixed1 <- function(v) {
  out <- sprintf("%.1f", v)
  exact <- sprintf("%.60f", v)
  tail_digits <- sub("^[^.]*\\.[0-9]", "", exact)
  tie <- grepl("^50*$", tail_digits)
  out[tie] <- sprintf("%.1f", (floor(abs(v[tie]) * 10) + 1) / 10 * sign(v[tie]))
  out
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


# =============================================================================
# UpSet chart
# =============================================================================

#' Order keys of masks: fewer sets first, then the earlier set first
#'
#' A, B, C, AB, AC, BC, ABC: with the same number of sets, the mask holding the
#' earliest set where they differ comes first.
#' @return A list of keys for [order()].
#' @keywords internal
#' @noRd
.upset_set_order <- function(mask, n) {
  c(list(.venn_popcount(mask)),
    lapply(seq_len(n) - 1L, function(b) {
      -as.integer(bitwAnd(mask, bitwShiftL(1L, b)) != 0L)
    }))
}

#' The columns of the UpSet chart
#'
#' The exclusive regions with at least `min_size` proteins, in the chosen
#' order. With more than `max_columns`, the largest stay (size, then the order
#' of sets), shown in the chosen order.
#'
#' @param regions The `regions` of [.ix_build()].
#' @return A list with `columns` (rows of `regions`), `hidden` (regions not
#'   shown) and `small` (of those, the ones below `min_size`).
#' @keywords internal
#' @noRd
.upset_columns <- function(regions, n, order = c("size", "degree", "sets"),
                           min_size = 1, max_columns = 30) {
  order <- match.arg(order)
  keys <- function(r) {
    so <- .upset_set_order(r$mask, n)
    switch(order,
      size   = c(list(-r$size), so),
      degree = c(list(r$degree, -r$size), so[-1]),
      sets   = so)
  }
  sort_by <- function(r, k) r[do.call(base::order, c(k, method = "radix")), ,
                              drop = FALSE]
  kept <- regions[regions$size >= min_size, , drop = FALSE]
  columns <- sort_by(kept, keys(kept))
  if (nrow(columns) > max_columns) {
    largest <- sort_by(kept, c(list(-kept$size),
                               .upset_set_order(kept$mask, n)))
    largest <- largest[seq_len(max_columns), , drop = FALSE]
    columns <- sort_by(largest, keys(largest))
  }
  rownames(columns) <- NULL
  list(columns = columns, hidden = nrow(regions) - nrow(columns),
       small = nrow(regions) - nrow(kept))
}

#' The largest number 1, 2 or 5 x 10^k not above v (v >= 1)
#' @keywords internal
#' @noRd
.upset_round_below <- function(v) {
  power <- 10^floor(log10(v))
  cand <- c(5, 2, 1) * power
  cand[cand <= v][1]
}

#' The chart events of the UpSet chart
#'
#' The lines of the matrix let the pointer through to the dots under them.
#' @keywords internal
#' @noRd
.upset_events_js <- function() {
  highcharter::JS(
    "function () {",
    "  this.series.forEach(function (s) {",
    "    if (s.options.className === 'upsetLinks' && s.group) {",
    "      s.group.css({ pointerEvents: 'none' });",
    "    }",
    "  });",
    "}")
}

#' UpSet chart of the differential proteins
#'
#' Draws the exclusive regions of the sets of [deps_intersections()] as
#' columns, one per region, with a matrix below marking the sets of each
#' column and, on the right, the size of every set (Lex et al., 2014). Unlike
#' a Venn diagram it has no limit on the number of sets, and every count is
#' shown at its exact height.
#'
#' @inheritParams deps_intersections
#' @param order Order of the columns: `"size"` (largest first), `"degree"`
#'   (fewest sets first, then largest) or `"sets"` (A, B, C, AB, AC, ...).
#' @param min_size Smallest region shown.
#' @param max_columns Most columns shown; the largest are kept.
#' @param palette Colours of the sets, by position, as in
#'   [deps_venn_highchart()].
#' @param bar_color Colour of the columns.
#' @param direction_colors With `split = TRUE`, colour each column by the
#'   direction of its sets: `up_color` if all are up, `down_color` if all are
#'   down, `mixed_color` otherwise.
#' @param up_color,down_color,mixed_color Those colours.
#' @param show_counts Write the size above each column.
#' @param count_size Size in pixels of those numbers and of the set sizes.
#' @param bar_radius Radius of the upper corners of the columns. It has no
#'   effect yet: highcharter ships Highcharts 9, which cannot round only those
#'   corners, so the columns are square.
#' @param set_label_own_color Draw each set name in the colour of its set.
#' @param show_set_sizes Add the size of each set to its name.
#' @param dot_size Radius of the dots of the matrix.
#' @param dot_set_colors Colour the dots of each set with its colour; if
#'   `FALSE`, with `dot_color`.
#' @param dot_color Colour of the dots when `dot_set_colors` is `FALSE`.
#' @param empty_dot_color Colour of the dots of the sets a column leaves out.
#' @param band_color Colour of the bands behind every other set.
#' @param matrix_gap Room between the columns and the matrix, in percent of
#'   the plot height (0 to 15).
#' @param show_set_bars Draw the size of each set as a bar on the right.
#' @param set_bars_width Width of that panel, in percent of the plot width
#'   (10 to 40).
#' @param set_bars_own_color Draw each bar in the colour of its set; if
#'   `FALSE`, in `set_bar_color`.
#' @param set_bar_color Colour of the bars when `set_bars_own_color` is
#'   `FALSE`.
#' @param show_set_bar_counts Write the size at the end of each bar.
#' @param show_set_axis Show the scale under the bars.
#' @param title Chart title; `NULL` for none.
#' @param x_title,y_title Titles of the set-size axis and of the column axis;
#'   `NULL` for `"Set size"` and `"Intersection size"`.
#' @param height Chart height in pixels; `NULL` for one that grows with the
#'   number of sets.
#'
#' @return A `highchart` object (highcharter).
#'
#' @details
#' Columns are the exclusive regions (`mode = "distinct"` in ComplexHeatmap's
#' terms): a protein counts in one column only, the one of all its sets.
#' Columns left out by `min_size` or `max_columns` are reported in a message;
#' their proteins are still in [deps_intersections()].
#'
#' Hovering a column or a dot of the matrix shows the sets of the column and
#' its proteins. Styles common to every chart (title, fonts, grid) can be
#' changed with the usual `highcharter::hc_*()` functions.
#'
#' @seealso [deps_intersections()] for the proteins of each column,
#'   [deps_venn_highchart()] for a Venn diagram of up to six sets.
#' @export
#'
#' @examples
#' data(nadia_dia)
#' res <- process_proteomics(nadia_dia, verbose = FALSE)
#'
#' if (requireNamespace("highcharter", quietly = TRUE)) {
#'   deps_upset_highchart(res)
#'
#'   # Up and down apart, coloured by direction, fewest sets first
#'   deps_upset_highchart(res, split = TRUE, order = "degree")
#' }
deps_upset_highchart <- function(
    x,
    comparisons = NULL,
    split = FALSE,
    p_col = c("adj.P.Val", "P.Value"),
    alpha = NULL,
    lfc_thr = NULL,
    order = c("size", "degree", "sets"),
    min_size = 1,
    max_columns = 30,
    palette = NULL,
    bar_color = "#1D3557",
    direction_colors = TRUE,
    up_color = "#457B9D",
    down_color = "#E63946",
    mixed_color = "#8E6CB8",
    show_counts = TRUE,
    count_size = 11,
    bar_radius = 4,
    set_label_own_color = TRUE,
    show_set_sizes = FALSE,
    dot_size = 5,
    dot_set_colors = TRUE,
    dot_color = "#1D3557",
    empty_dot_color = "#D9D9D9",
    band_color = "#F1F3F4",
    matrix_gap = 1.5,
    show_set_bars = TRUE,
    set_bars_width = 12,
    set_bars_own_color = TRUE,
    set_bar_color = "#1D3557",
    show_set_bar_counts = TRUE,
    show_set_axis = FALSE,
    title = NULL,
    x_title = NULL,
    y_title = NULL,
    height = NULL) {
  .check_suggests("highcharter", "deps_upset_highchart()")
  order <- match.arg(order)
  .pa_check_style(
    colours = list(bar_color = bar_color, up_color = up_color,
                   down_color = down_color, mixed_color = mixed_color,
                   dot_color = dot_color, empty_dot_color = empty_dot_color,
                   band_color = band_color, set_bar_color = set_bar_color),
    numbers = list(min_size = min_size, max_columns = max_columns,
                   count_size = count_size, bar_radius = bar_radius,
                   dot_size = dot_size, matrix_gap = matrix_gap,
                   set_bars_width = set_bars_width),
    flags   = list(direction_colors = direction_colors,
                   show_counts = show_counts,
                   set_label_own_color = set_label_own_color,
                   show_set_sizes = show_set_sizes,
                   dot_set_colors = dot_set_colors,
                   show_set_bars = show_set_bars,
                   set_bars_own_color = set_bars_own_color,
                   show_set_bar_counts = show_set_bar_counts,
                   show_set_axis = show_set_axis))
  if (max_columns < 1) {
    stop("`max_columns` must be at least 1.", call. = FALSE)
  }

  ix <- .ix_build(x, comparisons = comparisons, split = split, p_col = p_col,
                  alpha = alpha, lfc_thr = lfc_thr)
  set_names <- names(ix$sets)
  sizes <- lengths(ix$sets)
  n <- length(set_names)
  colors <- unname(.ix_colors(palette, set_names))

  cols <- .upset_columns(ix$regions, n, order = order, min_size = min_size,
                         max_columns = max_columns)
  columns <- cols$columns
  k <- nrow(columns)
  if (cols$hidden > 0) {
    message(cols$hidden, " column(s) not shown: ",
            if (cols$small > 0) paste0(cols$small, " below `min_size`"),
            if (cols$small > 0 && cols$hidden > cols$small) " and ",
            if (cols$hidden > cols$small)
              paste0(cols$hidden - cols$small, " beyond `max_columns`"),
            ". Their proteins are in deps_intersections().")
  }

  bits <- bitwShiftL(1L, seq_len(n) - 1L)
  in_column <- function(mask) which(bitwAnd(mask, bits) != 0L)
  tooltip <- paste0("<b>Only in: ", .pa_escape(columns$sets),
                    "</b><br/>Proteins: <b>", .ix_count(columns$size),
                    "</b>")

  # --- Columns ---------------------------------------------------------------
  directions <- ix$set_info$direction
  column_color <- function(mask) {
    if (direction_colors && split) {
      d <- unique(directions[in_column(mask)])
      if (length(d) == 1L) return(if (d == "Up") up_color else down_color)
      return(mixed_color)
    }
    bar_color
  }
  count_style <- list(fontSize = paste0(count_size, "px"),
                      fontWeight = "normal", color = .IX_INK,
                      textOutline = "none")
  series <- list(list(
    type = "column",
    name = "Intersection size",
    yAxis = 0,
    showInLegend = FALSE,
    borderWidth = 0,
    # Rounded upper corners need Highcharts 11; highcharter ships 9.
    borderRadius = 0,
    pointPadding = 0.12,
    groupPadding = 0,
    data = lapply(seq_len(k), function(j) {
      list(x = j - 1, y = columns$size[j],
           color = column_color(columns$mask[j]),
           custom = list(mask = columns$mask[j], tooltip = tooltip[j],
                         text = .ix_count(columns$size[j])))
    }),
    dataLabels = list(
      enabled = show_counts, crop = FALSE, overflow = "allow",
      style = count_style,
      formatter = highcharter::JS(
        "function () { return this.point.custom.text; }"))))

  # --- Matrix ----------------------------------------------------------------
  matrix_series <- list(yAxis = 1, type = "scatter", showInLegend = FALSE,
                        states = list(inactive = list(opacity = 1),
                                      hover = list(enabled = FALSE)))
  empty <- filled <- lines <- list()
  for (j in seq_len(k)) {
    members <- in_column(columns$mask[j])
    point <- function(i) list(x = j - 1, y = i - 1,
                              custom = list(mask = columns$mask[j],
                                            tooltip = tooltip[j]))
    for (i in seq_len(n)) {
      if (i %in% members) {
        p <- point(i)
        p$color <- if (dot_set_colors) colors[i] else dot_color
        filled[[length(filled) + 1L]] <- p
      } else {
        empty[[length(empty) + 1L]] <- point(i)
      }
    }
    if (length(members) > 1) {
      lines <- c(lines, list(list(x = j - 1, y = members[1] - 1),
                             list(x = j - 1, y = members[length(members)] - 1),
                             list(x = j - 1, y = NA)))
    }
  }
  series[[2]] <- utils::modifyList(matrix_series, list(
    name = "empty", data = empty, color = empty_dot_color,
    marker = list(symbol = "circle", radius = dot_size,
                  fillColor = empty_dot_color, lineWidth = 0)))
  series[[3]] <- utils::modifyList(matrix_series, list(
    type = "line", name = "links", data = lines,
    lineWidth = max(1, dot_size * 0.45), marker = list(enabled = FALSE),
    enableMouseTracking = FALSE, connectNulls = FALSE,
    className = "upsetLinks",
    color = if (dot_set_colors) .IX_INK else dot_color))
  series[[4]] <- utils::modifyList(matrix_series, list(
    name = "members", data = filled,
    marker = list(symbol = "circle", radius = dot_size, lineWidth = 0)))

  # --- Set sizes -------------------------------------------------------------
  bars <- show_set_bars && n > 0
  share <- if (bars) min(40, max(10, set_bars_width)) else 0
  gap <- if (bars) 2 else 0
  largest <- max(1, sizes)
  if (bars) {
    half <- 0.34
    for (i in seq_len(n)) {
      size <- sizes[[i]]
      series[[length(series) + 1L]] <- list(
        type = "polygon", name = paste0("set-", i - 1), xAxis = 1, yAxis = 1,
        showInLegend = FALSE, enableMouseTracking = FALSE,
        color = if (set_bars_own_color) colors[i] else set_bar_color,
        lineWidth = 0, marker = list(enabled = FALSE),
        states = list(inactive = list(opacity = 1)),
        data = if (size > 0) list(c(0, i - 1 - half), c(size, i - 1 - half),
                                  c(size, i - 1 + half), c(0, i - 1 + half))
               else list())
    }
    if (show_set_bar_counts) {
      series[[length(series) + 1L]] <- list(
        type = "scatter", name = "set-sizes", xAxis = 1, yAxis = 1,
        showInLegend = FALSE, enableMouseTracking = FALSE,
        marker = list(enabled = FALSE),
        states = list(inactive = list(opacity = 1)),
        data = lapply(seq_len(n), function(i) {
          list(x = sizes[[i]], y = i - 1,
               custom = list(text = .ix_count(sizes[[i]])))
        }),
        dataLabels = list(
          enabled = TRUE, align = "left", verticalAlign = "middle", x = 4,
          y = 0, crop = FALSE, overflow = "allow", allowOverlap = TRUE,
          style = count_style,
          formatter = highcharter::JS(
            "function () { return this.point.custom.text; }")))
    }
  }

  # --- Axes ------------------------------------------------------------------
  pct <- function(v) paste0(format(v, digits = 15), "%")
  axis_style <- list(
    labels = list(style = list(color = .IX_INK, fontSize = "12px")),
    title  = list(style = list(color = .IX_INK, fontSize = "13px",
                               fontWeight = 500)),
    gridLineColor = .IX_GRID, lineColor = .IX_GRID, tickLength = 0)
  width <- pct(100 - share - gap)
  column_axis <- utils::modifyList(axis_style, list(
    width = width, min = -0.5, max = max(0, k - 0.5), startOnTick = FALSE,
    endOnTick = FALSE, lineWidth = 0, gridLineWidth = 0,
    labels = list(enabled = FALSE),
    categories = as.list(.pa_escape(columns$sets))))
  # modifyList() drops NULL elements: an axis without a title is set apart.
  column_axis$title <- list(text = NULL)
  set_axis <- utils::modifyList(axis_style, list(
    left = pct(100 - share), width = pct(share), min = 0,
    max = largest * (if (show_set_bar_counts) 1.3 else 1.05),
    startOnTick = FALSE, endOnTick = FALSE,
    tickPositions = list(0, .upset_round_below(largest)),
    lineWidth = 0, gridLineWidth = 0,
    labels = list(enabled = TRUE, distance = 6),
    title = list(text = x_title %||% "Set size"),
    visible = bars && show_set_axis))

  set_text <- if (show_set_sizes) {
    paste0(set_names, " (", .ix_count(sizes), ")")
  } else set_names
  names_html <- .pa_escape(set_text)
  matrix_height <- max(0.2, min(0.55, n * 26 / 420))
  matrix_gap <- min(15, max(0, matrix_gap)) / 100
  even <- seq(0, n - 1, by = 2)
  matrix_axis <- utils::modifyList(axis_style, list(
    categories = as.list(names_html),
    reversed = TRUE, min = -0.5, max = n - 0.5, startOnTick = FALSE,
    endOnTick = FALSE, tickPositions = as.list(seq_len(n) - 1),
    gridLineWidth = 0, lineWidth = 0, offset = 0,
    plotBands = lapply(even, function(i) {
      list(from = i - 0.5, to = i + 0.5, color = band_color)
    }),
    top = paste0(.ix_fixed1((1 - matrix_height) * 100), "%"),
    height = paste0(.ix_fixed1(matrix_height * 100), "%")))
  matrix_axis$title <- list(text = NULL)
  if (set_label_own_color) {
    matrix_axis$labels$formatter <- highcharter::JS(
      "function () {",
      paste0("  var colors = ", jsonlite::toJSON(colors), ";"),
      "  return '<span style=\"color:' + colors[this.pos] + '\">' +",
      "    this.value + '</span>';",
      "}")
  }
  size_axis <- utils::modifyList(axis_style, list(
    width = width, top = "0%",
    height = paste0(.ix_fixed1((1 - matrix_height - matrix_gap) * 100), "%"),
    offset = 0, min = 0, title = list(text = y_title %||% "Intersection size")))

  # --- Chart -----------------------------------------------------------------
  hc <- .ix_chart(height %||% .ix_height(n), title,
                  events = list(load = .upset_events_js())) |>
    highcharter::hc_legend(enabled = FALSE) |>
    highcharter::hc_tooltip(formatter = .ix_tooltip_js(), useHTML = TRUE,
                            animation = FALSE, hideDelay = 50,
                            backgroundColor = "#FFFFFF",
                            style = list(color = .IX_INK)) |>
    highcharter::hc_plotOptions(series = list(
      animation = FALSE, turboThreshold = 0, stickyTracking = FALSE,
      states = list(inactive = list(opacity = 1))))

  hc$x$hc_opts$xAxis  <- list(column_axis, set_axis)
  hc$x$hc_opts$yAxis  <- list(size_axis, matrix_axis)
  hc$x$hc_opts$series <- series
  hc
}
