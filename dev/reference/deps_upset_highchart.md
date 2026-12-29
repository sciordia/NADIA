# UpSet chart of the differential proteins

Draws the exclusive regions of the sets of
[`deps_intersections()`](https://sciordia.github.io/NADIA/dev/reference/deps_intersections.md)
as columns, one per region, with a matrix below marking the sets of each
column and, on the right, the size of every set (Lex et al., 2014).
Unlike a Venn diagram it has no limit on the number of sets, and every
count is shown at its exact height.

## Usage

``` r
deps_upset_highchart(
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
  height = NULL
)
```

## Arguments

- x:

  The result of
  [`process_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/process_proteomics.md),
  or a `.nadia` file read with
  [`read_nadia()`](https://sciordia.github.io/NADIA/dev/reference/read_nadia.md).

- comparisons:

  Comparisons to compare, in the order their sets take; `NULL` for all
  of them, in the order of the analysis.

- split:

  `FALSE` for one set per comparison, its Up and Down proteins together;
  `TRUE` for two, the comparison's name followed by a space and an up
  arrow (Up proteins) or a down arrow (Down proteins).

- p_col, alpha, lfc_thr:

  How a protein is called differential. With `alpha` and `lfc_thr` both
  `NULL` (the default), the `Change` of the analysis is used as it is.
  Giving either classifies the proteins again: Up or Down when
  `p_col <= alpha` and `|logFC| >= lfc_thr`. The one not given takes the
  analysis' value.

- order:

  Order of the columns: `"size"` (largest first), `"degree"` (fewest
  sets first, then largest) or `"sets"` (A, B, C, AB, AC, ...).

- min_size:

  Smallest region shown.

- max_columns:

  Most columns shown; the largest are kept.

- palette:

  Colours of the sets, by position, as in
  [`deps_venn_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_venn_highchart.md).

- bar_color:

  Colour of the columns.

- direction_colors:

  With `split = TRUE`, colour each column by the direction of its sets:
  `up_color` if all are up, `down_color` if all are down, `mixed_color`
  otherwise.

- up_color, down_color, mixed_color:

  Those colours.

- show_counts:

  Write the size above each column.

- count_size:

  Size in pixels of those numbers and of the set sizes.

- bar_radius:

  Radius of the upper corners of the columns. It has no effect yet:
  highcharter ships Highcharts 9, which cannot round only those corners,
  so the columns are square.

- set_label_own_color:

  Draw each set name in the colour of its set.

- show_set_sizes:

  Add the size of each set to its name.

- dot_size:

  Radius of the dots of the matrix.

- dot_set_colors:

  Colour the dots of each set with its colour; if `FALSE`, with
  `dot_color`.

- dot_color:

  Colour of the dots when `dot_set_colors` is `FALSE`.

- empty_dot_color:

  Colour of the dots of the sets a column leaves out.

- band_color:

  Colour of the bands behind every other set.

- matrix_gap:

  Room between the columns and the matrix, in percent of the plot height
  (0 to 15).

- show_set_bars:

  Draw the size of each set as a bar on the right.

- set_bars_width:

  Width of that panel, in percent of the plot width (10 to 40).

- set_bars_own_color:

  Draw each bar in the colour of its set; if `FALSE`, in
  `set_bar_color`.

- set_bar_color:

  Colour of the bars when `set_bars_own_color` is `FALSE`.

- show_set_bar_counts:

  Write the size at the end of each bar.

- show_set_axis:

  Show the scale under the bars.

- title:

  Chart title; `NULL` for none.

- x_title, y_title:

  Titles of the set-size axis and of the column axis; `NULL` for
  `"Set size"` and `"Intersection size"`.

- height:

  Chart height in pixels; `NULL` for one that grows with the number of
  sets.

## Value

A `highchart` object (highcharter).

## Details

Columns are the exclusive regions (`mode = "distinct"` in
ComplexHeatmap's terms): a protein counts in one column only, the one of
all its sets. Columns left out by `min_size` or `max_columns` are
reported in a message; their proteins are still in
[`deps_intersections()`](https://sciordia.github.io/NADIA/dev/reference/deps_intersections.md).

Hovering a column or a dot of the matrix shows the sets of the column
and its proteins. Styles common to every chart (title, fonts, grid) can
be changed with the usual `highcharter::hc_*()` functions.

## See also

[`deps_intersections()`](https://sciordia.github.io/NADIA/dev/reference/deps_intersections.md)
for the proteins of each column,
[`deps_venn_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_venn_highchart.md)
for a Venn diagram of up to six sets.

## Examples

``` r
data(nadia_dia)
res <- process_proteomics(nadia_dia, verbose = FALSE)

if (requireNamespace("highcharter", quietly = TRUE)) {
  deps_upset_highchart(res)

  # Up and down apart, coloured by direction, fewest sets first
  deps_upset_highchart(res, split = TRUE, order = "degree")
}

{"x":{"hc_opts":{"chart":{"reflow":true,"animation":false,"backgroundColor":"#FFFFFF","height":492.0,"spacing":[10.0,14.0,10.0,9.0],"events":{"load":"function () {\n  this.series.forEach(function (s) {\n    if (s.options.className === 'upsetLinks' && s.group) {\n      s.group.css({ pointerEvents: 'none' });\n    }\n  });\n}"}},"title":[],"yAxis":[{"labels":{"style":{"color":"#57667F","fontSize":"12px"}},"title":{"style":{"color":"#57667F","fontSize":"13px","fontWeight":500.0},"text":"Intersection size"},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"width":"86%","top":"0%","height":"61.4%","offset":0.0,"min":0.0},{"labels":{"style":{"color":"#57667F","fontSize":"12px"},"formatter":"function () {\n  var colors = [\"#E16A86\",\"#B88A00\",\"#50A315\",\"#00AD9A\",\"#009ADE\",\"#C86DD7\"];\n  return '<span style=\"color:' + colors[this.pos] + '\">' +\n    this.value + '\u003c/span>';\n}"},"title":{"text":null},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"categories":["B-A ↑","B-A ↓","D-A ↑","D-A ↓","D-B ↑","D-B ↓"],"reversed":true,"min":-0.5,"max":5.5,"startOnTick":false,"endOnTick":false,"tickPositions":[0.0,1.0,2.0,3.0,4.0,5.0],"gridLineWidth":0.0,"lineWidth":0.0,"offset":0.0,"plotBands":[{"from":-0.5,"to":0.5,"color":"#F1F3F4"},{"from":1.5,"to":2.5,"color":"#F1F3F4"},{"from":3.5,"to":4.5,"color":"#F1F3F4"}],"top":"62.9%","height":"37.1%"}],"credits":{"enabled":false},"exporting":{"enabled":true,"buttons":{"contextButton":{"menuItems":["downloadPNG","downloadSVG","downloadPDF"]}}},"boost":{"enabled":false},"plotOptions":{"series":{"label":{"enabled":false},"turboThreshold":0.0,"animation":false,"stickyTracking":false,"states":{"inactive":{"opacity":1.0}}},"treemap":{"layoutAlgorithm":"squarified","levels":[{"level":1,"colorByPoint":true}]},"sunburst":{"levels":[{"level":1,"colorByPoint":true}]}},"legend":{"enabled":false},"tooltip":{"formatter":"function () {\n  var c = this.point && this.point.custom;\n  return c && c.tooltip ? c.tooltip : false;\n}","useHTML":true,"animation":false,"hideDelay":50.0,"backgroundColor":"#FFFFFF","style":{"color":"#57667F"}},"xAxis":[{"labels":{"style":{"color":"#57667F","fontSize":"12px"},"enabled":false},"title":{"text":null},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"width":"86%","min":-0.5,"max":11.5,"startOnTick":false,"endOnTick":false,"lineWidth":0.0,"gridLineWidth":0.0,"categories":["D-A ↑","D-B ↓","D-A ↓","B-A ↑","D-B ↑","D-A ↓ ∩ D-B ↓","B-A ↑ ∩ D-A ↑","D-A ↑ ∩ D-B ↑","B-A ↓ ∩ D-A ↓","B-A ↑ ∩ D-B ↓","B-A ↑ ∩ D-A ↑ ∩ D-B ↑","B-A ↓ ∩ D-A ↓ ∩ D-B ↓"]},{"labels":{"style":{"color":"#57667F","fontSize":"12px"},"enabled":true,"distance":6.0},"title":{"style":{"color":"#57667F","fontSize":"13px","fontWeight":500.0},"text":"Set size"},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"left":"88%","width":"12%","min":0.0,"max":497.9,"startOnTick":false,"endOnTick":false,"tickPositions":[0.0,200.0],"lineWidth":0.0,"gridLineWidth":0.0,"visible":false}],"series":[{"type":"column","name":"Intersection size","yAxis":0.0,"showInLegend":false,"borderWidth":0.0,"borderRadius":0.0,"pointPadding":0.12,"groupPadding":0.0,"data":[{"x":0.0,"y":43,"color":"#457B9D","custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>","text":"43"}},{"x":1.0,"y":17,"color":"#E63946","custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>","text":"17"}},{"x":2.0,"y":15,"color":"#E63946","custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>","text":"15"}},{"x":3.0,"y":14,"color":"#457B9D","custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>","text":"14"}},{"x":4.0,"y":2,"color":"#457B9D","custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>","text":"2"}},{"x":5.0,"y":196,"color":"#E63946","custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>","text":"196"}},{"x":6.0,"y":47,"color":"#457B9D","custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>","text":"47"}},{"x":7.0,"y":24,"color":"#457B9D","custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>","text":"24"}},{"x":8.0,"y":7,"color":"#E63946","custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>","text":"7"}},{"x":9.0,"y":4,"color":"#8E6CB8","custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>","text":"4"}},{"x":10.0,"y":260,"color":"#457B9D","custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>","text":"260"}},{"x":11.0,"y":165,"color":"#E63946","custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>","text":"165"}}],"dataLabels":{"enabled":true,"crop":false,"overflow":"allow","style":{"fontSize":"11px","fontWeight":"normal","color":"#57667F","textOutline":"none"},"formatter":"function () { return this.point.custom.text; }"}},{"yAxis":1.0,"type":"scatter","showInLegend":false,"states":{"inactive":{"opacity":1.0},"hover":{"enabled":false}},"name":"empty","data":[{"x":0.0,"y":0.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"}},{"x":0.0,"y":1.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"}},{"x":0.0,"y":3.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"}},{"x":0.0,"y":4.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"}},{"x":0.0,"y":5.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"}},{"x":1.0,"y":0.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"}},{"x":1.0,"y":1.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"}},{"x":1.0,"y":2.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"}},{"x":1.0,"y":3.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"}},{"x":1.0,"y":4.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"}},{"x":2.0,"y":0.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"}},{"x":2.0,"y":1.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"}},{"x":2.0,"y":2.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"}},{"x":2.0,"y":4.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"}},{"x":2.0,"y":5.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"}},{"x":3.0,"y":1.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"}},{"x":3.0,"y":2.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"}},{"x":3.0,"y":3.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"}},{"x":3.0,"y":4.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"}},{"x":3.0,"y":5.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"}},{"x":4.0,"y":0.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"}},{"x":4.0,"y":1.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"}},{"x":4.0,"y":2.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"}},{"x":4.0,"y":3.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"}},{"x":4.0,"y":5.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"}},{"x":5.0,"y":0.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"}},{"x":5.0,"y":1.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"}},{"x":5.0,"y":2.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"}},{"x":5.0,"y":4.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"}},{"x":6.0,"y":1.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"}},{"x":6.0,"y":3.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"}},{"x":6.0,"y":4.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"}},{"x":6.0,"y":5.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"}},{"x":7.0,"y":0.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"}},{"x":7.0,"y":1.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"}},{"x":7.0,"y":3.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"}},{"x":7.0,"y":5.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"}},{"x":8.0,"y":0.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"}},{"x":8.0,"y":2.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"}},{"x":8.0,"y":4.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"}},{"x":8.0,"y":5.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"}},{"x":9.0,"y":1.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"}},{"x":9.0,"y":2.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"}},{"x":9.0,"y":3.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"}},{"x":9.0,"y":4.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"}},{"x":10.0,"y":1.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"}},{"x":10.0,"y":3.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"}},{"x":10.0,"y":5.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"}},{"x":11.0,"y":0.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"}},{"x":11.0,"y":2.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"}},{"x":11.0,"y":4.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"}}],"color":"#D9D9D9","marker":{"symbol":"circle","radius":5.0,"fillColor":"#D9D9D9","lineWidth":0.0}},{"yAxis":1.0,"type":"line","showInLegend":false,"states":{"inactive":{"opacity":1.0},"hover":{"enabled":false}},"name":"links","data":[{"x":5.0,"y":3.0},{"x":5.0,"y":5.0},{"x":5.0,"y":null},{"x":6.0,"y":0.0},{"x":6.0,"y":2.0},{"x":6.0,"y":null},{"x":7.0,"y":2.0},{"x":7.0,"y":4.0},{"x":7.0,"y":null},{"x":8.0,"y":1.0},{"x":8.0,"y":3.0},{"x":8.0,"y":null},{"x":9.0,"y":0.0},{"x":9.0,"y":5.0},{"x":9.0,"y":null},{"x":10.0,"y":0.0},{"x":10.0,"y":4.0},{"x":10.0,"y":null},{"x":11.0,"y":1.0},{"x":11.0,"y":5.0},{"x":11.0,"y":null}],"lineWidth":2.25,"marker":{"enabled":false},"enableMouseTracking":false,"connectNulls":false,"className":"upsetLinks","color":"#57667F"},{"yAxis":1.0,"type":"scatter","showInLegend":false,"states":{"inactive":{"opacity":1.0},"hover":{"enabled":false}},"name":"members","data":[{"x":0.0,"y":2.0,"custom":{"mask":4,"tooltip":"<b>Only in: D-A ↑\u003c/b><br/>Proteins: <b>43\u003c/b>"},"color":"#50A315"},{"x":1.0,"y":5.0,"custom":{"mask":32,"tooltip":"<b>Only in: D-B ↓\u003c/b><br/>Proteins: <b>17\u003c/b>"},"color":"#C86DD7"},{"x":2.0,"y":3.0,"custom":{"mask":8,"tooltip":"<b>Only in: D-A ↓\u003c/b><br/>Proteins: <b>15\u003c/b>"},"color":"#00AD9A"},{"x":3.0,"y":0.0,"custom":{"mask":1,"tooltip":"<b>Only in: B-A ↑\u003c/b><br/>Proteins: <b>14\u003c/b>"},"color":"#E16A86"},{"x":4.0,"y":4.0,"custom":{"mask":16,"tooltip":"<b>Only in: D-B ↑\u003c/b><br/>Proteins: <b>2\u003c/b>"},"color":"#009ADE"},{"x":5.0,"y":3.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"},"color":"#00AD9A"},{"x":5.0,"y":5.0,"custom":{"mask":40,"tooltip":"<b>Only in: D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>196\u003c/b>"},"color":"#C86DD7"},{"x":6.0,"y":0.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"},"color":"#E16A86"},{"x":6.0,"y":2.0,"custom":{"mask":5,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑\u003c/b><br/>Proteins: <b>47\u003c/b>"},"color":"#50A315"},{"x":7.0,"y":2.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"},"color":"#50A315"},{"x":7.0,"y":4.0,"custom":{"mask":20,"tooltip":"<b>Only in: D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>24\u003c/b>"},"color":"#009ADE"},{"x":8.0,"y":1.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"},"color":"#B88A00"},{"x":8.0,"y":3.0,"custom":{"mask":10,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓\u003c/b><br/>Proteins: <b>7\u003c/b>"},"color":"#00AD9A"},{"x":9.0,"y":0.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"},"color":"#E16A86"},{"x":9.0,"y":5.0,"custom":{"mask":33,"tooltip":"<b>Only in: B-A ↑ ∩ D-B ↓\u003c/b><br/>Proteins: <b>4\u003c/b>"},"color":"#C86DD7"},{"x":10.0,"y":0.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"},"color":"#E16A86"},{"x":10.0,"y":2.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"},"color":"#50A315"},{"x":10.0,"y":4.0,"custom":{"mask":21,"tooltip":"<b>Only in: B-A ↑ ∩ D-A ↑ ∩ D-B ↑\u003c/b><br/>Proteins: <b>260\u003c/b>"},"color":"#009ADE"},{"x":11.0,"y":1.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"},"color":"#B88A00"},{"x":11.0,"y":3.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"},"color":"#00AD9A"},{"x":11.0,"y":5.0,"custom":{"mask":42,"tooltip":"<b>Only in: B-A ↓ ∩ D-A ↓ ∩ D-B ↓\u003c/b><br/>Proteins: <b>165\u003c/b>"},"color":"#C86DD7"}],"marker":{"symbol":"circle","radius":5.0,"lineWidth":0.0}},{"type":"polygon","name":"set-0","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#E16A86","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,-0.34],[325.0,-0.34],[325.0,0.34],[0.0,0.34]]},{"type":"polygon","name":"set-1","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#B88A00","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,0.6599999999999999],[172.0,0.6599999999999999],[172.0,1.34],[0.0,1.34]]},{"type":"polygon","name":"set-2","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#50A315","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,1.66],[374.0,1.66],[374.0,2.34],[0.0,2.34]]},{"type":"polygon","name":"set-3","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#00AD9A","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,2.66],[383.0,2.66],[383.0,3.34],[0.0,3.34]]},{"type":"polygon","name":"set-4","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#009ADE","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,3.66],[286.0,3.66],[286.0,4.34],[0.0,4.34]]},{"type":"polygon","name":"set-5","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"color":"#C86DD7","lineWidth":0.0,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[[0.0,4.66],[382.0,4.66],[382.0,5.34],[0.0,5.34]]},{"type":"scatter","name":"set-sizes","xAxis":1.0,"yAxis":1.0,"showInLegend":false,"enableMouseTracking":false,"marker":{"enabled":false},"states":{"inactive":{"opacity":1.0}},"data":[{"x":325,"y":0.0,"custom":{"text":"325"}},{"x":172,"y":1.0,"custom":{"text":"172"}},{"x":374,"y":2.0,"custom":{"text":"374"}},{"x":383,"y":3.0,"custom":{"text":"383"}},{"x":286,"y":4.0,"custom":{"text":"286"}},{"x":382,"y":5.0,"custom":{"text":"382"}}],"dataLabels":{"enabled":true,"align":"left","verticalAlign":"middle","x":4.0,"y":0.0,"crop":false,"overflow":"allow","allowOverlap":true,"style":{"fontSize":"11px","fontWeight":"normal","color":"#57667F","textOutline":"none"},"formatter":"function () { return this.point.custom.text; }"}}]},"theme":{"chart":{"backgroundColor":"transparent"},"colors":["#7cb5ec","#434348","#90ed7d","#f7a35c","#8085e9","#f15c80","#e4d354","#2b908f","#f45b5b","#91e8e1"]},"conf_opts":{"lang":{"locale":"en"}},"type":"chart"},"evals":["hc_opts.chart.events.load","hc_opts.yAxis.1.labels.formatter","hc_opts.tooltip.formatter","hc_opts.series.0.dataLabels.formatter","hc_opts.series.10.dataLabels.formatter"],"jsHooks":[]}
```
