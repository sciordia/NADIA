# Interactive abundance profile of one protein

Draws the intensities of one protein in every sample, marking the values
that imputation filled in. Two views:

- `view = "samples"`: one point per sample, grouped by condition in
  shaded bands.

- `view = "boxplot"`: one box per condition with its samples on top and,
  optionally, significance brackets between the conditions NADIA
  compared, with asterisks as GraphPad Prism writes them.

It is the "Abundance profile" of the NADIA IRIS viewer, which generates
calls to this function to reproduce its charts in R.

## Usage

``` r
protein_abundance_highchart(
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
  imputed_symbol = c("diamond", "circle", "square", "triangle", "triangle-down"),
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
  height = NULL
)
```

## Arguments

- x:

  The result of
  [`process_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/process_proteomics.md),
  or a `.nadia` file read with
  [`read_nadia()`](https://sciordia.github.io/NADIA/dev/reference/read_nadia.md).
  Both give the same chart.

- protein:

  The protein, as its identifier (`Protein.IDs`, e.g.
  `"A0A140T897;P02769"`) or its gene name (`"ALB"`). A gene name shared
  by several protein groups is an error that lists them. Proteins
  removed by the filtering before normalization are not part of the
  analysis.

- assay:

  Values shown: `"imputed"` (default), the matrix the differential
  analysis was run on; `"norm"`, the normalized matrix with its gaps;
  `"corrected"`, the batch-corrected matrix imputation started from
  (only after batch correction), with its gaps; or `"observed"`, the
  log2 of the raw intensities.

- view:

  `"samples"` (one point per sample) or `"boxplot"` (one box per
  condition).

- scale:

  `"log2"`, the values as stored, or `"linear"`, `2^value`.

- comparison:

  A comparison of the analysis, such as `"B-A"`. Its two conditions are
  shaded: the numerator (positive log2 fold change) in red and the
  reference in blue. `NULL` shades nothing.

- condition_order:

  Conditions to show, in order. `NULL` shows them all, in the order of
  the analysis.

- palette:

  Colours of the conditions in the boxplot: `NULL` for
  `grDevices::hcl.colors(n, "Dark 3")`; `"pkg::name"` (paletteer);
  `"brewer:Name"` or a bare RColorBrewer name; or a vector of colours,
  unnamed or named after the conditions.

- point_size:

  Radius of the points.

- point_color:

  Colour of the points in the sample view. In the boxplot they take the
  colour of their condition.

- imputed_symbol:

  Marker of the imputed values: `"diamond"`, `"circle"`, `"square"`,
  `"triangle"` or `"triangle-down"`.

- imputed_color, imputed_size:

  Colour and radius of the imputed values.

- imputed_line_width, imputed_line_color:

  Border of the imputed values, drawn in the boxplot only, where they
  sit among points of other colours.

- box_fill_opacity:

  Opacity of the fill of the boxes, between 0 and 1.

- show_comparison_shading:

  Shade the two conditions of `comparison`.

- numerator_fill, reference_fill:

  Fill of the numerator and reference conditions.

- separator_color:

  Colour of the lines between conditions in the sample view.

- show_significance:

  Draw significance brackets (boxplot only).

- p_col:

  p-value of the brackets: `"adj.P.Val"` or `"P.Value"`. They are
  NADIA's own (limma, or limpa), not recomputed.

- significance_scope:

  `"all"` the comparisons of the analysis, or only the `"current"` one,
  `comparison`.

- show_ns:

  Also draw brackets for non-significant comparisons, as `ns`.

- significance_color, significance_width:

  Colour and width of the brackets.

- significance_size, significance_bold:

  Size in pixels and weight of the asterisks (`ns` is drawn at 80% of
  the size).

- title:

  Chart title; `NULL` for none. `{protein}` is replaced by the accession
  (`Protein.IDs`), `{gene}` by the gene name (the accession if there is
  none) and `{comparison}` by `comparison`. A group is shortened to its
  first member and the count of the others, so `"P1;P2;P3"` reads
  `"P1 +2"`; `{protein}` and `{gene}` count their own members.

- x_title, y_title:

  Axis titles; `NULL` for `"Sample"` or `"Condition"` and
  `"<Imputed|Normalized|Corrected|Observed> intensity (log2)"`.

- height:

  Chart height in pixels; `NULL` for the default.

## Value

A `highchart` object.

## Details

**Imputed values** are the cells that were missing in the matrix
imputation started from (the normalized one, or the batch-corrected one
when batch correction was used) and have a value in the imputed matrix.
They are marked in the `"imputed"` view only; the others have none. The
measured points are labelled `"Corrected"` in the imputed view of a
batch-corrected analysis, since they are then the corrected values.
Missing values are not drawn, but in the sample view the sample keeps
its place.

**Boxes** are drawn for conditions with at least two values, imputed
ones included in the imputed view. Quartiles are those of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) (type 7)
and the **whiskers run from the minimum to the maximum**, with no
outliers: with a handful of replicates per condition, Tukey's fences
would single out points for no good reason. This differs from
[`boxplot_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/boxplot_highchart_list.md).
The points are spread across the box in a fixed order, without random
jitter, so the chart is the same every time.

**Significance brackets** join the two conditions of each comparison:
`****` p \<= 0.0001, `***` p \<= 0.001, `**` p \<= 0.01, `*` p \<= 0.05,
`ns` otherwise. Comparisons that are not between two conditions shown on
the axis are skipped. Brackets are stacked from the shortest up, each on
the lowest level where it overlaps no other.

Common styling (fonts, title and axis sizes, background) is left to the
usual `highcharter::hc_*()` functions.

## See also

[`volcano_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/volcano_highchart_list.md)
to pick a protein,
[`boxplot_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/boxplot_highchart_list.md)
for the distribution of every sample.

## Examples

``` r
if (requireNamespace("highcharter", quietly = TRUE)) {
  data(nadia_dia)
  res <- process_proteomics(nadia_dia, verbose = FALSE)

  # One point per sample, with the comparison B-A shaded
  protein_abundance_highchart(res, "ALB", comparison = "B-A")

  # One box per condition, with the significance of the three comparisons
  protein_abundance_highchart(res, "ALB", view = "boxplot",
                              comparison = "B-A",
                              show_significance = TRUE)
}

{"x":{"hc_opts":{"chart":{"reflow":true,"type":"scatter","animation":false,"backgroundColor":"#FFFFFF","spacing":[10.0,14.0,10.0,9.0]},"title":[],"yAxis":{"labels":{"style":{"color":"#57667F","fontSize":"12px"}},"title":{"style":{"color":"#57667F","fontSize":"13px","fontWeight":500.0},"text":"Imputed intensity (log₂)"},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"softMax":18.92637142192102},"credits":{"enabled":false},"exporting":{"enabled":true,"buttons":{"contextButton":{"menuItems":["downloadPNG","downloadSVG","downloadPDF"]}}},"boost":{"enabled":false},"plotOptions":{"series":{"label":{"enabled":false},"turboThreshold":0.0,"animation":false,"states":{"inactive":{"opacity":1.0}}},"treemap":{"layoutAlgorithm":"squarified","levels":[{"level":1,"colorByPoint":true}]},"sunburst":{"levels":[{"level":1,"colorByPoint":true}]}},"legend":{"enabled":false},"tooltip":{"formatter":"function () {\n  var p = this.point, c = p.custom || {};\n  var num = function (v) { return Number(v.toPrecision(7)).toString(); };\n  if (c.significance) {\n    return '<b>' + c.comparison + '\u003c/b><br>' + c.p_name + ': ' +\n      c.p.toExponential(2) + ' (' + c.text + ')<br>' +\n      '<span style=\"font-size: 11px\">' +\n      '* \\u2264 0.05 \\u00b7 ** \\u2264 0.01' +\n      ' \\u00b7 *** \\u2264 0.001 \\u00b7 **** \\u2264 0.0001\u003c/span>';\n  }\n  if (this.series.type === 'boxplot') {\n    return '<b>' + c.condition + '\u003c/b><br>Maximum: ' + num(p.high) +\n      '<br>Q3: ' + num(p.q3) + '<br>Median: ' + num(p.median) +\n      '<br>Q1: ' + num(p.q1) + '<br>Minimum: ' + num(p.low) +\n      '<br>Samples with a value: ' + c.n;\n  }\n  return '<b>' + c.sample + '\u003c/b><br>Condition: ' + c.condition +\n    '<br>Replicate: ' + c.replicate + '<br>' + this.series.name + ': ' +\n    num(p.y);\n}","hideDelay":50.0,"backgroundColor":"#FFFFFF","style":{"color":"#57667F"}},"xAxis":{"labels":{"style":{"color":"#57667F","fontSize":"12px"}},"title":{"style":{"color":"#57667F","fontSize":"13px","fontWeight":500.0},"text":"Condition"},"gridLineColor":"#E5E9F1","lineColor":"#E5E9F1","tickLength":0.0,"categories":["A","B","D"],"min":0.0,"max":2.0,"plotBands":[{"from":-0.5,"to":0.5,"color":"#E3ECFC"},{"from":0.5,"to":1.5,"color":"#FDE6E4"}],"plotLines":[]},"series":[{"type":"boxplot","name":"Distribution","data":[{"x":0.0,"low":18.34684307552053,"q1":18.34909725915915,"median":18.37827388710026,"q3":18.41833183725921,"high":18.45322998755132,"color":"#E16A86","fillColor":"rgba(225, 106, 134, 0.18)","medianColor":"#E16A86","custom":{"condition":"A","n":4.0}},{"x":1.0,"low":18.48820368518386,"q1":18.52170596544756,"median":18.53387762176869,"q3":18.53572246476405,"high":18.53824430505044,"color":"#50A315","fillColor":"rgba(80, 163, 21, 0.18)","medianColor":"#50A315","custom":{"condition":"B","n":4.0}},{"x":2.0,"low":18.69846256216539,"q1":18.70813150718019,"median":18.71719089941405,"q3":18.73742592696126,"high":18.78062177791611,"color":"#009ADE","fillColor":"rgba(0, 154, 222, 0.18)","medianColor":"#009ADE","custom":{"condition":"D","n":4.0}}],"showInLegend":false,"medianWidth":2.0,"whiskerLength":"48%"},{"type":"scatter","name":"Normalized","data":[{"x":-0.16,"y":18.34684307552053,"custom":{"sample":"A_1","condition":"A","replicate":"1"},"color":"#E16A86"},{"x":-0.05333333333333334,"y":18.45322998755132,"custom":{"sample":"A_2","condition":"A","replicate":"2"},"color":"#E16A86"},{"x":0.05333333333333332,"y":18.34984865370536,"custom":{"sample":"A_3","condition":"A","replicate":"3"},"color":"#E16A86"},{"x":0.16,"y":18.40669912049517,"custom":{"sample":"A_4","condition":"A","replicate":"4"},"color":"#E16A86"},{"x":0.84,"y":18.48820368518386,"custom":{"sample":"B_1","condition":"B","replicate":"1"},"color":"#50A315"},{"x":0.9466666666666665,"y":18.53287339220213,"custom":{"sample":"B_2","condition":"B","replicate":"2"},"color":"#50A315"},{"x":1.053333333333333,"y":18.53488185133525,"custom":{"sample":"B_3","condition":"B","replicate":"3"},"color":"#50A315"},{"x":1.16,"y":18.53824430505044,"custom":{"sample":"B_4","condition":"B","replicate":"4"},"color":"#50A315"},{"x":1.84,"y":18.71135448885179,"custom":{"sample":"D_1","condition":"D","replicate":"1"},"color":"#009ADE"},{"x":1.946666666666667,"y":18.72302730997631,"custom":{"sample":"D_2","condition":"D","replicate":"2"},"color":"#009ADE"},{"x":2.053333333333333,"y":18.69846256216539,"custom":{"sample":"D_3","condition":"D","replicate":"3"},"color":"#009ADE"},{"x":2.16,"y":18.78062177791611,"custom":{"sample":"D_4","condition":"D","replicate":"4"},"color":"#009ADE"}],"color":"#6252C7","showInLegend":false,"marker":{"symbol":"circle","radius":5.0}},{"type":"line","name":"Significance B-A","showInLegend":false,"color":"#1F2633","lineWidth":1.0,"zIndex":6.0,"stickyTracking":false,"findNearestPointBy":"xy","marker":{"enabled":false,"states":{"hover":{"enabled":false}}},"states":{"hover":{"lineWidthPlus":0.0},"inactive":{"opacity":1.0}},"data":[{"x":0.04,"y":18.81705918891734,"custom":{"significance":true,"comparison":"B-A","p":0.00311850875413472,"text":"**","p_name":"FDR"}},{"x":0.04,"y":18.83267522220358,"custom":{"significance":true,"comparison":"B-A","p":0.00311850875413472,"text":"**","p_name":"FDR"}},{"x":0.5,"y":18.83267522220358,"custom":{"significance":true,"comparison":"B-A","p":0.00311850875413472,"text":"**","p_name":"FDR"},"dataLabels":{"enabled":true,"format":"**","y":2.0,"style":{"fontSize":"14px","fontWeight":"normal","color":"#1F2633","textOutline":"none"}}},{"x":0.96,"y":18.83267522220358,"custom":{"significance":true,"comparison":"B-A","p":0.00311850875413472,"text":"**","p_name":"FDR"}},{"x":0.96,"y":18.81705918891734,"custom":{"significance":true,"comparison":"B-A","p":0.00311850875413472,"text":"**","p_name":"FDR"}}]},{"type":"line","name":"Significance D-B","showInLegend":false,"color":"#1F2633","lineWidth":1.0,"zIndex":6.0,"stickyTracking":false,"findNearestPointBy":"xy","marker":{"enabled":false,"states":{"hover":{"enabled":false}}},"states":{"hover":{"lineWidthPlus":0.0},"inactive":{"opacity":1.0}},"data":[{"x":1.04,"y":18.81705918891734,"custom":{"significance":true,"comparison":"D-B","p":0.00007760612916244505,"text":"****","p_name":"FDR"}},{"x":1.04,"y":18.83267522220358,"custom":{"significance":true,"comparison":"D-B","p":0.00007760612916244505,"text":"****","p_name":"FDR"}},{"x":1.5,"y":18.83267522220358,"custom":{"significance":true,"comparison":"D-B","p":0.00007760612916244505,"text":"****","p_name":"FDR"},"dataLabels":{"enabled":true,"format":"****","y":2.0,"style":{"fontSize":"14px","fontWeight":"normal","color":"#1F2633","textOutline":"none"}}},{"x":1.96,"y":18.83267522220358,"custom":{"significance":true,"comparison":"D-B","p":0.00007760612916244505,"text":"****","p_name":"FDR"}},{"x":1.96,"y":18.81705918891734,"custom":{"significance":true,"comparison":"D-B","p":0.00007760612916244505,"text":"****","p_name":"FDR"}}]},{"type":"line","name":"Significance D-A","showInLegend":false,"color":"#1F2633","lineWidth":1.0,"zIndex":6.0,"stickyTracking":false,"findNearestPointBy":"xy","marker":{"enabled":false,"states":{"hover":{"enabled":false}}},"states":{"hover":{"lineWidthPlus":0.0},"inactive":{"opacity":1.0}},"data":[{"x":0.04,"y":18.86911263320481,"custom":{"significance":true,"comparison":"D-A","p":5.778484467141846e-7,"text":"****","p_name":"FDR"}},{"x":0.04,"y":18.88472866649105,"custom":{"significance":true,"comparison":"D-A","p":5.778484467141846e-7,"text":"****","p_name":"FDR"}},{"x":1.0,"y":18.88472866649105,"custom":{"significance":true,"comparison":"D-A","p":5.778484467141846e-7,"text":"****","p_name":"FDR"},"dataLabels":{"enabled":true,"format":"****","y":2.0,"style":{"fontSize":"14px","fontWeight":"normal","color":"#1F2633","textOutline":"none"}}},{"x":1.96,"y":18.88472866649105,"custom":{"significance":true,"comparison":"D-A","p":5.778484467141846e-7,"text":"****","p_name":"FDR"}},{"x":1.96,"y":18.86911263320481,"custom":{"significance":true,"comparison":"D-A","p":5.778484467141846e-7,"text":"****","p_name":"FDR"}}]}]},"theme":{"chart":{"backgroundColor":"transparent"},"colors":["#7cb5ec","#434348","#90ed7d","#f7a35c","#8085e9","#f15c80","#e4d354","#2b908f","#f45b5b","#91e8e1"]},"conf_opts":{"lang":{"locale":"en"}},"type":"chart"},"evals":["hc_opts.tooltip.formatter"],"jsHooks":[]}
```
