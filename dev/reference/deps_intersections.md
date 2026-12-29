# Differential proteins shared by several comparisons

Forms one set of differential proteins per comparison (or two, up and
down) and the exclusive regions they make: each protein falls in exactly
one region, the one of all the sets it belongs to and none other ("only
in B-A and D-A"). These are the counts
[`deps_venn_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_venn_highchart.md)
and
[`deps_upset_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_upset_highchart.md)
draw, and the lists of proteins behind them, ready for a functional
analysis of each region.

## Usage

``` r
deps_intersections(
  x,
  comparisons = NULL,
  split = FALSE,
  p_col = c("adj.P.Val", "P.Value"),
  alpha = NULL,
  lfc_thr = NULL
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

## Value

A list:

- `sets`: the proteins (`Protein.IDs`) of each set, named after it;

- `regions`: a data frame of the exclusive regions with any protein, by
  `mask` (bit i set for the set i + 1), with their `sets` (the names
  joined by the intersection sign), `degree` (number of sets) and
  `size`;

- `membership`: one row per protein of any set, in the order of the
  regions, with `Protein.IDs`, `Gene.Names`, `Sets` (the names of its
  sets joined by `" & "`), a logical column per set and, per comparison,
  `logFC_<comparison>`, `P.Value_<comparison>`, `adj.P.Val_<comparison>`
  and `Change_<comparison>`, the class used;

- `parameters`: `comparisons` and `split`, and the `p_col`, `alpha` and
  `lfc_thr` used (`NULL` when `Change` was used).

## Details

At least two and at most 30 sets can be compared. The counts are exact;
they match `ComplexHeatmap::make_comb_mat(sets, mode = "distinct")`.
Proteins are listed in byte order, so the result does not depend on the
locale.

## See also

[`deps_venn_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_venn_highchart.md)
and
[`deps_upset_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_upset_highchart.md)
draw these sets.

## Examples

``` r
data(nadia_dia)
res <- process_proteomics(nadia_dia, verbose = FALSE)

ix <- deps_intersections(res)
ix$regions
#>   mask            sets degree size
#> 1    1             B-A      1   14
#> 2    2             D-A      1   58
#> 3    3       B-A ∩ D-A      2   54
#> 4    4             D-B      1   19
#> 5    5       B-A ∩ D-B      2    4
#> 6    6       D-A ∩ D-B      2  220
#> 7    7 B-A ∩ D-A ∩ D-B      3  425

# The proteins differential in all three comparisons
in_all <- rowSums(ix$membership[names(ix$sets)]) == length(ix$sets)
head(ix$membership[in_all, c("Protein.IDs", "Gene.Names")])
#>           Protein.IDs Gene.Names
#> 370 A0A140T897;P02769        ALB
#> 371            O13535     TY1B-H
#> 372            O13563      RPN13
#> 373            O14455     RPL36B
#> 374            P00358       TDH2
#> 375            P00370       gdhA

# Up and down apart, with a stricter threshold
deps_intersections(res, comparisons = c("B-A", "D-A"), split = TRUE,
                   alpha = 0.01, lfc_thr = 1)$regions
#>   mask          sets degree size
#> 1    4         D-A ↑      1   78
#> 2    5 B-A ↑ ∩ D-A ↑      2  250
#> 3    8         D-A ↓      1  343
#> 4   10 B-A ↓ ∩ D-A ↓      2    8
```
