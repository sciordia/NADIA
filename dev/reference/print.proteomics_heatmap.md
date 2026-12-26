# Draw a proteomics heatmap

Renders the object built by
[`proteomics_heatmap()`](https://sciordia.github.io/NADIA/dev/reference/proteomics_heatmap.md)
on the current graphics device, adding the title stored in the object.
Printing is what actually draws the heatmap: building it does not.

## Usage

``` r
# S3 method for class 'proteomics_heatmap'
print(x, ...)
```

## Arguments

- x:

  A `proteomics_heatmap` object, as returned by
  [`proteomics_heatmap()`](https://sciordia.github.io/NADIA/dev/reference/proteomics_heatmap.md).

- ...:

  Further arguments passed to
  [`ComplexHeatmap::draw()`](https://rdrr.io/pkg/ComplexHeatmap/man/draw-dispatch.html).

## Value

The drawn `HeatmapList`, invisibly. Called for its side effect.

## Examples

``` r
if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
    requireNamespace("tidyHeatmap", quietly = TRUE) &&
    requireNamespace("circlize", quietly = TRUE)) {
  data(nadia_dia)
  res <- process_proteomics(nadia_dia, verbose = FALSE)
  hm <- proteomics_heatmap(res$PCA_Input, mode = "any")

  # Drawing needs a graphics device; send it to a temporary file
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  print(hm)
  grDevices::dev.off()
  file.remove(f)
}
#> Registered S3 method overwritten by 'dendextend':
#>   method     from 
#>   rev.hclust vegan
#> [1] TRUE
```
