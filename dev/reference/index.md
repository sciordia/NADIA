# Package index

## Import and preprocessing

Five readers, one output contract. Four convert a quantification report,
and
[`preprocess_se()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_se.md)
a `SummarizedExperiment` imported with another tool, into the same
`proteomics_data` object, so everything downstream is independent of the
search engine.

- [`preprocess_spectronaut()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_spectronaut.md)
  : Preprocess Spectronaut reports
- [`preprocess_diann()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_diann.md)
  : Preprocess DIA-NN protein-group matrices
- [`preprocess_tmt()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_tmt.md)
  : Preprocess Proteome Discoverer TMT exports
- [`preprocess_lfq()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_lfq.md)
  : Preprocess Proteome Discoverer LFQ exports
- [`preprocess_se()`](https://sciordia.github.io/NADIA/dev/reference/preprocess_se.md)
  : Import Protein Intensities from a SummarizedExperiment

## The analysis pipeline

[`process_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/process_proteomics.md)
runs normalisation, optional batch correction, imputation and
differential abundance in order. The individual stages are exported too,
for workflows that need them separately.

- [`process_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/process_proteomics.md)
  : Process proteomics data
- [`normalize_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/normalize_proteomics.md)
  : Normalize proteomics data
- [`batch_correct_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/batch_correct_proteomics.md)
  : Batch Correction with BERT
- [`impute_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/impute_proteomics.md)
  : Impute proteomics data
- [`de_analysis_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/de_analysis_proteomics.md)
  : Perform differential expression analysis on proteomics data

## Batch effects

Deciding whether a batch effect matters before correcting it: variance
decomposition and PCA against the covariates.

- [`pvca_analysis()`](https://sciordia.github.io/NADIA/dev/reference/pvca_analysis.md)
  : PVCA Analysis – Orchestrator
- [`pca_covariates_plot()`](https://sciordia.github.io/NADIA/dev/reference/pca_covariates_plot.md)
  : PCA Plots Colored by Covariates

## Choosing a normalisation method

Ranks methods on properties of the data themselves, with no ground truth
required. Pass `methods` to compare the twelve methods; without it the
assays already in the object are ranked instead.

- [`normalization_metrics()`](https://sciordia.github.io/NADIA/dev/reference/normalization_metrics.md)
  : Generate quality metric plots for normalization comparison
- [`nm_prepare_se()`](https://sciordia.github.io/NADIA/dev/reference/nm_prepare_se.md)
  : Prepare a SummarizedExperiment from a proteomics_data object
- [`nm_run_normalizations()`](https://sciordia.github.io/NADIA/dev/reference/nm_run_normalizations.md)
  : Run multiple normalization methods from a baseline assay
- [`import_norm_matrices()`](https://sciordia.github.io/NADIA/dev/reference/import_norm_matrices.md)
  : Import normalized matrices into a SummarizedExperiment

## Choosing an imputation method

Simulated missingness on complete rows. The masking hides observed
values, so the ranking measures MAR recovery: use it for the MAR stage,
not to choose an MNAR one.

- [`imputation_metrics()`](https://sciordia.github.io/NADIA/dev/reference/imputation_metrics.md)
  : Generate imputation quality metric plots and ranking
- [`im_prepare_se()`](https://sciordia.github.io/NADIA/dev/reference/im_prepare_se.md)
  : Build a SummarizedExperiment for imputation benchmarking
- [`import_imp_matrices()`](https://sciordia.github.io/NADIA/dev/reference/import_imp_matrices.md)
  : Import imputed matrices into a SummarizedExperiment

## Benchmarking one pipeline against a spike-in

With a known ground truth, how well a pipeline recovers the expected
changes. A positive counts only when it is significant and in the
expected direction.

- [`benchmarking_proteomics()`](https://sciordia.github.io/NADIA/dev/reference/benchmarking_proteomics.md)
  : Benchmark Proteomics Differential Expression Results

## Ranking several pipelines

Comparing normalisation and imputation combinations against each other,
with the OpDEA ranking and an extended eleven-metric one.

- [`benchmarking_multiple()`](https://sciordia.github.io/NADIA/dev/reference/benchmarking_multiple.md)
  : Multiple-method OpDEA Benchmarking

## Interactive figures

Highcharts volcano plots, boxplots and PCA, each returning a named list
with one entry per comparison or mode, and the abundance profile of one
protein.

- [`volcano_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/volcano_highchart_list.md)
  : Interactive Volcano Plot with Highcharter
- [`protein_abundance_highchart()`](https://sciordia.github.io/NADIA/dev/reference/protein_abundance_highchart.md)
  : Interactive abundance profile of one protein
- [`boxplot_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/boxplot_highchart_list.md)
  : Interactive Highcharts Boxplot for Proteomics
- [`pca_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/pca_highchart_list.md)
  : Build a List of PCA Plots for Multiple Subsets
- [`build_pca_scores()`](https://sciordia.github.io/NADIA/dev/reference/build_pca_scores.md)
  : Build a PCA scores data frame from data in long format

## Shared differential proteins

The differential proteins of several comparisons as sets, and the
exclusive regions they form.

- [`deps_intersections()`](https://sciordia.github.io/NADIA/dev/reference/deps_intersections.md)
  : Differential proteins shared by several comparisons
- [`deps_venn_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_venn_highchart.md)
  : Area-proportional Venn diagram of the differential proteins
- [`deps_upset_highchart()`](https://sciordia.github.io/NADIA/dev/reference/deps_upset_highchart.md)
  : UpSet chart of the differential proteins

## Static figures

Heatmaps through tidyHeatmap and ComplexHeatmap.

- [`proteomics_heatmap()`](https://sciordia.github.io/NADIA/dev/reference/proteomics_heatmap.md)
  : Create a tidyHeatmap Heatmap for Proteomics
- [`proteomics_heatmap_list()`](https://sciordia.github.io/NADIA/dev/reference/proteomics_heatmap_list.md)
  : Build a List of Heatmaps for Several Subsets

## Expression patterns

Fuzzy clustering of profiles across conditions, and the join that turns
it into the input for a functional analysis.

- [`pattern_profiler_analysis()`](https://sciordia.github.io/NADIA/dev/reference/pattern_profiler_analysis.md)
  : Pattern Profiler Analysis
- [`summarize_pattern_profiler()`](https://sciordia.github.io/NADIA/dev/reference/summarize_pattern_profiler.md)
  : Summary of the Pattern Profiler data
- [`read_pattern_profiler_data()`](https://sciordia.github.io/NADIA/dev/reference/read_pattern_profiler_data.md)
  : Read Pattern Profiler data from a parquet file
- [`cluster_profile_highchart()`](https://sciordia.github.io/NADIA/dev/reference/cluster_profile_highchart.md)
  : Cluster profile plot with Highcharts
- [`cluster_profile_highchart_list()`](https://sciordia.github.io/NADIA/dev/reference/cluster_profile_highchart_list.md)
  : List of cluster profile plots with Highcharts
- [`cluster_centroids_highchart()`](https://sciordia.github.io/NADIA/dev/reference/cluster_centroids_highchart.md)
  : Centroid plot for all the clusters
- [`deps_with_clusters()`](https://sciordia.github.io/NADIA/dev/reference/deps_with_clusters.md)
  : Differential abundance with the Pattern Profiler cluster of each
  protein

## Interactive tables

Reactable tables for reviewing results. `*_reactable()` returns the
table alone; `*_widget()` returns a complete page with a toolbar and
Excel export.

- [`results_list_reactable()`](https://sciordia.github.io/NADIA/dev/reference/results_list_reactable.md)
  : Interactive Reactable Table for Differential Expression Results
- [`results_list_widget()`](https://sciordia.github.io/NADIA/dev/reference/results_list_widget.md)
  : Full Widget with Filters, Search, Export and CSS
- [`protein_list_reactable()`](https://sciordia.github.io/NADIA/dev/reference/protein_list_reactable.md)
  : Interactive Reactable Table for Protein_ID Data (post-Spectronaut)
- [`protein_list_widget()`](https://sciordia.github.io/NADIA/dev/reference/protein_list_widget.md)
  : Full Widget for the Protein_ID Table with Filters, Search and Excel
  Export
- [`quant_list_widget()`](https://sciordia.github.io/NADIA/dev/reference/quant_list_widget.md)
  : Full Widget for the Protein_QUANT Table with the log2 Matrix
  Appended
- [`summary_list_widget()`](https://sciordia.github.io/NADIA/dev/reference/summary_list_widget.md)
  : Interactive Reactable Table for the Sample Metadata

## The .nadia archive

One DuckDB file holding a whole analysis: data, parameters and
provenance, with the reconstruction stored as SQL views rather than
duplicated rows.

- [`write_nadia()`](https://sciordia.github.io/NADIA/dev/reference/write_nadia.md)
  :

  Write a complete analysis to a single `.nadia` file

- [`read_nadia()`](https://sciordia.github.io/NADIA/dev/reference/read_nadia.md)
  :

  Read a `.nadia` file

- [`nadia_result()`](https://sciordia.github.io/NADIA/dev/reference/nadia_result.md)
  :

  Rebuild the processing result from a `.nadia` file

- [`nadia_preprocessing()`](https://sciordia.github.io/NADIA/dev/reference/nadia_preprocessing.md)
  :

  Rebuild the preprocessing object from a `.nadia` file

- [`nadia_tables()`](https://sciordia.github.io/NADIA/dev/reference/nadia_tables.md)
  :

  List the contents of a `.nadia` file without loading it

- [`nadia_connect()`](https://sciordia.github.io/NADIA/dev/reference/nadia_connect.md)
  :

  Open a connection to a `.nadia` file

- [`nadia_export_parquet()`](https://sciordia.github.io/NADIA/dev/reference/nadia_export_parquet.md)
  :

  Export the tables of a `.nadia` file to Parquet

- [`nadia_add_pattern_profiler()`](https://sciordia.github.io/NADIA/dev/reference/nadia_add_pattern_profiler.md)
  :

  Add a Pattern Profiler run to an existing `.nadia` file

- [`nadia_pattern_profiler()`](https://sciordia.github.io/NADIA/dev/reference/nadia_pattern_profiler.md)
  :

  Rebuild the Pattern Profiler table from a `.nadia` file

- [`nadia_deps_with_clusters()`](https://sciordia.github.io/NADIA/dev/reference/nadia_deps_with_clusters.md)
  :

  Differential abundance with clusters, from a `.nadia` file

## Running NADIA from an assistant

The agent skill shipped with the package.

- [`nadia_skill_path()`](https://sciordia.github.io/NADIA/dev/reference/nadia_skill_path.md)
  : Locate the NADIA agent skill

## Example data

A preprocessed DIA dataset: three conditions, four replicates, 2,000
protein groups, 8.1 % missing. The trimmed reports for all four input
formats live in `inst/extdata/`.

- [`nadia_dia`](https://sciordia.github.io/NADIA/dev/reference/nadia_dia.md)
  : Example DIA experiment, already preprocessed
