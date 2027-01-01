# =============================================================================
# The abundance profile of one protein: data layer
# =============================================================================
#
# What the chart shows is decided here, before any drawing: which values, which
# of them were imputed, the box statistics, where the points go and where the
# significance brackets sit. The expected numbers follow NADIA IRIS
# (frontend/abundance-profile.jsx), which the generated R code has to match.

local_result <- function(...) {
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressWarnings(suppressMessages(
        process_proteomics(nadia_dia, verbose = FALSE, ...)))
}

# A protein with imputed values, chosen from the data rather than hard-coded.
protein_with_imputation <- function(res) {
    roles <- NADIA:::.assay_roles(res)
    start <- SummarizedExperiment::assay(res$se_proc, roles$input)
    rownames(start)[which(rowSums(is.na(start)) >= 2)[1]]
}


# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------

test_that("the assay roles are the ones write_nadia() records", {
    skip_if_not_installed("duckdb")
    res <- local_result()
    roles <- NADIA:::.assay_roles(res)
    expect_identical(roles, list(norm = "cycloess", corrected = NA_character_,
                                 input = "cycloess", imputed = "Impseqrob_min"))

    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    db <- read_nadia(f)
    expect_identical(db$meta[["norm_assay"]], roles$norm)
    expect_identical(db$meta[["imputed_assay"]], roles$imputed)
    expect_true(is.na(db$meta[["corrected_assay"]]))
})

test_that("a .nadia file gives exactly the data of the result in memory", {
    skip_if_not_installed("duckdb")
    res <- local_result()
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    db <- read_nadia(f)
    id <- protein_with_imputation(res)

    for (a in c("imputed", "norm", "observed")) {
        expect_identical(NADIA:::.pa_data(db, id, assay = a),
                         NADIA:::.pa_data(res, id, assay = a), info = a)
    }
})

test_that("anything else is refused with a clear message", {
    expect_error(NADIA:::.pa_data(list(), "x"), "process_proteomics")
})


# -----------------------------------------------------------------------------
# Values and imputed cells
# -----------------------------------------------------------------------------

test_that("the values are those of the chosen assay, in drawing order", {
    res <- local_result()
    id  <- protein_with_imputation(res)
    se  <- res$se_proc

    d <- NADIA:::.pa_data(res, id, assay = "imputed")
    expect_identical(d$assay_name, "Impseqrob_min")
    expect_identical(d$measure, "Imputed")
    expect_identical(d$samples$Sample, colnames(se))
    expect_identical(d$samples$Value,
                     unname(SummarizedExperiment::assay(se, "Impseqrob_min")[id, ]))
    expect_identical(d$conditions, c("A", "B", "D"))

    # The observed values are the log2 rows of BoxPlot_Input.
    o  <- NADIA:::.pa_data(res, id, assay = "observed")
    bp <- res$BoxPlot_Input
    bp <- bp[bp$Assay == "log2" & bp$Protein.IDs == id, ]
    expect_equal(o$samples$Value, bp$Intensity[match(o$samples$Sample, bp$Column)])
    expect_identical(o$measure, "Observed")

    n <- NADIA:::.pa_data(res, id, assay = "norm")
    expect_identical(n$assay_name, "cycloess")
    expect_true(anyNA(n$samples$Value))
})

test_that("imputed cells are the ones missing where imputation started", {
    res <- local_result()
    id  <- protein_with_imputation(res)
    d   <- NADIA:::.pa_data(res, id, assay = "imputed")
    norm <- SummarizedExperiment::assay(res$se_proc, "cycloess")[id, ]

    expect_identical(d$samples$Imputed, unname(is.na(norm)))
    expect_true(sum(d$samples$Imputed) >= 2)
    # Outside the gaps the imputed assay is the normalized one (delta storage).
    expect_identical(d$samples$Value[!d$samples$Imputed],
                     unname(norm[!is.na(norm)]))

    # Only the imputed view has imputed values.
    expect_false(any(NADIA:::.pa_data(res, id, assay = "norm")$samples$Imputed))
    expect_false(any(NADIA:::.pa_data(res, id, assay = "observed")$samples$Imputed))
})

test_that("the imputed cells match the imputed_values of the .nadia file", {
    skip_if_not_installed("duckdb")
    res <- local_result()
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    db <- read_nadia(f)
    id <- protein_with_imputation(res)

    d <- NADIA:::.pa_data(db, id)
    iv <- db$imputed_values[db$imputed_values$protein_id == id, ]
    expect_setequal(d$samples$Sample[d$samples$Imputed], iv$sample)
})

test_that("after batch correction, imputation starts from the BERT assay", {
    skip_if_not_installed("BERT")
    data(nadia_dia, package = "NADIA")
    md  <- nadia_dia$metadata
    cov <- data.frame(Column = md$Coding,
                      Batch  = ifelse(md$R.Replicate <= 2, "b1", "b2"))
    res <- local_result(covariate_df = cov, batch_correct = TRUE)
    expect_identical(NADIA:::.assay_roles(res)$input, "BERT")

    id <- protein_with_imputation(res)
    d  <- NADIA:::.pa_data(res, id)
    bert <- SummarizedExperiment::assay(res$se_proc, "BERT")[id, ]
    expect_identical(d$samples$Imputed, unname(is.na(bert)))
})

test_that("assay = \"corrected\" shows the batch-corrected matrix", {
    skip_if_not_installed("BERT")
    data(nadia_dia, package = "NADIA")
    md  <- nadia_dia$metadata
    cov <- data.frame(Column = md$Coding,
                      Batch  = ifelse(md$R.Replicate <= 2, "b1", "b2"))
    res <- local_result(covariate_df = cov, batch_correct = TRUE)
    roles <- NADIA:::.assay_roles(res)
    expect_identical(roles$corrected, "BERT")
    expect_identical(roles$input, "BERT")

    id   <- protein_with_imputation(res)
    d    <- NADIA:::.pa_data(res, id, assay = "corrected")
    bert <- unname(SummarizedExperiment::assay(res$se_proc, "BERT")[id, ])
    bert[!is.finite(bert)] <- NA_real_
    expect_identical(d$assay_name, "BERT")
    expect_identical(d$measure, "Corrected")
    expect_true(d$corrected)
    expect_identical(d$samples$Value, bert)
    # Like the normalized matrix, it keeps its gaps: nothing is marked.
    expect_true(anyNA(d$samples$Value))
    expect_false(any(d$samples$Imputed))

    skip_if_not_installed("duckdb")
    f <- withr::local_tempfile(fileext = ".nadia")
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    db <- read_nadia(f)
    expect_identical(db$meta[["corrected_assay"]], "BERT")
    for (a in c("imputed", "corrected")) {
        expect_identical(NADIA:::.pa_data(db, id, assay = a),
                         NADIA:::.pa_data(res, id, assay = a), info = a)
    }
})

test_that("a model-based imputation stored whole still marks its cells", {
    skip_if_not_installed("limpa")
    res <- local_result(imp_method = "limpa", de_method = "limpa")
    id  <- protein_with_imputation(res)
    d   <- NADIA:::.pa_data(res, id)
    norm <- SummarizedExperiment::assay(res$se_proc, "cycloess")[id, ]
    expect_identical(d$assay_name, "limpa")
    expect_identical(d$samples$Imputed, unname(is.na(norm)))
})

test_that("the linear scale is 2^value", {
    res <- local_result()
    id  <- protein_with_imputation(res)
    lg  <- NADIA:::.pa_data(res, id, scale = "log2")
    li  <- NADIA:::.pa_data(res, id, scale = "linear")
    expect_identical(li$samples$Value, 2^lg$samples$Value)
    expect_identical(li$samples$Imputed, lg$samples$Imputed)
})


# -----------------------------------------------------------------------------
# Finding the protein
# -----------------------------------------------------------------------------

test_that("a protein is found by identifier or by gene name", {
    res <- local_result()
    expect_identical(NADIA:::.pa_data(res, "A0A140T897;P02769")$protein,
                     "A0A140T897;P02769")
    d <- NADIA:::.pa_data(res, "ALB")
    expect_identical(d$protein, "A0A140T897;P02769")
    expect_identical(d$gene, "ALB")
    expect_identical(d$label, "ALB")
    expect_identical(d$protein_label, "A0A140T897 +1")
    expect_identical(d$gene_label, "ALB")
})

test_that("a group is named by its first member and the count of the others", {
    label <- NADIA:::.pa_group_label
    expect_identical(label("P1"), "P1")
    expect_identical(label("P1;P2;P3"), "P1 +2")
    expect_identical(label("P1; P2"), "P1 +1")
    expect_identical(label(" ;G2"), "G2")
    expect_identical(label(" P1 ;;P2; "), "P1 +1")
    expect_identical(label(";"), ";")
})

# The ALB row renamed as another group, with other genes.
with_group <- function(res, id, gene) {
    i <- match("A0A140T897;P02769", rownames(res$se_proc))
    rownames(res$se_proc)[i] <- id
    rd <- SummarizedExperiment::rowData(res$se_proc)
    rd$Gene.Names[i] <- gene
    SummarizedExperiment::rowData(res$se_proc) <- rd
    res
}

test_that("{protein} and {gene} count their own members", {
    res <- local_result()
    d <- NADIA:::.pa_data(with_group(res, "P1;P2;P3", "G1;G2"), "P1;P2;P3")
    expect_identical(c(d$protein_label, d$gene_label), c("P1 +2", "G1 +1"))

    # Without a gene, {gene} is the accession.
    for (g in list(NA_character_, "")) {
        d <- NADIA:::.pa_data(with_group(res, "P1;P2", g), "P1;P2")
        expect_identical(c(d$protein_label, d$gene_label), c("P1 +1", "P1 +1"))
    }

    # Spaces and empty entries are dropped.
    d <- NADIA:::.pa_data(with_group(res, "P1; P2", " ;G2"), "P1; P2")
    expect_identical(c(d$protein_label, d$gene_label), c("P1 +1", "G2"))
})

test_that("an unknown or ambiguous protein is an error that says why", {
    res <- local_result()
    expect_error(NADIA:::.pa_data(res, "NOT_A_PROTEIN"), "not among the")
    expect_error(NADIA:::.pa_data(res, c("a", "b")), "single protein")

    # Two protein groups sharing a gene.
    rd <- SummarizedExperiment::rowData(res$se_proc)
    rd$Gene.Names[1:2] <- c("SHARED", "OTHER;SHARED")
    SummarizedExperiment::rowData(res$se_proc) <- rd
    expect_error(NADIA:::.pa_data(res, "SHARED"), "belongs to 2 protein groups")
})


# -----------------------------------------------------------------------------
# Conditions and comparisons
# -----------------------------------------------------------------------------

test_that("condition_order orders and selects the conditions shown", {
    res <- local_result()
    id  <- protein_with_imputation(res)

    d <- NADIA:::.pa_data(res, id, condition_order = c("D", "A"))
    expect_identical(d$conditions, c("D", "A"))
    expect_identical(unique(d$samples$Condition), c("D", "A"))
    expect_identical(d$samples$Sample, c(paste0("D_", 1:4), paste0("A_", 1:4)))

    expect_error(NADIA:::.pa_data(res, id, condition_order = c("A", "Z")),
                 "Unknown condition")
})

test_that("a comparison is recognized only between two known conditions", {
    pair <- NADIA:::.pa_comparison_pair
    expect_identical(pair("B-A", c("A", "B", "D")),
                     c(numerator = "B", reference = "A"))
    expect_identical(pair("B.1-A", c("A", "B.1")),
                     c(numerator = "B.1", reference = "A"))
    expect_null(pair("A-A", c("A", "B")))
    expect_null(pair("X-A", c("A", "B")))
    expect_null(pair("(A+B)/2-D", c("A", "B", "D")))
    expect_null(pair(NULL, c("A", "B")))
})

test_that("the comparisons of the protein carry their two conditions", {
    res <- local_result()
    id  <- protein_with_imputation(res)
    d   <- NADIA:::.pa_data(res, id)
    expect_identical(d$comparisons$Comparison, c("B-A", "D-A", "D-B"))
    expect_identical(d$comparisons$Numerator, c("B", "D", "D"))
    expect_identical(d$comparisons$Reference, c("A", "A", "B"))
    de <- res$DEPs_results
    expect_identical(d$comparisons$adj.P.Val,
                     de$adj.P.Val[de$Protein.IDs == id])
})


# -----------------------------------------------------------------------------
# Boxes, points, asterisks and brackets
# -----------------------------------------------------------------------------

test_that("boxes use type-7 quartiles and run from minimum to maximum", {
    v <- c(3, 1, NA, 10, 2)
    s <- NADIA:::.pa_box_stats(v)
    q <- stats::quantile(c(1, 2, 3, 10), c(0.25, 0.5, 0.75), names = FALSE)
    expect_identical(unname(s), c(1, q, 10, 4))
    expect_identical(names(s), c("low", "q1", "median", "q3", "high", "n"))
    expect_null(NADIA:::.pa_box_stats(c(5, NA)))
})

test_that("points are spread without randomness, missing ones keeping a slot", {
    pos <- NADIA:::.pa_positions(c("A", "A", "A", "A", "B"), c("A", "B"))
    expect_equal(pos, c(-0.16, -0.16 + 0.32 / 3, 0.16 - 0.32 / 3, 0.16, 1))
    # The order of the levels, not of the samples, sets the slot.
    expect_equal(NADIA:::.pa_positions(c("B", "B"), c("A", "B")), c(0.84, 1.16))
})

test_that("asterisks follow Prism, with inclusive thresholds", {
    expect_identical(
        NADIA:::.pa_stars(c(1e-5, 1e-4, 1e-3, 0.005, 0.01, 0.05, 0.051, 1)),
        c("****", "****", "***", "**", "**", "*", "ns", "ns"))
})

# A minimal .pa_data() result for the bracket layout.
fake_profile <- function(values = c(1, 2, 3, 4, 5, 6), p = c(0.01, 1e-5, 0.2)) {
    list(samples = data.frame(Condition = rep(c("A", "B", "D"), each = 2),
                              Value = values),
         conditions = c("A", "B", "D"),
         comparisons = data.frame(Comparison = c("B-A", "D-A", "D-B"),
                                  P.Value = p / 10, adj.P.Val = p,
                                  Numerator = c("B", "D", "D"),
                                  Reference = c("A", "A", "B")))
}

test_that("brackets stack the shortest first, on the lowest free level", {
    b <- NADIA:::.pa_brackets(fake_profile(), show_ns = TRUE)
    br <- b$brackets
    # D-B shares only an end with B-A, so it fits on the same level.
    expect_identical(br$Comparison, c("B-A", "D-B", "D-A"))
    expect_identical(br$level, c(0L, 0L, 1L))
    expect_identical(br$text, c("**", "ns", "****"))

    step <- 0.12 * (6 - 1)
    expect_equal(br$y, 6 + step * (br$level + 1))
    expect_equal(br$tick, rep(0.3 * step, 3))
    expect_equal(br$left, br$from + 0.04)
    expect_equal(br$right, br$to - 0.04)
    expect_equal(b$top, 6 + step * (2 + 0.8))
})

test_that("brackets honour show_ns, the p column and the scope", {
    p <- fake_profile()
    expect_identical(NADIA:::.pa_brackets(p)$brackets$Comparison, c("B-A", "D-A"))
    # P.Value is ten times smaller here, so D-B (0.02) becomes significant.
    expect_identical(NADIA:::.pa_brackets(p, p_col = "P.Value")$brackets$text,
                     c("***", "*", "****"))
    cur <- NADIA:::.pa_brackets(p, scope = "current", comparison = "D-A")
    expect_identical(cur$brackets$Comparison, "D-A")
    expect_identical(cur$brackets$level, 0L)
    expect_null(NADIA:::.pa_brackets(p, scope = "current", comparison = NULL))
    expect_null(NADIA:::.pa_brackets(p, scope = "current", comparison = "D-B"))
})

test_that("brackets skip conditions not shown and degenerate ranges", {
    p <- fake_profile()
    p$conditions <- c("A", "B")
    expect_identical(NADIA:::.pa_brackets(p)$brackets$Comparison, "B-A")

    flat <- NADIA:::.pa_brackets(fake_profile(values = rep(5, 6)))
    expect_equal(flat$brackets$y[1], 5 + 0.12 * 5)
    zero <- NADIA:::.pa_brackets(fake_profile(values = rep(0, 6)))
    expect_equal(zero$brackets$y[1], 0.12)
})


# =============================================================================
# Drawing layer: protein_abundance_highchart()
# =============================================================================

series_named <- function(hc, name) {
    Filter(function(s) identical(s$name, name), hc$x$hc_opts$series)
}

test_that("the sample view has one category per sample and its bands", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    id  <- protein_with_imputation(res)
    d   <- NADIA:::.pa_data(res, id)
    hc  <- protein_abundance_highchart(res, id, comparison = "D-A")
    o   <- hc$x$hc_opts

    expect_s3_class(hc, "highchart")
    expect_identical(unlist(o$xAxis$categories), d$samples$Sample)
    expect_identical(o$xAxis$title$text, "Sample")
    expect_identical(o$yAxis$title$text, "Imputed intensity (log\u2082)")
    expect_null(o$title$text)

    # Points keep the slot of their sample; imputed ones go to their own series.
    imp <- series_named(hc, "Imputed")[[1]]
    obs <- series_named(hc, "Normalized")[[1]]
    expect_identical(vapply(imp$data, `[[`, numeric(1), "x"),
                     which(d$samples$Imputed) - 1)
    expect_identical(vapply(obs$data, `[[`, numeric(1), "y"),
                     d$samples$Value[!d$samples$Imputed])
    expect_identical(imp$marker$symbol, "diamond")
    expect_null(imp$marker$lineWidth)
    expect_true(o$legend$enabled)

    # One band per condition: D (numerator) red, A (reference) blue.
    bands <- o$xAxis$plotBands
    expect_identical(vapply(bands, function(b) b$label$text, ""), c("A", "B", "D"))
    expect_identical(vapply(bands, `[[`, "", "color"),
                     c("#E3ECFC", "transparent", "#FDE6E4"))
    expect_identical(vapply(bands, function(b) b$label$style$color, ""),
                     c("#2F62C0", "#56647C", "#C2433A"))
    expect_equal(vapply(bands, `[[`, 0, "from"), c(-0.5, 3.5, 7.5))
    expect_equal(vapply(o$xAxis$plotLines, `[[`, 0, "value"), c(3.5, 7.5))
})

test_that("without shading no band is filled or coloured", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    id  <- protein_with_imputation(res)
    o <- protein_abundance_highchart(res, id, comparison = "D-A",
                                     show_comparison_shading = FALSE)$x$hc_opts
    expect_true(all(vapply(o$xAxis$plotBands, `[[`, "", "color") == "transparent"))
    expect_true(all(vapply(o$xAxis$plotBands, function(b) b$label$style$fontWeight, "")
                    == "normal"))
})

test_that("the boxplot view draws a box per condition and its brackets", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    id  <- protein_with_imputation(res)
    d   <- NADIA:::.pa_data(res, id)
    hc  <- protein_abundance_highchart(res, id, view = "boxplot",
                                       comparison = "D-A",
                                       show_significance = TRUE, show_ns = TRUE)
    o <- hc$x$hc_opts

    expect_identical(unlist(o$xAxis$categories), c("A", "B", "D"))
    expect_identical(o$xAxis$title$text, "Condition")
    # Only the two compared conditions are shaded, with no labels or lines.
    expect_length(o$xAxis$plotBands, 2)
    expect_null(o$xAxis$plotBands[[1]]$label)
    expect_length(o$xAxis$plotLines, 0)

    box <- series_named(hc, "Distribution")[[1]]
    st  <- NADIA:::.pa_box_stats(d$samples$Value[d$samples$Condition == "A"])
    expect_identical(box$data[[1]]$median, st[["median"]])
    expect_identical(box$data[[1]]$high, st[["high"]])
    expect_identical(box$whiskerLength, "48%")
    pal <- grDevices::hcl.colors(3, "Dark 3")
    expect_identical(vapply(box$data, `[[`, "", "color"), pal)
    expect_identical(box$data[[1]]$fillColor, NADIA:::.hex_to_rgba(pal[1], 0.18))

    # Observed points take the colour of their condition; imputed ones a border.
    expect_false(series_named(hc, "Normalized")[[1]]$showInLegend)
    expect_identical(series_named(hc, "Imputed")[[1]]$marker$lineWidth, 1)
    pos <- NADIA:::.pa_positions(d$samples$Condition, d$conditions)
    expect_identical(vapply(series_named(hc, "Imputed")[[1]]$data, `[[`, 0, "x"),
                     pos[d$samples$Imputed])

    br <- NADIA:::.pa_brackets(d, show_ns = TRUE)
    lines <- Filter(function(s) identical(s$type, "line"), o$series)
    expect_length(lines, nrow(br$brackets))
    mid <- lines[[1]]$data[[3]]
    expect_identical(mid$dataLabels$format, br$brackets$text[1])
    expect_identical(mid$y, br$brackets$y[1])
    expect_identical(o$yAxis$softMax, br$top)
})

test_that("brackets are not drawn unless asked, nor in the sample view", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    id  <- protein_with_imputation(res)
    for (hc in list(protein_abundance_highchart(res, id, view = "boxplot"),
                    protein_abundance_highchart(res, id, show_significance = TRUE))) {
        types <- vapply(hc$x$hc_opts$series, `[[`, "", "type")
        expect_false("line" %in% types)
        expect_null(hc$x$hc_opts$yAxis$softMax)
    }
})

test_that("without imputed values there is no legend", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    id  <- protein_with_imputation(res)
    hc  <- protein_abundance_highchart(res, id, assay = "norm")
    expect_false(hc$x$hc_opts$legend$enabled)
    expect_length(series_named(hc, "Imputed"), 0)
    expect_identical(hc$x$hc_opts$yAxis$title$text, "Normalized intensity (log\u2082)")
    lin <- protein_abundance_highchart(res, id, assay = "observed", scale = "linear")
    expect_identical(lin$x$hc_opts$yAxis$title$text, "Observed intensity")
    expect_length(series_named(lin, "Observed"), 1)
})

test_that("texts, palette and condition order are honoured", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    hc <- protein_abundance_highchart(
        res, "ALB", view = "boxplot", comparison = "B-A",
        condition_order = c("B", "A"), palette = c(A = "red", B = "navy"),
        title = "{gene} ({protein}) in {comparison}", x_title = "Group",
        y_title = "Value")
    o <- hc$x$hc_opts
    expect_identical(o$title$text, "ALB (A0A140T897 +1) in B-A")
    expect_identical(o$xAxis$title$text, "Group")
    expect_identical(o$yAxis$title$text, "Value")
    expect_identical(unlist(o$xAxis$categories), c("B", "A"))
    box <- series_named(hc, "Distribution")[[1]]
    expect_identical(vapply(box$data, `[[`, "", "color"), c("#000080", "#FF0000"))
})

test_that("the title names a group by its accession and its gene", {
    skip_if_not_installed("highcharter")
    res <- with_group(local_result(), "P1;P2;P3", "G1;G2")
    hc <- protein_abundance_highchart(res, "G2", title = "{protein} / {gene}")
    expect_identical(hc$x$hc_opts$title$text, "P1 +2 / G1 +1")
})

test_that("a .nadia file draws the same chart", {
    skip_if_not_installed("highcharter")
    skip_if_not_installed("duckdb")
    res <- local_result()
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    db <- read_nadia(f)
    id <- protein_with_imputation(res)
    args <- list(protein = id, view = "boxplot", comparison = "B-A",
                 show_significance = TRUE)
    expect_identical(do.call(protein_abundance_highchart, c(list(db), args))$x$hc_opts,
                     do.call(protein_abundance_highchart, c(list(res), args))$x$hc_opts)
})

test_that("after batch correction the measured points are the corrected ones", {
    skip_if_not_installed("highcharter")
    skip_if_not_installed("BERT")
    data(nadia_dia, package = "NADIA")
    md  <- nadia_dia$metadata
    cov <- data.frame(Column = md$Coding,
                      Batch  = ifelse(md$R.Replicate <= 2, "b1", "b2"))
    res <- local_result(covariate_df = cov, batch_correct = TRUE)
    id  <- protein_with_imputation(res)

    hc <- protein_abundance_highchart(res, id, assay = "corrected")
    expect_identical(hc$x$hc_opts$yAxis$title$text,
                     "Corrected intensity (log\u2082)")
    expect_length(series_named(hc, "Corrected"), 1)
    expect_length(series_named(hc, "Imputed"), 0)

    # In the imputed view the measured values come from the corrected matrix.
    hc <- protein_abundance_highchart(res, id)
    expect_identical(hc$x$hc_opts$yAxis$title$text,
                     "Imputed intensity (log\u2082)")
    expect_length(series_named(hc, "Corrected"), 1)
    expect_length(series_named(hc, "Normalized"), 0)
    expect_length(series_named(hc, "Imputed"), 1)
})

test_that("bad arguments fail before anything is drawn", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    expect_error(protein_abundance_highchart(res, "ALB", comparison = "Z-A"),
                 "Unknown comparison")
    expect_error(protein_abundance_highchart(res, "ALB", point_color = "nocolour"),
                 "single colour")
    expect_error(protein_abundance_highchart(res, "ALB", box_fill_opacity = 2),
                 "between 0 and 1")
    expect_error(protein_abundance_highchart(res, "ALB", show_ns = NA),
                 "TRUE or FALSE")
    expect_error(protein_abundance_highchart(res, "ALB", imputed_symbol = "star"))
    # Without batch correction there is no corrected matrix: say what to use.
    expect_error(protein_abundance_highchart(res, "ALB", assay = "corrected"),
                 "no batch correction: use assay = \"norm\"", fixed = TRUE)
})

test_that("names are escaped in labels and tooltips", {
    expect_identical(NADIA:::.pa_escape(c("a<b>&c", NA)), c("a&lt;b&gt;&amp;c", "\u2014"))
})
