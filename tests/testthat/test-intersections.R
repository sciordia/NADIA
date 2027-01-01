# =============================================================================
# Differential proteins shared by several comparisons, and the Venn geometry
# =============================================================================
#
# The counts must be exact; the geometry must be that of NADIA IRIS
# (frontend/venn-core.js), whose generated R code calls these functions. The
# reference values below were computed by venn-core.js itself on 2026-12-28.

local_result <- function(...) {
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressWarnings(suppressMessages(
        process_proteomics(nadia_dia, verbose = FALSE, ...)))
}

# Sets and regions from plain lists, as the layout receives them.
regions_of <- function(sets) {
    ids <- sort(unique(unlist(sets)), method = "radix")
    mask <- integer(length(ids))
    for (i in seq_along(sets)) {
        hit <- match(unique(sets[[i]]), ids)
        mask[hit] <- mask[hit] + bitwShiftL(1L, i - 1L)
    }
    t <- table(mask)
    list(sizes = lengths(lapply(sets, unique)),
         regions = data.frame(mask = as.integer(names(t)),
                              size = as.integer(t)))
}


# -----------------------------------------------------------------------------
# Sets and regions
# -----------------------------------------------------------------------------

test_that("each set holds the proteins the analysis calls Up or Down", {
    res <- local_result()
    ix  <- deps_intersections(res)
    de  <- res$DEPs_results

    expect_identical(names(ix$sets), c("B-A", "D-A", "D-B"))
    for (cmp in names(ix$sets)) {
        expected <- de$Protein.IDs[de$Comparison == cmp &
                                       de$Change %in% c("Up", "Down")]
        expect_identical(ix$sets[[cmp]],
                         sort(unique(expected), method = "radix"), info = cmp)
    }
    expect_null(ix$parameters$alpha)
    expect_null(ix$parameters$p_col)
})

test_that("the regions partition the proteins, as make_comb_mat counts them", {
    res <- local_result()
    ix  <- deps_intersections(res)

    expect_identical(sum(ix$regions$size),
                     length(unique(unlist(ix$sets))))
    expect_identical(ix$regions$mask, sort(ix$regions$mask))
    expect_identical(ix$regions$degree,
                     as.integer(c(1, 1, 2, 1, 2, 2, 3)))
    expect_identical(ix$regions$sets[7],
                     paste(c("B-A", "D-A", "D-B"), collapse = " \u2229 "))

    # Brute force: every protein in exactly the sets of its region.
    for (r in seq_len(nrow(ix$regions))) {
        in_sets <- bitwAnd(ix$regions$mask[r], c(1L, 2L, 4L)) != 0L
        members <- ix$membership$Protein.IDs[
            ix$membership$Sets == gsub(" \u2229 ", " & ", ix$regions$sets[r])]
        expect_length(members, ix$regions$size[r])
        for (k in 1:3) {
            expect_identical(all(members %in% ix$sets[[k]]), in_sets[k])
        }
    }

    skip_if_not_installed("ComplexHeatmap")
    m <- ComplexHeatmap::make_comb_mat(ix$sets, mode = "distinct")
    cs <- ComplexHeatmap::comb_size(m)
    # Combination codes are "110"-style strings, first set first.
    codes <- vapply(ix$regions$mask, function(mk) {
        paste(as.integer(bitwAnd(mk, c(1L, 2L, 4L)) != 0L), collapse = "")
    }, character(1))
    expect_identical(unname(cs[codes]), ix$regions$size)
})

test_that("membership lists every protein with its values per comparison", {
    res <- local_result()
    ix  <- deps_intersections(res)
    mb  <- ix$membership
    de  <- res$DEPs_results

    expect_identical(nrow(mb), sum(ix$regions$size))
    expect_identical(
        names(mb)[1:6], c("Protein.IDs", "Gene.Names", "Sets",
                          "B-A", "D-A", "D-B"))
    expect_true(all(c("logFC_B-A", "P.Value_B-A", "adj.P.Val_B-A",
                      "Change_B-A") %in% names(mb)))
    # In the order of the regions, and in byte order inside each.
    region_of <- match(gsub(" & ", " \u2229 ", mb$Sets), ix$regions$sets)
    expect_false(is.unsorted(region_of))
    for (r in unique(region_of)) {
        ids <- mb$Protein.IDs[region_of == r]
        expect_identical(ids, sort(ids, method = "radix"))
    }
    # The values are those of the analysis.
    rows <- de[de$Comparison == "D-A", ]
    hit <- match(mb$Protein.IDs, rows$Protein.IDs)
    expect_identical(mb[["logFC_D-A"]], rows$logFC[hit])
    expect_identical(mb[["adj.P.Val_D-A"]], rows$adj.P.Val[hit])
    expect_identical(mb[["Change_D-A"]], as.character(rows$Change[hit]))
    expect_identical(mb[["D-A"]], mb$Protein.IDs %in% ix$sets[["D-A"]])
})

test_that("split gives an up and a down set per comparison, disjoint", {
    res <- local_result()
    ix  <- deps_intersections(res, comparisons = c("D-B", "B-A"), split = TRUE)
    up <- "\u2191"
    down <- "\u2193"
    expect_identical(names(ix$sets),
                     c(paste("D-B", up), paste("D-B", down),
                       paste("B-A", up), paste("B-A", down)))
    expect_length(intersect(ix$sets[[1]], ix$sets[[2]]), 0)
    de <- res$DEPs_results
    expect_identical(ix$sets[[3]], sort(de$Protein.IDs[
        de$Comparison == "B-A" & de$Change == "Up"], method = "radix"))
    expect_true(ix$parameters$split)

    # One comparison is enough when it is split.
    expect_length(deps_intersections(res, "B-A", split = TRUE)$sets, 2)
})

test_that("alpha and lfc_thr classify again, with p <= alpha", {
    res <- local_result()
    de  <- res$DEPs_results
    rows <- de[de$Comparison == "B-A", ]
    # A threshold equal to an observed p-value must include that protein.
    alpha <- sort(rows$adj.P.Val)[100]
    ix <- deps_intersections(res, comparisons = c("B-A", "D-A"), alpha = alpha)
    expected <- rows$Protein.IDs[rows$adj.P.Val <= alpha & rows$logFC != 0]
    expect_identical(ix$sets[["B-A"]], sort(expected, method = "radix"))
    expect_identical(ix$parameters$alpha, alpha)
    expect_identical(ix$parameters$p_col, "adj.P.Val")
    # lfc_thr not given: the analysis' threshold (0 here).
    expect_identical(ix$parameters$lfc_thr, 0)

    strict <- deps_intersections(res, comparisons = c("B-A", "D-A"),
                                 p_col = "P.Value", alpha = 0.01, lfc_thr = 1)
    expected <- rows$Protein.IDs[rows$P.Value <= 0.01 & abs(rows$logFC) >= 1]
    expect_identical(strict$sets[["B-A"]], sort(expected, method = "radix"))
})

test_that("comparisons default to the analysis order and are checked", {
    res <- local_result()
    expect_identical(deps_intersections(res)$parameters$comparisons,
                     as.character(res$comparisons))
    expect_error(deps_intersections(res, comparisons = c("B-A", "Z-A")),
                 "Unknown comparison")
    expect_error(deps_intersections(res, comparisons = "B-A"),
                 "At least two sets")
    expect_error(deps_intersections(res, alpha = 2), "between 0 and 1")
    expect_error(deps_intersections(res, lfc_thr = -1), "at least 0")
    expect_error(deps_intersections(res, split = NA), "TRUE or FALSE")
    expect_error(deps_intersections(list()), "process_proteomics")
})

test_that("a .nadia file gives the same intersections", {
    skip_if_not_installed("duckdb")
    res <- local_result()
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    expect_identical(deps_intersections(read_nadia(f), split = TRUE),
                     deps_intersections(res, split = TRUE))
})


# -----------------------------------------------------------------------------
# Geometry
# -----------------------------------------------------------------------------

test_that("lens areas and the distance for an overlap are inverse", {
    expect_equal(NADIA:::.venn_lens_area(1, 1, 2), 0)
    expect_equal(NADIA:::.venn_lens_area(2, 1, 0.5), pi)
    # Two unit circles at distance 1: 2*pi/3 - sqrt(3)/2.
    expect_equal(NADIA:::.venn_lens_area(1, 1, 1), 2 * pi / 3 - sqrt(3) / 2)
    d <- NADIA:::.venn_distance_for_overlap(2, 1.5, 3)
    expect_equal(NADIA:::.venn_lens_area(2, 1.5, d), 3, tolerance = 1e-10)
})

test_that("exact areas agree with a fine grid", {
    x <- c(0, 1.2, 0.5); y <- c(0, 0.3, 1); r <- c(1, 0.9, 0.8)
    areas <- NADIA:::.venn_exclusive_areas(x, y, r)
    g <- seq(-1.5, 2.5, length.out = 1601)
    cell <- (g[2] - g[1])^2
    px <- rep(g, times = length(g)); py <- rep(g, each = length(g))
    mask <- integer(length(px))
    for (i in 1:3) {
        inside <- (px - x[i])^2 + (py - y[i])^2 < r[i]^2
        mask[inside] <- mask[inside] + bitwShiftL(1L, i - 1L)
    }
    grid <- vapply(1:7, function(m) sum(mask == m) * cell, numeric(1))
    expect_equal(areas, grid, tolerance = 5e-3)
    expect_equal(sum(areas), sum(grid), tolerance = 1e-3)
})

test_that("the eigenvectors are those of NADIA IRIS, also when values repeat", {
    # Any eigenvectors of the repeated value 1 would do; only the same routine
    # gives the same ones. (Compared with a tolerance because R's parser does
    # not always round 17-digit literals to the nearest double.)
    e <- NADIA:::.venn_symmetric_eigen(matrix(c(2, 1, 1, 1, 2, 1, 1, 1, 2), 3))
    expect_equal(e$values, c(0.9999999999999999, 0.9999999999999988,
                                 3.9999999999999987), tolerance = 1e-14)
    expect_equal(c(t(e$vectors)), tolerance = 1e-14, c(
        -0.8161297827738474, 0.02447129616876062, 0.5773502691896257,
        0.38687212724124387, -0.7190247727516079, 0.5773502691896253,
        0.42925765553260353, 0.6945534765828466, 0.5773502691896262))
})

test_that("two sets, disjoint sets and empty sets are drawn exactly", {
    two <- regions_of(list(A = 1:30, B = 21:60))
    L <- NADIA:::.venn_layout(two$sizes, two$regions)
    expect_lt(L$diagError, 1e-9)
    expect_equal(L$circles$r, sqrt(c(30, 40) / pi))
    # The largest circle to the left, on the x axis.
    expect_lt(L$circles$x[2], L$circles$x[1])
    expect_identical(L$circles$y[2], 0)

    apart <- regions_of(list(A = 1:10, B = 11:30, C = 31:35))
    expect_lt(NADIA:::.venn_layout(apart$sizes, apart$regions)$diagError, 1e-9)

    holes <- regions_of(list(A = 1:10, B = character(0), C = 5:20))
    holes$sizes <- c(10L, 0L, 16L)
    L <- NADIA:::.venn_layout(holes$sizes, holes$regions)
    expect_true(is.na(L$circles$r[2]))
    expect_lt(L$diagError, 1e-9)
})

test_that("the layout is that of NADIA IRIS", {
    # DeepVenn's example 2 (three sets), and the three comparisons of nadia_dia.
    check <- function(sets, circles, diag_error, labels) {
        L <- NADIA:::.venn_layout(sets$sizes, sets$regions)
        scale <- max(circles[, 3], na.rm = TRUE)
        expect_lt(max(abs(as.matrix(L$circles) - circles)), 1e-6 * scale)
        expect_equal(L$diagError, diag_error, tolerance = 1e-6)
        lab <- NADIA:::.venn_labels(L$circles, sets$regions$mask)
        lab <- lab[match(labels[, 1], lab$mask), ]
        expect_lt(max(abs(cbind(lab$x, lab$y) - labels[, 2:3])), 1e-6 * scale)
        expect_true(all(lab$depth > 0))
    }
    sp <- function(s) strsplit(s, " ")[[1]]
    dv2 <- regions_of(list(
        A = sp("1007_s_at 1053_at 117_at 121_at 1255_g_at 1294_at"),
        B = sp("1255_g_at 1294_at 1316_at 1320_at 1405_i_at"),
        C = sp("1007_s_at 1405_i_at 1255_g_at 1431_at 1438_at 1487_at 1494_f_at")))
    check(dv2,
          rbind(c(0.659193871195, 0.620221735626, 1.38197659789),
                c(0.436793508809, -0.744266082751, 1.26156626101),
                c(-0.877018681602, 0, 1.49270533036)),
          0.0025641829894004764,
          rbind(c(2, 0.723575928551, -1.35109019423),
                c(4, -1.51252869778, 0.0747306391074),
                c(6, -0.35831682254, -0.903882729947),
                c(3, 1.05498529782, -0.221410958131),
                c(7, 0.108711937286, -0.062504069249),
                c(1, 1.01975117824, 1.16163760588),
                c(5, -0.246859894125, 0.827569692722)))

    ix <- NADIA:::.ix_build(local_result())
    dia <- regions_of(ix$sets)
    check(dia,
          rbind(c(2.25578089214, -2.60182205817, 12.5777586808),
                c(-0.911579068064, 0, 15.5229051354),
                c(-0.645296031242, 1.93578677083, 14.5818724439)),
          0.005037783375314861,
          rbind(c(2, -7.8772637777, -12.3010527326),
                c(3, 2.26154883662, -13.7706867725),
                c(1, 11.986996321, -9.62994641962),
                c(7, 1.19916867408, -1.27341953129),
                c(6, -10.0487140731, 7.77050105633),
                c(4, 1.97236436072, 15.7667084878)))
})

test_that("the layout is deterministic and reports regions it cannot draw", {
    sets <- regions_of(list(A = c(1:10, 31:35, 46:50), B = c(11:20, 31:35, 51:55),
                            C = c(21:30, 46:50, 51:55)))
    a <- NADIA:::.venn_layout(sets$sizes, sets$regions)
    b <- NADIA:::.venn_layout(sets$sizes, sets$regions)
    expect_identical(a, b)
    # Three equal sets with equal pairwise overlaps and nothing shared by all:
    # circles cannot avoid a common region, so the error is not zero.
    expect_gt(a$diagError, 0.01)
    # The objective is flat here, so the number of Nelder-Mead evaluations
    # depends on the platform's libm (633 on macOS arm64, 679 on x86_64).
    expect_gt(a$refined$evaluations, 0)

    # A region with one element among many cannot always get space.
    nested <- regions_of(list(A = 1:200, B = 150:350, C = c(1, 350, 400:500)))
    L <- NADIA:::.venn_layout(nested$sizes, nested$regions)
    expect_true(all(L$missing %in% nested$regions$mask))
})


# -----------------------------------------------------------------------------
# Venn diagram
# -----------------------------------------------------------------------------

series_named <- function(hc, name) {
    Filter(function(s) identical(s$name, name), hc$x$hc_opts$series)
}

test_that("the Venn draws one circle per set and a number per region", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    hc <- suppressMessages(deps_venn_highchart(res))
    o <- hc$x$hc_opts
    circles <- Filter(function(s) s$type == "polygon", o$series)
    expect_identical(vapply(circles, `[[`, "", "name"),
                     c("B-A (497)", "D-A (757)", "D-B (668)"))
    # 180 vertices, the first at angle 0: (x + r, y).
    L <- NADIA:::.venn_layout(lengths(deps_intersections(res)$sets),
                              deps_intersections(res)$regions)
    expect_length(circles[[1]]$data, 180)
    expect_equal(circles[[1]]$data[[1]],
                 c(L$circles$x[1] + L$circles$r[1], L$circles$y[1]))
    # Default palette, by position, and the fill with its opacity.
    cols <- grDevices::hcl.colors(3, "Dark 3")
    expect_identical(vapply(circles, `[[`, "", "lineColor"), toupper(cols))
    expect_identical(circles[[1]]$color, "rgba(225, 106, 134, 0.35)")
    expect_equal(attr(hc, "diagError"), L$diagError)

    # B-A only in D-B (4 proteins) has no room: no number, and a message.
    expect_message(deps_venn_highchart(res),
                   "No room .* B-A \u2229 D-B \\(4\\)")
    pts <- series_named(hc, "regions")[[1]]$data
    expect_identical(vapply(pts, function(p) p$custom$mask, 1L),
                     c(1L, 2L, 3L, 4L, 6L, 7L))
    expect_identical(pts[[1]]$custom$text, "14")
    expect_identical(pts[[1]]$custom$tooltip,
                     "<b>Only in: B-A</b><br/>Proteins: <b>14</b> (1.8%)")
    # Height: max(440, min(640, 360 + 22 * 3)).
    expect_identical(o$chart$height, 440)
})

test_that("numbers, names and legend follow their arguments", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    hc <- suppressMessages(deps_venn_highchart(
        res, comparisons = c("B-A", "D-A"), split = TRUE, numbers = "both",
        legend_set_sizes = FALSE, show_set_labels = TRUE,
        show_set_sizes = FALSE,
        set_label_own_color = FALSE, set_label_color = "black",
        palette = c("red", "blue", "darkgreen", "orange"), height = 500))
    o <- hc$x$hc_opts
    up <- "\u2191"
    circles <- Filter(function(s) s$type == "polygon", o$series)
    expect_identical(circles[[1]]$name, paste("B-A", up))
    expect_identical(circles[[2]]$lineColor, "#0000FF")
    pts <- series_named(hc, "regions")[[1]]$data
    expect_match(pts[[1]]$custom$text,
                 paste0("^[0-9,]+<br/><span style=\"font-size:0.8em;",
                        "font-weight:normal\">[0-9.]+%</span>$"))
    names_series <- series_named(hc, "sets")[[1]]
    expect_length(names_series$data, 4)
    expect_identical(names_series$data[[1]]$dataLabels$format, paste("B-A", up))
    expect_identical(names_series$data[[1]]$dataLabels$style$color, "black")
    expect_identical(o$chart$height, 500)
    expect_identical(o$legend$itemStyle$fontWeight, "normal")
})

test_that("percentages round half away from zero, as JavaScript", {
    expect_identical(NADIA:::.ix_percent(c(12.25, 0.15, 99.95, 1 / 3 * 100)),
                     c("12.3%", "0.1%", "100.0%", "33.3%"))
    expect_identical(NADIA:::.ix_count(c(5, 1234, 1234567)),
                     c("5", "1,234", "1,234,567"))
})

test_that("the Venn refuses more than six sets and warns from five", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    expect_message(deps_venn_highchart(res, split = TRUE), "6 sets")
    expect_error(deps_venn_highchart(res, fill_opacity = 2), "between 0 and 1")
    expect_error(deps_venn_highchart(res, number_color = "nocolour"),
                 "single colour")
    expect_error(deps_venn_highchart(res, refine = NA), "TRUE or FALSE")
})

test_that("a .nadia file draws the same Venn", {
    skip_if_not_installed("highcharter")
    skip_if_not_installed("duckdb")
    res <- local_result()
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    expect_identical(
        suppressMessages(deps_venn_highchart(read_nadia(f)))$x$hc_opts,
        suppressMessages(deps_venn_highchart(res))$x$hc_opts)
})


# -----------------------------------------------------------------------------
# UpSet chart
# -----------------------------------------------------------------------------

test_that("UpSet columns are the exclusive regions of ComplexHeatmap", {
    skip_if_not_installed("highcharter")
    skip_if_not_installed("ComplexHeatmap")
    res <- local_result()
    ix <- deps_intersections(res, split = TRUE)
    hc <- deps_upset_highchart(res, split = TRUE)
    bars <- hc$x$hc_opts$series[[1]]$data
    got <- vapply(bars, `[[`, 1, "y")
    m <- ComplexHeatmap::make_comb_mat(ix$sets, mode = "distinct")
    expect_identical(as.numeric(got),
                     as.numeric(sort(ComplexHeatmap::comb_size(m),
                                     decreasing = TRUE)))
    # Largest first; ties by the order of the sets.
    masks <- vapply(bars, function(p) p$custom$mask, 1L)
    ref <- ix$regions[order(-ix$regions$size,
                            NADIA:::.venn_popcount(ix$regions$mask)), ]
    expect_identical(sort(masks), sort(ref$mask))
})

test_that("the three orders and the column limits follow IRIS", {
    r <- data.frame(mask = 1:7, degree = c(1L, 1L, 2L, 1L, 2L, 2L, 3L),
                    size = c(14, 58, 54, 19, 4, 220, 425))
    cols <- function(...) NADIA:::.upset_columns(r, 3, ...)$columns$mask
    expect_identical(cols(order = "size"), c(7L, 6L, 2L, 3L, 4L, 1L, 5L))
    expect_identical(cols(order = "degree"), c(2L, 4L, 1L, 6L, 3L, 5L, 7L))
    expect_identical(cols(order = "sets"), c(1L, 2L, 4L, 3L, 5L, 6L, 7L))
    out <- NADIA:::.upset_columns(r, 3, order = "sets", min_size = 5,
                                  max_columns = 4)
    expect_identical(out$columns$mask, c(2L, 3L, 6L, 7L))
    expect_identical(c(out$hidden, out$small), c(3L, 1L))
    expect_identical(NADIA:::.upset_round_below(c(984)), 500)
    expect_identical(NADIA:::.upset_round_below(1), 1)
    expect_identical(NADIA:::.upset_round_below(23), 20)
})

test_that("the UpSet matrix, colours and set bars", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    hc <- deps_upset_highchart(res, split = TRUE, order = "sets",
                               show_set_sizes = TRUE)
    o <- hc$x$hc_opts
    expect_identical(vapply(o$series, `[[`, "", "name"),
                     c("Intersection size", "empty", "links", "members",
                       paste0("set-", 0:5), "set-sizes"))
    ix <- deps_intersections(res, split = TRUE)
    k <- length(o$series[[1]]$data)
    # n dots per column, filled or empty.
    expect_identical(length(o$series[[2]]$data) + length(o$series[[4]]$data),
                     6L * k)
    # Colour of a column: all up, all down, or mixed.
    col_of <- function(mask) {
        p <- Filter(function(p) p$custom$mask == mask, o$series[[1]]$data)
        p[[1]]$color
    }
    # Sets: B-A up 1, B-A down 2, D-A up 4, D-A down 8, D-B up 16, down 32.
    expect_identical(col_of(1L), "#457B9D")            # B-A up
    expect_identical(col_of(8L), "#E63946")            # D-A down
    expect_identical(col_of(2L + 8L), "#E63946")       # B-A down, D-A down
    expect_identical(col_of(1L + 4L + 16L), "#457B9D") # all up
    expect_identical(col_of(1L + 32L), "#8E6CB8")      # B-A up, D-B down
    up <- "\u2191"
    expect_identical(o$yAxis[[2]]$categories[[1]],
                     paste0("B-A ", up, " (",
                            sum(ix$membership[[paste("B-A", up)]]), ")"))
    expect_null(o$yAxis[[2]]$title$text)
    expect_true("title" %in% names(o$yAxis[[2]]))
    expect_identical(o$yAxis[[1]]$title$text, "Intersection size")
    expect_identical(o$xAxis[[2]]$left, "88%")
    expect_identical(o$xAxis[[1]]$width, "86%")
    # Matrix height: 6 sets of 26 px over 420.
    expect_identical(o$yAxis[[2]]$top, "62.9%")
    # Without split, one colour for every column.
    plain <- deps_upset_highchart(res, bar_color = "black",
                                  show_set_bars = FALSE)$x$hc_opts
    expect_identical(unique(vapply(plain$series[[1]]$data, `[[`, "",
                                   "color")), "black")
    expect_length(plain$series, 4)
})

test_that("hidden columns are reported, and a .nadia draws the same UpSet", {
    skip_if_not_installed("highcharter")
    res <- local_result()
    expect_message(deps_upset_highchart(res, min_size = 10),
                   "^1 column\\(s\\) not shown: 1 below `min_size`\\.")
    expect_message(deps_upset_highchart(res, max_columns = 3),
                   "4 beyond `max_columns`")
    expect_error(deps_upset_highchart(res, max_columns = 0), "at least 1")
    expect_error(deps_upset_highchart(res, order = "nope"))
    skip_if_not_installed("duckdb")
    f <- withr::local_tempfile(fileext = ".nadia")
    data(nadia_dia, package = "NADIA", envir = environment())
    suppressMessages(write_nadia(f, nadia_dia, res, verbose = FALSE))
    expect_identical(deps_upset_highchart(read_nadia(f))$x$hc_opts,
                     deps_upset_highchart(res)$x$hc_opts)
})
