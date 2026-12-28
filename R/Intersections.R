# =============================================================================
# The differential proteins shared by several comparisons
# =============================================================================
#
# Which proteins are differential in which comparisons: one set per
# comparison (or two, up and down), and the exclusive regions they form --
# "only in B-A and D-A, not in D-B". This is what the Venn diagram and the
# UpSet chart draw, and the lists a functional analysis of each region needs.
#
# The sets are compared through a bit mask per protein (bit i set when the
# protein is in set i + 1), so every count is exact. The definitions follow
# NADIA IRIS (`frontend/venn-core.js`), whose generated R code calls these
# functions.
#
# Copyright 2025 Sergio Ciordia
# License: GPL-3
# =============================================================================


# Separators of set names, written as escapes to keep the sources ASCII.
.IX_UP   <- "\u2191"
.IX_DOWN <- "\u2193"
.IX_AND  <- " \u2229 "


#' Classify the rows of the differential analysis
#'
#' With neither `alpha` nor `lfc_thr`, the `Change` the analysis stored. With
#' either, the rows are classified again, as NADIA IRIS does: significant when
#' `p <= alpha`, `|logFC| >= lfc_thr` and `logFC != 0`, Up or Down by the sign;
#' a row whose p-value or logFC is not finite keeps its `Change`. The one not
#' given takes the analysis' value (`alpha`, `logFC_threshold`), or 0.05 and 0.
#'
#' @param de Rows of `DEPs_results`.
#' @param parameters The `parameters` of the analysis.
#' @return A character vector of `"Up"`, `"Down"` and `"No Change"`.
#' @keywords internal
#' @noRd
.ix_classify <- function(de, p_col, alpha, lfc_thr, parameters) {
  stored <- as.character(de$Change)
  stored[is.na(stored) | !stored %in% c("Up", "Down")] <- "No Change"
  if (is.null(alpha) && is.null(lfc_thr)) return(stored)

  alpha   <- alpha   %||% parameters$alpha           %||% 0.05
  lfc_thr <- lfc_thr %||% parameters$logFC_threshold %||% 0
  p  <- de[[p_col]]
  fc <- de$logFC
  ok <- is.finite(p) & is.finite(fc)
  significant <- ok & p <= alpha & abs(fc) >= lfc_thr & fc != 0
  out <- stored
  out[ok] <- "No Change"
  out[significant & fc > 0] <- "Up"
  out[significant & fc < 0] <- "Down"
  out
}

#' Check a single number argument
#' @keywords internal
#' @noRd
.ix_check_number <- function(value, name, upper = Inf) {
  if (is.null(value)) return(invisible(NULL))
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || value > upper) {
    stop("`", name, "` must be a single number",
         if (is.finite(upper)) paste0(" between 0 and ", upper)
         else " of at least 0", ".", call. = FALSE)
  }
  invisible(NULL)
}

#' Sets and exclusive regions of the differential proteins
#'
#' The shared engine of [deps_intersections()], [deps_venn_highchart()] and
#' [deps_upset_highchart()].
#'
#' @return A list: `de` (the rows used, with their class in `Class`),
#'   `comparisons`, `sets` (a named list of identifiers, in byte order),
#'   `set_info` (a data frame with `name`, `comparison` and `direction`),
#'   `regions` (a data frame with `mask`, `sets`, `degree`, `size`, and the
#'   list column `ids`), `total` and `parameters`.
#' @keywords internal
#' @noRd
.ix_build <- function(x, comparisons = NULL, split = FALSE,
                      p_col = c("adj.P.Val", "P.Value"), alpha = NULL,
                      lfc_thr = NULL) {
  p_col <- match.arg(p_col)
  if (!is.logical(split) || length(split) != 1L || is.na(split)) {
    stop("`split` must be TRUE or FALSE.", call. = FALSE)
  }
  .ix_check_number(alpha, "alpha", upper = 1)
  .ix_check_number(lfc_thr, "lfc_thr")

  res <- .as_result(x)
  de  <- res$DEPs_results
  de$Protein.IDs <- as.character(de$Protein.IDs)
  de$Comparison  <- as.character(de$Comparison)
  de <- de[!is.na(de$Protein.IDs) & nzchar(de$Protein.IDs) &
             !is.na(de$Comparison) & nzchar(de$Comparison), , drop = FALSE]

  # The comparisons of the analysis, in its order.
  present  <- unique(de$Comparison)
  analysis <- intersect(as.character(res$comparisons), present)
  available <- c(analysis, sort(setdiff(present, analysis), method = "radix"))
  if (is.null(comparisons)) {
    comparisons <- available
  } else {
    comparisons <- unique(as.character(comparisons))
    unknown <- setdiff(comparisons, available)
    if (length(unknown) > 0) {
      stop("Unknown comparison(s): ", paste(unknown, collapse = ", "),
           ". The analysis has: ", paste(available, collapse = ", "), ".",
           call. = FALSE)
    }
  }

  n_sets <- length(comparisons) * (if (split) 2L else 1L)
  if (n_sets < 2L) {
    stop("At least two sets are needed: give two or more comparisons, or ",
         "split one by direction (`split = TRUE`).", call. = FALSE)
  }
  if (n_sets > 30L) {
    stop("At most 30 sets can be compared; ", n_sets, " were asked for.",
         call. = FALSE)
  }

  de <- de[de$Comparison %in% comparisons, , drop = FALSE]
  de$Class <- .ix_classify(de, p_col, alpha, lfc_thr, res$parameters)

  # Sets, in the order of the comparisons (up before down).
  set_info <- if (split) {
    data.frame(comparison = rep(comparisons, each = 2L),
               direction  = rep(c("Up", "Down"), length(comparisons)),
               stringsAsFactors = FALSE)
  } else {
    data.frame(comparison = comparisons, direction = NA_character_,
               stringsAsFactors = FALSE)
  }
  set_info$name <- if (split) {
    paste(set_info$comparison,
          ifelse(set_info$direction == "Up", .IX_UP, .IX_DOWN))
  } else {
    set_info$comparison
  }
  sets <- lapply(seq_len(nrow(set_info)), function(i) {
    keep <- de$Comparison == set_info$comparison[i] &
      (if (split) de$Class == set_info$direction[i]
       else de$Class %in% c("Up", "Down"))
    sort(unique(de$Protein.IDs[keep]), method = "radix")
  })
  names(sets) <- set_info$name

  # One mask per protein; each mask present is an exclusive region.
  ids <- sort(unique(unlist(sets, use.names = FALSE)), method = "radix")
  mask <- integer(length(ids))
  for (i in seq_along(sets)) {
    hit <- match(sets[[i]], ids)
    mask[hit] <- mask[hit] + bitwShiftL(1L, i - 1L)
  }
  by_mask <- split(ids, mask)
  region_masks <- as.integer(names(by_mask))
  o <- order(region_masks)
  region_masks <- region_masks[o]
  by_mask <- unname(by_mask[o])
  set_bits <- bitwShiftL(1L, seq_along(sets) - 1L)
  region_names <- vapply(region_masks, function(m) {
    paste(names(sets)[bitwAnd(m, set_bits) != 0L], collapse = .IX_AND)
  }, character(1))
  regions <- data.frame(mask   = region_masks,
                        sets   = region_names,
                        degree = .venn_popcount(region_masks),
                        size   = lengths(by_mask),
                        stringsAsFactors = FALSE)
  regions$ids <- by_mask

  reclassified <- !(is.null(alpha) && is.null(lfc_thr))
  list(
    de          = de,
    comparisons = comparisons,
    sets        = sets,
    set_info    = set_info,
    regions     = regions,
    total       = length(ids),
    parameters  = list(
      comparisons = comparisons,
      split       = split,
      p_col       = if (reclassified) p_col else NULL,
      alpha       = if (reclassified)
        alpha %||% res$parameters$alpha %||% 0.05 else NULL,
      lfc_thr     = if (reclassified)
        lfc_thr %||% res$parameters$logFC_threshold %||% 0 else NULL))
}


#' Differential proteins shared by several comparisons
#'
#' Forms one set of differential proteins per comparison (or two, up and down)
#' and the exclusive regions they make: each protein falls in exactly one
#' region, the one of all the sets it belongs to and none other ("only in B-A
#' and D-A"). These are the counts [deps_venn_highchart()] and
#' [deps_upset_highchart()] draw, and the lists of proteins behind them, ready
#' for a functional analysis of each region.
#'
#' @param x The result of [process_proteomics()], or a `.nadia` file read with
#'   [read_nadia()].
#' @param comparisons Comparisons to compare, in the order their sets take;
#'   `NULL` for all of them, in the order of the analysis.
#' @param split `FALSE` for one set per comparison, its Up and Down proteins
#'   together; `TRUE` for two, the comparison's name followed by a space and
#'   an up arrow (Up proteins) or a down arrow (Down proteins).
#' @param p_col,alpha,lfc_thr How a protein is called differential. With
#'   `alpha` and `lfc_thr` both `NULL` (the default), the `Change` of the
#'   analysis is used as it is. Giving either classifies the proteins again:
#'   Up or Down when `p_col <= alpha` and `|logFC| >= lfc_thr`. The one not
#'   given takes the analysis' value.
#'
#' @return A list:
#'   * `sets`: the proteins (`Protein.IDs`) of each set, named after it;
#'   * `regions`: a data frame of the exclusive regions with any protein, by
#'     `mask` (bit i set for the set i + 1), with their `sets` (the names
#'     joined by the intersection sign), `degree` (number of sets) and `size`;
#'   * `membership`: one row per protein of any set, in the order of the
#'     regions, with `Protein.IDs`, `Gene.Names`, `Sets` (the names of its
#'     sets joined by `" & "`), a logical column per set and, per comparison,
#'     `logFC_<comparison>`, `P.Value_<comparison>`, `adj.P.Val_<comparison>`
#'     and `Change_<comparison>`, the class used;
#'   * `parameters`: `comparisons` and `split`, and the `p_col`, `alpha` and
#'     `lfc_thr` used (`NULL` when `Change` was used).
#'
#' @details
#' At least two and at most 30 sets can be compared. The counts are exact;
#' they match `ComplexHeatmap::make_comb_mat(sets, mode = "distinct")`.
#' Proteins are listed in byte order, so the result does not depend on the
#' locale.
#'
#' @seealso [deps_venn_highchart()] and [deps_upset_highchart()] draw these
#'   sets.
#' @export
#'
#' @examples
#' data(nadia_dia)
#' res <- process_proteomics(nadia_dia, verbose = FALSE)
#'
#' ix <- deps_intersections(res)
#' ix$regions
#'
#' # The proteins differential in all three comparisons
#' in_all <- rowSums(ix$membership[names(ix$sets)]) == length(ix$sets)
#' head(ix$membership[in_all, c("Protein.IDs", "Gene.Names")])
#'
#' # Up and down apart, with a stricter threshold
#' deps_intersections(res, comparisons = c("B-A", "D-A"), split = TRUE,
#'                    alpha = 0.01, lfc_thr = 1)$regions
deps_intersections <- function(x, comparisons = NULL, split = FALSE,
                               p_col = c("adj.P.Val", "P.Value"),
                               alpha = NULL, lfc_thr = NULL) {
  ix <- .ix_build(x, comparisons = comparisons, split = split,
                  p_col = p_col, alpha = alpha, lfc_thr = lfc_thr)
  de <- ix$de

  # Membership: the proteins of every region, region by region.
  ids  <- unlist(ix$regions$ids, use.names = FALSE)
  rmsk <- rep(ix$regions$mask, ix$regions$size)
  set_bits <- bitwShiftL(1L, seq_along(ix$sets) - 1L)
  membership <- data.frame(
    Protein.IDs = ids,
    Gene.Names  = as.character(de$Gene.Names)[match(ids, de$Protein.IDs)],
    Sets        = rep(gsub(.IX_AND, " & ", ix$regions$sets, fixed = TRUE),
                      ix$regions$size),
    stringsAsFactors = FALSE, check.names = FALSE)
  for (i in seq_along(ix$sets)) {
    membership[[names(ix$sets)[i]]] <- bitwAnd(rmsk, set_bits[i]) != 0L
  }
  for (cmp in ix$comparisons) {
    rows <- de[de$Comparison == cmp, , drop = FALSE]
    hit  <- match(ids, rows$Protein.IDs)
    membership[[paste0("logFC_", cmp)]]     <- rows$logFC[hit]
    membership[[paste0("P.Value_", cmp)]]   <- rows$P.Value[hit]
    membership[[paste0("adj.P.Val_", cmp)]] <- rows$adj.P.Val[hit]
    membership[[paste0("Change_", cmp)]]    <- rows$Class[hit]
  }
  rownames(membership) <- NULL

  regions <- ix$regions[, c("mask", "sets", "degree", "size")]
  rownames(regions) <- NULL
  list(sets = ix$sets, regions = regions, membership = membership,
       parameters = ix$parameters)
}
