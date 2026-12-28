# =============================================================================
# Area-proportional Venn diagrams: the geometry
# =============================================================================
#
# Circles whose areas are the sizes of their sets, placed so that the areas
# they share match the sizes of the intersections as closely as circles allow.
#
# The method is that of DeepVenn (Hulsen, 2022): a target distance for every
# pair of circles, the one at which their lens has the area of the pair's
# intersection (BioVenn, Hulsen et al., 2008), and gradient descent on the
# centres from two deterministic starts. The layout is then refined against
# every exclusive region, with exact areas, by Nelder-Mead, and its error is
# reported as eulerr's diagError (Wilkinson, 2012).
#
# Everything here follows `frontend/venn-core.js` of NADIA IRIS step by step,
# constants included, so that the R code IRIS generates draws the same
# diagram: change one and the two no longer agree. Nothing is random.
#
# Conventions: a mask is an integer whose bit i (from 0) says that set i + 1
# is present; vectors of areas or counts are indexed by mask (element m is mask
# m, mask 0 is never stored). A layout is a flat vector x1, y1, x2, y2, ...,
# the order in which the optimisers move the coordinates.
#
# Copyright 2025 Sergio Ciordia
# License: GPL-3
# =============================================================================


# =============================================================================
# Masks
# =============================================================================

# Results that depend only on the number of sets, computed once.
.venn_pairs_cache <- new.env(parent = emptyenv())

#' Number of sets in each mask
#' @param mask Integer (or whole-number double) masks.
#' @return Integer vector.
#' @keywords internal
#' @noRd
.venn_popcount <- function(mask) {
  mask <- as.integer(mask)
  out <- integer(length(mask))
  for (b in 0:30) out <- out + (bitwAnd(mask, bitwShiftL(1L, b)) != 0L)
  out
}

#' The 1-based sets in each mask of `n` sets
#' @param n Number of sets.
#' @return A list, element m holding the sets of mask m.
#' @keywords internal
#' @noRd
.venn_mask_sets <- function(n) {
  key <- paste0("sets", n)
  if (is.null(.venn_pairs_cache[[key]])) {
    bits <- bitwShiftL(1L, seq_len(n) - 1L)
    .venn_pairs_cache[[key]] <-
      lapply(seq_len(2^n - 1), function(m) which(bitwAnd(m, bits) != 0L))
  }
  .venn_pairs_cache[[key]]
}


# =============================================================================
# Geometry of circles
# =============================================================================

#' The length of (a, b), computed as JavaScript's Math.hypot()
#'
#' V8 scales by the larger magnitude before squaring, so its result can differ
#' from `sqrt(a^2 + b^2)` in the last bit; Nelder-Mead can amplify such a
#' difference into another layout, so the same arithmetic is used here.
#' @keywords internal
#' @noRd
.venn_hypot <- function(a, b) {
  a <- abs(a)
  b <- abs(b)
  m <- pmax(a, b)
  out <- sqrt((a / m)^2 + (b / m)^2) * m
  out[m == 0] <- 0
  out
}


#' Area of the lens of two circles at distance d
#' @keywords internal
#' @noRd
.venn_lens_area <- function(r1, r2, d) {
  if (d >= r1 + r2) return(0)
  if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  clamp <- function(v) min(1, max(-1, v))
  a <- r1 * r1 * acos(clamp((d * d + r1 * r1 - r2 * r2) / (2 * d * r1))) +
    r2 * r2 * acos(clamp((d * d + r2 * r2 - r1 * r1) / (2 * d * r2)))
  b <- 0.5 * sqrt(max(0, (-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) *
                        (d + r1 + r2)))
  a - b
}

#' Distance at which the lens of two circles has a given area
#'
#' Bisection: the area decreases from |r1 - r2| to r1 + r2.
#' @keywords internal
#' @noRd
.venn_distance_for_overlap <- function(r1, r2, overlap) {
  lo <- abs(r1 - r2)
  hi <- r1 + r2
  if (overlap <= 0) return(hi)
  if (overlap >= pi * min(r1, r2)^2) return(lo)
  i <- 0L
  while (i < 200L && hi - lo > 1e-13 * (r1 + r2)) {
    mid <- (lo + hi) / 2
    if (.venn_lens_area(r1, r2, mid) > overlap) lo <- mid else hi <- mid
    i <- i + 1L
  }
  (lo + hi) / 2
}

# The pairs i < j of k circles, in the order of two nested loops on i and j.
.venn_pairs <- function(k) {
  key <- as.character(k)
  if (is.null(.venn_pairs_cache[[key]])) {
    .venn_pairs_cache[[key]] <- if (k < 2) matrix(integer(0), 2, 0) else
      utils::combn(k, 2)
  }
  .venn_pairs_cache[[key]]
}

#' Exact area of the intersection of several circles
#'
#' The region is convex. Its vertices are the crossings of two circles that lie
#' inside all the others; between two consecutive vertices (counterclockwise)
#' the border is the arc of a circle through both whose midpoint is inside all
#' the circles. The area is the polygon of the vertices plus the circular
#' segment of each arc.
#'
#' @param x,y,r Centres and radii of the circles.
#' @return The area.
#' @keywords internal
#' @noRd
.venn_intersection_area <- function(x, y, r) {
  k <- length(r)
  if (k == 1L) return(pi * r^2)
  tol <- 1e-10 * max(r)

  # Crossings of every pair, two per pair, in the order the loops meet them.
  P  <- .venn_pairs(k)
  i  <- P[1, ]
  j  <- P[2, ]
  dx <- x[j] - x[i]
  dy <- y[j] - y[i]
  d  <- .venn_hypot(dx, dy)
  ok <- !(d == 0 | d > r[i] + r[j] | d < abs(r[i] - r[j]))
  if (any(ok)) {
    i <- i[ok]; j <- j[ok]; dx <- dx[ok]; dy <- dy[ok]; d <- d[ok]
    along <- (r[i]^2 - r[j]^2 + d * d) / (2 * d)
    h  <- sqrt(pmax(0, r[i]^2 - along^2))
    px <- x[i] + along * dx / d
    py <- y[i] + along * dy / d
    X  <- c(rbind(px - h * dy / d, px + h * dy / d))
    Y  <- c(rbind(py + h * dx / d, py - h * dx / d))
    pa <- rep(i, each = 2L)
    pb <- rep(j, each = 2L)
  } else {
    X <- Y <- numeric(0)
    pa <- pb <- integer(0)
  }

  # Which crossings lie inside every circle.
  inside_all <- if (length(X)) {
    dist <- .venn_hypot(outer(X, x, "-"), outer(Y, y, "-"))
    rowSums(dist <= rep(r, each = length(X)) + tol) == k
  } else logical(0)

  near <- if (length(X) > 1) {
    dd <- .venn_hypot(outer(X, X, "-"), outer(Y, Y, "-")) <= tol
    diag(dd) <- FALSE
    dd
  } else matrix(FALSE, length(X), length(X))

  if (!any(near)) {
    keep <- which(inside_all)
    vx <- X[keep]; vy <- Y[keep]
    parents <- Map(c, pa[keep], pb[keep])
  } else {
    # Three circles through the same point: one vertex, with every parent.
    vx <- vy <- numeric(0)
    parents <- list()
    for (p in seq_along(X)) {
      same <- if (length(vx)) which(.venn_hypot(vx - X[p], vy - Y[p]) <= tol)
              else integer(0)
      if (inside_all[p] && !length(same)) {
        vx <- c(vx, X[p]); vy <- c(vy, Y[p])
        parents[[length(parents) + 1L]] <- c(pa[p], pb[p])
      } else if (length(same)) {
        s <- same[1]
        parents[[s]] <- c(parents[[s]], setdiff(c(pa[p], pb[p]), parents[[s]]))
      }
    }
  }

  if (length(vx) < 2L) {
    # No border crossings: the smallest circle is either inside all the others
    # or the intersection is empty.
    s <- which.min(r)
    inside <- .venn_hypot(x - x[s], y - y[s]) + r[s] <= r + tol
    return(if (all(inside)) pi * r[s]^2 else 0)
  }

  cx <- sum(vx) / length(vx)
  cy <- sum(vy) / length(vy)
  o  <- order(atan2(vy - cy, vx - cx))
  vx <- vx[o]; vy <- vy[o]; parents <- parents[o]
  nv <- length(vx)
  nxt <- c(seq_len(nv)[-1], 1L)
  polygon <- sum(vx * vy[nxt] - vx[nxt] * vy)

  segments <- 0
  for (a in seq_len(nv)) {
    b <- nxt[a]
    best <- NA_real_
    for (kk in parents[[a]]) {
      if (!kk %in% parents[[b]]) next
      from  <- atan2(vy[a] - y[kk], vx[a] - x[kk])
      theta <- atan2(vy[b] - y[kk], vx[b] - x[kk]) - from
      while (theta <= 0) theta <- theta + 2 * pi
      mx <- x[kk] + r[kk] * cos(from + theta / 2)
      my <- y[kk] + r[kk] * sin(from + theta / 2)
      if (!all(.venn_hypot(mx - x, my - y) <= r + tol * 10)) next
      area <- 0.5 * r[kk]^2 * (theta - sin(theta))
      if (is.na(best) || area < best) best <- area
    }
    if (!is.na(best)) segments <- segments + best
  }
  polygon / 2 + segments
}

#' Exact area of every exclusive region
#'
#' From the intersections of every subset of circles, by inclusion-exclusion.
#'
#' @param x,y,r Centres and radii; `r` is `NA` or 0 for an empty set.
#' @return Areas indexed by mask (length `2^n - 1`).
#' @keywords internal
#' @noRd
.venn_exclusive_areas <- function(x, y, r) {
  n <- length(r)
  size <- 2^n
  sets <- .venn_mask_sets(n)
  areas <- numeric(size - 1)
  absent <- is.na(r) | r == 0
  for (mask in seq_len(size - 1)) {
    s <- sets[[mask]]
    # Empty if the intersection without one of its circles is already empty
    # (smaller masks come first, so those are known).
    if (length(s) > 1L) {
      sub <- mask - bitwShiftL(1L, s - 1L)
      if (any(areas[sub] <= 0)) next
    }
    areas[mask] <- if (any(absent[s])) 0 else
      .venn_intersection_area(x[s], y[s], r[s])
  }
  # Superset Moebius transform: exclusive(m) = sum over s >= m of
  # (-1)^|s \ m| I(s).
  masks <- seq_len(size - 1)
  for (b in seq_len(n) - 1L) {
    bit <- bitwShiftL(1L, b)
    m <- masks[bitwAnd(masks, bit) == 0L]
    areas[m] <- areas[m] - areas[m + bit]
  }
  small <- abs(areas) < 1e-9 * size
  areas[small] <- pmax(0, areas[small])
  areas
}

#' eulerr's diagError and the error of every region
#'
#' For every region, the difference between its share of the drawn area and
#' its share of the elements; diagError is the largest (Wilkinson, 2012).
#'
#' @param areas,counts Indexed by mask.
#' @return A list with `diagError` and `regionError`.
#' @keywords internal
#' @noRd
.venn_diag_error <- function(areas, counts) {
  a <- pmax(0, areas)
  drawn <- sum(a)
  total <- sum(counts)
  e <- abs((if (drawn) a / drawn else 0) - (if (total) counts / total else 0))
  list(diagError = max(0, e), regionError = e)
}


# =============================================================================
# Layout
# =============================================================================

#' Target of each pair of circles
#'
#' An exact distance, or a bound when the sets do not overlap (at least
#' r1 + r2) or one holds the other (at most |r1 - r2|).
#' @return A data frame with `i`, `j`, `kind` and `target`.
#' @keywords internal
#' @noRd
.venn_pair_targets <- function(radii, overlaps, sizes) {
  P <- .venn_pairs(length(radii))
  i <- P[1, ]
  j <- P[2, ]
  o <- overlaps[cbind(i, j)]
  kind <- ifelse(o <= 0, "apart",
                 ifelse(o >= pmin(sizes[i], sizes[j]), "inside", "exact"))
  target <- vapply(seq_along(i), function(p) {
    switch(kind[p],
      apart  = radii[i[p]] + radii[j[p]],
      inside = abs(radii[i[p]] - radii[j[p]]),
      exact  = .venn_distance_for_overlap(radii[i[p]], radii[j[p]], o[p]))
  }, numeric(1))
  data.frame(i = i, j = j, kind = kind, target = target,
             stringsAsFactors = FALSE)
}

#' Loss of a layout against the pair targets, and its gradient
#' @keywords internal
#' @noRd
.venn_pair_loss <- function(xy, pairs, gradient = FALSE) {
  i <- pairs$i
  j <- pairs$j
  dx <- xy[2 * i - 1] - xy[2 * j - 1]
  dy <- xy[2 * i] - xy[2 * j]
  d <- .venn_hypot(dx, dy)
  # Same centre: a fixed direction, so that the result stays deterministic.
  same <- d < 1e-12
  dx[same] <- 1
  dy[same] <- 0
  d[same] <- 1e-12
  e <- d - pairs$target
  e[pairs$kind == "apart"]  <- pmin(0, e[pairs$kind == "apart"])
  e[pairs$kind == "inside"] <- pmax(0, e[pairs$kind == "inside"])
  loss <- sum(e * e)
  if (!gradient) return(loss)
  g <- numeric(length(xy))
  gx <- 2 * e / d * dx
  gy <- 2 * e / d * dy
  for (p in which(e != 0)) {
    g[2 * i[p] - 1] <- g[2 * i[p] - 1] + gx[p]
    g[2 * i[p]]     <- g[2 * i[p]] + gy[p]
    g[2 * j[p] - 1] <- g[2 * j[p] - 1] - gx[p]
    g[2 * j[p]]     <- g[2 * j[p]] - gy[p]
  }
  list(loss = loss, gradient = g)
}

#' Gradient descent with an adaptive step
#'
#' Longer after each improvement, halved when the loss would grow.
#' @return A list with the layout `xy`, its `loss` and the `iterations`.
#' @keywords internal
#' @noRd
.venn_descend <- function(xy, pairs, scale) {
  cur <- .venn_pair_loss(xy, pairs, gradient = TRUE)
  loss <- cur$loss
  gradient <- cur$gradient
  step <- 0.1
  iterations <- 0L
  while (iterations < 5000L && loss > 1e-20 * scale * scale) {
    improved <- FALSE
    for (tries in seq_len(60)) {
      trial <- xy - step * gradient
      nxt <- .venn_pair_loss(trial, pairs)
      if (nxt < loss) {
        gain <- loss - nxt
        xy <- trial
        cur <- .venn_pair_loss(xy, pairs, gradient = TRUE)
        loss <- cur$loss
        gradient <- cur$gradient
        step <- step * 1.5
        improved <- gain > 1e-15 * (loss + scale * scale * 1e-12)
        break
      }
      step <- step / 2
    }
    iterations <- iterations + 1L
    if (!improved) break
  }
  list(xy = xy, loss = loss, iterations = iterations)
}

#' DeepVenn's start: the circles evenly around a ring
#'
#' The largest circle first, then each time the closest one (by target
#' distance) to the previous one.
#' @keywords internal
#' @noRd
.venn_ring_start <- function(radii, pairs) {
  n <- length(radii)
  tg <- matrix(0, n, n)
  tg[cbind(pairs$i, pairs$j)] <- pairs$target
  tg[cbind(pairs$j, pairs$i)] <- pairs$target
  ord <- which.max(radii)
  while (length(ord) < n) {
    last <- ord[length(ord)]
    best <- -1L
    for (k in seq_len(n)) {
      if (k %in% ord) next
      if (best < 0 || tg[last, k] < tg[last, best]) best <- k
    }
    ord <- c(ord, best)
  }
  spacing <- 0
  for (k in seq_len(n)[-1]) spacing <- spacing + tg[ord[k - 1], ord[k]]
  spacing <- spacing / max(1, n - 1)
  ring <- if (n > 1) spacing / (2 * sin(pi / n)) else 0
  xy <- numeric(2 * n)
  k <- seq_len(n) - 1
  xy[2 * ord - 1] <- ring * cos(2 * pi * k / n)
  xy[2 * ord]     <- ring * sin(2 * pi * k / n)
  xy
}

#' Eigenvalues and eigenvectors of a symmetric matrix
#'
#' Householder tridiagonalisation and implicit QL, as EISPACK's tred2 and tql2
#' (through JAMA), unsorted. It is the routine NADIA IRIS uses, ported rather
#' than replaced by [eigen()]: when eigenvalues repeat, the eigenvectors are
#' not unique, and only the same routine gives the same ones.
#'
#' @param A A symmetric matrix.
#' @return A list with `values` and `vectors` (one per column).
#' @keywords internal
#' @noRd
.venn_symmetric_eigen <- function(A) {
  n <- nrow(A)
  V <- A
  d <- numeric(n)
  e <- numeric(n)
  # R indices are the JavaScript ones plus 1.
  for (j in 1:n) d[j] <- V[n, j]
  if (n > 1) for (i in n:2) {
    scale <- 0
    h <- 0
    for (k in seq_len(i - 1)) scale <- scale + abs(d[k])
    if (scale == 0) {
      e[i] <- d[i - 1]
      for (j in seq_len(i - 1)) {
        d[j] <- V[i - 1, j]
        V[i, j] <- 0
        V[j, i] <- 0
      }
    } else {
      for (k in seq_len(i - 1)) {
        d[k] <- d[k] / scale
        h <- h + d[k] * d[k]
      }
      f <- d[i - 1]
      g <- sqrt(h)
      if (f > 0) g <- -g
      e[i] <- scale * g
      h <- h - f * g
      d[i - 1] <- f - g
      for (j in seq_len(i - 1)) e[j] <- 0
      for (j in seq_len(i - 1)) {
        f <- d[j]
        V[j, i] <- f
        g <- e[j] + V[j, j] * f
        if (j + 1 <= i - 1) for (k in (j + 1):(i - 1)) {
          g <- g + V[k, j] * d[k]
          e[k] <- e[k] + V[k, j] * f
        }
        e[j] <- g
      }
      f <- 0
      for (j in seq_len(i - 1)) {
        e[j] <- e[j] / h
        f <- f + e[j] * d[j]
      }
      hh <- f / (h + h)
      for (j in seq_len(i - 1)) e[j] <- e[j] - hh * d[j]
      for (j in seq_len(i - 1)) {
        f <- d[j]
        g <- e[j]
        for (k in j:(i - 1)) V[k, j] <- V[k, j] - (f * e[k] + g * d[k])
        d[j] <- V[i - 1, j]
        V[i, j] <- 0
      }
    }
    d[i] <- h
  }
  if (n > 1) for (i in 1:(n - 1)) {
    V[n, i] <- V[i, i]
    V[i, i] <- 1
    h <- d[i + 1]
    if (h != 0) {
      for (k in 1:i) d[k] <- V[k, i + 1] / h
      for (j in 1:i) {
        g <- 0
        for (k in 1:i) g <- g + V[k, i + 1] * V[k, j]
        for (k in 1:i) V[k, j] <- V[k, j] - g * d[k]
      }
    }
    for (k in 1:i) V[k, i + 1] <- 0
  }
  for (j in 1:n) {
    d[j] <- V[n, j]
    V[n, j] <- 0
  }
  V[n, n] <- 1
  e[1] <- 0
  if (n > 1) for (i in 2:n) e[i - 1] <- e[i]
  e[n] <- 0

  hypot <- .venn_hypot
  f <- 0
  tst1 <- 0
  eps <- 2^-52
  for (l in 1:n) {
    tst1 <- max(tst1, abs(d[l]) + abs(e[l]))
    m <- l
    while (m <= n && abs(e[m]) > eps * tst1) m <- m + 1
    if (m > l) {
      repeat {
        g <- d[l]
        p <- (d[l + 1] - g) / (2 * e[l])
        r <- hypot(p, 1)
        if (p < 0) r <- -r
        d[l] <- e[l] / (p + r)
        d[l + 1] <- e[l] * (p + r)
        dl1 <- d[l + 1]
        h <- g - d[l]
        if (l + 2 <= n) for (i in (l + 2):n) d[i] <- d[i] - h
        f <- f + h
        p <- d[m]
        c <- 1
        c2 <- c
        c3 <- c
        el1 <- e[l + 1]
        s <- 0
        s2 <- 0
        for (i in (m - 1):l) {
          c3 <- c2
          c2 <- c
          s2 <- s
          g <- c * e[i]
          h <- c * p
          r <- hypot(p, e[i])
          e[i + 1] <- s * r
          s <- e[i] / r
          c <- p / r
          p <- c * d[i] - s * g
          d[i + 1] <- h + s * (c * g + s * d[i])
          hv <- V[, i + 1]
          V[, i + 1] <- s * V[, i] + c * hv
          V[, i] <- c * V[, i] - s * hv
        }
        p <- (-s * s2 * c3 * el1 * e[l]) / dl1
        e[l] <- s * p
        d[l] <- c * p
        if (!(abs(e[l]) > eps * tst1)) break
      }
    }
    d[l] <- d[l] + f
    e[l] <- 0
  }
  list(values = d, vectors = V)
}

#' Classical scaling of the target distances: the second start
#'
#' The sign of each eigenvector is fixed (its component of largest absolute
#' value is positive, the first one on ties), so that R and NADIA IRIS start
#' from the same point.
#' @keywords internal
#' @noRd
.venn_scaling_start <- function(n, pairs) {
  d2 <- matrix(0, n, n)
  d2[cbind(pairs$i, pairs$j)] <- pairs$target^2
  d2[cbind(pairs$j, pairs$i)] <- pairs$target^2
  row_mean <- numeric(n)
  mean_all <- 0
  for (i in 1:n) {
    for (j in 1:n) row_mean[i] <- row_mean[i] + d2[i, j] / n
    mean_all <- mean_all + row_mean[i] / n
  }
  B <- -0.5 * (d2 - outer(row_mean, row_mean, "+") + mean_all)
  eig <- .venn_symmetric_eigen(B)
  ord <- order(eig$values, decreasing = TRUE, method = "radix")
  xy <- numeric(2 * n)
  for (axis in 1:2) {
    k <- ord[axis]
    s <- sqrt(max(0, eig$values[k]))
    v <- eig$vectors[, k]
    largest <- which.max(abs(v))
    sgn <- if (v[largest] < 0) -1 else 1
    xy[seq(axis, by = 2, length.out = n)] <- sgn * v * s
  }
  xy
}

#' Error of a layout against the counts, with exact areas
#'
#' `"shares"`, the sum of squared differences between each region's share of
#' the drawn area and its share of the elements (smooth, for the search), or
#' `"max"`, the largest of those differences (the diagError shown).
#' @keywords internal
#' @noRd
.venn_region_loss <- function(xy, radii, counts, objective) {
  m <- length(radii)
  areas <- pmax(0, .venn_exclusive_areas(xy[2 * seq_len(m) - 1],
                                         xy[2 * seq_len(m)], radii))
  e <- areas / sum(areas) - counts / sum(counts)
  if (objective == "max") max(0, abs(e)) else sum(e * e)
}

#' Nelder-Mead, as NADIA IRIS runs it
#'
#' Reflection -1, expansion -2, contraction 1/2 and shrinkage 1/2, from a
#' simplex of the start and one step along each coordinate. Stops when the
#' values of the simplex differ by at most `ftol`, its vertices lie within
#' `xtol` of the best one, or after `max_evaluations`. Not [stats::optim()],
#' whose simplex and stopping rules are different.
#' @keywords internal
#' @noRd
.venn_nelder_mead <- function(f, start, step, max_evaluations, ftol = 0,
                              xtol = 0) {
  dim <- length(start)
  S <- matrix(start, dim + 1, dim, byrow = TRUE)
  for (k in seq_len(dim)) S[k + 1, k] <- S[k + 1, k] + step
  values <- vapply(seq_len(dim + 1), function(i) f(S[i, ]), numeric(1))
  evaluations <- dim + 1
  toward <- function(from, to, t) from + t * (to - from)
  while (evaluations < max_evaluations) {
    o <- order(values, method = "radix")
    S <- S[o, , drop = FALSE]
    values <- values[o]
    if (values[dim + 1] - values[1] <= max(ftol, 1e-14 * abs(values[1]))) break
    spread <- max(abs(sweep(S[-1, , drop = FALSE], 2, S[1, ])))
    if (spread <= xtol) break
    centroid <- numeric(dim)
    for (i in seq_len(dim)) centroid <- centroid + S[i, ] / dim
    worst <- S[dim + 1, ]
    reflected <- toward(centroid, worst, -1)
    fr <- f(reflected)
    evaluations <- evaluations + 1
    if (fr < values[1]) {
      expanded <- toward(centroid, worst, -2)
      fe <- f(expanded)
      evaluations <- evaluations + 1
      if (fe < fr) {
        S[dim + 1, ] <- expanded
        values[dim + 1] <- fe
      } else {
        S[dim + 1, ] <- reflected
        values[dim + 1] <- fr
      }
    } else if (fr < values[dim]) {
      S[dim + 1, ] <- reflected
      values[dim + 1] <- fr
    } else {
      outside <- fr < values[dim + 1]
      contracted <- toward(centroid, if (outside) reflected else worst, 0.5)
      fc <- f(contracted)
      evaluations <- evaluations + 1
      if (fc < (if (outside) fr else values[dim + 1])) {
        S[dim + 1, ] <- contracted
        values[dim + 1] <- fc
      } else {
        for (i in 2:(dim + 1)) {
          S[i, ] <- toward(S[1, ], S[i, ], 0.5)
          values[i] <- f(S[i, ])
          evaluations <- evaluations + 1
        }
      }
    }
  }
  best <- which.min(values)
  list(point = S[best, ], value = values[best], evaluations = evaluations)
}

#' Centre and turn a layout
#'
#' The weighted centre (by r^2) goes to the origin, the largest circle to the
#' left on the x axis, and the next largest one off the axis above it:
#' equivalent layouts are drawn the same way.
#' @keywords internal
#' @noRd
.venn_orient <- function(xy, radii) {
  n <- length(radii)
  w <- radii^2
  xs <- xy[2 * seq_len(n) - 1]
  ys <- xy[2 * seq_len(n)]
  xs <- xs - sum(w * xs) / sum(w)
  ys <- ys - sum(w * ys) / sum(w)
  by_size <- order(-radii, seq_len(n))
  scale <- max(radii)
  first <- by_size[1]
  if (.venn_hypot(xs[first], ys[first]) > 1e-9 * scale) {
    angle <- pi - atan2(ys[first], xs[first])
    cs <- cos(angle)
    sn <- sin(angle)
    nx <- xs * cs - ys * sn
    ys <- xs * sn + ys * cs
    xs <- nx
    ys[first] <- 0
  }
  rest <- by_size[-1]
  second <- rest[abs(ys[rest]) > 1e-9 * scale][1]
  if (!is.na(second) && ys[second] < 0) ys <- -ys
  xy[2 * seq_len(n) - 1] <- xs
  xy[2 * seq_len(n)] <- ys
  xy[xy == 0] <- 0   # no negative zeros
  xy
}

#' The circles of an area-proportional Venn diagram
#'
#' @param sizes Elements of each set (empty sets get no circle).
#' @param regions A data frame of the exclusive regions, with `mask` and
#'   `size`.
#' @param refine Also fit every region (from three circles).
#' @param max_evaluations Budget of the refinement, shared by its three passes.
#' @return A list: `circles` (a data frame with `x`, `y`, `r`, `NA` for an
#'   empty set), `areas` and `regionError` (by mask), `diagError`, `missing`
#'   (masks with elements but no area), `pairs` and `refined` (diagnostics).
#' @keywords internal
#' @noRd
.venn_layout <- function(sizes, regions, refine = TRUE,
                         max_evaluations = 20000) {
  n <- length(sizes)
  counts <- numeric(2^n - 1)
  counts[regions$mask] <- regions$size
  present <- which(sizes > 0)
  m <- length(present)
  radii <- sqrt(sizes[present] / pi)
  scale <- max(1e-12, radii)

  # Overlap of each pair of present sets: every region holding both.
  overlaps <- matrix(0, m, m)
  if (m > 1) for (r in seq_len(nrow(regions))) {
    inr <- bitwAnd(regions$mask[r], bitwShiftL(1L, present - 1L)) != 0L
    w <- which(inr)
    if (length(w) > 1) {
      pp <- utils::combn(w, 2)
      overlaps[t(pp)] <- overlaps[t(pp)] + regions$size[r]
    }
  }
  pairs <- .venn_pair_targets(radii, overlaps, sizes[present])

  xy <- numeric(2 * m)
  pair_result <- list(loss = 0, iterations = 0L, start = "ring")
  if (m > 1) {
    starts <- list(ring = .venn_ring_start(radii, pairs))
    if (m > 2) starts$scaling <- .venn_scaling_start(m, pairs)
    for (start in names(starts)) {
      res <- .venn_descend(starts[[start]], pairs, scale)
      if (start == "ring" ||
          res$loss < pair_result$loss - 1e-12 * scale * scale) {
        xy <- res$xy
        pair_result <- list(loss = res$loss, iterations = res$iterations,
                            start = start)
      }
    }
  }

  # Refinement over every region, in the masks of the present sets.
  refined <- NULL
  if (refine && m > 2) {
    local <- numeric(2^m - 1)
    for (r in seq_len(nrow(regions))) {
      inr <- bitwAnd(regions$mask[r], bitwShiftL(1L, present - 1L)) != 0L
      k <- sum(bitwShiftL(1L, which(inr) - 1L))
      if (k > 0) local[k] <- local[k] + regions$size[r]
    }
    # Shares first (two passes: Nelder-Mead may stall, and a restart from its
    # best point helps), then the largest error itself. The pairwise layout is
    # kept if the refined one is not better by the measure shown.
    shares <- function(p) .venn_region_loss(p, radii, local, "shares")
    worst  <- function(p) .venn_region_loss(p, radii, local, "max")
    before <- worst(xy)
    point <- xy
    evaluations <- 0
    # Nothing to fit when the pairs already draw every region.
    if (before > 1e-9) {
      passes <- list(list(shares, 0.2, 1e-13), list(shares, 0.05, 1e-13),
                     list(worst, 0.05, 1e-7))
      for (ps in passes) {
        res <- .venn_nelder_mead(ps[[1]], point, ps[[2]] * scale,
                                 max_evaluations / 3, ftol = ps[[3]],
                                 xtol = 1e-6 * scale)
        point <- res$point
        evaluations <- evaluations + res$evaluations
      }
    }
    after <- worst(point)
    if (after < before) xy <- point
    refined <- list(before = before, after = min(before, after),
                    evaluations = evaluations)
  }

  if (m > 0) xy <- .venn_orient(xy, radii)
  circles <- data.frame(x = rep(NA_real_, n), y = NA_real_, r = NA_real_)
  circles$x[present] <- xy[2 * seq_len(m) - 1]
  circles$y[present] <- xy[2 * seq_len(m)]
  circles$r[present] <- radii

  areas <- .venn_exclusive_areas(circles$x, circles$y, circles$r)
  err <- .venn_diag_error(areas, counts)
  total <- sum(pmax(0, areas))
  missing <- regions$mask[regions$size > 0 &
                            areas[regions$mask] <= 1e-9 * total]
  list(circles = circles, areas = areas, diagError = err$diagError,
       regionError = err$regionError, missing = missing,
       pairs = pair_result, refined = refined)
}


# =============================================================================
# Where the numbers go
# =============================================================================

#' Depth of points in a region: the distance to its nearest border
#'
#' The region is inside the circles of `mask` and outside the rest, so its
#' border is made of all of them; negative outside the region.
#' @keywords internal
#' @noRd
.venn_depth <- function(px, py, circles, mask) {
  best <- rep(Inf, length(px))
  for (i in which(!is.na(circles$r))) {
    d <- .venn_hypot(px - circles$x[i], py - circles$y[i])
    v <- if (bitwAnd(mask, bitwShiftL(1L, i - 1L)) != 0L) circles$r[i] - d
         else d - circles$r[i]
    best <- pmin(best, v)
  }
  best
}

#' The pole of inaccessibility of each region
#'
#' The point farthest from the region's border (Agafonkin, 2016): the deepest
#' point of a 257 x 257 grid over the drawing (the first one, by rows from the
#' bottom, on ties), then a pattern search around it, halving the step down to
#' a thousandth of a cell.
#'
#' @param circles The `circles` of [.venn_layout()].
#' @param masks The regions to place.
#' @return A data frame with `mask`, `x`, `y` and `depth`, for the regions
#'   that have a cell.
#' @keywords internal
#' @noRd
.venn_labels <- function(circles, masks, grid = 256) {
  shown <- which(!is.na(circles$r))
  empty <- data.frame(mask = integer(0), x = numeric(0), y = numeric(0),
                      depth = numeric(0))
  if (!length(shown)) return(empty)
  cx <- circles$x[shown]; cy <- circles$y[shown]; cr <- circles$r[shown]
  left <- min(cx - cr); right <- max(cx + cr)
  bottom <- min(cy - cr); top <- max(cy + cr)
  cell <- max(right - left, top - bottom) / grid

  # gx varies fastest: the order in which the grid is walked.
  g <- expand.grid(gx = 0:grid, gy = 0:grid)
  px <- left + g$gx * cell
  py <- bottom + g$gy * cell
  pmask <- integer(length(px))
  for (i in shown) {
    inside <- .venn_hypot(px - circles$x[i], py - circles$y[i]) < circles$r[i]
    pmask[inside] <- pmask[inside] + bitwShiftL(1L, i - 1L)
  }

  out <- list()
  for (mask in masks) {
    idx <- which(pmask == mask)
    if (!length(idx)) next
    dep <- .venn_depth(px[idx], py[idx], circles, mask)
    b <- idx[which.max(dep)]
    x <- px[b]; y <- py[b]; d <- max(dep)
    dirs <- list(c(1, 0), c(-1, 0), c(0, 1), c(0, -1), c(1, 1), c(1, -1),
                 c(-1, 1), c(-1, -1))
    step <- cell
    while (step > cell / 1000) {
      moved <- FALSE
      for (dd in dirs) {
        v <- .venn_depth(x + dd[1] * step, y + dd[2] * step, circles, mask)
        if (v > d) {
          x <- x + dd[1] * step
          y <- y + dd[2] * step
          d <- v
          moved <- TRUE
          break
        }
      }
      if (!moved) step <- step / 2
    }
    out[[length(out) + 1L]] <- data.frame(mask = mask, x = x, y = y, depth = d)
  }
  if (!length(out)) return(empty)
  do.call(rbind, out)
}
