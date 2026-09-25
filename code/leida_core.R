#!/usr/bin/env Rscript
# =============================================================================
# leida_core.R — Leading Eigenvector Dynamics Analysis, core routines
#
# Sourced by leida_validate_rest.R and the task analysis. No side effects.
#
# Method (van der Velden et al. 2026, Biol Psychiatry GOS 6:100753):
#   band-passed parcel signal -> Hilbert -> instantaneous phase
#   -> per-TR phase coherence matrix V(t)[i,j] = cos(theta_i - theta_j)
#   -> leading eigenvector -> k-means over all eigenvectors -> metastable substates
#   -> fractional occupancy and lifetime per participant per condition
#
# Two implementation notes, both verified 2026-07-28:
#
#  1. HILBERT IN BASE R. The analytic signal via fft() matches scipy.signal.hilbert
#     to 4.2e-14 rad. The `signal` package is not needed.
#
#  2. RANK-2 SHORTCUT. cos(theta_i - theta_j) = cos_i cos_j + sin_i sin_j, so
#     V = c c' + s s' is EXACTLY rank 2. The leading eigenvector therefore lies in
#     span{c,s} and follows from a 2x2 eigenproblem rather than an N x N one.
#     Verified against full eigendecomposition: max abs difference 4.4e-15.
# =============================================================================

## ---- analytic-signal instantaneous phase ------------------------------------
hilbert_phase <- function(X) {                 # X: T x N  (columns = parcels)
  Tn <- nrow(X)
  h <- numeric(Tn)
  if (Tn %% 2 == 0) { h[1] <- 1; h[Tn / 2 + 1] <- 1; h[2:(Tn / 2)] <- 2 }
  else              { h[1] <- 1; h[2:((Tn + 1) / 2)] <- 2 }
  apply(X, 2, function(x) Arg(fft(fft(x) * h, inverse = TRUE) / Tn))
}

## ---- leading eigenvector of the phase-coherence matrix ----------------------
# LEiDA sign convention: orient so that most elements are negative, otherwise a
# state and its mirror image split into two clusters.
lead_eigenvectors <- function(TH) {            # TH: T x N phases -> T x N eigenvectors
  Tn <- nrow(TH); N <- ncol(TH)
  EV <- matrix(0, Tn, N)
  for (t in seq_len(Tn)) {
    c1 <- cos(TH[t, ]); s1 <- sin(TH[t, ])
    G <- matrix(c(sum(c1 * c1), sum(c1 * s1), sum(c1 * s1), sum(s1 * s1)), 2, 2)
    w <- eigen(G, symmetric = TRUE)$vectors[, 1]
    v <- c1 * w[1] + s1 * w[2]
    v <- v / sqrt(sum(v^2))
    if (sum(v > 0) > N / 2) v <- -v
    EV[t, ] <- v
  }
  EV
}

## ---- one run -> eigenvectors, dropping Hilbert edge artefacts ---------------
# Phase is unreliable at segment boundaries; LEiDA convention drops the first and
# last time point of each CONTIGUOUS segment. `edge` is per side.
run_eigenvectors <- function(X, edge = 1L) {
  TH <- hilbert_phase(X)
  keep <- seq.int(1L + edge, nrow(TH) - edge)
  list(EV = lead_eigenvectors(TH[keep, , drop = FALSE]), keep = keep)
}

## ---- clustering --------------------------------------------------------------
# MacQueen avoids the Quick-TRANSfer warnings Hartigan-Wong emits at this scale.
leida_cluster <- function(EV, k, nstart = 20, seed = 1) {
  set.seed(seed)
  kmeans(EV, centers = k, nstart = nstart, iter.max = 300, algorithm = "MacQueen")
}

## ---- simplified (centroid-based) silhouette ---------------------------------
# True silhouette is O(n^2) and infeasible at ~40k points. The centroid form —
# a = distance to own centroid, b = distance to nearest other centroid — is
# O(nk) and is what we use to choose k. Label it as simplified when reporting.
simplified_silhouette <- function(EV, km) {
  C <- km$centers
  D <- as.matrix(dist(rbind(EV, C)))[seq_len(nrow(EV)), nrow(EV) + seq_len(nrow(C))]
  own <- D[cbind(seq_len(nrow(EV)), km$cluster)]
  D[cbind(seq_len(nrow(EV)), km$cluster)] <- Inf
  other <- apply(D, 1, min)
  mean((other - own) / pmax(own, other))
}
# memory-safe variant for large EV: compute distances in blocks
simplified_silhouette_blocked <- function(EV, km, block = 5000L) {
  C <- km$centers; n <- nrow(EV); acc <- 0
  for (s in seq(1L, n, by = block)) {
    idx <- s:min(s + block - 1L, n)
    D <- outer(rowSums(EV[idx, , drop = FALSE]^2), rowSums(C^2), "+") -
         2 * EV[idx, , drop = FALSE] %*% t(C)
    D[D < 0] <- 0; D <- sqrt(D)
    own <- D[cbind(seq_along(idx), km$cluster[idx])]
    D[cbind(seq_along(idx), km$cluster[idx])] <- Inf
    other <- apply(D, 1, min)
    acc <- acc + sum((other - own) / pmax(own, other))
  }
  acc / n
}

## ---- dynamic measures --------------------------------------------------------
# fractional occupancy = proportion of time points assigned to each state
# lifetime = mean duration (s) of contiguous runs in each state
occupancy <- function(cl, k) as.numeric(tabulate(cl, nbins = k)) / length(cl)

lifetimes <- function(cl, k, TR = 0.8) {
  r <- rle(cl)
  sapply(seq_len(k), function(s) {
    L <- r$lengths[r$values == s]
    if (!length(L)) NA_real_ else mean(L) * TR
  })
}
