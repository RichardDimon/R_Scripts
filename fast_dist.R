
# fast_dist(): same result as as.matrix(dist(gt)) (Euclidean), including dist()'s
# handling of missing genotypes: a pair's sum of squares over loci called in
# both samples is scaled up by (all loci / loci called in both).
#   d_ij^2 = [ sum_k w_ik w_jk (x_ik - x_jk)^2 ] * p / n_ij
#          = [ X2 W' + W X2' - 2 X X' ]_ij * p / [ W W' ]_ij
# (X = genotypes with NA set to 0, X2 = X^2, W = 1 if called, 0 if NA).
# threads > 1 splits the rows into blocks computed on separate R processes.
fast_dist <- function(gt, threads = 1L) {
  X <- as.matrix(gt)
  storage.mode(X) <- "double"
  W <- !is.na(X)
  X[!W] <- 0
  storage.mode(W) <- "double"
  X2 <- X * X
  p <- ncol(X)
  rn <- rownames(X)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(X)))
  block <- function(rows) {
    S <- tcrossprod(X2[rows, , drop = FALSE], W) + tcrossprod(W[rows, , drop = FALSE], X2) -
      2 * tcrossprod(X[rows, , drop = FALSE], X)
    N <- tcrossprod(W[rows, , drop = FALSE], W)
    S[S < 0] <- 0                      # rounding
    out <- sqrt(S * p / N)
    out[N == 0] <- NA_real_            # no shared loci: dist() also gives NA
    out
  }
  n <- nrow(X)
  threads <- max(1L, min(as.integer(threads), n))
  if (threads == 1L) {
    D <- block(seq_len(n))
  } else {
    chunks <- split(seq_len(n), cut(seq_len(n), threads, labels = FALSE))
    cl <- parallel::makeCluster(threads)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("X", "W", "X2", "p"), envir = environment())
    D <- do.call(rbind, parallel::parLapply(cl, chunks, function(rows) {
      S <- tcrossprod(X2[rows, , drop = FALSE], W) + tcrossprod(W[rows, , drop = FALSE], X2) -
        2 * tcrossprod(X[rows, , drop = FALSE], X)
      N <- tcrossprod(W[rows, , drop = FALSE], W)
      S[S < 0] <- 0
      out <- sqrt(S * p / N)
      out[N == 0] <- NA_real_
      out
    }))
  }
  diag(D) <- 0
  D <- (D + t(D)) / 2                  # exact symmetry
  dimnames(D) <- list(rn, rn)
  D
}
