#' @keywords internal
#' @noRd
IVweight <- function(byse, bXse, Rxy) {
  bZse <- cbind(bXse, byse)
  p <- dim(bZse)[2]
  n <- dim(bZse)[1]
  RxyList <- array(0, c(n, p, p))
  for (i in 1:n) {
    s <- bZse[i, ]
    RxyList[i, , ] <- t(t(Rxy) * s) * s
  }
  return(RxyList)
}

#' @keywords internal
#' @noRd
#' @useDynLib MRBEE, .registration = TRUE
#' @importFrom Rcpp evalCpp
imrpdetect <- function(
  x,
  theta,
  RxyList,
  indvalid,
  var.est = "empirical",
  FDR = TRUE,
  adjust.method = "Sidak",
  residual.scale = NULL
) {
  if (length(var.est) != 1L || is.na(var.est)) {
    stop("var.est must be 'empirical' or 'formula'.")
  }
  if (var.est == "variance") var.est <- "empirical"
  if (var.est == "ordinal") var.est <- "formula"
  if (!var.est %in% c("empirical", "formula")) {
    stop("Use 'empirical' or 'formula'; MAD is selected automatically below 50% valid IVs.")
  }
  if (!is.logical(FDR) || length(FDR) != 1L || is.na(FDR)) stop("FDR must be TRUE or FALSE.")
  ans <- imrp_detect_cpp(x, theta, RxyList, indvalid, var.est, residual.scale)
  ans$p.value <- if (FDR) {
    FDRestimation::p.fdr(pvalues = ans$p.raw, adjust.method = adjust.method)$fdrs
  } else {
    ans$p.raw
  }
  return(ans)
}

#' @keywords internal
#' @noRd
validadj <- function(vector1, vector2, tau) {
  diff <- length(vector2) / length(vector1)
  if (diff < tau) {
    missing_indices <- setdiff(1:length(vector1), vector2)
    sorted_missing_indices <- missing_indices[order(vector1[missing_indices])]
    num_to_add <- ceiling(tau * length(vector1)) - length(vector2)
    vector2 <- c(vector2, sorted_missing_indices[1:num_to_add])
  }
  return(vector2)
}

#' @keywords internal
#' @noRd
biasterm <- function(RxyList, indvalid) {
  X <- RxyList[1, , ] * 0
  for (i in indvalid) {
    X <- X + RxyList[i, , ]
  }
  return(X)
}
