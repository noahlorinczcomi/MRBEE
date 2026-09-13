#' Estimate Causal Effect with MRBEE
#'
#' This function estimates the causal effect using a bias-correction estimating equation, considering potential pleiotropy and measurement errors.
#'
#' @param by A vector (n x 1) of the GWAS effect size of outcome.
#' @param bX A matrix (n x p) of the GWAS effect sizes of p exposures.
#' @param byse A vector (n x 1) of the GWAS effect size SE of outcome.
#' @param bXse A matrix (n x p) of the GWAS effect size SEs of p exposures.
#' @param Rxy A matrix (p+1 x p+1) of the correlation matrix of the p exposures and outcome. The last one should be the outcome.
#' @param max.iter Maximum number of iterations for causal effect estimation. Defaults to 30.
#' @param max.eps Tolerance for stopping criteria. Defaults to 1e-4.
#' @param pv.thres P-value threshold in pleiotropy detection. Defaults to 0.05.
#' @param var.est Residual variance for IV testing: `"empirical"` (default)
#'   estimates the overall residual variance; `"formula"` adds moment-estimated
#'   overdispersion to each IV's theoretical variance. `"variance"` is an alias
#'   for `"empirical"`; `"ordinal"` now selects `"formula"`, including overdispersion.
#'   The old `"robust"` option is replaced by automatic MAD fallback below 50% valid IVs.
#' @param FDR Logical. Whether to apply the FDR to convert the p-value to q-value. Defaults to TRUE.
#' @param adjust.method Method for estimating q-value. Defaults to "Sidak".
#' @param maxdiff The maximum difference between the MRBEE causal estimate and the initial estimator. Defaults to 3.
#' @details IV variance is estimated only from the previous iteration's valid
#'   set. With n reference IVs and p fitted parameters (including the Egger
#'   intercept), empirical variance is `var(e) * (n - 1) / (n - p)`.
#'   If fewer than half of all IVs are valid, retain those IVs and randomly
#'   supplement without replacement to `ceiling(length(by) / 2)`. Only this
#'   variance reference uses squared MAD with the same degrees-of-freedom
#'   multiplier; supplemented IVs are not automatically declared valid.
#'   Supplementation follows `set.seed()`.
#'   Formula mode estimates non-negative tau squared in original outcome-effect
#'   units by subtracting the mean theoretical variance from the corrected
#'   residual variance. This borrows the MR-RAPS overdispersion decomposition,
#'   without replacing MRBEE's estimating equation with a RAPS estimator.
#'   IV p-values use a Student t reference with n-p degrees of freedom before
#'   the existing multiple-testing adjustment. Final causal p-values and 95%
#'   intervals use the final valid count minus p. These t references are working
#'   approximations under adaptive screening, not exact calibration guarantees.
#' @return The original causal effect, covariance/variance, and pleiotropy
#'   fields, plus `theta.se`, `theta.df`, `p.value` (causal Student t p-values),
#'   `theta.conf.int`, `iv.p.value` and `iv.p.raw` (last IV test), `tau2`
#'   (extra variance; NA for empirical), `iv.df`, `iv.reference`, `iv.var.res`,
#'   `iv.scale.method`, and `iv.fallback`.
#' @importFrom MASS rlm
#' @export
#' @md
#'
MRBEE.IMRP <- function(
  by,
  bX,
  byse,
  bXse,
  Rxy,
  max.iter = 30,
  max.eps = 1e-4,
  pv.thres = 0.05,
  var.est = "empirical",
  FDR = TRUE,
  adjust.method = "Sidak",
  maxdiff = 3
) {
    ######### Standardize data  ############
    bX <- as.matrix(bX)
    bXse <- as.matrix(bXse)
    by <- by / byse
    byseinv <- 1 / byse
    bX <- bX * byseinv
    bXse <- bXse * byseinv
    byse1 <- byse
    byse <- byse / byse
    n <- length(by)
    p <- ncol(bX)
    RxyList <- IVweight(byse, bXse, Rxy)
    Rxyall <- biasterm(RxyList = RxyList, c(1:n))

    ########## Initial Estimation ############
    fit <- MASS::rlm(by ~ bX - 1)
    theta.ini <- fit$coefficient
    theta <- theta.ini
    theta1 <- 10000
    e <- c(by - bX %*% theta)
    indvalid <- which(abs(e) <= 3 * stats::mad(e))

    ########## Iteration ###################
    error <- sqrt(sum((theta - theta1)^2))
    iter <- 0
    while (error > max.eps & iter < max.iter) {
        theta1 <- theta

        # infer horizontal pleiotropy
        e <- c(by - bX %*% theta)
        det <- imrpdetect(
            x = e,
            theta = theta,
            RxyList = RxyList,
            var.est = var.est,
            FDR = FDR,
            adjust.method = adjust.method,
            indvalid = indvalid,
            residual.scale = byse1
        )
        pv <- det$p.value
        indvalid <- which(pv > pv.thres)
        if (length(indvalid) <= p) {
            stop("Detected valid IV count must exceed the number of fitted parameters.")
        }

        # update causal effect estimation
        if (length(indvalid) == n) {
            Rxysum <- Rxyall
        } else {
            Rxysum <- Rxyall - biasterm(RxyList = RxyList, setdiff(1:n, indvalid))
        }
        Hinv <- t(bX[indvalid, ]) %*% bX[indvalid, ] - Rxysum[1:p, 1:p]
        Hinv <- solve(Hinv)
        theta <- Hinv %*% (t(bX[indvalid, ]) %*% by[indvalid] - Rxysum[1 + p, 1:p])

        # record the error and check the stopping criteria
        # (MRBEE may generate large theta if Hinv is not well-conditioned, so setting an upper boundary on it)
        if ((norm(theta, "2") / norm(theta.ini, "2")) > maxdiff) {
            theta <- theta / norm(theta, "2") * maxdiff * norm(theta.ini, "2")
        }

        iter <- iter + 1
        if (iter > 5) error <- sqrt(sum((theta - theta1)^2))
    }

    ########## Inference ###################
    # estimate the covariance of the converged causal effect estimates
    adjf <- n / (length(indvalid) - dim(bX)[2])
    D <- bX[indvalid, ] %*% (Hinv %*% t(bX[indvalid, ]))
    D <- (rep(1, length(indvalid)) - diag(D))
    D[which(D < 0.25)] <- 0.25
    E <- -bX[indvalid, , drop = FALSE] * (e[indvalid] / D)
    for (i in 1:length(indvalid)) {
        E[i, ] <- E[i, ] + RxyList[indvalid[i], p + 1, 1:p] - c(RxyList[indvalid[i], 1:p, 1:p] %*% theta)
    }
    V <- t(E) %*% E
    covtheta <- (Hinv %*% V %*% Hinv) * adjf
    r <- c((by - bX %*% theta)) * byse1
    r[indvalid] <- 0

    # assign names to the output and return the results
    names(theta) <- colnames(bX)
    names(r) <- rownames(bX)
    A <- list()
    A$theta <- theta
    A$covtheta <- covtheta
    A$delta <- r
    A$theta.se <- sqrt(diag(covtheta))
    A$theta.df <- length(indvalid) - p
    A$p.value <- 2 * stats::pt(-abs(theta / A$theta.se), df = A$theta.df)
    A$theta.conf.int <- cbind(
        lower = c(theta) - stats::qt(0.975, df = A$theta.df) * A$theta.se,
        upper = c(theta) + stats::qt(0.975, df = A$theta.df) * A$theta.se
    )
    A$iv.p.value <- det$p.value
    A$iv.p.raw <- det$p.raw
    A$tau2 <- det$tau2
    A$iv.df <- det$df
    A$iv.reference <- det$reference
    A$iv.var.res <- det$var.res
    A$iv.scale.method <- det$scale.method
    A$iv.fallback <- det$fallback
    return(A)
}
