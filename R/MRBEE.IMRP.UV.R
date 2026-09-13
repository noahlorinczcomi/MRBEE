#' Univariable MR Estimation using MRBEE Method
#'
#' This function performs univariable Mendelian Randomization (MR) analysis using
#' the MRBEE method.
#'
#' @param by Vector of GWAS effect sizes for the outcome (n x 1).
#' @param bx Vector of GWAS effect sizes for the exposure (n x 1).
#' @param byse Vector of standard errors (SE) for the GWAS effect sizes of the outcome (n x 1).
#' @param bxse Vector of SE for the GWAS effect sizes of the exposure (n x 1).
#' @param Rxy Correlation matrix (p+1 x p+1) of the exposures and outcome, with the outcome being the last.
#' @param max.iter Maximum number of iterations for the estimation process. Defaults to 30.
#' @param max.eps Tolerance level for convergence. Defaults to 1e-4.
#' @param pv.thres P-value threshold for pleiotropy detection. Defaults to 0.05.
#' @param var.est Residual variance for IV testing: `"empirical"` (default)
#'   estimates the overall residual variance; `"formula"` adds moment-estimated
#'   overdispersion to each IV's theoretical variance. `"variance"` is an alias
#'   for `"empirical"`; `"ordinal"` now selects `"formula"`, including overdispersion.
#'   The old `"robust"` option is replaced by automatic MAD fallback below 50% valid IVs.
#' @param FDR Logical indicating whether to apply False Discovery Rate (FDR) correction. Defaults to TRUE.
#' @param adjust.method Method for estimating q-values, defaults to "Sidak".
#' @param var.method Method for estimating variance of causal effect, defaults to "sandwich".
#' @param sampling.time Number of bootstrap resamples when var.method is not "sandwich". Defaults to 100.
#'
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


MRBEE.IMRP.UV <- function(
  by,
  bx,
  byse,
  bxse,
  Rxy,
  max.iter = 30,
  max.eps = 1e-4,
  pv.thres = 0.05,
  var.est = "empirical",
  FDR = TRUE,
  adjust.method = "Sidak",
  var.method = "sandwich",
  sampling.time = 100
) {
    ########## Standardize data ############
    by <- by / byse
    byseinv <- 1 / byse
    bx <- bx * byseinv
    bxse <- bxse * byseinv
    byse1 <- byse
    byse <- byse / byse
    n <- length(by)
    RxyList <- IVweight(byse, bxse, Rxy)

    ########## Initial Estimation ############
    fit <- MASS::rlm(by ~ bx - 1)
    theta <- fit$coefficient
    theta1 <- 10000
    e <- c(by - bx * theta)
    indvalid <- which(abs(e) <= 3 * stats::mad(e))

    ########## Iteration ###################
    error <- abs(theta - theta1)
    iter <- 0
    while (error > max.eps & iter < max.iter) {
        theta1 <- theta

        # infer horizontal pleiotropy
        e <- c(by - bx * theta)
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

        # update causal effect estimation
        if (length(indvalid) <= 1) {
            stop("Detected valid IV count must exceed the number of fitted parameters.")
        }
        h <- sum(bx[indvalid]^2) - sum(bxse[indvalid]^2 * Rxy[1, 1])
        g <- sum(bx[indvalid] * by[indvalid]) - Rxy[1, 2] * sum(bxse[indvalid] * byse[indvalid])
        theta <- g / h

        # record the error and check the stopping criteria
        iter <- iter + 1
        if (iter > 5) error <- sqrt(sum((theta - theta1)^2))
    }

    ########## Inference ###################
    # estimate the variance of the converged causal effect estimates
    if (var.method == "sandwich") {
        adjf <- n / (length(indvalid) - 1)
        Hat <- outer(bx[indvalid], bx[indvalid]) / h
        Hat <- 1 - diag(Hat)
        Hat[Hat < 0.5] <- 0.5
        e[indvalid] <- e[indvalid] / Hat
        E <- -bx[indvalid] * e[indvalid] + bxse[indvalid] * byse[indvalid] - bxse[indvalid]^2 * theta
        vartheta <- sum(E^2) / h^2 * adjf
    } else {
        thetavec <- c(1:sampling.time)
        for (i in 1:sampling.time) {
            indvalidj <- sample(indvalid, length(indvalid), replace = TRUE)
            h <- sum(bx[indvalidj]^2) - sum(bxse[indvalidj]^2 * Rxy[1, 1])
            g <- sum(bx[indvalidj] * by[indvalidj]) - Rxy[1, 2] * sum(bxse[indvalidj] * byse[indvalidj])
            thetavec[i] <- g / h
        }
        vartheta <- stats::var(thetavec) * n / (length(indvalid) - 1)
    }

    # generate output list and return the results
    A <- list()
    A$theta <- theta
    A$vartheta <- vartheta
    r <- c(by - bx * theta) * byse1
    r[indvalid] <- 0
    names(r) <- rownames(bx)
    A$delta <- r
    A$theta.se <- sqrt(vartheta)
    A$theta.df <- length(indvalid) - 1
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
    if (var.method != "sandwich") A$sampling.theta <- mean(thetavec)

    return(A)
}
