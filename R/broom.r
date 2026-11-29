# /usr/bin/r
#
# Copyright 2026-2026 Steven E. Pav. All Rights Reserved.
# Author: Steven E. Pav 
#
# This file is part of MarkowitzR.
#
# MarkowitzR is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# MarkowitzR is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with MarkowitzR.  If not, see <http://www.gnu.org/licenses/>.
#
# Created: 2026.11.28
# Copyright: Steven E. Pav, 2014-2026
# Author: Steven E. Pav <shabbychef@gmail.com>
# Comments: Steven E. Pav

# Methods for the "markowitz" class, returned by mp_vcov and mpfit.
# Besides the estimates, the object records fit.intercept, Jmat, Gmat, 
# weights, normalize_wts and vcov.name; 
# an mpfit also names its hedge assets in hedges, which is
# NULL for mp_vcov output.

#' @title Tidy a markowitz object
#'
#' @description
#'
#' Summarize the Markowitz coefficient of a \code{markowitz} object, one row
#' per element.
#'
#' @details
#'
#' One row per element of the Markowitz coefficient \eqn{W}, with the
#' rows grouped by asset (all terms of the first asset, then the next),
#' following the \code{tidy} method for multivariate linear models in
#' \pkg{broom}. Standard errors are the square roots of the diagonal of
#' the estimated variance of \eqn{vec(W)}; statistics are marginal Wald
#' statistics, with normal p-values and confidence intervals.
#'
#' @param x  an object of class \code{markowitz}.
#' @param conf.int  logical; whether to include confidence intervals.
#' @param conf.level  the confidence level of the intervals.
#' @param ...  arguments for generic consistency.
#' @return A data frame with fields
#' \describe{
#'  \item{response}{The asset, a row name of \eqn{W}.}
#'  \item{term}{The feature, a column name of \eqn{W}; the intercept first.}
#'  \item{estimate}{The element of \eqn{W}.}
#'  \item{std.error}{Its estimated standard error.}
#'  \item{statistic}{The Wald statistic, \code{estimate / std.error}.}
#'  \item{p.value}{The two-sided p-value, under the normal approximation.}
#'  \item{conf.low, conf.high}{The confidence interval, only when
#'  \code{conf.int} is true.}
#'  \item{hedge}{Logical; whether the asset is a named hedge. Always
#'  false for \code{\link{mp_vcov}} output, where hedges are given only
#'  through \code{Gmat}.}
#' }
#' @seealso \code{\link{mp_vcov}}
#' @template etc
#' @exportS3Method generics::tidy
tidy.markowitz <- function(x, conf.int=FALSE, conf.level=0.95, ...) {
  W <- x$W
  p <- nrow(W)
  ff <- ncol(W)
  se <- sqrt(diag(as.matrix(x$What)))
  dim(se) <- c(p,ff)
  # W and What are in vec(W) order, terms by column; transpose to group
  # the rows by asset.
  response <- rep(rownames(W),each=ff)
  estimate <- as.numeric(t(W))
  std.error <- as.numeric(t(se))
  statistic <- estimate / std.error
  result <- data.frame(response=response,
                       term=rep(colnames(W),times=p),
                       estimate=estimate,
                       std.error=std.error,
                       statistic=statistic,
                       p.value=2 * stats::pnorm(-abs(statistic)),
                       stringsAsFactors=FALSE)
  if (conf.int) {
    zq <- stats::qnorm(0.5 + conf.level / 2)
    result$conf.low <- estimate - zq * std.error
    result$conf.high <- estimate + zq * std.error
  }
  result$hedge <- response %in% x$hedges
  rownames(result) <- NULL
  return(result)
}

#' @title Extract the Markowitz coefficient from a markowitz object
#'
#' @description
#'
#' Returns the Markowitz coefficient \eqn{W}, including the rows of any
#' hedge assets, since those are held in the portfolio.
#'
#' @param object  an object of class \code{markowitz}.
#' @param ...  arguments for generic consistency.
#' @return The Markowitz coefficient, a matrix with one row per asset
#' (hedges included) and one column per feature (the intercept first).
#' @seealso \code{\link{mp_vcov}}
#' @template etc
#' @importFrom stats coef
#' @export
coef.markowitz <- function(object, ...) {
  object$W
}

#' @title Variance of the Markowitz coefficient of a markowitz object
#'
#' @description
#'
#' Returns the estimated variance covariance matrix of \eqn{vec(W)}, the
#' Markowitz coefficient stacked by column.
#'
#' @return The square matrix \code{What}, with dimnames like
#' \code{"A x Intercept"}.
#' @seealso \code{\link{mp_vcov}}, \code{\link{coef.markowitz}}
#' @inheritParams coef.markowitz
#' @template etc
#' @export
vcov.markowitz <- function(object, ...) {
  object$What
}

#' @title Glance at a markowitz object
#'
#' @description
#'
#' A one row summary of a \code{markowitz} object.
#'
#' @details
#'
#' Reports summary statistics of the Markowitz fit. For an unconditional
#' fit (an intercept and no other features), \code{zeta.sq} is the
#' estimated squared signal-noise ratio of the Markowitz portfolio. For a
#' conditional fit, it is the Hotelling-Lawley trace, the expected squared
#' signal-noise ratio of the conditional Markowitz portfolio. For a hedged
#' fit, it is the gain over the hedges (the Rao, or Giri, statistic in the
#' unconditional case). For weighted fits it is computed from the weighted
#' second moment. See the \code{zeta.sq} field of \code{\link{mp_vcov}}.
#'
#' The confidence interval and p-value are from the Cholesky test, as in
#' \code{confint(x, parm="zeta.sq")} and \code{\link{zeta_sq_test}};
#' they are \code{NA} if the Cholesky factorization failed.
#'
#' @param x  an object of class \code{markowitz}.
#' @param ...  arguments for generic consistency.
#' @return A one row data frame with fields
#' \describe{
#'  \item{nobs}{The number of observations used.}
#'  \item{n.assets}{The number of assets, excluding hedges.}
#'  \item{n.hedges}{The number of hedge assets.}
#'  \item{n.features}{The number of features, excluding the intercept.}
#'  \item{intercept}{Logical; whether the intercept is a feature.}
#'  \item{weighted}{Logical; whether the fit used weights.}
#'  \item{zeta.sq}{The estimated squared signal-noise ratio, or
#'  Hotelling-Lawley trace, as above.}
#'  \item{conf.low, conf.high}{The two-sided 95 percent Cholesky
#'  confidence interval on \code{zeta.sq}.}
#'  \item{p.value}{The p-value of the Cholesky test that the population
#'  \code{zeta.sq} is zero, against the alternative that it is
#'  positive.}
#'  \item{vcov}{The name of the variance estimator, if known.}
#' }
#' @seealso \code{\link{mp_vcov}}
#' @template etc
#' @exportS3Method generics::glance
glance.markowitz <- function(x, ...) {
  intercept <- x$fit.intercept
  n.hedges <- length(x$hedges)
  n.features <- x$ff - as.numeric(intercept)
  zeta.sq <- if (is.null(x$zeta.sq)) NA_real_ else x$zeta.sq
  conf <- c(NA_real_,NA_real_)
  p.value <- NA_real_
  if (.has_chol(x)) {
    conf <- as.numeric(confint.markowitz(x,parm="zeta.sq",level=0.95))
    p.value <- zeta_sq_test(x)$p.value
  }
  result <- data.frame(nobs=as.numeric(x$n),
                       n.assets=nrow(x$W) - n.hedges,
                       n.hedges=n.hedges,
                       n.features=n.features,
                       intercept=intercept,
                       weighted=!is.null(x$weights),
                       zeta.sq=zeta.sq,
                       conf.low=conf[1],
                       conf.high=conf[2],
                       p.value=p.value,
                       vcov=x$vcov.name,
                       stringsAsFactors=FALSE)
  return(result)
}

#' @title Number of observations in a markowitz object
#'
#' @inheritParams coef.markowitz
#' @return The number of observations used in the fit; with frequency
#' weights, the sum of the weights.
#' @seealso \code{\link{mp_vcov}}
#' @template etc
#' @importFrom stats nobs
#' @export
nobs.markowitz <- function(object, ...) {
  as.numeric(object$n)
}

# "1 row", "2 rows"
.n_rows <- function(M) {
  nr <- nrow(if (is.null(dim(M))) t(M) else M)
  paste(nr,if (nr == 1) "row" else "rows")
}

# the coefficient table: Estimate, Std. Error, z value, Pr(>|z|)
.markowitz_coefmat <- function(x) {
  td <- tidy.markowitz(x)
  cmat <- cbind(td$estimate,td$std.error,td$statistic,td$p.value)
  dimnames(cmat) <- list(paste(td$response,"x",td$term),
                         c("Estimate","Std. Error","z value","Pr(>|z|)"))
  cmat
}
# the description of the fit, as print shows it
.print_markowitz_header <- function(x,gl) {
  cat("Markowitz coefficient, ",gl$n.assets," asset",if (gl$n.assets != 1) "s",sep="")
  if (gl$n.hedges > 0)
    cat(", hedged against ",paste(x$hedges,collapse=", "),sep="")
  cat("\n")
  feats <- c(if (gl$intercept) "intercept",
             if (gl$n.features > 0) paste(gl$n.features,if (gl$n.features != 1) "features" else "feature"))
  cat("terms: ",paste(feats,collapse=" and "),
      "; n = ",format(gl$nobs),
      if (gl$weighted) " (weighted)",
      "; vcov: ",gl$vcov,"\n",sep="")
  if (!is.null(x$Jmat))
    cat("constrained to the rowspace of Jmat (",.n_rows(x$Jmat),")\n",sep="")
  if (!is.null(x$Gmat) && (nrow(as.matrix(x$Gmat)) > gl$n.hedges))
    cat("hedged against the rowspace of Gmat (",.n_rows(x$Gmat),")\n",sep="")
}
.print_zeta_sq <- function(x,gl,digits,interval=TRUE) {
  if (!is.na(gl$zeta.sq)) {
    cat("\n",if (gl$n.features > 0) "Hotelling-Lawley trace" else "squared signal-noise ratio",
        if (!is.null(x$Gmat)) " over the hedges",": ",format(gl$zeta.sq,digits=digits),sep="")
    if (interval && !is.na(gl$conf.low))
      cat(", 95 percent interval [",format(gl$conf.low,digits=digits),", ",
          format(gl$conf.high,digits=digits),"]",sep="")
    cat("\n")
  }
}

#' @title Print a markowitz object
#'
#' @description
#'
#' Prints a summary of the fit, then the elements of the Markowitz
#' coefficient with their standard errors and marginal Wald statistics,
#' grouped by asset, as in \code{\link{tidy.markowitz}}. Also prints the
#' squared signal-noise ratio, or for conditional fits the
#' Hotelling-Lawley trace, as in \code{\link{glance.markowitz}}, with
#' its Cholesky interval.
#'
#' @param x an object of class \code{markowitz}.
#' @param digits the number of significant digits to print.
#' @param ... passed on to \code{\link[stats]{printCoefmat}}.
#' @return \code{x}, invisibly.
#' @seealso \code{\link{mp_vcov}}, \code{\link{summary.markowitz}}
#' @template etc
#' @export
print.markowitz <- function(x, digits=max(3L, getOption("digits") - 3L), ...) {
  gl <- glance.markowitz(x)
  .print_markowitz_header(x,gl)
  cat("\n")
  stats::printCoefmat(.markowitz_coefmat(x),digits=digits,...)
  .print_zeta_sq(x,gl,digits)
  invisible(x)
}

#' @title Summarize a markowitz object
#'
#' @description
#'
#' Collects the coefficient table, the one row summary of
#' \code{\link{glance.markowitz}}, and Cholesky inference on the
#' squared signal-noise ratio.
#'
#' @details
#'
#' The coefficient table has the elements of the Markowitz coefficient,
#' with standard errors and marginal Wald statistics, as printed by
#' \code{\link{print.markowitz}}; \code{coef(summary(fit))} returns it, as
#' for \code{lm}.
#'
#' The summary also has the Cholesky confidence interval on the squared signal-noise
#' ratio (or the Hotelling-Lawley trace, for conditional fits), as from
#' \code{confint(object, parm="zeta.sq")}, and the test that it is zero,
#' as from \code{\link{zeta_sq_test}}.
#'
#' @param object an object of class \code{markowitz}.
#' @param level the confidence level for the Cholesky interval.
#' @param ... arguments for generic consistency.
#' @return An object of class \code{summary.markowitz}, a list with
#' \item{call}{the call, for an \code{mpfit}, else \code{NULL}.}
#' \item{coefficients}{the coefficient table, a matrix with columns
#' \code{Estimate}, \code{Std. Error}, \code{z value} and
#' \code{Pr(>|z|)}.}
#' \item{glance}{the output of \code{\link{glance.markowitz}}.}
#' \item{zeta_sq_test}{the \code{htest} from \code{\link{zeta_sq_test}},
#' with \code{conf.int} the two-sided interval at \code{level}; or
#' \code{NULL} if the Cholesky factorization failed.}
#' @seealso \code{\link{print.markowitz}}, \code{\link{confint.markowitz}},
#' \code{\link{zeta_sq_test}}
#' @template etc
#' @export
#' @examples
#' set.seed(1001)
#' df <- data.frame(A=rnorm(500,mean=0.05),B=rnorm(500,mean=0.02),
#'                  MKT=rnorm(500,mean=0.03))
#' fit <- mpfit(A + B ~ 1 | MKT,df)
#' summary(fit)
#' coef(summary(fit))
summary.markowitz <- function(object, level=0.95, ...) {
  zt <- NULL
  if (.has_chol(object)) {
    zt <- zeta_sq_test(object)
    zt$conf.int <- confint.markowitz(object,parm="zeta.sq",level=level)[1,]
    attr(zt$conf.int,'conf.level') <- level
  }
  retv <- list(call=object$call,
               coefficients=.markowitz_coefmat(object),
               glance=glance.markowitz(object),
               zeta_sq_test=zt,
               fit=object[c('hedges','Jmat','Gmat')])
  class(retv) <- 'summary.markowitz'
  retv
}

#' @title Print a summary of a markowitz object
#'
#' @param x an object of class \code{summary.markowitz}.
#' @param digits the number of significant digits to print.
#' @param ... passed on to \code{\link[stats]{printCoefmat}}.
#' @return \code{x}, invisibly.
#' @seealso \code{\link{summary.markowitz}}
#' @template etc
#' @export
print.summary.markowitz <- function(x, digits=max(3L, getOption("digits") - 3L), ...) {
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  gl <- x$glance
  .print_markowitz_header(x$fit,gl)
  cat("\n")
  stats::printCoefmat(x$coefficients,digits=digits,...)
  # the interval is in the Cholesky block below, at the summary level
  .print_zeta_sq(x$fit,gl,digits,interval=FALSE)
  zt <- x$zeta_sq_test
  if (!is.null(zt)) {
    ci <- zt$conf.int
    cat("\n",zt$method,":\n",sep="")
    cat("  estimate ",format(zt$estimate[[1]],digits=digits),
        ", ",format(100 * attr(ci,'conf.level'))," percent interval [",
        format(ci[1],digits=digits),", ",format(ci[2],digits=digits),"]\n",sep="")
    cat("  test of zero: chi-squared = ",format(zt$statistic[[1]],digits=digits),
        " on ",zt$parameter[['df']]," df, d^2 = ",format(zt$parameter[['d.sq']],digits=digits),
        ", p-value ",format.pval(zt$p.value,digits=digits),"\n",sep="")
  }
  invisible(x)
}

#for vim modeline: (do not edit)
# vim:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:et:nu:syn=r:ft=r
