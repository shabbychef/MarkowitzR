# Copyright 2014-2020 Steven E. Pav. All Rights Reserved.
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

# Created: 2014.01.31
# Copyright: Steven E. Pav, 2014
# Author: Steven E. Pav
# Comments: Steven E. Pav

# 2FIX:
# Should also modify to include the theta estimates.

#' @title Estimate Markowitz Portfolio
#'
#' @description
#'
#' Estimates the Markowitz Portfolio or Markowitz Coefficient subject
#' to subspace and hedging constraints, and heteroskedasticity.
#'
#' @details
#'
#' Suppose that the expectation of \eqn{p}-vector \eqn{x} is linear
#' in the \eqn{f}-vector \eqn{f}, but the covariance of \eqn{x} is
#' stationary and independent of \eqn{f}. The 'Markowitz Coefficient' 
#' is the \eqn{p \times f}{p x f} matrix \eqn{W} such that, 
#' conditional on observing \eqn{f}, the portfolio \eqn{Wf} maximizes
#' Sharpe. When \eqn{f} is the constant 1, the Markowitz Coefficient
#' is the traditional Markowitz Portfolio.
#'
#' Given \eqn{n} observations of the returns and features, given
#' as matrices \eqn{X, F}, this code computes the Markowitz Coefficient
#' along with the variance-covariance matrix of the Coefficient and the
#' precision matrix.  One may also give optional matrices \eqn{J, G}
#' which define subspace and hedging constraints. Briefly, they constrain
#' the portfolio optimization problem to portfolios in the row space of
#' \eqn{J} and with zero covariance with the rows of \eqn{G}. It must 
#' be the case that the rows of \eqn{J} span the rows of \eqn{G}. 
#' \eqn{J} defaults to the \eqn{p \times p}{p x p} identity matrix, 
#' and \eqn{G} defaults to a null matrix.
#'
#' One may give optional \emph{replication weights}.
#' To account for conditional heteroskedasticity, these should be inverse
#' conditional variance. 
#' 
#' One may use the default method for computing covariance,
#' via the \code{\link{vcov}} function, or via a \dQuote{fancy} estimator,
#' like \code{sandwich:vcovHAC}, \code{sandwich:vcovHC}, \emph{etc.}
#'
#' @param X an \eqn{n \times p}{n x p} matrix of observed returns.
#' @param feat an optional \eqn{n \times f}{n x f} matrix of observed features.
#' defaults to none, in which case \code{fit.intercept} must be
#' \code{TRUE}. If \code{fit.intercept} is true, ones will be prepended
#' to the features.
#' @param weights an optional \eqn{n} vector of nonnegative replication
#' weights. The second moment of the intercept, features and returns is
#' estimated as the weighted mean, so integer weights give the same
#' estimate as repeating rows. To account for conditional
#' heteroskedasticity, weights should be inverse variance values,
#' \eqn{1/\sigma_t^2}{1/sigma_t^2}. 
#' Rows where the returns, features or weights are missing are dropped. 
#' When \code{vcov.func="normal"} we require \code{normalize_wts=FALSE}. 
#' Defaults to equal weights.
#' @param normalize_wts a boolean controlling weight normalization,
#' which affects the variance estimates.
#' When true, the default, the weights are rescaled to
#' have mean 1 and treated as \emph{survey weights}:
#' the effective sample size is the number of rows, including those with
#' zero weight, and any \code{vcov.func} may be used. 
#' With the default \code{vcov.func} this gives the linearization (sandwich) 
#' variance of the weighted mean used for survey data; see Lumley (2010).
#' When false, the weights are \emph{frequency weights}: the effective
#' sample size is the sum of the weights, and the estimate is exactly that
#' of repeating rows. For now, frequency weights are only
#' supported with the default \code{vcov.func} or \code{"normal"}, as robust
#' and HAC estimators are not defined for them. Conversely,
#' \code{vcov.func="normal"} with weights requires frequency weights, since
#' the Gaussian shortcut does not hold for survey weights (\emph{e.g.}
#' inverse variance weights under conditional heteroskedasticity, where returns
#' are a scale mixture of normals). 
#' Normalization is ignored when \code{weights} is \code{NULL}.
#' @param Jmat an optional \eqn{p_j \times p}{pj x p} matrix of the
#' subspace in which we constrain portfolios. Defaults essentially to the
#' \eqn{p \times p}{p x p} identity matrix.
#' The computation is done for the \eqn{p_j} portfolios \code{Jmat x},
#' so its cost depends on \eqn{p_j}, not \eqn{p}; the results are then
#' mapped back to the \eqn{p} assets.
#' A vector is taken as a single row.
#' @param Gmat an optional \eqn{p_g \times p}{pg x p} matrix of the
#' subspace to which we constrain portfolios to have zero covariance. 
#' The rowspace of \code{Gmat} must be spanned by the rowspace of \code{Jmat}.
#' Defaults essentially to the \eqn{0 \times p}{0 x p} empty matrix.
#' A vector is taken as a single row.
#' @param check_nesting if Gmat and Jmat are both given and this is true,
#' checks that the rowspace of \code{Gmat} is in that of \code{Jmat},
#' to a tolerance relative to the size of each row of \code{Gmat}.
#' Otherwise assumes it is; if it is not, \code{Gmat} is in effect
#' replaced by its projection onto the rowspace of \code{Jmat}.
#' @param keep_theta whether to keep the estimated second moment and its
#' variance in the result, as \code{Theta} and \code{Theta.vcov}. These
#' cost no extra computation, but \code{Theta.vcov} is as large as
#' \code{Ohat}. The Cholesky inference of \code{\link{zeta_sq_test}} and
#' \code{\link[=confint.markowitz]{confint}} with \code{parm="zeta.sq"}
#' needs them only for a \code{given} set of features that does not lead
#' the features of the fit; otherwise it uses \code{chol.V}.
#'
#' @inheritParams theta_vcov
#' @keywords univar 
#'
#' @return an object of class \code{markowitz}, a list containing the
#' following components:
#' \item{mu}{Letting \eqn{r = f + p + fit.intercept}, this is a 
#' \eqn{q = (r)(r+1)/2} vector. It is the \eqn{vech(\Theta^{-1})}.
#' It is a one-column matrix, with rownames as in \code{\link{itheta_vcov}}.}
#' \item{Ohat}{The \eqn{q \times q}{q x q} estimated variance covariance 
#' matrix of \code{mu}, with the same names.}
#' \item{W}{The estimated Markowitz coefficient, a 
#' \eqn{p \times (fit.intercept + f)}{p x (fit.intercept + f)} matrix. The
#' first column corresponds to the intercept term if it is fit. Note that
#' for convenience this function performs the sign flip, which is not performed
#' on \code{mu}.}
#' \item{What}{The estimated variance covariance matrix of \code{vec(W)}.
#' Letting \eqn{s = p(fit.intercept + f)}, this is a \eqn{s \times s}{s x s}
#' matrix.}
#' \item{widxs}{The indices into \code{mu} giving \code{W}, and into
#' \code{Ohat} giving \code{What}.}
#' \item{n}{The effective sample size: the number of rows used, after
#' those with missing values are dropped, or, with frequency weights
#' (\code{normalize_wts=FALSE}), the sum of the weights.}
#' \item{zeta.sq}{The estimated squared signal-noise ratio of the
#' Markowitz portfolio: for an unconditional fit, \eqn{\zeta^2}; with
#' features, this is the Hotelling-Lawley trace
#' \eqn{tr(\Sigma^{-1} B \Gamma B')}{tr(Sigma^-1 B Gamma B')}, where
#' \eqn{\Gamma} is the second moment of the features; with \code{Gmat},
#' the gain over the hedges. Computed from the sample second moment,
#' which is weighted if \code{weights} are given. With features this is
#' the expected conditional squared signal-noise ratio, not the squared
#' signal-noise ratio of the dynamic strategy that holds the conditional
#' Markowitz portfolio: the variation of the conditional mean adds to the
#' variance of that strategy, so its ratio is somewhat smaller, though
#' close when the signal is small.}
#' \item{ff}{The number of features plus \code{as.numeric(fit.intercept)}.}
#' \item{p}{The number of assets.}
#' \item{fit.intercept, Jmat, Gmat, weights, normalize_wts}{The
#' corresponding inputs.}
#' \item{vcov.name}{The \code{vcov.func} used, as a string.}
#' \item{chol.V, chol.V.vcov}{The block of the Cholesky factor of the
#' second moment used for inference on \code{zeta.sq}: the
#' \eqn{(p-g) \times ff}{(p-g) x ff} matrix \eqn{V} of
#' \code{\link[=confint.markowitz]{confint}}, for the assets after the
#' hedges (with \code{Jmat}, the \code{Jmat} portfolios), and the
#' estimated variance covariance of its \eqn{vec}. Its squared norm is
#' \code{zeta.sq}. \code{NULL} if the factorization fails.}
#' \item{Theta, Theta.vcov}{Only when \code{keep_theta} is true: the
#' estimated \eqn{vech(\Theta)}, before any \code{Gmat} is applied, and
#' its estimated variance covariance matrix, as returned by
#' \code{\link{theta_vcov}}. With a \code{Jmat}, these are for the
#' features and the \eqn{p_j} portfolios \code{Jmat x}, not for the
#' \eqn{p} assets.}
#'
#' There are \code{print}, \code{coef}, \code{vcov}, \code{nobs},
#' \code{\link[=confint.markowitz]{confint}},
#' \code{\link[=tidy.markowitz]{tidy}} and
#' \code{\link[=glance.markowitz]{glance}} methods for this class,
#' and \code{\link{zeta_sq_test}} tests the squared signal-noise ratio.
#' For a formula interface, see \code{\link{mpfit}}.
#'
#' @seealso \code{\link{theta_vcov}}, \code{\link{itheta_vcov}}
#' @rdname mp_vcov
#' @export 
#' @template etc
#' @template ref-SEP13
#' @references
#'
#' Lumley, Thomas. "Complex Surveys: A Guide to Analysis Using R."
#' Wiley, 2010. \doi{10.1002/9780470580066}
#'
#' @examples 
#' # unconditional returns
#' set.seed(1001)
#' X <- matrix(rnorm(1000*3),ncol=3)
#' ism <- mp_vcov(X,fit.intercept=TRUE)
#' walds <- ism$W / sqrt(diag(ism$What))
#' print(t(walds))
#' # subspace constraint
#' Jmat <- matrix(rnorm(6),ncol=3)
#' ism <- mp_vcov(X,fit.intercept=TRUE,Jmat=Jmat)
#' walds <- ism$W / sqrt(diag(ism$What))
#' print(t(walds))
#' # hedging constraint
#' Gmat <- matrix(1,nrow=1,ncol=3)
#' ism <- mp_vcov(X,fit.intercept=TRUE,Gmat=Gmat)
#' walds <- ism$W / sqrt(diag(ism$What))
#' 
#' # now conditional expectation:
#'
#' # generate data with given W, Sigma
#' Xgen <- function(W,Sigma,Feat) {
#'  Btrue <- Sigma %*% W
#'  Xmean <- Feat %*% t(Btrue)
#'  Shalf <- chol(Sigma)
#'  X <- Xmean + matrix(rnorm(prod(dim(Xmean))),ncol=dim(Xmean)[2]) %*% Shalf
#' }
#' 
#' n.feat <- 2
#' n.ret <- 8
#' n.obs <- 10000
#' set.seed(101)
#' Feat <- matrix(rnorm(n.obs * n.feat),ncol=n.feat)
#' Wtrue <- 10 * matrix(rnorm(n.feat * n.ret),ncol=n.feat)
#' Sigma <- cov(matrix(rnorm(100*n.ret),ncol=n.ret))
#' Sigma <- Sigma + diag(seq(from=1,to=3,length.out=n.ret))
#' X <- Xgen(Wtrue,Sigma,Feat)
#' ism <- mp_vcov(X,feat=Feat,fit.intercept=TRUE)
#' Wcomp <- cbind(0,Wtrue)
#' errs <- ism$W - Wcomp
#' dim(errs) <- c(length(errs),1)
#' Zerr <- solve(t(chol(ism$What)),errs)
#'
mp_vcov <- function(X,feat=NULL,vcov.func=vcov,fit.intercept=TRUE,
                    weights=NULL,Jmat=NULL,Gmat=NULL,check_nesting=TRUE,
                    normalize_wts=TRUE,keep_theta=FALSE) {
  # before vcov.func is touched, so this is what the caller wrote
  vcov.name <- if (is.null(vcov.func)) 'vcov' else
    if (is.character(vcov.func)) vcov.func else deparse(substitute(vcov.func),nlines=1)
  X <- .set_coln(X,deparse(substitute(X),nlines=1))
  if (is.null(feat) && !fit.intercept) {
    stop("must give features feat if fit.intercept is False")
  }
  Jmat <- .as_rows(Jmat)
  Gmat <- .as_rows(Gmat)
  if (!is.null(Jmat) && !is.null(Gmat)) {
    # Gmat = GJ Jmat
    GJ <- .row_coords(as.matrix(Gmat),as.matrix(Jmat))
    if (check_nesting && !GJ$nested) {
      stop("If Jmat and Gmat are given, the rowspace of Gmat must be in the rowspace of Jmat")
    }
  }
  if (is.null(vcov.func))  # belt and suspenders defaults
    vcov.func=vcov

  if (!is.null(feat)) {
    feat <- .set_coln(feat,deparse(substitute(feat),nlines=1))
    f <- dim(feat)[2]
  } else {
    f <- 0
  }
  p <- dim(X)[2]
  ff <- f + as.numeric(fit.intercept)

  # pads out a matrix M with zeroes corresponding to the ff features.
  twidlize <- function(M) { 
    rbind(cbind(diag(ff),matrix(0,nrow=ff,ncol=dim(M)[2])),
          cbind(matrix(0,nrow=dim(M)[1],ncol=ff),M)) 
  }
  if (is.null(Jmat)) {
    if (is.null(feat)) {
      XY <- as.matrix(X)
    } else {
      XY <- cbind(as.matrix(feat),as.matrix(X))
    }
    # compute second moment and variance/covariance;
    # missing values, and weights, are dealt with here:
    asymv <- .theta_vcov(XY,fit.intercept=fit.intercept,
                         vcov.func=vcov.func,weights=weights,
                         normalize_wts=normalize_wts)
    Theta <- ivech(asymv$mu)
    up.t <- .theta_grinder(Theta,M=NULL)
    PTheta <- up.t$iT
    preH <- up.t$iiT

    if (!is.null(Gmat)) {
      Gtwid <- twidlize(Gmat)
      down.t <- .theta_grinder(Theta,M=Gtwid)
      PTheta <- PTheta - down.t$iT
      preH <- preH - down.t$iiT
    }
    mu <- .vech(PTheta)
    # the feature block of PTheta is Gamma^-1 + B' Sigma^-1 B, less the
    # same for the hedges, with Gamma the second moment of the features;
    # so the Hotelling-Lawley trace, tr(Sigma^-1 B Gamma B'), is
    # tr(PTheta_11 Gamma) - ff, or the gain over the hedges.
    fidx <- seq_len(ff)
    zeta.sq <- sum(PTheta[fidx,fidx] * Theta[fidx,fidx]) - ff * as.numeric(is.null(Gmat))

    # H = - L preH D
    H.mat <- - .rduplication(.elimination(preH))
    Ohat <- (H.mat) %*% asymv$Ohat %*% t(H.mat)
    Ynames <- rownames(asymv$mu)
    nobs <- asymv$n
    kept <- asymv
    # the Cholesky block, for inference on zeta.sq; small, unlike
    # Theta.vcov. NULL if it fails, e.g. for a degenerate Gmat.
    cholv <- tryCatch(.chol_block(asymv$mu,asymv$Ohat,ff,G=if (is.null(Gmat)) NULL else as.matrix(Gmat)),error=function(e) NULL)
    if (!is.null(cholv) && is.null(Gmat))
      rownames(cholv$V) <- colnames(X)
  } else {
    # the problem depends on the returns only through the pj portfolios
    # Jmat x, so solve it for those, then map back to the assets via
    # PTheta = Jtwid' PTheta_J Jtwid, which is linear in PTheta_J.
    J <- as.matrix(Jmat)
    if (qr(t(J))$rank < nrow(J))
      stop("Jmat must have full row rank")
    XJ <- as.matrix(X) %*% t(J)
    colnames(XJ) <- if (is.null(rownames(J))) paste0('J',seq_len(nrow(J))) else rownames(J)
    # recursive call!
    sub <- mp_vcov(XJ,feat=feat,vcov.func=vcov.func,fit.intercept=fit.intercept,
                   weights=weights,Gmat=if (is.null(Gmat)) NULL else GJ$coef,
                   normalize_wts=normalize_wts,keep_theta=keep_theta)
    back <- .congruence(sub$mu,sub$Ohat,t(twidlize(J)))
    mu <- back$theta
    Ohat <- back$Omega
    # the feature block, and so the trace, is unchanged
    zeta.sq <- sub$zeta.sq
    zn <- c(if (fit.intercept) 'Intercept',colnames(feat),colnames(X))
    TF <- outer(seq_along(zn),seq_along(zn),FUN=">=")
    Ynames <- paste(zn[col(TF)[TF]],"x",zn[row(TF)[TF]])
    nobs <- sub$n
    kept <- list(mu=sub$Theta,Ohat=sub$Theta.vcov)
    cholv <- if (is.null(sub$chol.V)) NULL else list(V=sub$chol.V,vcov=sub$chol.V.vcov)
  }

  # same vech order and names as itheta_vcov
  dim(mu) <- c(length(mu),1)
  rownames(mu) <- Ynames
  dimnames(Ohat) <- list(Ynames,Ynames)

  # figure out indices of interest and then subselect!
  botidx <- 0:(ff-1) * p + sapply(0:(ff-1),function(n)sum((ff-n):ff))
  widxs <- outer(1:p,botidx,"+") 
  dim(widxs) <- c(length(widxs),1)

  # sign flip to get Markowitz Coefficient ...
  W <- - mu[widxs]
  dim(W) <- c(p,ff)
  rownames(W) <- colnames(X)
  colnames(W)[(1:f) + as.numeric(fit.intercept)] <- colnames(feat)
  if (fit.intercept)
    colnames(W)[1] <- "Intercept"

  if (!is.null(cholv))
    colnames(cholv$V) <- colnames(W)

  What <- Ohat[widxs,widxs,drop=FALSE]
  Wnames <- outer(rownames(W),colnames(W),FUN=function(x,y) { paste(x,"x",y) })
  dim(Wnames) <- c(length(Wnames),1)
  rownames(What) <- Wnames
  colnames(What) <- Wnames

  retval <- list(mu=mu,
                 Ohat=Ohat,
                 W=W,
                 What=What,
                 widxs=widxs,
                 n=nobs,
                 zeta.sq=zeta.sq,
                 chol.V=cholv$V,
                 chol.V.vcov=cholv$vcov,
                 p=p,
                 ff=ff,
                 fit.intercept=fit.intercept,
                 Jmat=Jmat,
                 Gmat=Gmat,
                 weights=weights,
                 normalize_wts=normalize_wts,
                 vcov.name=vcov.name)
  if (keep_theta) {
    retval$Theta <- kept$mu
    retval$Theta.vcov <- kept$Ohat
  }
  class(retval) <- 'markowitz'
  return(retval)
}

#for vim modeline: (do not edit)
# vim:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r
