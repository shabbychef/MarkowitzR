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
# Created: 2026.11.29
# Copyright: Steven E. Pav, 2026
# Author: Steven E. Pav <shabbychef@gmail.com>
# Comments: Steven E. Pav

# the variables of a + b + c, as a list of expressions. as in lm, a
# repeated variable appears once.
.plus_vars <- function(e,env) {
  as.list(attr(stats::terms(stats::as.formula(call('~',e),env=env)),'variables'))[-1L]
}
# check a constraint matrix has one column per asset and hedge, and if
# it has colnames, put its columns in that order.
.match_constraint <- function(M,nms,what) {
  if (is.null(M))
    return(NULL)
  if (is.null(dim(M)))
    M <- matrix(M,nrow=1,dimnames=list(NULL,names(M)))
  M <- as.matrix(M)
  if (ncol(M) != length(nms))
    stop(what," must have one column per asset and hedge (",length(nms),")")
  if (!is.null(colnames(M))) {
    if (!setequal(colnames(M),nms))
      stop("the colnames of ",what," do not match the assets and hedges")
    M <- M[,nms,drop=FALSE]
  }
  M
}

#' @title Markowitz portfolio inference, with a formula interface.
#'
#' @description
#'
#' Estimates the Markowitz coefficient, and its asymptotic variance, from
#' asset returns, optional features, and optional hedge assets named in
#' a formula. This is a user-friendly front end to \code{\link{mp_vcov}}, 
#' and computes the same thing.
#'
#' @details
#'
#' This function accepts specifications given by formula.
#' The formula has the form \code{assets ~ features | hedges}:
#' \itemize{
#' \item The left hand side names the asset returns, joined with \code{+},
#' as in \code{A + B + C}. A lone \code{.} means every column of
#' \code{data} not otherwise used as a feature, hedge, weight, or in
#' \code{subset}. The asset returns may be expressions; for returns in
#' excess of a risk-free rate or benchmark, write
#' \code{I(A - rf) + I(B - rf)}. There is no \code{offset}, as this
#' covers it.
#' \item The features are the right hand side before the \code{|}, and are
#' those of the linear conditional expectation model, where the expected
#' return of the assets is linear in the features. \code{~ 1} is the
#' unconditional model. \code{0 +} or \code{- 1} drops the intercept, and
#' then at least one feature is required. The features go through
#' \code{\link[stats]{model.matrix}}, so factors and transformations like
#' \code{log(x)} work.
#' \item The hedges, after the \code{|}, are the names of assets to hedge
#' against, joined with \code{+}. The portfolio is constrained to have
#' zero covariance with each hedge asset, and the hedge assets themselves
#' are held in it, so they get rows in the Markowitz coefficient. To
#' hedge against a portfolio of assets, use \code{Gmat}.
#' }
#'
#' Row \eqn{i} of \code{data} should hold the features known at time
#' \eqn{i} and the asset returns over the following period. Lagging the
#' features is up to the user.
#'
#' The hedge constraint is a row selecting each hedge asset, stacked on
#' top of \code{Gmat}, if given. \code{Jmat} and \code{Gmat} take one
#' column per asset and hedge, assets first; if they have colnames, those
#' are matched to the asset and hedge names.
#'
#' @param formula a formula of the form \code{assets ~ features | hedges};
#' see the details.
#' @param data a data frame holding the variables in the formula.
#' @param weights optional replication weights, evaluated in \code{data}
#' as in \code{\link[stats]{lm}}. See \code{\link{mp_vcov}}.
#' @param subset an optional expression selecting rows of \code{data}.
#' @param na.action a function for missing values, as in
#' \code{\link[stats]{lm}}; defaults to \code{getOption("na.action")}.
#' @param vcov.func a function which takes an object of class \code{lm},
#' and computes a variance-covariance matrix, or the string
#' \code{"normal"}. See \code{\link{mp_vcov}}.
#' @param Jmat an optional matrix constraining the portfolio to its
#' rowspace, with one column per asset and hedge.
#' @param Gmat an optional matrix of further hedging constraints, with one
#' column per asset and hedge.
#' @param normalize_wts whether the weights are survey weights (the
#' default) or frequency weights. See \code{\link{mp_vcov}}.
#' @param check_nesting whether to check that the hedge constraints lie
#' in the rowspace of \code{Jmat}, when both are given.
#' @param keep_theta whether to keep the estimated second moment and its
#' variance, needed by \code{\link{zeta_sq_test}} and
#' \code{\link[=confint.markowitz]{confint}} with \code{parm="zeta.sq"}
#' only for a \code{given} set of features that does not lead the
#' formula's features. See \code{\link{mp_vcov}}.
#' @return An object of class \code{c("mpfit","markowitz")}: the output
#' of \code{\link{mp_vcov}}, with the Markowitz coefficient named by
#' asset and feature (\code{"(Intercept)"} for the intercept), plus
#' \item{call}{the call.}
#' \item{formula}{the formula.}
#' \item{terms}{the terms of the features.}
#' \item{assets}{the names of the assets.}
#' \item{hedges}{the names of the hedge assets.}
#' \item{features}{the names of the features, excluding the intercept.}
#' \item{na.action}{the rows dropped for missing values, if any.}
#' The \code{Gmat} field holds the full hedging constraint used.
#' There are also \code{print}, \code{coef}, \code{vcov}, \code{nobs},
#' \code{\link[=confint.markowitz]{confint}},
#' \code{\link[=tidy.markowitz]{tidy}}, and
#' \code{\link[=glance.markowitz]{glance}} methods.
#' @seealso \code{\link{mp_vcov}}
#' @template etc
#' @template ref-SEP13
#' @export
#' @examples
#' set.seed(1001)
#' df <- data.frame(A=rnorm(500,mean=0.05),B=rnorm(500,mean=0.02),
#'                  MKT=rnorm(500,mean=0.03),divyld=rnorm(500))
#' # unconditional
#' mpfit(A + B ~ 1,df)
#' # hedged against MKT
#' mpfit(A + B ~ 1 | MKT,df)
#' # linear conditional expectation, every other column an asset
#' fit <- mpfit(. ~ divyld,df)
#' coef(fit)
#' # linear conditional expectation, hedging MKT
#' fit <- mpfit(. ~ divyld | MKT,df)
#' coef(fit)
mpfit <- function(formula,data,weights,subset,na.action,
                  vcov.func=vcov,Jmat=NULL,Gmat=NULL,
                  normalize_wts=TRUE,check_nesting=TRUE,keep_theta=FALSE) {
  cl <- match.call()
  vcov.name <- if (is.null(vcov.func)) 'vcov' else
    if (is.character(vcov.func)) vcov.func else deparse(substitute(vcov.func),nlines=1)
  if (!inherits(formula,'formula') || (length(formula) != 3))
    stop("formula must be two-sided, as in assets ~ features | hedges")
  fenv <- environment(formula)

  # pick apart the formula#FOLDUP
  lhs <- formula[[2]]
  rhs <- formula[[3]]
  hedge_exprs <- list()
  if (is.call(rhs) && identical(rhs[[1]],as.name('|'))) {
    hedge_exprs <- .plus_vars(rhs[[3]],fenv)
    rhs <- rhs[[2]]
    if (!all(vapply(hedge_exprs,is.name,logical(1))))
      stop("hedges must be plain column names")
  }
  hedges <- vapply(hedge_exprs,as.character,character(1))
  feat_terms <- stats::terms(stats::as.formula(call('~',rhs),env=fenv))
  feat_exprs <- as.list(attr(feat_terms,'variables'))[-1L]
  feat_vars <- all.vars(rhs)
  fit.intercept <- (attr(feat_terms,'intercept') == 1)

  if (identical(lhs,as.name('.'))) {
    if (missing(data))
      stop("'.' on the left hand side needs data")
    used <- c(feat_vars,hedges,
              if (!missing(weights)) all.vars(cl$weights),
              if (!missing(subset)) all.vars(cl$subset))
    asset_exprs <- lapply(setdiff(names(data),used),as.name)
    if (length(asset_exprs) < 1)
      stop("no columns of data are left to be assets")
  } else {
    asset_exprs <- .plus_vars(lhs,fenv)
  }

  # no variable in two roles
  asset_vars <- unique(unlist(lapply(asset_exprs,all.vars)))
  dupes <- c(intersect(asset_vars,feat_vars),intersect(asset_vars,hedges),
             intersect(feat_vars,hedges))
  if (length(dupes) > 0)
    stop("variables used in more than one role: ",paste(unique(dupes),collapse=", "))
  #UNFOLD

  # one model frame, for joint missing value handling, weights and subset#FOLDUP
  mf_vars <- c(asset_exprs,feat_exprs,hedge_exprs)
  mf <- cl[c(1L,match(c('data','subset','weights','na.action'),names(cl),0L))]
  mf$formula <- stats::reformulate(vapply(mf_vars,deparse,character(1),
                                          backtick=TRUE,nlines=1),env=fenv)
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf,parent.frame())

  # the model frame leads with the assets
  assets <- names(mf)[seq_along(asset_exprs)]
  XH <- mf[c(assets,hedges)]
  isnum <- vapply(XH,function(v) is.numeric(v) && is.null(dim(v)),logical(1))
  if (!all(isnum))
    stop("asset and hedge columns must be numeric: ",paste(c(assets,hedges)[!isnum],collapse=", "))
  XH <- as.matrix(XH)
  # model.matrix picks the feature columns from the model frame by name.
  mm <- stats::model.matrix(feat_terms,mf)
	# drop the intercept because we deal with it explicitly later.
  feat <- mm[,colnames(mm) != '(Intercept)',drop=FALSE]
  features <- colnames(feat)
  if (ncol(feat) == 0) {
    if (!fit.intercept)
      stop("a formula without an intercept needs at least one feature")
    feat <- NULL
  }
  wts <- stats::model.weights(mf)
  #UNFOLD

  # constraints#FOLDUP
  allnames <- c(assets,hedges)
  Jmat <- .match_constraint(Jmat,allnames,'Jmat')
  Gmat <- .match_constraint(Gmat,allnames,'Gmat')
  nh <- length(hedges)
  if (nh > 0) {
    Gsel <- cbind(matrix(0,nrow=nh,ncol=length(assets)),diag(nh))
    colnames(Gsel) <- allnames
    Gmat <- rbind(Gsel,Gmat)
  }
  #UNFOLD

  retv <- mp_vcov(XH,feat=feat,vcov.func=vcov.func,fit.intercept=fit.intercept,
                  weights=wts,Jmat=Jmat,Gmat=Gmat,check_nesting=check_nesting,
                  normalize_wts=normalize_wts,keep_theta=keep_theta)

  # name things as model.matrix does
  if (fit.intercept)
    colnames(retv$W)[1] <- '(Intercept)'
  if (!is.null(retv$chol.V))
    colnames(retv$chol.V) <- colnames(retv$W)
  Wnames <- outer(rownames(retv$W),colnames(retv$W),FUN=function(x,y) { paste(x,"x",y) })
  dimnames(retv$What) <- list(as.vector(Wnames),as.vector(Wnames))

  retv$vcov.name <- vcov.name
  retv$call <- cl
  retv$formula <- formula
  retv$terms <- feat_terms
  retv$assets <- assets
  retv$hedges <- hedges
  retv$features <- features
  retv$na.action <- attr(mf,'na.action')
  class(retv) <- c('mpfit',class(retv))
  return(retv)
}

#' @title Print an mpfit object
#'
#' @description
#'
#' Prints the call, then the fit as \code{\link{print.markowitz}} does.
#'
#' @param x an object of class \code{mpfit}.
#' @param ... passed on to \code{\link{print.markowitz}}.
#' @return \code{x}, invisibly.
#' @seealso \code{\link{mpfit}}
#' @template etc
#' @export
print.mpfit <- function(x, ...) {
  cat("\nCall:\n",paste(deparse(x$call),sep="\n",collapse="\n"),"\n\n",sep="")
  NextMethod()
}

#for vim modeline: (do not edit)
# vim:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r
