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

# coerce X to a matrix, and if it has no colnames, name them
# prefix1, prefix2, ...; callers typically pass the deparsed
# argument, as in
#   X <- .set_coln(X,deparse(substitute(X),nlines=1))
.set_coln <- function(X,prefix) {
  X <- as.matrix(X)
  if (is.null(colnames(X)))
    colnames(X) <- paste0(prefix,seq_len(ncol(X)))
  X
}

# inverse vech. 
# take a vector x, and replicate out to matrix X such that
# x = vech(X)
#
# why isn't this in matrixcalc?
ivech <- function(x) { 
  n <- length(x)
  p <- (-0.5 + sqrt(2*n + 0.25))
  if (abs(p - round(p)) > 1e-4) stop('wrong sized input')
  M <- matrix(0,ncol=p,nrow=p)
  islo <- row(M) >= col(M)
  M[islo] <- x
  M <- t(M)
  M[islo] <- x
  return(M)
}
# vech(M): the lower triangle of M, by column
.vech <- function(M) {
  M <- as.matrix(M)
  x <- M[lower.tri(M,diag=TRUE)]
  dim(x) <- c(length(x),1)
  x
}
# elimination and duplication matrices, applied without forming them.
# with L and D the p^2 x p(p+1)/2 elimination and duplication matrices
# of Magnus and Neudecker, so that vech(A) = L vec(A) and
# vec(A) = D vech(A) for symmetric p x p A:
#   .elimination(X)  = L %*% X,  X has p^2 rows
#   .duplication(X)  = D %*% X,  X has p(p+1)/2 rows
#   .rduplication(X) = X %*% D,  X has p^2 columns
#
# D has a single 1 per row: vec(A)[i] = vech(A)[k[i]].
.dupl_idx <- function(p) {
  ii <- rep(seq_len(p),times=p)
  jj <- rep(seq_len(p),each=p)
  lo <- pmin(ii,jj)
  hi <- pmax(ii,jj)
  # magic formulat
  (lo - 1) * p - ((lo - 1) * (lo - 2)) / 2 + (hi - lo + 1)
}
.p_from_vec <- function(n) {
  p <- round(sqrt(n))
  if (p * p != n) stop('wrong sized input')
  p
}
.p_from_vech <- function(n) {
  p <- round(-0.5 + sqrt(2*n + 0.25))
  if (p * (p+1) != 2*n) stop('wrong sized input')
  p
}
# computes Elim %*% X
.elimination <- function(X) {
  X <- as.matrix(X)
  p <- .p_from_vec(nrow(X))
  X[which(lower.tri(diag(p),diag=TRUE)),,drop=FALSE]
}
# computes Dupp %*% X
.duplication <- function(X) {
  X <- as.matrix(X)
  p <- .p_from_vech(nrow(X))
  X[.dupl_idx(p),,drop=FALSE]
}
# computes X %*% Dupp
# column j of X D is the column of X at the vec position of the j-th
# lower triangular element (r,c), plus, off the diagonal, the column at
# the transposed position (c,r).
.rduplication <- function(X) {
  X <- as.matrix(X)
  p <- .p_from_vec(ncol(X))
  M <- diag(p)
  islo <- lower.tri(M,diag=TRUE)
  rr <- row(M)[islo]
  cc <- col(M)[islo]
  retv <- X[,(cc - 1) * p + rr,drop=FALSE]
  offd <- which(rr != cc)
  retv[,offd] <- retv[,offd] + X[,(rr[offd] - 1) * p + cc[offd]]
  dimnames(retv) <- NULL
  retv
}

# the inverse of a symmetric positive definite matrix, equilibrated by
# its diagonal: A^-1 = S (S A S)^-1 S, with S = diag(A)^-1/2. This is
# exact, but keeps solve from failing when the variables are on very
# different scales, as with tiny returns or features in large units.
.isolve <- function(A) {
  s <- 1 / sqrt(abs(diag(A)))
  s[!is.finite(s)] <- 1
  # not the most efficient way to do this, but
  ss <- outer(s,s)
  ss * solve(ss * A)
}
# x kron x
.xkronx <- function(x) {
  return(x %x% x)
}
# quadratic form: x' Sigma x
.qform <- function(Sigma,x) {
  return(t(x) %*% (Sigma %*% x))
}
# 'outer' quadratic form: x Sigma x'
.qoform <- function(Sigma,x) {
  return(x %*% (Sigma %*% t(x)))
}
# Projection: A' (A Sigma A')^-1 A
.Proj <- function(A,Sigma) {
  return(t(A) %*% solve(.qoform(Sigma,A),A))
}
# computes proj(M,Theta) and 
# (M'kronM') ((M Theta M')^-1 kron (M Theta M')^-1) (M kron M)
# except if M is NULL, we assume it is the identity matrix
# and so compute Theta^-1 and Theta^-1 kron Theta^-1
.theta_grinder <- function(Theta,M=NULL) {
  if (is.null(M)) {
    iT <- .isolve(Theta)
    iiT <- .xkronx(iT)
  } else {
    halfproj <- .isolve(.qoform(Theta,M))
    iT <- .qform(halfproj,M)
    #iT <- .Proj(M,Theta)  # redundant computations.
    iiT <- .xkronx(t(M)) %*% (.xkronx(halfproj) %*% .xkronx(M))
  }
  retval <- list(iT=iT,iiT=iiT)
  return(retval)
}

# vech(T Theta T') and its variance, from vech(Theta) and its variance.
# The map is linear: vech(T Theta T') = M vech(Theta), with
# M = L (T kron T) D, L the elimination and D the duplication matrix.
.congruence <- function(theta,Omega,Tmat) {
  Th <- ivech(theta)
  M <- .rduplication(.elimination(Tmat %x% Tmat))
  list(theta=.vech(Tmat %*% Th %*% t(Tmat)),Omega=M %*% Omega %*% t(M))
}

# vectors are one row
.as_rows <- function(M) {
  if (is.null(M) || !is.null(dim(M))) return(M)
  matrix(M,nrow=1,dimnames=list(NULL,names(M)))
}
# writes G = A J, for J of full row rank: A' is the least squares
# solution of J' A' = G', via QR of J'. nested is whether each row of G
# is in the rowspace of J, to a tolerance relative to that row's size.
.row_coords <- function(G,J,tol=1e-7) {
  qrj <- qr(t(J))
  if (qrj$rank < nrow(J))
    stop("Jmat must have full row rank")
  res <- qr.resid(qrj,t(G))
  nested <- all(sqrt(colSums(res^2)) <= tol * sqrt(rowSums(G^2)))
  list(coef=t(qr.coef(qrj,t(G))),nested=nested)
}

#for vim modeline: (do not edit)
# vim:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r
