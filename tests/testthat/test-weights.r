# Copyright 2026 Steven E. Pav. All Rights Reserved.
# Author: Steven E. Pav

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

# Created: 2026.11.30
# Copyright: Steven E. Pav, 2026
# Author: Steven E. Pav
# Comments: Steven E. Pav

# test weights: replication weights, normalize_wts, frequency weights.

# helpers#FOLDUP
set.char.seed <- function(str) {
  set.seed(as.integer(charToRaw(str)))
}
#UNFOLD

context("weights")#FOLDUP
# weights are replication weights (as in fromo): the second moment is
# sum_i w_i z_i z_i' / sum_i w_i with z = [1, f, x], so integer weights
# give the same estimate as duplicating rows.
# normalize_wts (default TRUE, as in fromo) controls the effective sample size
# in the variance: TRUE counts n observations, FALSE counts sum(w), exactly as
# if rows were duplicated.
dup_rows <- function(X,Feat,w,...) {
  idx <- rep(seq_len(nrow(X)),times=w)
  mp_vcov(X[idx,,drop=FALSE],feat=if (is.null(Feat)) NULL else Feat[idx,,drop=FALSE],...)
}
test_that("duplication weights in unconditional fit",{#FOLDUP
  set.char.seed("8a1b0c33-weights-unconditional")
  n <- 500; p <- 3
  X <- matrix(rnorm(n*p),ncol=p) + 0.1
  w <- sample(1:3,n,replace=TRUE)
  got <- mp_vcov(X,weights=w)
  expect_equal(unname(got$W),unname(dup_rows(X,NULL,w)$W))
})#UNFOLD
test_that("weights multiply returns and intercept, not only features",{#FOLDUP
  set.char.seed("8a1b0c33-weights-conditional")
  n <- 500; p <- 3
  X <- matrix(rnorm(n*p),ncol=p) + 0.1
  Feat <- matrix(rnorm(n*2),ncol=2)
  w <- sample(1:3,n,replace=TRUE)
  got <- mp_vcov(X,feat=Feat,weights=w)
  expect_equal(unname(got$W),unname(dup_rows(X,Feat,w)$W))
})#UNFOLD
test_that("normalize_wts=FALSE is exactly duplicated rows",{#FOLDUP
  set.char.seed("8a1b0c33-weights-freq")
  n <- 500; p <- 3
  X <- matrix(rnorm(n*p),ncol=p) + 0.1
  Feat <- matrix(rnorm(n),ncol=1)
  w <- sample(1:3,n,replace=TRUE)
  got <- mp_vcov(X,feat=Feat,weights=w,normalize_wts=FALSE)
  dup <- dup_rows(X,Feat,w)
  expect_equal(unname(got$W),unname(dup$W))
  expect_equal(unname(got$What),unname(dup$What))
  expect_equal(got$n,sum(w))
  # frequency weights are not defined for robust / HAC estimators
  skip_if_not_installed("sandwich")
  expect_error(mp_vcov(X,feat=Feat,weights=w,normalize_wts=FALSE,vcov.func=sandwich::vcovHAC))
})#UNFOLD
test_that("normalize_wts=TRUE: scale free, unit weights are no-op, any vcov.func",{#FOLDUP
  set.char.seed("8a1b0c33-weights-norm")
  n <- 500; p <- 3
  X <- matrix(rnorm(n*p),ncol=p) + 0.1
  Feat <- matrix(rnorm(n),ncol=1)
  w <- 1 + runif(n)
  got <- mp_vcov(X,feat=Feat,weights=w,normalize_wts=TRUE)
  expect_equal(got$n,n)
  ests <- c('mu','Ohat','W','What','n')
  expect_equal(mp_vcov(X,feat=Feat,weights=10 * w,normalize_wts=TRUE)[ests],got[ests])
  expect_equal(mp_vcov(X,feat=Feat,weights=rep(3,n),normalize_wts=TRUE)[ests],mp_vcov(X,feat=Feat,normalize_wts=TRUE)[ests])
  skip_if_not_installed("sandwich")
  expect_error(mp_vcov(X,feat=Feat,weights=w,vcov.func=sandwich::vcovHAC,normalize_wts=TRUE),NA)
})#UNFOLD
test_that("normal shortcut: error for survey weights, duplicated rows for frequency weights",{#FOLDUP
  set.char.seed("8a1b0c33-weights-normal")
  n <- 500; p <- 3
  X <- matrix(rnorm(n*p),ncol=p) + 0.1
  expect_error(mp_vcov(X,weights=1 + runif(n),vcov.func="normal"))
  w <- sample(1:3,n,replace=TRUE)
  got <- mp_vcov(X,weights=w,normalize_wts=FALSE,vcov.func="normal")
  dup <- dup_rows(X,Feat=NULL,w=w,vcov.func="normal")
  expect_equal(unname(got$W),unname(dup$W))
  expect_equal(unname(got$What),unname(dup$What))
  expect_equal(got$n,sum(w))
})#UNFOLD
test_that("bad weights are rejected",{#FOLDUP
  set.char.seed("8a1b0c33-weights-bad")
  n <- 200; p <- 3
  X <- matrix(rnorm(n*p),ncol=p)
  Feat <- matrix(rnorm(n),ncol=1)
  expect_error(mp_vcov(X,feat=Feat,weights=1:3))
  expect_error(mp_vcov(X,feat=Feat,weights=-rep(1,n)))
  expect_error(mp_vcov(X,feat=Feat,weights=rep(0,n)))
})#UNFOLD
#UNFOLD

#for vim modeline: (do not edit)
# vim:ts=2:sw=2:tw=79:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r:ai:si:cin:nu:fo=croql:cino=p0t0c5(0:
