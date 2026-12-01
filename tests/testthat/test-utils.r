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

# test the elimination and duplication helpers against their
# defining identities.

# helpers#FOLDUP
set.char.seed <- function(str) {
	set.seed(as.integer(charToRaw(str)))
}
# the explicit matrices, built the slow way, by applying the helpers
# to the identity.
L_mat <- function(p) { MarkowitzR:::.elimination(diag(p*p)) }
D_mat <- function(p) { MarkowitzR:::.duplication(diag(p*(p+1)/2)) }
#UNFOLD

context("elimination and duplication")#FOLDUP
test_that("vech and ivech invert each other",{#FOLDUP
	set.char.seed("b1d3c7a2-1e5f-4a8b-9c0d-2f6e8a4b7c91")
	for (p in 1:7) {
		x <- rnorm(p*(p+1)/2)
		expect_equal(as.numeric(MarkowitzR:::.vech(MarkowitzR:::ivech(x))),x)
	}
})#UNFOLD
test_that("L vec(A) = vech(A) and D vech(A) = vec(A)",{#FOLDUP
	set.char.seed("5e0a9d14-7b2c-4f63-a8e1-c3d92b6f0e57")
	for (p in 1:7) {
		A <- crossprod(matrix(rnorm(p*p),p,p))
		vecA <- A
		dim(vecA) <- c(p*p,1)
		vechA <- MarkowitzR:::.vech(A)
		expect_equal(MarkowitzR:::.elimination(vecA),vechA)
		expect_equal(MarkowitzR:::.duplication(vechA),vecA)
		# vech(A) is the lower triangle, by column
		expect_equal(as.numeric(vechA),A[lower.tri(A,diag=TRUE)])
	}
})#UNFOLD
test_that("helpers agree with multiplying by the explicit matrices",{#FOLDUP
	set.char.seed("a47f2c90-3d18-4b5e-96c2-8e0b1f7d3a64")
	for (p in 1:7) {
		q <- p*(p+1)/2
		L <- L_mat(p)
		D <- D_mat(p)
		expect_equal(dim(L),c(q,p*p))
		expect_equal(dim(D),c(p*p,q))
		# D has a single 1 per row; L D is the identity
		expect_equal(rowSums(D),rep(1,p*p))
		expect_equal(L %*% D,diag(q))
		A <- matrix(rnorm(p*p*3),p*p,3)
		B <- matrix(rnorm(q*2),q,2)
		C <- matrix(rnorm(4*p*p),4,p*p)
		expect_equal(MarkowitzR:::.elimination(A),L %*% A)
		expect_equal(MarkowitzR:::.duplication(B),D %*% B)
		expect_equal(MarkowitzR:::.rduplication(C),C %*% D)
	}
})#UNFOLD
test_that("helpers reject wrongly sized input",{#FOLDUP
	expect_error(MarkowitzR:::.elimination(matrix(1,5,2)))
	expect_error(MarkowitzR:::.duplication(matrix(1,4,2)))
	expect_error(MarkowitzR:::.rduplication(matrix(1,2,7)))
})#UNFOLD
#UNFOLD

#for vim modeline: (do not edit)
# vim:ts=2:sw=2:tw=79:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r:ai:si:cin:nu:fo=croql:cino=p0t0c5(0:
