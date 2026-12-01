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

# test the methods on markowitz objects, as returned by mp_vcov.

# helpers#FOLDUP
set.char.seed <- function(str) {
	set.seed(as.integer(charToRaw(str)))
}
# what mpfit will return: mp_vcov output, with the hedges named.
as_mpfit <- function(fit,hedges) {
	fit$hedges <- hedges
	class(fit) <- c('mpfit',class(fit))
	fit
}
# squared Sharpe of the Markowitz portfolio, the ML way
zeta_sq <- function(X) {
	X <- as.matrix(X)
	n <- nrow(X)
	mu <- colMeans(X)
	Sig <- cov(X) * (n-1) / n
	as.numeric(t(mu) %*% solve(Sig,mu))
}
#UNFOLD

context("broom methods")#FOLDUP
test_that("tidy matches W and What",{#FOLDUP
	set.char.seed("e3a1f0b7-52c4-4d9e-8a16-7b0c3f9d2e48")
	X <- matrix(rnorm(400*3,mean=0.05),ncol=3)
	colnames(X) <- c('A','B','C')
	Feat <- matrix(rnorm(400*2),ncol=2)
	colnames(Feat) <- c('f1','f2')
	fit <- mp_vcov(X,feat=Feat)
	expect_s3_class(fit,'markowitz')
	td <- tidy.markowitz(fit)
	expect_equal(nrow(td),3 * 3)
	expect_equal(names(td),c('response','term','estimate','std.error','statistic','p.value','hedge'))
	# grouped by asset
	expect_equal(td$response,rep(c('A','B','C'),each=3))
	expect_equal(td$term,rep(c('Intercept','f1','f2'),times=3))
	for (iii in seq_len(nrow(td))) {
		expect_equal(td$estimate[iii],fit$W[td$response[iii],td$term[iii]])
		wname <- paste(td$response[iii],'x',td$term[iii])
		expect_equal(td$std.error[iii],sqrt(fit$What[wname,wname]))
	}
	expect_equal(td$statistic,td$estimate / td$std.error)
	expect_true(all(td$p.value >= 0 & td$p.value <= 1))
	expect_false(any(td$hedge))

	tdc <- tidy.markowitz(fit,conf.int=TRUE,conf.level=0.9)
	expect_equal(tdc$conf.high - tdc$estimate,qnorm(0.95) * tdc$std.error)
	expect_equal(tdc$estimate - tdc$conf.low,qnorm(0.95) * tdc$std.error)

	expect_equal(coef(fit),fit$W)
	expect_equal(vcov(fit),fit$What)
})#UNFOLD
test_that("tidy flags hedges",{#FOLDUP
	set.char.seed("1b7d9e24-c8f3-4a05-b6e2-03f5a8c71d9e")
	X <- matrix(rnorm(400*3,mean=0.05),ncol=3)
	colnames(X) <- c('A','B','H')
	fit <- mp_vcov(X,Gmat=matrix(c(0,0,1),nrow=1))
	# mp_vcov does not name hedges
	expect_false(any(tidy.markowitz(fit)$hedge))
	td <- tidy.markowitz(as_mpfit(fit,hedges='H'))
	expect_equal(td$hedge,td$response == 'H')
})#UNFOLD
test_that("glance reports zeta.sq",{#FOLDUP
	# just make sure that glance and zeta_sq_test
	# return the same thing on a markowitzobject.
	set.char.seed("7c2e5a90-d14b-4f38-9e7a-b6d0c2f83a15")
	X <- matrix(rnorm(500*3,mean=0.08),ncol=3)
	colnames(X) <- c('A','B','H')

	fit <- mp_vcov(X)
	gl <- glance.markowitz(fit)
	expect_equal(nrow(gl),1)
	expect_equal(gl$nobs,500)
	expect_equal(gl$n.assets,3)
	expect_equal(gl$n.hedges,0)
	expect_equal(gl$n.features,0)
	expect_true(gl$intercept)
	expect_false(gl$weighted)
	expect_equal(gl$vcov,'vcov')
	expect_equal(gl$zeta.sq,zeta_sq(X))
	# the Cholesky interval and test, with or without the second moment
	gl1 <- glance.markowitz(mp_vcov(X,keep_theta=TRUE))
	expect_false(any(is.na(gl[,c('conf.low','conf.high','p.value')])))
	expect_equal(gl,gl1)
	expect_equal(c(gl$conf.low,gl$conf.high),as.numeric(confint(fit,parm='zeta.sq')))
	expect_equal(gl$p.value,zeta_sq_test(fit)$p.value)
	expect_equal(gl$zeta.sq,zeta_sq_test(fit)$estimate[[1]])

	# hedged: the Rao/Giri statistic
	G <- matrix(c(0,0,1),nrow=1)
	fit <- mp_vcov(X,Gmat=G)
	gl <- glance.markowitz(fit)
	expect_equal(gl$n.assets,3)
	expect_equal(gl$n.hedges,0)
	expect_equal(gl$zeta.sq,zeta_sq(X) - zeta_sq(X[,'H']))
	gl <- glance.markowitz(as_mpfit(fit,hedges='H'))
	expect_equal(gl$n.assets,2)
	expect_equal(gl$n.hedges,1)
	expect_equal(gl$zeta.sq,zeta_sq(X) - zeta_sq(X[,'H']))
	# a subspace constraint is not a hedge
	J <- matrix(c(1,1,0,0,0,1),nrow=2,byrow=TRUE)
	expect_equal(glance.markowitz(mp_vcov(X,Jmat=J))$zeta.sq,zeta_sq(X %*% t(J)))

	# conditional: the Hotelling-Lawley trace, as zeta_sq_test computes it
	Feat <- matrix(rnorm(500),ncol=1)
	X[,1] <- X[,1] + 0.2 * Feat[,1]
	gl <- glance.markowitz(mp_vcov(X,feat=Feat,vcov.func="normal"))
	expect_equal(gl$n.features,1)
	expect_equal(gl$vcov,'normal')
	ztest <- function(...) zeta_sq_test(mp_vcov(...,keep_theta=TRUE))$estimate[[1]]
	expect_equal(gl$zeta.sq,ztest(X,feat=Feat))

	test_fit <- function(...) {
		fit1 <- mp_vcov(...)
		fit2 <- mp_vcov(...,keep_theta=TRUE)
		expect_equal(glance.markowitz(fit1)$zeta.sq,zeta_sq_test(fit2)$estimate[[1]])
	}
	test_fit(X)
	test_fit(X,feat=Feat,Gmat=G)
	test_fit(X,feat=Feat,Jmat=J)
	test_fit(X,feat=Feat,fit.intercept=FALSE)
	w <- runif(500)
	test_fit(X,feat=Feat,weights=w)

	expect_output(print(mp_vcov(X,feat=Feat)),'Hotelling-Lawley trace')
	expect_output(print(mp_vcov(X,feat=Feat,keep_theta=TRUE)),'95 percent interval')

	# weighted
	gl <- glance.markowitz(mp_vcov(X,weights=runif(500)))
	expect_equal(gl$vcov,'vcov')
	expect_true(gl$weighted)
	if (requireNamespace('sandwich',quietly=TRUE)) {
		gl <- glance.markowitz(mp_vcov(X,vcov.func=sandwich::vcovHAC))
		expect_equal(gl$vcov,'sandwich::vcovHAC')
	}
})#UNFOLD
test_that("summary",{#FOLDUP
	set.char.seed("a2c47e19-6b0d-4f83-9d15-3e8f0b7c2a64")
	X <- matrix(rnorm(500*3,mean=0.08),ncol=3)
	colnames(X) <- c('A','B','H')
	G <- matrix(c(0,0,1),nrow=1)
	fit <- mp_vcov(X,Gmat=G)
	sm <- summary(fit)
	expect_s3_class(sm,'summary.markowitz')
	td <- tidy.markowitz(fit)
	cm <- coef(sm)
	expect_equal(colnames(cm),c('Estimate','Std. Error','z value','Pr(>|z|)'))
	expect_equal(rownames(cm),paste(td$response,'x',td$term))
	expect_equal(unname(cm[,1]),td$estimate)
	expect_equal(unname(cm[,2]),td$std.error)
	expect_equal(sm$glance,glance.markowitz(fit))
	# the Cholesky part, as from confint and zeta_sq_test; the same with
	# the second moment kept
	sm <- summary(fit,level=0.9)
	expect_equal(sm$zeta_sq_test,summary(mp_vcov(X,Gmat=G,keep_theta=TRUE),level=0.9)$zeta_sq_test)
	expect_equal(as.numeric(sm$zeta_sq_test$conf.int),
							 as.numeric(confint(fit,parm='zeta.sq',level=0.9)))
	expect_equal(sm$zeta_sq_test$p.value,zeta_sq_test(fit)$p.value)
	expect_output(print(sm),'Cholesky test')
	expect_output(print(sm),'90 percent interval')
	# an mpfit shows its call
	fit <- as_mpfit(fit,hedges='H')
	fit$call <- quote(mpfit(A + B ~ 1 | H, df))
	expect_output(print(summary(fit)),'Call:')
	expect_output(print(summary(fit)),'hedged against H')
})#UNFOLD
test_that("methods register with generics",{#FOLDUP
	skip_if_not_installed('generics')
	set.char.seed("4f8a0c6d-e2b9-4b71-a3d5-9e1c7b0f2a86")
	X <- matrix(rnorm(200*2,mean=0.05),ncol=2)
	fit <- mp_vcov(X)
	expect_equal(generics::tidy(fit),tidy.markowitz(fit))
	expect_equal(generics::glance(fit),glance.markowitz(fit))
})#UNFOLD
#UNFOLD

#for vim modeline: (do not edit)
# vim:ts=2:sw=2:tw=79:fdm=marker:fmr=FOLDUP,UNFOLD:cms=#%s:syn=r:ft=r:ai:si:cin:nu:fo=croql:cino=p0t0c5(0:
