dnl divert here just means the output from basedefs does not appear.
divert(-1)
include(basedefs.m4)
divert(0)dnl
Package: PKG_NAME()
Maintainer: Steven E. Pav <shabbychef@gmail.com>
Authors@R: c(person(c("Steven", "E."), "Pav", 
    role=c("aut","cre"),
    email="shabbychef@gmail.com",
    comment = c(ORCID = "0000-0002-4197-6195")))
Version: VERSION()
Date: DATE()
License: LGPL-3
Title: Statistical Significance of the Markowitz Portfolio
BugReports: https://github.com/shabbychef/MarkowitzR/issues
Description: A collection of tools for analyzing significance of 
    Markowitz portfolios, using the delta method on the second moment
    matrix, <doi:10.48550/arXiv.1312.0557>.
Depends: 
    R (>= 3.6.0)
Imports:
    stats
Suggests: 
    generics,
    numDeriv,
    sandwich,
    SharpeR,
    testthat, 
    formatR,dnl do not know why
    knitr
URL: https://github.com/shabbychef/MarkowitzR
VignetteBuilder: knitr
Collate:
m4_R_FILES()
dnl vim:ts=2:sw=2:tw=79:syn=m4:ft=m4:et
