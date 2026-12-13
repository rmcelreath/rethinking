# tests for sim() with ulam models
# n is honoured (#339), n is capped at the number of draws,
# and models without linear models can be simulated

library(rethinking)

set.seed(1)
y <- rnorm(50, 1)

# 2 chains with 300 draws each
m <- ulam(
    alist(
        y ~ dnorm(mu, sigma),
        mu <- a,
        a ~ dnorm(0, 1),
        sigma ~ dexp(1)
    ), data=list(y=y), chains=2, iter=600 )

s <- sim(m, n=50)
stopifnot( identical( dim(s) , c(50L, 50L) ) )

# more draws requested than available: all 600 draws
s <- sim(m, n=5000)
stopifnot( identical( dim(s) , c(600L, 50L) ) )

# no linear model: mu is a parameter in the likelihood
m2 <- ulam(
    alist(
        y ~ dnorm(mu, 1),
        mu ~ dnorm(0, 1)
    ), data=list(y=y), chains=2, iter=600 )

s2 <- sim(m2, n=100)
stopifnot( identical( dim(s2) , c(100L, 50L) ) )
post <- extract.samples(m2)
# simulated outcomes are centred on the posterior of mu
stopifnot( abs( mean(s2) - mean(post$mu) ) < 0.2 )
