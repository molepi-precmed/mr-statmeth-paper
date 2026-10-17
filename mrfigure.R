library(data.table)
library(ggplot2)
require(matrixStats)
require(ggrepel)

set.seed(12345)

mean.ratio.delta <- function(alpha, se.alpha, gamma) {
    return( se.alpha^2 * gamma / alpha^3 )
}

var.ratio.delta <- function(alpha, se.alpha, gamma) {
    return( (gamma * se.alpha / alpha^2)^2)
}

N <- 1L
J <- 10L
fraction_pleio <- 0.4 # prior expectation of fraction of nonzero coefficients
theta.sim <- 0.5
slab_scale <- 0.05

use.delta <- TRUE

## 1. Simulate N coeff datasets under the null, with expected prop of instruments pleiotropic equal to fraction_pleio

## typical scale params of alpha and gamma are 0.02 
alpha.sim <-rnorm(n=J, mean=0, sd=0.1)
beta.sim <- numeric(J)
num.nonzero <- 4 # rbinom(n=1, size=J, prob=fraction_pleio) 

se.alpha_hat <- rgamma(n=J, shape=10, scale=0.0005)
alpha_hat <- rnorm(n=J, mean=as.numeric(alpha.sim), sd=se.alpha_hat)
alphahat_sign <- sign(alpha_hat)
alpha_hat <- alphahat_sign * alpha_hat
alpha.sim <- alphahat_sign * alpha.sim

if(num.nonzero > 0) {
    ##beta.sim[i, 1:n.nonzero] <- rnorm(n=n.nonzero, mean=0, sd=slab_scale)
    beta.sim[1:num.nonzero] <- rt(n=num.nonzero, df=4) * slab_scale
}
## sampling beta.sim from t dist with 4 df is equivalent to specifying 4 df for regularization param eta

gamma.sim <- beta.sim  + theta.sim * alpha.sim 

## typical values for se.alpha_hat and se.gamma_hat are around 0.005
## when exposures and instruments are scaled to SD of 1
## this implies sample size of about 40,000 for GWAS of exposure and outcome
## mean of gamma is shape * scale
se.gamma_hat <- rgamma(n=J, shape=10, scale=0.003)
gamma_hat <- rnorm(n=J, mean=as.numeric(gamma.sim), sd=se.gamma_hat)

## flip sign of each instrument so that all elements of alpha_hat are positive
#gamma_hat <- alphahat_sign * gamma_hat
#gamma.sim <- alphahat_sign * gamma.sim


## calculate coefficient ratio estimates and standard errors (delta method)
theta_IV <- gamma_hat / alpha_hat +
    ifelse(use.delta, mean.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat), 0)
se.theta_IV <- sqrt((se.gamma_hat / alpha_hat)^2 +
                    ifelse(use.delta, var.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat), 0))

data.sim <- data.table(instrument=1:J, gamma_hat, alpha_hat, gamma.sim, alpha.sim, beta.sim,
                       Instruments=factor(ifelse(beta.sim != 0,
                                                 "Nonzero direct effect",
                                                 "No direct effect")))
data.long <- melt(data.sim, id.vars=c("instrument", "Instruments", "beta.sim"),
                  measure.vars=patterns(alpha="^alpha", gamma="^gamma"),
                  variable.name="Coefficients", value.names=c("alpha", "gamma"))
data.long[, Coefficients := factor(ifelse(Coefficients==1, "Estimated", "True value"))]
                                       
# Plot of simulated instrument-outcome coefficients against instrument-exposure coefficients

p.mr <- ggplot(data=data.long, aes(x=alpha, y=gamma, color=Instruments,
                                   shape=Coefficients)) +
    geom_point(size=3) +
    scale_shape_manual(values=c(16, 4)) + 
    scale_color_manual(values=c("Nonzero direct effect"="red", "No direct effect"="black")) + 
    geom_abline(slope=theta.sim, intercept=0, linetype="dotted") +
    geom_segment(data=data.sim, aes(x=alpha.sim, xend=alpha.sim,
                                    y=alpha.sim * theta.sim,
                                    yend=beta.sim + alpha.sim * theta.sim,
                                    linetype="Direct effect"),
                 inherit.aes=FALSE) +
    geom_segment(data=data.sim, aes(x=alpha_hat, xend=alpha.sim,
                                    y=gamma_hat,
                                    yend=beta.sim + alpha.sim*theta.sim,
                                    linetype="Sampling error"),
                 inherit.aes=FALSE) +
    scale_linetype_manual(name="Residuals",
                          values=c("Direct effect"="dashed", "Sampling error"="dotted")) + 
    xlab("Effect of instrument on exposure") +
    ylab("Effect of instrument on outcome")



