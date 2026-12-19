# Contribution of incorrect statistical methods to the excess of false-positive results in Mendelian randomization analyses

Paul M McKeigue<sup>1 3</sup>, Tim Old<sup>2</sup>, Andrii Iakovliev<sup>3</sup>, Buddhiprabha Erabadda<sup>2</sup>, Helen M Colhoun<sup>3</sup>, Athina Spiliopoulou<sup>2 3</sup>

**1** Corresponding author - paul.mckeigue@ed.ac.uk. Usher Institute, College of Medicine and Veterinary Medicine, University of Edinburgh, Teviot Place, Edinburgh EH8 9AG, Scotland.

**2** Usher Institute, College of Medicine and Veterinary Medicine, University of Edinburgh, Teviot Place, Edinburgh EH8 9AG, Scotland.

**3** Institute of Genetics and Cancer, College of Medicine and Veterinary Medicine, University of Edinburgh, Western General Hospital Campus, Crewe Road, Edinburgh EH4 2XUC, Scotland.

## Abstract

Recent commentaries have noted a “deluge” of 2-sample Mendelian randomization (2SMR) studies that report support for causality, and have recommended that 2SMR studies without other supporting evidence should no longer be accepted for publication. To investigate reasons for this apparent excess of positive results, we sampled 40 published 2SMR studies to determine what statistical tests were used and we examined the code used to calculate these tests. Of the 30 studies that reported support for causality, 27 used the weighted median or mode-based tests and 7 used the “outlier-corrected MR-PRESSO” test. Examination of the code used to calculate these tests identifies incorrect methods for calculating the standard errors of the estimators. Simulations from a null model with pleiotropic effects sampled from a spike-and-slab distribution show that these methods fail to control the Type 1 error rate. Tests based on marginalizing over the distribution of direct effects control the Type 1 error rate but are not widely used. We conclude that the proliferation of 2SMR studies reporting evidence of causality is at least partly attributable to widespread use of incorrect statistical methods that are implemented in widely used packages. More broadly, we argue that the plethora of methods based on the sampling distributions of estimators should be replaced by methods based on computing the marginal likelihood of the effect parameter given the model and the data. This requires modelling assumptions, for instance about the distribution of direct effects, to be stated explicitly, and focuses attention on sensitivity of results to these assumptions. Used with care, and with measures to control confounding of associations between instrument-exposure and instrument-outcome effects, 2SMR can support systematic causal inference.

**Keywords:** Mendelian Randomization Analysis; Causality; Computer Simulation; Likelihood Functions; Bayes Theorem; False Positive Reactions; Genome-Wide Association Study; Pleiotropy, Genetic

## Querying the paper and data files with an LLM agent

The data files and code used to generate this paper are at https://github.com/molepi-precmed/mr-statmeth-paper. The `mcp` folder in this repository contains a Model Context Protocol server, built with the Paper2Agent skill (Miao J et al. Reimagining research papers as interactive and reliable AI agents. _Nature_ 2026; 658: 1272–1280, https://doi.org/10.1038/s41586-026-11044-y). Readers can clone the repository and query the paper with an LLM agent.

## Introduction

Instrumental variable analysis with genetic instruments (“Mendelian randomization”) has been widely used to infer causal effects of exposures (broadly defined to include behavioural traits, biomarkers and gene expression levels) on diseases. The availability of summary statistics on genotype-exposure and genotype-outcome associations in different studies has made it possible to combine these data in “two-sample MR” (2SMR) studies for “systematic causal inference across the human phenome”<sup>1</sup>. Early enthusiasm for this approach has given way to disenchantment, expressed in recent commentaries<sup>2–5</sup> that have noted the rapid growth in published studies using 2SMR to infer support for causality without critical evaluation. One commentary notes that<sup>2</sup>:

_we are unfortunately seeing an ever-increasing number of MR studies that simply use summary GWAS data, and lack negative controls or evidence from other study designs and methodologies to strengthen inference . . . there are now relatively few studies applying MR methods that report null results._

The authors advise reviewers and editors to “simply reject papers that only report 2SMR findings, with no additional supporting evidence”, and recommend that studies should include tests for causal effects on “negative control” outcomes that are not plausibly associated with the exposure under study.

The apparent excess of false-positive results has been attributed to “poor understanding among practitioners, reviewers, and editors of gene-environment equivalence”<sup>5</sup>. This leaves unexplained why widely-used methods for 2SMR analysis are apparently generating false-positive results. Statistical inference given observed data and a model that incorporates prior information is a well-posed problem: it has a unique solution (the posterior) and slight perturbation of the inputs will only slightly perturb this solution<sup>6</sup>. If there is not enough information to infer causality, inference should yield a flat posterior distribution (or flat likelihood) of the causal effect parameter; it should not yield false-positive results supporting causality.

This paper investigates whether defects in widely-used methods for 2SMR analysis underlie what has been described as a “deluge of papers and misleading findings”<sup>2</sup>. The paper is organized as follows. First, we briefly describe the statistical model on which 2SMR is based. Second, we examine a sample of papers that report evidence for causality to determine what statistical methods were used for inference. Third, we examine the theoretical properties of these widely-used statistical methods. Fourth, we use simulation under plausible assumptions about the distribution of pleiotropic effects to evaluate the Type 1 and Type 2 error rates of the tests based on these statistical methods. In the Discussion, we propose that statistical methods for 2SMR that are based on sampling theory should be supplanted by conceptually simpler methods based on computing the likelihood of the causal effect parameter given the model and the data, allowing critical evaluation to focus on the assumptions specified in the model. In this context we discuss how to distinguish causal effects from confounding by shared genetic factors (heritable confounding). We conclude with some recommendations for the conduct of 2SMR studies that differ from existing guidelines.

## Statistical model for 2-sample Mendelian randomization

Instrumental variable analysis as originally formulated assumes no direct effects of the instrument on the outcome: the exclusion restriction<sup>7</sup>. For genetic instruments this assumption cannot generally be relied on, as effects of genetic variants on human complex traits are typically pleiotropic<sup>8</sup>. With multiple unlinked instruments, the exclusion restriction can be replaced by the less stringent assumption that the effects of the instruments on the exposure and the direct effects of the instruments on the outcome are independent in magnitude and direction. If this assumption holds, it is possible to infer a causal effect by marginalizing over the distribution of (unobserved) direct effects, given the data and a statistical model for these direct effects.

For a study with $J$ unlinked genetic instruments, we specify the model with three parameters:

- $\boldsymbol{\alpha}$ vector of coefficients of effects of the instruments on exposure $X$

- $\boldsymbol{\beta}$ vector of coefficients of direct (pleiotropic) effects of the instruments on outcome $Y$

- $\theta$ causal effect of $X$ on $Y$

The crude effect of the $j$th instrument on the outcome is the sum of the direct effect and the causal effect mediated through the exposure.

$$\gamma_j = \beta_j + \theta \alpha_j$$

For instruments with no direct effects, $\beta_j = 0$ and $\theta = \gamma_j/\alpha_j$, and a scatter plot of the true coefficients $\gamma_j$ against $\alpha_j$ will give points lying on a straight line with gradient $\theta$ passing through the origin. For instruments with nonzero direct effects the points will lie off this line, as shown in Fig 1. In a scatter plot of the coefficient estimates $\hat{\gamma}_j$ against $\hat{\alpha}_j$, sampling error will contribute additional dispersion about this line. In testing for causality, we are effectively testing for coupling of the instrument-exposure effects $\alpha_j$ and the instrument-outcome effects $\gamma_j$. We discuss later other possible explanations for this coupling.

The prior distribution of the unobserved direct effects $\beta_j$ is centred at zero. We expect this distribution to be more heavy-tailed than a Gaussian: some of the genetic instruments may have large pleiotropic effects, others may have near-zero pleiotropic effect. Any symmetric distribution can be represented as a scale mixture of Gaussian distributions. A convenient prior distribution for $\beta_j$ is a horseshoe prior on the shrinkage coefficients for the direct effects, which resembles a spike-and-slab mixture<sup>9</sup>. The observations are the coefficient estimates $\hat{\alpha}_j, \hat{\gamma}_j$, with their standard errors. We model these coefficient estimates as independent Gaussian variables with means equal to the true values $\gamma_j$, $\alpha_j$, and standard deviations equal to the standard errors of the estimates. Where the coefficient estimates are based on large GWAS studies, their standard errors will be small and thus the posterior distribution will not be sensitive to the priors on $\gamma_j, \alpha_j$. Having specified the model with prior distributions on $\beta_j$, $\alpha_j$ and $\theta$ it is straightforward to use a probabilistic programming language such as BUGS/JAGS, Stan or NumPyro, to compute the joint posterior distribution of the parameters given the maximum likelihood estimates $\hat{\alpha}_j, \hat{\gamma}_j$ and their standard errors. We can then divide the posterior distribution over $\theta$ by the prior on $\theta$ to obtain the marginal likelihood of $\theta$, i.e. the likelihood of $\theta$ given the data, with all nuisance parameters marginalized out. The likelihood is not sensitive to the prior on $\theta$ as long as this prior covers the range of values that are supported by the data.

### Inference of the causal effect

As a reference method for inferring the causal effect parameter based on marginalizing over the distribution of direct effects, we have used a probabilistic programming language to compute a test based on modelling the distribution of direct effects with a regularized horseshoe prior on the shrinkage coefficients<sup>10</sup>. Source code for this test together with documentation is available as an R package at https://github.com/molepi-precmed/mrhevo. (submitted to CRAN). For comparison, we also implemented the model used in the MR-HORSE package<sup>11</sup>. Our model differs from the MR-HORSE model only in that: (1) regularization is specified for the horseshoe prior; (2) the prior on the global shrinkage parameter is not hard-coded but can be set by the user to encode a prior guess of the proportion of instruments that have nonzero direct effects. Although inference based on the likelihood function does not require construction of an estimator, when the log-likelihood is accurately approximated by a quadratic it is convenient to communicate the location and the width of this quadratic as the maximum likelihood estimate and the standard error, from which a classical _p_-value can be calculated.

The most widely-used methods for 2SMR analysis are based not on computing the likelihood function but on constructing estimators of the causal effect parameter and demonstrating that these estimators have desirable sampling properties – consistency, unbiasedness, and minimum variance – over hypothetical repetitions of the experiment. As these sampling theory-based methods are not grounded in likelihood theory, it may not be obvious whether they generate misleading results.

### Statistical power of a 2SMR study design

As the usefulness of 2SMR for inference of causal effects depends upon adequate statistical power, we briefly comment on the statistical power of 2SMR study designs. The marginal likelihood of the causal effect parameter is an integral over the distribution of unobserved direct effects. The log-likelihood of the causal effect parameter is a sum of the contributions of the $J$ unlinked instruments through their coefficient estimates and their standard errors, having marginalized out the part attributable to the unobserved direct effects. The number of observations in a 2SMR study design is thus effectively the number of instruments. We cannot calculate the required number of instruments (for given statistical power) analytically without strong assumptions on the shape and scale of the distribution of unobserved direct effects, but we can derive a crude approximation from a non-parametric sign test. Under the null hypothesis of no coupling between instrument-exposure and instrument-outcome effects, the signs of the instrument-outcome coefficient estimates (after flipping the signs of the instrument-exposure coefficients to be positive) will be distributed as Bernoulli variables with parameter 0.5. The most extreme result possible is that all $J$ instrument-outcome coefficients have the same sign; for this result the two-sided _p_-value is $2^{1-J}$. Thus at least 11 instruments are required for a sign test to yield a _p_-value less than 0.001, however strong the instruments.

The sign test is useful as a sanity check, but is less powerful than a test based on the marginal likelihood. To evaluate in a real-world setting how the statistical power of 2SMR studies varies with the number of instruments, Fig 2 plots the standard error of the maximum likelihood estimate of the causal effect parameter against the number of instruments, using data taken from a recent study that used _trans_-QTLs for circulating proteins as instruments to identify proteins that are causal for type 1 diabetes<sup>12</sup>. This shows that, in the specific setting of this study, the standard error of the causal effect parameter rises steeply when the number of instruments is less than 15. This is to be expected, as marginalizing over the distribution of direct effects requires the number of instruments to be large enough for the shape and scale of this distribution to be learned from the data.

## Sampling of methods used in published papers

A search of PubMed was performed on 18 October 2024. The query `[("MR-Base" OR "MR Base" OR "MRBase" OR "weighted median") AND "mendelian randomization"]` retrieved 2629 papers. Additional citation searches identified 3174 papers that cited the original exposition of the weighted median estimator<sup>13</sup>, 308 that cited a commentary on two-sample Mendelian randomization<sup>14</sup>, 59 that cited the R package `MendelianRandomization`<sup>15</sup>, and 2695 that cited the paper describing the R package `TwoSampleMR` and the MR-Base platform<sup>1</sup>. After merging and deduplicating these search results, a list of 6311 papers remained.

A random sample of 40 papers from this merged list was examined. These papers were scored for number of unlinked genetic instruments, reported support for causality, and which statistical tests were used; fixed-effect inverse variance-weighted (IVW), random-effects IVW<sup>16</sup>, weighted median<sup>13</sup>, mode-based<sup>14</sup>, MR-PRESSO<sup>17</sup> with or without outlier correction, MR-RAPS<sup>18</sup>, and MR-Egger<sup>19</sup>. Of the 40 papers sampled, two were excluded as reviews or methodology papers not reporting original results. Table 1 shows the methods used in the 38 remaining papers. Of the 30 papers that reported support for causality, 25 used the fixed effect IVW test (25 with non-null results), 27 used the weighted median test (25 non-null), 15 used the mode-based test (12 non-null), 7 used MR-PRESSO with outliers removed (7 non-null) and 9 without outliers removed (9 non-null), 4 papers used MR-RAPS (4 non-null), 29 used the MR-Egger slope test (16 non-null), and finally 13 papers used the random-effects IVW test (12 non-null). Of the 30 papers that reported support for causality, 22 used $p < 0.05$ as a threshold for declaring support.

## Statistical properties of widely-used methods.

We briefly outline the statistical properties of the tests most widely used to infer causality in the sampled papers.

- The fixed-effects inverse-variance weighted (IVW) estimator was originally formulated as a weighted average of the coefficient ratios $\gamma_j/\alpha_j$ with weights $\alpha_j^2/\mathrm{Var}\left(\hat{\gamma}_j\right)$ that are inversely proportional to the sampling variances of the ratios, assuming no sampling error in the denominators<sup>20</sup>. If all coefficient estimates are from the same study, the variance of $\hat{\gamma}_j$ is inversely proportional to $\mathrm{Var}\left(g_j\right)$, so the IVW estimator can be rearranged as $\sum_j \mathrm{Var}\left(g_j\right) \alpha_j \gamma_j \, / \sum_j \mathrm{Var}\left(g_j\right) \alpha_j^2$. This is the coefficient of a weighted regression of $\gamma_j$ on $\alpha_j$ with no intercept term, where the weights are the variances of the genotypes $g_j$. With individual-level data this is equivalent to regressing the outcome variable on a linear predictor of the exposure, with residual variance set by the sampling variance of the instrument-outcome coefficients. This regression coefficient can be computed even if most of the instruments are weak ($\alpha_j$ close to 0). This formulation of the IVW estimator as a parameter of an implicit regression model allows us to focus on criticism of the model rather than on the sampling properties of the estimator.

- The random-effects IVW test extends the regression model to allow for inflation of the residual variance of the instrument-outcome effects by a multiplicative factor<sup>16</sup>. This is equivalent to marginalizing over a Gaussian distribution of direct effects with an inverse gamma prior on the variance (equivalent to Student t tests). The uncorrected Pleiotropy Residual Sum and Outlier (MR-PRESSO) test is identical to the random-effects IVW test<sup>17</sup>.

- The MR-Egger test<sup>19</sup> extends the random-effects model by relaxing the assumption (encoded by specifying a zero intercept) that the direct effects and the instrument-exposure effects are uncoupled in direction, without relaxing the assumption that they are uncoupled in magnitude. It is not obvious why this would be a biologically realistic assumption, as a shared genetically-influenced pathway affecting exposure and outcome would be expected to generate coupling in both direction and magnitude.

- The weighted median and weighted mode-based tests modify the formulation of the IVW test as a weighted average of coefficient ratios to use the median or mode, rather than the mean, so as to downweight outliers. They obtain the sampling distribution of the estimator by what is described as a “parametric bootstrap” procedure<sup>13,14</sup>. Parametric bootstrapping models the observed data as generated by a known distribution or family of distributions, estimates the parameters of that distribution from the data, and uses this posterior predictive distribution to draw new observations. The procedure used for these tests however does not draw new observations (instruments) from the posterior predictive distribution, but simulates new estimates of the instrument-exposure coefficients for the same instruments. This incorrect procedure yields a standard error for the estimator that is too small.

- The “outlier-corrected” Pleiotropy Residual Sum and Outlier (MR-PRESSO) test<sup>17</sup> recalculates the estimator and the residual variance after excluding outlying observations. This procedure is incorrect, as it calculates the sampling variance as if the outliers had not been observed, and yields a standard error for the causal effect parameter that is too small. A more appropriate procedure to evaluate the sensitivity of the results to a single locus of large effect would be a leave-one-out analysis<sup>21</sup>.

- The Robust Adjusted Profile Likelihood (MR-RAPS) test fits a model under the null hypothesis of no causal effect and constructs a score test based on the gradient and second derivative of the profile likelihood<sup>18</sup>. Under some regularity conditions profile likelihoods (where nuisance parameters are held at their maximum likelihood values) behave similarly to marginal likelihoods, but these conditions may not hold when the number of nuisance parameters (direct effects) equals the number of observations,<sup>22</sup> as in this case.

## Simulation study

In the preceding section we have noted that some widely-used tests for Mendelian randomization use incorrect methods to calculate the standard error of the estimator. In this section we use simulation to examine the Type 1 error rates of these methods. Without loss of generality, we assume that the instruments and the outcome have been scaled to a standard deviation of 1. For each simulated dataset with $J = 20$ unlinked instruments, we generate data as follows:

- the number of instruments that have nonzero direct effects are drawn from a binomial distribution with probability 0.4 and $J$ trials.

- the direct effects $\beta_j$ are drawn from a Student _t_ distribution with zero mean, 4 degrees of freedom and scale 0.05

- the instrument-exposure effects $\alpha_j$ are drawn from a Gaussian distribution with zero mean and standard deviation 0.1. This standard deviation is twice the scale of the direct effects. We are thus assuming that for most genetic instruments the direct effects, even when nonzero, are typically small compared with the size of the instrument-exposure effects.

- the instrument-outcome effects $\gamma_j$ are defined as $\gamma_j = \beta_j + \theta\alpha_j$.

- the coefficient estimates $\hat{\alpha}_j, \hat{\gamma}_j$ are drawn from Gaussian distributions with means $\alpha_j$, $\gamma_j$. The standard deviations (equivalent to the standard errors of the estimates) of these Gaussian distributions are drawn from a Gamma distribution with mean 0.005 and standard deviation 0.0016 (encoded as shape 10 and scale 0.0005). This precision for the coefficient estimates implies an effective sample size of 40,000 for the studies from which they were estimated.

Without loss of generality, we flip the signs of the instruments so that all $\hat{\alpha}_j$ estimates are positive: for each instrument where the sign of $\hat{\alpha}_j$ is flipped, the sign of $\hat{\gamma}_j$ is also flipped.

The MR-PRESSO tests<sup>17</sup> were calculated from the function `mr_presso()` with argument `SignifThreshold=0.001`. The MR-RAPS test<sup>18</sup> was calculated with the default settings. For the IVW, weighted median and mode-based estimators, we calculated the standard errors of the coefficient ratios $\hat{\gamma}_j / \hat{\alpha}_j$ using the first-order and second-order terms from the delta expansion (second-order Taylor expansions for the moments of the distribution of the ratio of two independent Gaussian variables) which takes into account the sampling variance of the denominators. For the weighted median and mode-based tests, we used the procedures described previously to calculate the standard errors of the causal effect estimators.<sup>14</sup>

Table 2 compares the variance of the test statistic and the Type 1 error rate at a threshold of $p < 0.001$ for the various tests against 1000 simulations under the null. As expected, the variance of the test statistic and the Type 1 error rate were highest for the IVW test, which assumes no direct effects. However the variance of the test statistic was markedly inflated also for tests that were intended to be robust in the presence of pleiotropic effects: 5-fold for the outlier-corrected MR-PRESSO test, 5-fold for the weighted median test and 7-fold for the weighted mode test. The corresponding ratios of observed to nominal Type 1 error rates were 34, 72 and 76. When standard errors for the weighted median and weighted mode estimators were calculated by fitting the regularized horseshoe model to each simulated dataset, drawing new instruments from the posterior predictive distribution, and computing the standard deviation of the estimator across draws, the variance of the test statistic was 0.43 for the weighted median and 0.02 for the weighted mode, confirming that the inflation of the variances is attributable to the incorrect procedure used for the parametric bootstrap. With the random-effects IVW test, and the MR-Egger slope test, the variance of the test statistic was less markedly inflated. With tests based on the marginal likelihood, the variance of the test statistic was less than 1 and the Type 1 error rate was close to the nominal value.

Table 3 compares the statistical power and mean squared error of the estimator at a threshold of $p < 0.001$ in 500 simulations from a model with causal effect size $\pm 0.25$, for the four tests that had less than twofold inflation of the variance of the test statistic: random-effects IVW, MR-Egger, marginal likelihood with regularized horseshoe (MR-Hevo) and marginal likelihood with unregularized horseshoe (MR-HORSE). Tests based on the marginal likelihood had the highest statistical power and the smallest mean squared error. Surprisingly, the unregularized horseshoe had higher power than the regularized horseshoe which limits the size of the largest direct effects. With a larger number of instruments, the two tests would be asymptotically equivalent. The MR-Egger test had lower statistical power than the random-effects IVW, as expected because relaxing the assumption of a zero intercept increases the uncertainty about the causal effect parameter.

## Discussion

We have shown that most published 2SMR studies that report evidence of causality rely on tests that give highly inflated Type 1 error rates in simulations based on plausible settings for the size and frequency of direct effects of instruments on outcome. The most widely-used test is the weighted median test, which in our simulations had Type 1 error rate inflated more than 72-fold. This suggests that the “deluge of papers and misleading findings” may be at least partly attributable to the use of statistical methods that fail to control the Type 1 error rate. The random-effects IVW test achieves somewhat better control of the Type 1 error rate than these other methods. However most of the papers that reported evidence of causality did not report the results of random-effects IVW tests. Negative results with the MR-Egger test were mostly ignored, perhaps on the basis of uncertainties about interpretation of this test<sup>23</sup>. From this small sample of published papers, we estimate that more than 4000 published papers have relied on incorrect methods to infer support for causality.

Inflated Type 1 error rates with the weighted median and outlier-corrected MR-PRESSO tests have been noted previously<sup>24–26</sup>, but as these tests are provided in widely-used statistical packages including `TwoSampleMR`<sup>1</sup> and `MendelianRandomization`<sup>15,27</sup> researchers have continued to use them. It is possible to calculate the sampling distribution of the weighted median or weighted mode correctly by generating new observations from the posterior predictive distribution under the null. However if the posterior distribution of all model parameters can be computed there is no point in using the weighted median or mode as estimators, as the marginal likelihood of the parameter of interest can be calculated directly. Using the median or the mode is less efficient than using the likelihood directly. Because incentives for researchers inevitably encourage the use of methods that generate positive results<sup>28</sup>, the status of Mendelian randomization as a useful method of inference is unlikely to improve unless these methods, and the papers that originally described them, are withdrawn or corrected.

### Why causal inference should be based on the likelihood function

Probabilistic inference is based on the Likelihood Principle, which states that all evidence conveyed by observations that supports one model or one parameter value over another is contained in the ratio of the likelihoods of these models or parameter values, given the observations. For Bayesians, the Likelihood Principle is no more than a trivial corollary of Bayes’ theorem, as it is the likelihood ratio that transforms prior odds to posterior odds.<sup>29</sup> Thus any axiomatic foundation for manipulating uncertainties about propositions in accordance with the rules of probability theory is also a foundation for the Likelihood Principle. Such axiomatic foundations were provided by de Finetti (1931) based on pricing of bets<sup>30</sup>, Cox (1946) based on rules of logical consistency<sup>31</sup>, and Bernardo & Smith (1994) based on quantitative coherence of preferences<sup>32</sup>. The Likelihood Principle can also be derived without recourse to Bayesian arguments, based on the principle that the evidence from observations, computed from some function of the model and the observations, should not be altered by including irrelevant material<sup>33,34</sup>. The likelihood-based approach to causal inference described in this paper is aligned with the not yet universally-accepted principle that causal inference is just a special case of probabilistic statistical inference, requiring attention to assumptions about exchangeability between observations of exposure and predictions of the effect of perturbing that exposure<sup>35</sup>.

A recent review of methods for MR analysis covered 47 methods<sup>36</sup>; few users of these methods will be in a position to assess their theoretical and practical validity. A key advantage of inference based on the marginal likelihood is its conceptual and practical simplicity. With modern probabilistic programming languages it is straightforward to compute the posterior distribution of all model parameters given the model and the data, and to obtain the marginal likelihood of the parameter under study by dividing the posterior by the prior. Built-in diagnostics allow the user to check that the algorithm used to generate the posterior has worked correctly. The user can then focus on checking the sensitivity of the results to modelling assumptions. Where the log-likelihood function is asymptotically quadratic, statistical theory guarantees that the maximum-likelihood estimate has the sampling properties that are desirable for an estimator: consistency, minimum variance and unbiasedness. Where the log-likelihood is not approximately quadratic, it is preferable to base inference directly on the likelihood (or the posterior) rather than on the sampling properties of an estimator.

### Other explanations for coupling of instrument-exposure and instrument-outcome effects

The statistical model for 2SMR assumes that instrument-exposure effects and direct instrument-outcome effects are not coupled by a shared pathway under genetic influence. A recent commentary suggests that coupling between instrument-exposure effects and direct instrument-outcome effects, denoted as “heritable confounding”<sup>37</sup>, “contributes to the tsunami of published nonsensical MR studies”<sup>5</sup>. In a situation where most published 2SMR studies have used methods that fail to control the Type 1 error rate, it is difficult to assess the contribution of heritable confounding to misattribution of causality.

We briefly discuss how coupling of genetic effects on exposure and outcome by a shared pathway can be investigated. If the assumption of no coupling is relaxed, it is not possible to distinguish between causality and confounding without a strong prior on the strength of coupling, because models with and without a causal effect can fit the data equally well with the same number of adjustable parameters. The MR-HORSE package allows the instrument-exposure effects and the instrument-outcome direct effects to be correlated, but can infer causality in this situation only by specifying a strong prior on these correlations such that most of the prior mass is close to zero<sup>11</sup>. Another proposed approach to this problem is to use independent component analysis (a method for separating sources in a high-dimensional mixture) to infer a latent causal factor that gives rise to genetic covariance between the exposure and the outcome<sup>38</sup>. This however does not establish causality; an exposure that is strongly correlated with a latent variable may simply be a good biomarker for that variable.

Where a shared pathway couples instrument-exposure and instrument-outcome coefficients, the nature of this pathway will often be evident when multiple exposures and multiple outcomes are tested. For instance the effects of genetic variants on expression of multiple interferon-stimulated genes are strongly coupled with their effects on systemic lupus erythematosus<sup>39,40</sup>. This is recognizable as an “interferon signature”, pointing to interferon signalling as a shared pathway coupling the exposures (gene expression levels) with the disease; this pathway is a target for therapeutic intervention<sup>41</sup>. Other shared mechanisms that confound the association of instrument-exposure coefficients with instrument-outcome coefficients may be less interesting but may be amenable to control by standard epidemiological methods, provided that individual-level data are available.

### Revised guidelines for MR analysis

This is not the first time that incautious application of statistical methods in complex trait genetics has led to an excess of positive findings<sup>42</sup>. With the advent of genome-wide association studies, these problems were resolved by quality control procedures to detect and reduce inflation of the variance of the test statistic, and by adoption of stringent _p_-value thresholds for declaring association.

Guidelines for the conduct of Mendelian randomization studies have recently been updated<sup>21,43</sup>. Based on the work described here, some suggestions for revisions to these guidelines are listed below.

- Investigators should not “pick a sensible range of methods”, but should specify a statistical model and compute the likelihood or the posterior distribution of the causal effect parameter given the model and the data. Investigators should assess the sensitivity of their results to prior assumptions encoded in the model. For some widely-used “estimators” the causal effect is the parameter of an implicit model and the test is asymptotically equivalent to a test based on the likelihood; this formulation allows critical evaluation to focus on the modelling assumptions.

- There is no need to exclude weak instruments, which can be handled correctly in the framework of regression models by imposing a regularization penalty (equivalent to a shrinkage prior) to limit overfitting. The most relevant exposures may be those on which many weak polygenic effects coalesce to influence a disease or trait directly<sup>44</sup>.

- For adequate statistical power to detect a causal effect in the presence of direct effects, the number of unlinked genetic instruments should be at least 10. More accurate sample size calculations may be possible in settings where previous studies provide information on the relation of the standard error of the maximum likelihood estimator to the number of instruments.

- For declaring evidence of causality in a discovery study (rather than confirming a hypothesis supported by other evidence), _p_-value thresholds should be more stringent than $p < 0.05$<sup>45</sup>.

- To exclude reverse causation or a shared pathway under genetic influence as explanations for coupling between instrument-exposure and instrument-outcome coefficients, standard epidemiological methods should be used. Thus reverse causation can be excluded by establishing temporal sequence between effects on exposure and the outcome, or (for a disease) by restriction of the data from which genotype-exposure effects are learned to individuals free of disease. Coupling between instrument-exposure and instrument-outcome effects can be investigated by testing multiple exposures or multiple outcomes to identify a likely shared pathway that is under genetic control. Where measurements of a likely shared factor that is under genetic influence – such as body composition – are available, that factor can be controlled for by restriction, stratification or adjustment.

- Extension of the analysis to examine association of the instruments for the exposure under study with multiple outcomes, and to evaluate the association of the outcome under study with instruments for multiple exposures should not be limited to including (as a sanity check) “negative control” outcomes that could not plausibly be caused by the exposures under study. Specificity of the association between an exposure and an outcome supports a causal explanation<sup>46</sup>. Studying multiple exposures makes it possible to identify instruments that have highly pleiotropic effects and to exclude them as a sensitivity analysis.

- Individual-level data will often be required to exclude confounding or reverse causation. This is feasible given the availability of large biobanks such as UK Biobank that provide access to individual-level data for approved researchers, but limits the usefulness of platforms that provide only summary-level data.

We conclude that when used correctly, 2-sample Mendelian randomization can allow systematic inference of genetic causality. This does not necessarily imply gene-enviroment equivalence, as genetic effects during development may be buffered by canalization<sup>47</sup>. The value of genetic evidence is that it can help to establish the case for testing an intervention, as in drug development where clear genetic evidence of causality of the target increases threefold the chances of success at clinical stage<sup>48</sup>.

## Declarations

## Data and code availability

The code to generate all simulations and comparisons of tests described in this manuscript, together with all files required to render the manuscript, is available at https://github.com/molepi-precmed/mr-statmeth-paper. The R package `mrhevo` for computing the marginal likelihood of the causal effect parameter is available at https://github.com/molepi-precmed/mrhevo.

## Acknowledgements

No specific funding was received for this work. AI is supported by the Medical Research Council Cross Disciplinary Fellowship (XDF) Programme (MC_FE_00035). AS is supported by an Arthritis UK (formerly Versus Arthritis) Career Development Fellowship (MT/CDF/23270). HC is supported by an endowed chair from the AXA Research Foundation.

## Declaration of interests

The authors declare no competing interests.

## Web resources

## References

1. Hemani, G., Zheng, J., Elsworth, B., Wade, K.H., Haberland, V., Baird, D., Laurin, C., Burgess, S., Bowden, J., Langdon, R., et al. (2018). The MR-Base platform supports systematic causal inference across the human phenome. eLife _7_, e34408. https://doi.org/10.7554/eLife.34408.

2. Stender, S., Gellert-Kristensen, H., and Davey Smith, G. (2024). Reclaiming mendelian randomization from the deluge of papers and misleading findings. Lipids Health Dis. _23_, 286. https://doi.org/10.1186/s12944-024-02284-w.

3. Chen, L., Guillot, A., and Schneider, C.V. (2025). Attention to the misuse of Mendelian randomisation in medical research. eGastroenterology _3_, e100187. https://doi.org/10.1136/egastro-2025-100187.

4. Munafò, M.R., Brown, J., Hefler, M., and Davey Smith, G. (2024). Managing the exponential growth of Mendelian randomization studies. Addict. Abingdon Engl. https://doi.org/10.1111/add.16627.

5. Davey Smith, G., Hemani, G., and Ebrahim, S. (2026). Gene-environment equivalence: The fundamental principle of Mendelian randomization. PLOS Med. _23_, e1005013. https://doi.org/10.1371/journal.pmed.1005013.

6. Jaynes, E.T. (1973). The well-posed problem. Found. Phys. _3_, 477–492. https://doi.org/10.1007/BF00709116.

7. Angrist, J.D., Imbens, G.W., and Rubin, D.B. (1996). Identification of Causal Effects Using Instrumental Variables. J. Am. Stat. Assoc. _91_, 444–455. https://doi.org/10.1080/01621459.1996.10476902.

8. Sivakumaran, S., Agakov, F., Theodoratou, E., Prendergast, J.G., Zgaga, L., Manolio, T., Rudan, I., McKeigue, P., Wilson, J.F., and Campbell, H. (2011). Abundant pleiotropy in human complex diseases and traits. Am. J. Hum. Genet. _89_, 607–618. https://doi.org/10.1016/j.ajhg.2011.10.004.

9. Carvalho, C.M., Polson, N.G., and Scott, J.G. (2010). The horseshoe estimator for sparse signals. Biometrika _97_, 465–480. https://doi.org/10.1093/biomet/asq017.

10. Piironen, J., and Vehtari, A. (2017). Sparsity information and regularization in the horseshoe and other shrinkage priors. Electron. J. Stat. _11_, 5018–5051.

11. Grant, A.J., and Burgess, S. (2024). A Bayesian approach to Mendelian randomization using summary statistics in the univariable and multivariable settings with correlated pleiotropy. Am. J. Hum. Genet. _111_, 165–180. https://doi.org/10.1016/j.ajhg.2023.12.002.

12. Zhou, X., Iakovliev, A., McGurnaghan, S., Erabadda, B., Hayward, C., McKeigue, P.M., Colhoun, H.M., and Spiliopoulou, A. (2025). Genome-wide aggregated trans effects analysis for circulating proteins indicates a key role of immune checkpoints in type 1 diabetes. Diabetes _db250067_. https://doi.org/10.2337/db25-0067.

13. Bowden, J., Davey Smith, G., Haycock, P.C., and Burgess, S. (2016). Consistent Estimation in Mendelian Randomization with Some Invalid Instruments Using a Weighted Median Estimator. Genet. Epidemiol. _40_, 304–314. https://doi.org/10.1002/gepi.21965.

14. Hartwig, F.P., Davey Smith, G., and Bowden, J. (2017). Robust inference in summary data Mendelian randomization via the zero modal pleiotropy assumption. Int. J. Epidemiol. _46_, 1985–1998. https://doi.org/10.1093/ije/dyx102.

15. Yavorska, O.O., and Burgess, S. (2017). MendelianRandomization: An R package for performing Mendelian randomization analyses using summarized data. Int. J. Epidemiol. _46_, 1734–1739. https://doi.org/10.1093/ije/dyx034.

16. Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G., Sheehan, N., and Thompson, J. (2017). A framework for the investigation of pleiotropy in two-sample summary data Mendelian randomization. Stat. Med. _36_, 1783. https://doi.org/10.1002/sim.7221.

17. Verbanck, M., Chen, C.-Y., Neale, B., and Do, R. (2018). Detection of widespread horizontal pleiotropy in causal relationships inferred from Mendelian randomization between complex traits and diseases. Nat. Genet. _50_, 693–698. https://doi.org/10.1038/s41588-018-0099-7.

18. Zhao, Q., Wang, J., Hemani, G., Bowden, J., and Small, D.S. (2020). Statistical inference in two-sample summary-data Mendelian randomization using robust adjusted profile score. Ann. Stat. _48_, 1742–1769. https://doi.org/10.1214/19-AOS1866.

19. Bowden, J., Davey Smith, G., and Burgess, S. (2015). Mendelian randomization with invalid instruments: Effect estimation and bias detection through Egger regression. Int. J. Epidemiol. _44_, 512–525. https://doi.org/10.1093/ije/dyv080.

20. Burgess, S., Butterworth, A., and Thompson, S.G. (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. Genet. Epidemiol. _37_, 658–665. https://doi.org/10.1002/gepi.21758.

21. Burgess, S., Davey Smith, G., Davies, N.M., Dudbridge, F., Gill, D., Glymour, M.M., Hartwig, F.P., Kutalik, Z., Holmes, M.V., Minelli, C., et al. (2023). Guidelines for performing Mendelian randomization investigations: Update for summer 2023. Wellcome Open Res. _4_, 186. https://doi.org/10.12688/wellcomeopenres.15555.3.

22. McCullagh, P., and Nelder, J.A. (1989). Generalized Linear Models 2nd ed. (Chapman and Hall) https://doi.org/10.1201/9780203753736.

23. Burgess, S., and Thompson, S.G. (2017). Interpreting findings from Mendelian randomization using the MR-Egger method. Eur. J. Epidemiol. _32_, 377–389. https://doi.org/10.1007/s10654-017-0255-x.

24. Burgess, S., Foley, C.N., Allara, E., Staley, J.R., and Howson, J.M.M. (2020). A robust and efficient method for Mendelian randomization with hundreds of genetic variants. Nat. Commun. _11_, 376. https://doi.org/10.1038/s41467-019-14156-4.

25. Cinelli, C., LaPierre, N., Hill, B.L., Sankararaman, S., and Eskin, E. (2022). Robust Mendelian randomization in the presence of residual population stratification, batch effects and horizontal pleiotropy. Nat. Commun. _13_, 1093. https://doi.org/10.1038/s41467-022-28553-9.

26. Hu, X., Cai, M., Xiao, J., Wan, X., Wang, Z., Zhao, H., and Yang, C. (2024). Benchmarking Mendelian randomization methods for causal inference using genome-wide association study summary statistics. Am. J. Hum. Genet. _111_, 1717–1735. https://doi.org/10.1016/j.ajhg.2024.06.016.

27. Patel, A., Ye, T., Xue, H., Lin, Z., Xu, S., Woolf, B., Mason, A.M., and Burgess, S. (2023). MendelianRandomization v0.9.0: Updates to an R package for performing Mendelian randomization analyses using summarized data. Wellcome Open Res. _8_, 449. https://doi.org/10.12688/wellcomeopenres.19995.1.

28. Smaldino, P.E., and McElreath, R. (2016). The natural selection of bad science. R. Soc. Open Sci. _3_, 160384. https://doi.org/10.1098/rsos.160384.

29. Wrinch, D., and Jeffreys, H. (1921). On certain fundamental principles of scientific inquiry. Philos. Mag. _42_, 369–390. https://doi.org/10.1080/14786442108633773.

30. De Finetti, B. (1931). Sul significato soggettivo della probabilità. Fundam. Math. _17_, 298–329. https://doi.org/10.4064/fm-17-1-298-329.

31. Cox, R.T. (1946). Probability, frequency and reasonable expectation. Am. J. Phys. _14_, 1–13. https://doi.org/10.1119/1.1990764.

32. Bernardo, J.M., and Smith, A.F.M. (1994). Bayesian Theory: 316 (Wiley).

33. Birnbaum, A. (1962). On the foundations of statistical inference. J. Am. Stat. Assoc. _57_, 269–326. https://doi.org/10.2307/2281640.

34. Berger, J.O., and Wolpert, R.L. (1988). The likelihood principle: A review, generalizations, and statistical implications (Institute of Mathematical Statistics) https://doi.org/10.1214/lnms/1215466210.

35. Rohde, D. (2022). Causal Inference, is just Inference: A beautifully simple idea that not everyone accepts. In Still Cant Believe Its Better Workshop NeurIPS 2021 (Proceeding of Machine Learning Research), pp. 75–79.

36. Boehm, F.J., and Zhou, X. (2022). Statistical methods for Mendelian randomization in genome-wide association studies: A review. Comput. Struct. Biotechnol. J. _20_, 2338–2351. https://doi.org/10.1016/j.csbj.2022.05.015.

37. Sanderson, E., Rosoff, D., Palmer, T., Tilling, K., Davey Smith, G., and Hemani, G. (2025). Heritable confounding in Mendelian randomization studies: Structure, consequences and relevance for gene-environment equivalence. 2024.09.05.24312293. https://doi.org/10.1101/2024.09.05.24312293.

38. O’Connor, L.J., and Price, A.L. (2018). Distinguishing genetic correlation from causation across 52 diseases and complex traits. Nat. Genet. _50_, 1728–1734. https://doi.org/10.1038/s41588-018-0255-0.

39. Võsa, U., Claringbould, A., Westra, H.-J., Bonder, M.J., Deelen, P., Zeng, B., Kirsten, H., Saha, A., Kreuzhuber, R., Yazar, S., et al. (2021). Large-scale cis- and trans-eQTL analyses identify thousands of genetic loci and polygenic scores that regulate blood gene expression. Nat. Genet. _53_, 1300–1310. https://doi.org/10.1038/s41588-021-00913-z.

40. Iakovliev, A., Castellini-Pérez, O., Erabadda, B., Martín, J., Barturen, G., McKeigue, P.M., Carnero-Montoro, E., Alarcón-Riquelme, M.E., and Spiliopoulou, A. (2025). Discovery of core genes for systemic lupus erythematosus via genome-wide aggregated trans-effects analysis. Genes Immun., 1–12. https://doi.org/10.1038/s41435-025-00352-4.

41. Baechler, E.C., Batliwalla, F.M., Karypis, G., Gaffney, P.M., Ortmann, W.A., Espe, K.J., Shark, K.B., Grande, W.J., Hughes, K.M., Kapur, V., et al. (2003). Interferon-inducible gene expression signature in peripheral blood cells of patients with severe lupus. Proc. Natl. Acad. Sci. U. S. A. _100_, 2610–2615. https://doi.org/10.1073/pnas.0337679100.

42. Colhoun, H.M., McKeigue, P.M., and Davey Smith, G. (2003). Problems of reporting genetic associations with complex outcomes. Lancet _361_, 865—872. https://doi.org/10.1016/s0140-6736(03)12715-8.

43. Skrivankova, V.W., Richmond, R.C., Woolf, B.A.R., Davies, N.M., Swanson, S.A., VanderWeele, T.J., Timpson, N.J., Higgins, J.P.T., Dimou, N., Langenberg, C., et al. (2021). Strengthening the reporting of observational studies in epidemiology using mendelian randomisation (STROBE-MR): Explanation and elaboration. BMJ _375_, n2233. https://doi.org/10.1136/bmj.n2233.

44. Boyle, E.A., Li, Y.I., and Pritchard, J.K. (2017). An Expanded View of Complex Traits: From Polygenic to Omnigenic. Cell _169_, 1177–1186. https://doi.org/10.1016/j.cell.2017.05.038.

45. Benjamin, D.J., Berger, J.O., Johannesson, M., Nosek, B.A., Wagenmakers, E.-J., Berk, R., Bollen, K.A., Brembs, B., Brown, L., Camerer, C., et al. (2018). Redefine statistical significance. Nat. Hum. Behav. _2_, 6–10. https://doi.org/10.1038/s41562-017-0189-z.

46. Hill, A.B. (1965). The environment and disease: Association or causation? Proc. R. Soc. Med. _58_, 295–300. https://doi.org/10.1177/003591576505800503.

47. Richmond, R.C., and Davey Smith, G. (2022). Mendelian Randomization: Concepts and Scope. Cold Spring Harb. Perspect. Med. _12_, a040501. https://doi.org/10.1101/cshperspect.a040501.

48. Minikel, E.V., Painter, J.L., Dong, C.C., and Nelson, M.R. (2024). Refining the impact of genetic evidence on clinical success. Nature _629_, 624–629. https://doi.org/10.1038/s41586-024-07316-0.

## Figures

[Figure 1](../assets/figure/figure-1.jpg)

**Fig 1.** Plot of instrument-outcome coefficients against instrument-exposure coefficients, based on simulated data. Of the 10 instruments, 6 have no direct effect; the coordinates of the true values of the coefficients of these instruments (black crosses) lie on a straight line passing through the origin. The slope of this line is the causal effect parameter. For the other 4 instruments, the coordinates of the true values of the coefficients (red crosses) are shifted vertically by the direct effects. The coordinates of the estimated values of the coefficients (filled circles) are shifted vertically and horizontally from the true values by sampling errors

[Figure 2](../assets/figure/figure-2.jpg)

**Fig 2.** Plot of standard errors of maximum likelihood estimates of causal effects of 27 circulating proteins on type 1 diabetes. Data from Supplementary Table 3 of reference [12]

## Tables

**Table 1.** Tests of causality used in a sample of 38 publications reporting original results of 2-sample Mendelian randomization analysis

[Table 1](../assets/table/table-1.csv)

| PubMed ID | Year | Number of unlinked instruments | p-value threshold | Support for causality reported | Inflated: Fixed-Effects IVW | Inflated: Weighted Median | Inflated: Weighted Mode | Inflated: out-MR-PRESSO | Inflated: MR-RAPS | Not inflated: MR-Egger-slope | Not inflated: Random-Effects IVW | Not inflated: raw-MR-PRESSO |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 37547307 | 2023 | 7 to 81 | <0.01 | - |  | - |  | - |  | - | - | - |
| 38427644 | 2024 | 32 to 91 | <0.05 | - | - | - | - | - |  | - | - |  |
| 36722420 | 2023 | 43 | <0.05 | - | - | - | - | - |  | - | - |  |
| 39052079 | 2024 | 87 | <0.05 | - | - | - | - |  |  | - |  |  |
| 31801993 | 2020 | 4 to 62 | <0.05 | - | - | - | - |  |  | - |  |  |
| 34279564 | 2021 | 1 to 7 | <0.05 | - | - | - |  |  |  | - |  | - |
| 32467347 | 2020 | 12 | <0.05 | - | - | - |  |  |  | - |  |  |
| 38681765 | 2024 | 14 to 37 | <0.05 | - | - | - | - | - |  | - |  |  |
| 37805541 | 2023 | 3 to 71 | <0.05 | + |  | + |  | + |  | + | + |  |
| 38990854 | 2024 | 6 to 64 | <0.001 | + |  | + |  | + | + | + | + | + |
| 34187478 | 2021 | 56 | <0.001 | + | + |  |  |  |  | + | + |  |
| 36972688 | 2023 | 294 to 361 | <0.05 | + | + | + |  |  |  | + | + |  |
| 39148061 | 2024 | 12 to 49 | <0.05 | + |  | + | + |  |  | + | + |  |
| 38784581 | 2024 | 11 to 142 | <0.05 | + | + | + | + | + |  | + | + |  |
| 37900136 | 2023 | 132 to 580 | <0.05 | + | + | + |  |  |  | + | + |  |
| 35856088 | 2022 | 103 to 139 | <0.001 | + | + | + |  |  |  | + | + |  |
| 38469141 | 2024 | 26 | <0.05 | + | + | + | + |  | + | - | + | + |
| 39193020 | 2024 | 11 to 29 | <0.001 | + | + | + |  | + |  | - | + |  |
| 38909247 | 2024 | 8 to 17 | <0.001 | + |  | + |  |  |  | - | + |  |
| 32997995 | 2020 | 7 to 96 | <0.05 | + |  |  |  |  |  |  | + |  |
| 38455666 | 2024 | 16 to 25 | <0.05 | + | + | + | + | + |  | + | - | + |
| 38605947 | 2024 | 16 | <0.05 | + | + | + | + |  |  | + |  | + |
| 32162118 | 2020 | 16 | <0.05 | + | + | + | + |  |  | + |  |  |
| 39173282 | 2024 | 11 | <0.05 | + | + | + | + |  |  | + |  |  |
| 33594380 | 2021 | 32 to 124 | <0.01 | + | + | + | + | + |  | + |  | + |
| 35995490 | 2022 | 22 to 524 | <0.05 | + | + | + | + |  |  | + |  |  |
| 32996171 | 2021 | 10 to 704 | <0.05 | + | + | + | + | + |  | + |  | + |
| 30723964 | 2019 | 37 to 78 | <0.05 | + | + | + |  |  |  | + |  |  |
| 37275551 | 2023 | 16 to 22 | <0.05 | + | + | + |  |  | + | - |  |  |
| 36118886 | 2022 | 11 | <0.05 | + | + | - | - |  |  | - |  |  |
| 38169560 | 2024 | 35 | <0.05 | + | + | + | - |  |  | - |  | + |
| 38659993 | 2024 | 5 to 19 | <0.05 | + | + | + |  |  |  | - |  | + |
| 38316767 | 2024 | 45 | <0.05 | + | + | + | + |  |  | - |  |  |
| 37480221 | 2023 | 7 | <0.05 | + | + | + | + |  |  | - |  |  |
| 29974225 | 2019 | 60 | <0.05 | + | + | + |  |  |  | - |  |  |
| 38903105 | 2024 | Not stated | <0.001 | + | + | + |  |  | + | - |  | + |
| 31253830 | 2019 | 3 | <0.001 | + | + |  |  |  |  | - |  |  |
| 39262796 | 2024 | 26 to 130 | <0.05 | + | + | - | - |  |  | - |  |  |

"+" indicates method used and gave at least one positive result, "-" indicates method used and gave null results, blank indicates method not used; IVW: inverse variance weighted; out-MR-PRESSO: outlier-corrected MR-PRESSO, raw-MR-PRESSO: without outlier removal. Methods are grouped into those with an inflated test statistic based on our simulations and those without.

**Table 2.** Comparison of Type 1 error rates, based on 1000 simulations from a null model with 20 unlinked instruments

[Table 2](../assets/table/table-2.csv)

| Test | N | Variance of test statistic | Number of tests with p < 0.001, out of 1000 | Ratio of observed to nominal Type 1 error rate |
| --- | --- | --- | --- | --- |
| Marginal likelihood (unregularized horseshoe as in MR-HORSE) | 1000 | 0.5 | 0 | 0 |
| Marginal likelihood (regularized horseshoe) | 1000 | 0.5 | 0 | 0 |
| MR-Egger | 1000 | 1.4 | 13 | 13 |
| MR-PRESSO Raw | 1000 | 1.5 | 4 | 4 |
| Random effects IVW | 1000 | 1.5 | 10 | 10 |
| MR-RAPS | 1000 | 3.4 | 17 | 17 |
| MR-PRESSO outlier-corrected | 1000 | 4.9 | 34 | 34 |
| Weighted median Bowden (2016) | 1000 | 5.3 | 72 | 72 |
| Weighted mode Hartwig (2017) | 1000 | 6.5 | 76 | 76 |
| Fixed-effect IVW | 1000 | 46.7 | 542 | 542 |

Simulation settings: number of instruments with nonzero direct effects distributed as binomial with probability 0.4; nonzero direct effects distributed as Student _t_ with 4 df, mean zero, scale 0.05; instrument-exposure coefficients $\alpha_j$ distributed as Gaussian with mean zero, standard deviation 0.1; standard errors for the instrument-exposure and instrument-outcome coefficients distributed as Gamma with shape 10, scale 0.0005

**Table 3.** Comparison of mean squared error and statistical power, based on 500 simulations from a model with causal effect size $\pm 0.25$

[Table 3](../assets/table/table-3.csv)

| Test | Mean squared error | Mean squared standard error of estimator | Statistical power to detect at p < 0.001 |
| --- | --- | --- | --- |
| Marginal likelihood (unregularized horseshoe as in MR-HORSE) | 0.0011 | 0.0019 | 0.95 |
| Marginal likelihood (regularized horseshoe) | 0.0015 | 0.0025 | 0.90 |
| Random effects IVW | 0.0058 | 0.0069 | 0.71 |
| MR-Egger | 0.0421 | 0.0386 | 0.17 |

Simulation settings same as Table 2, except for causal effect

## Conversion notes

- Inline mathematics flattened by PDF text extraction has been transcribed as LaTeX ($...$) after checking the page images and the Rmd source.
- Table 1 (table-1.csv): the source's two-level column header (spanners 'Inflated' over Fixed-Effects IVW, Weighted Median, Weighted Mode, out-MR-PRESSO and MR-RAPS; 'Not inflated' over MR-Egger-slope, Random-Effects IVW and raw-MR-PRESSO) has been flattened into combined column names of the form 'Inflated: <method>'. Blank cells mean the method was not used. The source's visual grouping of rows in fives is not represented.
- Tables 2 and 3: multi-line header cells have been joined into single strings.
- Rendered with `make` from MRstatmeth.Rmd in the companion repository molepi-precmed/mr-statmeth-paper. The manuscript has no separate supplement; all tables and figures are in the main PDF.
