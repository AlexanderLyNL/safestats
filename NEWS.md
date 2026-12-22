# safestats 0.9.1
* Added:
  - update() for savi tests, the logrank test and the meta-analyses: continue
  an analysis with a new batch of data, without the earlier data. The result
  equals the analysis of all data at once.
  - saviContrasts(): anytime-valid confidence intervals for the (adjusted)
  mean differences of the anova and ancova, simultaneous for all differences.
  - saviCorTest() and designSaviCor(): savi test of a correlation, or of the
  difference between two correlations, based on Fisher's z (approximate).
  - Sequential logrank test: saviLogrankTest() gives the e-value after each
  event and can be plotted. designSaviLogrank() returns a design as
  designSaviT(), and gains hrTrue and nPlan.
  - saviIpdMa(): formula interface (outcome ~ group | site), and the
  arguments timeCol, metaStop, and strataCol for two strata.
  - simulateIpdMaOrders() and simulateMaOrders() redo a meta-analysis for
  random orders of the participants or of the studies.
  - imom e-variable for the t-test.
  - Relevance test for designs that derive the minimal effect size from
  nPlan (scenario 3 of designSaviT() and designSaviZ()).
  - deltaMinRule="leastFavourable" in the anova and ancova designs.
  - saviPlotStyle() sets the style of all plots. plot() of a 'saviTest'
  object gains type ("joint", "split", "eValue", "eRelevance") and, for
  two-sample tests, wantAllocation.
  - saviAnovaOne() and saviAncovaOne() can be called without a formula,
  with outcome, group and covariates as column names.
  - saviPaths(): the sequential results of any test as one data frame.
  - Vignettes on the anova, the ancova, the logrank test, and the
  computation of the e-values of the t-test.
  - Added funding information
* Changed:
  - License now GPL (>=3) instead of LGPL (>=3)
  - saviAnovaOneB() and saviAncovaOneB() are renamed saviAnovaOne() and
  saviAncovaOne(). The old names are deprecated.
  - Anova and ancova designs: a single number deltaMin is now the difference
  of one group with the others, g = 2*deltaMin^2/K, instead of g =
  deltaMin^2. Designs and e-values with K > 2 change.
  - Two-sample z- and t-tests are analysed after each observation in order
  of arrival, instead of at a fixed ratio n2/n1. The final e-value is
  unchanged, but the sequence of e-values, fpt and the confidence sequence
  change. Designs simulate this way, so nPlan can be one smaller per group.
  - Plots of the meta-analyses: the e-value and the e-relevance value are
  shown in separate panels, colours show whether a threshold is reached,
  and many sites are summarised by a band.
  - Confidence sequences of the t-test with "mom" and "grow" are solved to
  full precision, so bounds can differ from the sixth significant digit on.
  - Progress bars only appear after two seconds, and functions called with
  a seed leave the random number generator of the session unchanged.
  - Errors have class "saviError", and input checks are separate functions,
  for use by other front ends such as a JASP module.
* Bug fixes:
  - designSaviT() and designSaviZ() with alternative="less" simulated data
  with a positive effect, so nPlan and the power were wrong.
  - t-test e-values: "grow" with alternative="less" was computed for the
  wrong direction, and "grow", the relevance test and one-sided "mom" could
  be off by orders of magnitude for extreme t-statistics. These now use
  numerical integration.
  - designSaviT(): the batch sample size used the parameter of the z-test.
  - designSaviLogrank(): the simulations ignored a user-provided parameter
  and stopped at 1000 events.
  - Sequential Welch t-test: the standard deviation was scaled with the
  final instead of the current sample size.
  - designSaviZ() failed for two samples with ratio > 1, and two-sample
  designs with a relevance test gave a warning.
  - designSaviZ() with eType="imom" used tau = |delta| when deriving the
  effect size from nPlan and power.
  - Plots failed for meta e-values above about 1e278, and for designs in
  which no simulated experiment rejects.
  - Print of a design with a relevance test showed "<= 1/alphaR".
  - generateSurvData(seed=NULL) reset the random number generator.

# safestats 0.9.0
* Added:
  - added savi one-way ancova test functions (initial version)
  - added savi one-way anova and ancova design functions (initial version)
  - generateMaData() and generateIpdData() to simulate summary statistics and
  individual participant data for a meta-analysis.
  - added savi meta-analysis based on summary statistics modelled
  after metafor (initial versions)
  - added savi individual participant data meta-analysis based on
  the ALL-IN methodology, but with eRelevance testing (initial version)
  - added savi network meta-analysis based on the ancova functions (initial version)
* Changed:
  - saviAnovaOne() now takes a designObj from designSaviAnova() instead of
  the argument parameter, returns a 'saviTest' object, respects subset and
  na.action, and gains the argument sequential. Without a designObj a pilot
  test is computed with a warning. Code that calls
  saviAnovaOne(..., parameter=) has to be updated; saviAnovaStat() still
  accepts parameter directly.
  - plot() of a 'saviTest' object with a relevance test: if only one of the
  e-value and the e-relevance value reaches its threshold, then the other is
  drawn dashed and thinner.
* Bug fixes:
  - saviTwoProportionsTest(): the posterior hyperparameters betaA2 and betaB1
  were stored under each other's names. This affected designs built with
  previousSaviTestResult (optional continuation), and the order in which the
  hyperparameters are printed.
  - The Gaussian savi logrank test (saviLogrankTest() with exact=FALSE, and
  saviLogrankTestStat()) now uses the eType of the design object instead of
  always "mom", and designSaviLogrank() passes eType on to the underlying
  z-test design (#87).
  - generateNormalData() no longer resets the random number generator when
  seed=NULL, so a set.seed() by the user before the call is respected.
  - Installation vignette now points to the development branch, and uses pak.

# safestats 0.8.9
* Added:
  - runningIntersection argument added to display the resulting running
  intersection confidence sequence if needed
  - added savi 2x2 test conditional
  - added savi one-way anova test functions (initial versions)
* Bug fixes:
  - Removed some html code from the help files
  - Cleaned up vignette code

# safestats 0.8.8
* Added:
  - Generic plot functions for saviDesign and saviTest objects.
  - Cleaned up print functions for saviDesigns.
  - Added relevance testing for z- and t-tests.
  - References in help files.
  - Possibility to design z and t-tests based on nPlan only.
* Bug fixes:
  - Deprecated "safeDesign"" and "safeTest" function identifiers and
  changed to "saviDesign" and "saviTest" functions instead.

# safestats 0.8.7
* Added:
  - safeDesign objects for z-, t-, and logrank tests now show nMean
* Bug fixes:
  - Removed browser statement in designSafeLogrank
  - Deprecated alternative="two.sided" in favour of alternative="twoSided"
  - checkAndReturnsNPlan now correctly show nPlan for testType="paired"

# safestats 0.8.6
* First release:
  - safe z-tests
	- safe t-tests
	- safe test for two proportions
  - safe logrank tests
