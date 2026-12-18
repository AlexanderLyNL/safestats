# safestats 0.9.1

## New

- **Marginal confidence sequences for the anova and ancova:**
  `saviContrasts()` gives the (adjusted) mean differences with their
  confidence intervals, as an overview of the groups. The intervals are the
  projections of the confidence ellipsoid of the test, so they hold
  simultaneously for all differences and at any sample size, without a
  correction for multiplicity. By default the K-1 differences with the first
  group; `reference=` picks another reference group, and `type="pairwise"`
  gives all pairs, printed as an indented list or with
  `print(x, format="matrix")` as a matrix. `saviAnovaOne()` and
  `saviAncovaOne()` have the arguments `reference` and `ciValue`, and their
  print shows the table. The derivations are in
  `inst/notes/marginalConfSeqAnova.tex`.

- **Relevance test in scenario 3 of `designSaviT()` and `designSaviZ()`.**
  A design that computes the minimal effect size from the planned sample
  size (with or without power) can now have `relevanceTest=TRUE`: the
  relevance test refers to the effect size that the design finds, unless a
  `relevanceSize` is given. Before, this stopped without a relevanceSize,
  and with one it returned a design with which the test failed. A design
  of scenario 3 with a power now also keeps and prints that power.

- **Print of a design with a relevance test:** the rejection rule now reads
  "Reject H_R: e-relevance <= alphaR" (before "<= 1/alphaR", while the value
  shown was alphaR), and the unnamed "parameter:" is now "relevance effect
  size".

- **Progress bars only for long computations.** The default progress bar
  appears once a computation has taken longer than two seconds (option
  `safestats.progressDelay`), so quick computations stay silent and long ones
  show their progress. `simulateIpdMaOrders()` now also has `pb=TRUE` by
  default.

- **Anova and ancova without a formula:**
  `saviAnovaOne(data=dat, outcome="y", group="g")` and
  `saviAncovaOne(data=dat, outcome="y", group="g", covariates="age")`, for
  front ends that pass column names.

- **The sites of `saviIpdMa()` as states:** `getSaviIpdMaSiteState()`, with
  `convertSiteStatsToSaviState()` and `convertSaviStateToSiteStats()`.

- **`update()` for the logrank test.** `update(object, data=currentData)`
  takes the survival data as they are now, only processes the event times
  after the last one of the earlier analysis, and adds their terms to its
  sums, for the exact and the Gaussian test. The past should be unchanged,
  which is checked.

- **Renamed: `saviAnovaOne()` and `saviAncovaOne()`**, before
  `saviAnovaOneB()` and `saviAncovaOneB()`, which remain as deprecated
  wrappers.

- **Correlation test: `saviCorTest()` with `designSaviCor()`.** A savi
  z-test on Fisher's z-transform atanh(r), with n - 3 as sample size, for
  one correlation or for the difference between the correlations of two
  groups. This is a z-approximation, marked as such in the design and the
  result (`exact=FALSE`, as for the logrank test); the exact test is not yet
  available and `exact=TRUE` stops. Works with `update()`.

- **`update()` for the meta-analyses.** `update(saviIpdMaObject, data=newRows)`
  continues an individual participant data meta-analysis: the object keeps
  the sums of each site, new sites may come in, and a meta-analysis that
  stopped does not analyse further data. `update(saviMaObject, data=...)`,
  or with named vectors such as `yi=0.4, vi=0.02`, adds studies to a
  meta-analysis of summary statistics. Both equal the analysis of all data
  at once.

- **Plots of analyses per batch.** A test that was updated per batch is
  drawn as steps, as the meta-analyses are: the e-value stays where it is
  until the end of the next batch. Blocks at the bottom mark the batches,
  instead of a tick per observation.

- **Data updates: `update()`.** A 'saviTest' object of `saviZTest()`,
  `saviTTest()`, `saviAnovaOne()` or `saviAncovaOne()` now has a `state`
  with the sums of the data seen so far: per group the cross-product matrix
  of (1, variables - centre), with as variables the outcome, or for the
  ancova the covariates and the outcome. `update(object, x, y)`, or for the
  anova and ancova `update(object, data=newRows)`, continues the analysis
  with a new batch without the earlier data. The result equals the analysis
  of all data at once. Each batch is analysed at its end, or after each of
  its observations with `sequential=TRUE`. `wantPaths=FALSE` drops the paths
  for a small object. The state also keeps a record of the first crossings
  of the thresholds, for plots and exploration. A test without data
  (`saviTTest(designObj=...)`, `saviAnovaOne(y ~ g, data=dat[0, ], ...)`)
  gives the start of an analysis (e-value 1). The tests themselves are now
  the analysis without data plus one update, so there is one code path;
  their results are unchanged. New: `constructSaviState()`,
  `addSaviStateData()`, `recentreSaviState()`, `computeSaviStateSummary()`,
  and `computeCorrelationAnalysis()` for the correlation analysis from a
  state with two variables. The specification of the state, shared with the
  planned JASP module and Python package, is in `inst/spec`.

- **`metaStop` in `saviIpdMa()` and `simulateIpdMaOrders()`.** With
  `metaStop=FALSE` there is no stopping at the level of the meta-analysis:
  all participants are processed and the meta e-values are the products of
  the e-values of the sites at the end. With `siteStop=TRUE` each site is
  then a sequential study that stops by itself. Default `TRUE`, as before.

- **Strata for the one-sample z-test in `saviIpdMa()`.** The new argument
  `strataCol` names a column with two strata. The mean of a site is then the
  unweighted average of its two stratum means, (m1 + m2)/2, instead of the
  mean of all its participants. Its variance is sigma^2/nEff with
  nEff = 4 n1 n2/(n1 + n2), which is used as the sample size of the z-test.
  The e-values of a site are 1 until both
  strata have `nStratumMin` (default 3) participants. This is the analysis
  of the choosing or rejecting study of Shafir (1993). Off by default, also
  available in the formula interface and in `simulateIpdMaOrders()`, where it
  is vectorised.

- **imom for the t-test.** `designSaviT(eType="imom")` and the resulting
  `saviTTest()` now work (they failed with "Can't compute the batched planned
  sample size"). The e-value integrates the ratio of the noncentral to the
  central t-density over the inverse moment prior on the standardised effect
  size, `computeLogTImom()` (adaptive) and `computeLogTImomPath()`
  (vectorised, used for sample paths and designs). The parameter is
  tau = deltaMin^2, so that the modes of the prior are at plus and minus
  deltaMin, as for the z-test. (Before, the never-working t-test code mapped
  deltaMin to tau = |deltaMin|.) A design with imom takes roughly a minute
  per 1,000 simulations, about twenty times longer than with mom.
- **imom in the z-test aligned.** When `designSaviZ(nPlan=, power=,
  eType="imom")` derives the detectable effect size, it now uses
  tau = delta^2, as the rest of the z-test does (it used tau = |delta| in
  this one place). The reported effect size and parameter of such designs
  change accordingly.
- **Bug fix, plots of meta-analyses with very large e-values.** `plot()` of
  a 'saviMa', 'saviIpdMa' or 'saviNma' object stopped with "need finite
  'ylim' values" when a meta e-value exceeded about 1e278 (found with the
  Many Labs 2 data of Gray & Wegner, log meta e-value 849). The curves are
  drawn up to 1e300 as before; the axis limits now stay finite.
- **Order simulations of correlations are fast.** `simulateIpdMaOrders()`
  now also uses the vectorised method for `analysisType="correlation"` (one
  and two groups), with `computeIpdMaCorrelationPaths()`. Before, these fell
  back to one `saviIpdMa()` call per order.
- **Least favourable g for the anova.** `designSaviAnova()`,
  `designSaviAncova()` and `computeGAnova()` gain
  `deltaMinRule=c("oneGroup", "leastFavourable")`. The default is unchanged
  (one group differs by deltaMin from the rest, g = 2 deltaMin^2/K). With
  "leastFavourable" a single deltaMin is the smallest pairwise difference
  worth detecting, and g = deltaMin^2/(K-1), the value for one group at 0,
  one at deltaMin and the others halfway.

## Refactoring for use by other code (such as a JASP module)

- **One format for sequential results.** Every sequential test (t, z, anova,
  ancova, logrank, two proportions) now stores `paths`, a data frame with one
  row per analysis and the columns index, time, n1, n2, group, logE,
  logERelevance, lower and upper. `saviPaths()` returns it, also for objects
  made with earlier versions. For the two-sample t- and z-test `paths` gained
  the columns time, lower and upper, and the column group moved.
- **Labels in the object.** 'saviTest' and 'saviDesign' objects store
  `labels` (axis, estimate and statistic names). `computeSaviLabels()` is the
  one place where they are defined, `getSaviLabels()` returns them and derives
  them for old objects. The plots use them, so changing `x$labels` relabels a
  plot.
- **Errors have classes.** All errors raised by the package are signalled with
  `saviStop()` and have class "saviError"; errors about arguments or data also
  "saviInputError", failed computations "saviComputationError". The messages
  are unchanged. `stopifnot()` is replaced by `checkSaviInput()`.
- **Validation separate from computation.** The checks of the main functions
  are functions of their own, which check and complete the input without
  computing or simulating, and which the main functions call:
  `checkDesignSaviZOrTInput()` (designs of the z- and t-test),
  `checkSaviZOrTTestInput()` (the z- and t-test), `checkSaviLogrankDesign()`,
  `checkSaviLogrankData()` and `checkSaviLogrankTestInput()` (logrank test),
  `checkSaviOneWayFormula()` and `checkSaviOneWayModelFrame()` (anova and
  ancova), `checkSaviMaSettings()`, `checkSaviMaData()` and
  `checkSaviMaInput()` (saviMa), `checkSaviNmaSettings()` and
  `checkSaviNmaData()` (saviNma), `checkGenerateIpdDataInput()` and
  `checkSaviIpdMaInput()`. What stays in the main functions is reading the
  variables from the formula, the data frame or the calling environment.
  In `saviNma()` the checks per study (one arm, the same treatment twice, a
  treatment compared with itself) are now done before any computation.
- **One sampler for the z- and the t-test.** `sampleStoppingTimesSaviT()` and
  `sampleStoppingTimesSaviZ()` are now thin wrappers of
  `sampleStoppingTimesSaviZOrT()`, with `computeZOrTStatPath()` as the kernel
  in which the tests differ. Results for a given seed are unchanged.
- **Computing split from drawing.** `computeSaviDesignPlotData()` and
  `computeSaviTestPlotData()` return what the plots of a design and of a test
  show (histogram bins, the paths with their outcome, end points, thresholds,
  quantiles, legend percentages, default scale and limits, the finite
  confidence sequence) as data. `plot.saviDesign()`, `ggplotSaviDesign()`,
  `plot.saviTest()` and `ggplotSaviTest()` only draw from these, so the base
  and ggplot2 versions cannot drift apart, and another front end can draw its
  own figure. A design in which no simulated experiment rejects used to stop
  with "dim(X) must have a positive length" halfway the base plot; it is now
  drawn.
- **Seeds do not leak.** A function called with `seed` leaves the random
  number generator of the session as it found it (`preserveSeedOnExit()`).
  Results for a given seed are unchanged. `generateSurvData(seed=NULL)` no
  longer re-initialises the generator, so it now respects a `set.seed()` by
  the user.
- **No console side effects.** Progress bars go through
  `createSaviProgressBar()`: silent with `pb=FALSE`, and replaceable with
  `options(safestats.progressBar=function(title) list(update=, close=))`. A
  stray `print("TODO")` in the logrank design was removed.
* Added:
  - R/vectorisedEValues.R: e-values of a whole sequence of z- or t-statistics 
  at once, computeZEValuePath(), computeZRelevancePath(), 
  computeTEValuePath() and computeTRelevancePath(), built on 
  computeLogNoncentralTRatio() and computeLogTOneSidedMixture(). See the 
  vignette "Technical note: Computing the e-values of the t-test" for the 
  method, the checks and the reference values, which are also pinned in 
  tests/testthat/test-referenceValuesTTest.R.
  - saviTTest() and saviZTest() gain the argument groupOrder, the order in 
  which the observations of a two-sample test came in, and return paths (one 
  row per observation, as saviIpdMa()), nVec and groupOrder. 
  computeGroupOrder() gives the default order.
  - plot() of a two-sample 'saviTest' object gains the argument 
  wantAllocation, which shows which group each observation came from.
  - plot() of a 'saviTest' object gains the argument type: "joint" (default, 
  as before), "split" for the e-values and the e-relevance values in 
  separate panels, or "eValue" or "eRelevance" for one of these. The panels 
  are drawn with the same code as the plots of the meta-analyses.
  - saviPlotStyle(), the style shared by the plots of 'saviTest' and 
  'saviDesign' objects and of the meta-analyses, which can be set for all 
  plots with options(safestats.plotStyle=saviPlotStyle(...)). It is 
  saviMetaPlotStyle() under a general name. The plots of 'saviTest' and 
  'saviDesign' objects gain the argument style.
  - simulateIpdMaOrders() and simulateMaOrders() redo a meta-analysis for 
  random orders of the participants or of the studies. For the t- and z-tests 
  with "mom", "eGauss" and "grow" the analysis of an order is computed with 
  vector operations, and equals saviIpdMa() on the reordered data.
  - computeConfidenceIntervalTPath() and computeConfidenceIntervalZPath() 
  compute the confidence intervals of a sequence of analyses at once.
* Changed: 
  - Two-sample t- and z-tests are analysed after each observation in the 
  order of arrival, and no longer at a fixed ratio n2/n1 of the two groups. 
  With x and y the two groups are interleaved proportionally, with a formula 
  the rows of the data are the order of arrival. There is no evidence 
  (e-value 1) as long as one of the groups is empty. The e-value of the full 
  data is not affected; the sequence of e-values, fpt and the confidence 
  sequence are, and they are indexed by the total sample size.
  - designSaviT() and designSaviZ() simulate two-sample experiments with an 
  analysis after each observation. The planned sample sizes can be one 
  smaller per group than before. The design object carries the allocation, 
  and its plot shows the total sample size. Objects made with earlier 
  versions are plotted as before.
  - The design simulations compute the e-values of a sample path at once, 
  for "mom", "eGauss" and "grow" (and the relevance test). "imom" and 
  "eCauchy" are computed one analysis at a time as before.
  - The sequential analysis of saviAnovaOne() and saviAncovaOne() is 
  computed from running sums of squares and cross-products, as in saviIpdMa().
  - The confidence sequences of saviTTest() and saviZTest() are computed 
  for the whole sequence at once. For the t-test with "mom" and "grow" the 
  bounds are now solved to full precision, where stats::uniroot stopped at 
  its default tolerance. Bounds can differ from earlier versions from the 
  sixth significant digit on.
* Bug fixes:
  - saviTTestStatNEffNuGrow(), and therefore the relevance test of the t-test 
  (saviRelevanceTStatNEffNu()): the representation in terms of confluent 
  hypergeometric functions lost its accuracy for large nEff*deltaS^2 and in 
  the tails, where it could return an e-value that is off by many orders of 
  magnitude, for instance, log e = 197.4 instead of 9.81 at t=15, nu=6, 
  sqrt(nEff)*deltaS=23.2. It is replaced by a numerical integration.
  - saviTTestStatNEffNuMom() with a one-sided alternative: for a t-statistic 
  far on the side opposite to the alternative the e-value collapsed to the 
  smallest positive number, for instance, log e = -693.3 instead of -6.37 at 
  t=-13.3, nEff=16.7, nu=29, g=0.2. It is replaced by a numerical integration.
  - saviTTestStatNEffNu() with eType="eGauss" and a one-sided alternative 
  could fail for a t-statistic far on the side opposite to the alternative.
  - designSaviT() and designSaviZ() with relevanceTest=TRUE and 
  testType="twoSample" gave the warning "number of items to replace is not a 
  multiple of replacement length".
  - designSaviZ() with testType="twoSample" and ratio > 1 failed.
  - Sequential Welch t-test (varEqual=FALSE): along the path the standard 
  deviation was scaled with the final instead of the current effective 
  sample size.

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
