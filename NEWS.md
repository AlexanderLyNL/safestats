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
  - saviAnovaOneB() now takes a designObj from designSaviAnova() instead of 
  the argument parameter, returns a 'saviTest' object, respects subset and 
  na.action, and gains the argument sequential. Without a designObj a pilot 
  test is computed with a warning. Code that calls 
  saviAnovaOneB(..., parameter=) has to be updated; saviAnovaStat() still 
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
