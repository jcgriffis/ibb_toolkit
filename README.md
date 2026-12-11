# ibb_toolkit
Iowa Brain-Behavior Toolkit: An open-source MATLAB tool for inferential and predictive modeling of imaging-behavior and lesion-deficit relationships

The /tutorials folder contains MATLAB Live notebooks illustrating how to perform different kinds of modeling analyses using the toolkit. These tutorials illustrate how to import different kinds of datasets, how to specify and run different modeling analyses, and how to output and evaluate analysis results. 

The /manual folder contains a User Manual that provides an overview of toolkit functionality. 

To invoke the GUI, navigate to the /ibb_toolkit directory in MATLAB, and type run_modeling_gui into the command window. 

See CHANGELOG.md for changes between versions, including changes that affect results. Unit tests are in the /test folder; run test/run_all_tests.m in MATLAB to check the toolkit on your installation.

NOTE - Mass-univariate OLS regressions (muniolsr, with or without an interaction term), t-tests, proportional subtraction analyses, and correlations are computed in vectorized form for all voxels (and blocks of permutations) at once, so permutation testing for these models is fast. Brunner-Munzel tests (bmunz) are also vectorized. For mass-univariate logistic and ordinal logistic regressions (munilr, munimnr), the default Wald statistics require fitting one model per voxel per permutation, which can be slow. Setting cfg.glm_stat = 'score' uses score (Rao) statistics instead: these only require fitting the null (covariates-only) model, so permutation testing is about as fast as for OLS regressions. For munimnr, positive statistics mean that higher predictor values are associated with higher outcome levels. For both statistics, parametric p-values can also be obtained from these models without permutation testing, but this precludes use of the cFWE procedure and requires correction across all voxels, which may be more conservative. Partial correlations (Pearson or Spearman) can be computed by using "municorr" option and supplying covariates. To use Spearman, set cfg.cor_type = 'Spearman'.

NOTE - Running PLSR/PLS-DA without stratification will break in R2023b due to a bug in plsregress() that prevents using both the 'CV' and 'MCReps' name-value pair arguments with integer values. I have reported the bug to MATLAB, and they basically said "it's fixed in later versions, so just use those". Please either (a) use MATLAB R2022b or a version later than R2023b for PLSR/PLS-DA analyses if stratification is not wanted, or (b) use stratification for PLSR/PLS-DA analyses if you are running in R2023b. 
