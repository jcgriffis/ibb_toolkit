# Changelog

## Unreleased

### Score statistics for logistic and ordinal logistic models (much faster permutation testing)
- New option `cfg.glm_stat` for `munilr` and `munimnr`: `'wald'` (default, unchanged behaviour) or `'score'`.
- With `'score'`, each voxel is tested with a score (Rao) test: the slope of the log-likelihood with respect to the voxel coefficient, evaluated at the null model (nuisance covariates only) and standardized by its variance (Rao, 1948). The null model does not depend on the voxel (main effects) or on the permutation, so it is fitted once. The observed and permuted statistics for all voxels are then computed with matrix products instead of one `glmfit`/`fitmnr` call per voxel per permutation. In testing, this was more than 1000 times faster per voxel and permutation. For interaction tests, one null model (voxel main effect + covariates) is fitted per voxel.
- The permutation scheme is unchanged (Potter, 2005: the residualized predictor of interest is permuted). Observed and permuted statistics are both score statistics, and parametric p-values use the standard normal distribution.
- Score statistics stay well defined when a voxel's data separate the outcome groups. This is common for sparsely lesioned voxels, where Wald statistics shrink towards zero (Hauck & Donner, 1977).
- With `'score'`, no coefficients are estimated (`model_results.coeff` is not set).

### Faster Brunner-Munzel tests
- Brunner-Munzel tests (`bmunz`) are computed for all voxels (and blocks of permutations) with matrix products, instead of one `approxbrunnermunzel` call per voxel per permutation. Statistics, p-values and permutation results are identical to before for the same random seed.

### Changes that affect results
- **Ordinal regression (`munimnr`) statistics have the opposite sign to earlier versions.** `mnrfit`/`fitmnr` model `logit P(Y <= j) = alpha_j + x*b`, so a positive coefficient means *lower* outcome levels. Statistics and coefficients are now multiplied by -1, so that positive values mean that higher voxel values are associated with higher outcome levels, as for `muniolsr` and `munilr`. Two-sided p-values and cFWE thresholds are unchanged.
- **cFWE critical values ignore infinite permutation statistics.** `get_wholebrain_cfwe_thresh` now leaves +/-Inf permutation statistics out of each permutation, as it already did for NaN. Infinite statistics arise, for example, in Brunner-Munzel tests (`bmunz`) when the lesioned and spared groups of a voxel do not overlap, which is likely under permutation for voxels lesioned in only a few subjects. If the v-th largest statistic was infinite in more than `cfg.fwe_thresh` of the permutations, the critical value was infinite; it was then reported as "no valid critical value" (with an explanation that v exceeds the number of voxels with a defined statistic), and no thresholded map was written. The critical value is now computed from the finite statistics, and v must not exceed the number of finite statistics in any permutation. Observed infinite statistics exceed any finite critical value, so voxels whose observed groups do not overlap (in the tested direction) survive cFWE thresholding (they are written to the thresholded map as the largest finite absolute statistic; see below). Voxel-level permutation p-values are unchanged (infinite observed statistics are still compared with infinite permuted statistics).
- **Thresholded maps no longer contain NaN.** Voxels/connections whose statistic could not be estimated (NaN) were written as NaN to thresholded maps (FWE, FDR, uncorrected and cFWE). They are now 0 in thresholded maps (they remain NaN in the unthresholded map). The same applied to infinite statistics, e.g., Brunner-Munzel tests (`bmunz`) of groups that do not overlap (+/-Inf): mass-univariate thresholded maps (NIfTI and `.edge`) were computed as the statistic multiplied by the threshold mask, and Inf * 0 gave NaN for infinite statistics that did not pass (for example, -Inf in a test of positive effects). Values that do not pass are now set to 0 (`mask_stat_map`). Infinite statistics that pass are written as +/-(the largest finite absolute statistic in the map), so thresholded maps contain neither NaN nor Inf, and a warning names the map and the number of values replaced. The unthresholded map keeps the infinite values.
- **Connectome cFWE maps for mass-univariate models.** For `munilr`, `muniolsr`, `munimnr` and `ttest`, cFWE-thresholded `.edge` files failed because these models have no separate coefficient. They are now written as `tstat_fwe<alpha>_v<v>` (`bmstat_...` for `bmunz`), as for NIfTI maps, and one-sided Brunner-Munzel tests are thresholded in the tested direction.
- **Leave-one-out cross-validation always uses one repeat.** With `cfg.cv.cv_type = 'LOOCV'` and `cfg.cv.repeats` > 1 (the default is 5), the outer loop ran the same leave-one-out partition on every repeat, and the CV results grew past their preallocated size with zeros instead of NaN. The out-of-fold predictions summarized across folds (`cv_results.all.pred_y`, and `pred_score` for classification) were then divided by N for every repeat after the first, which distorted the full-sample cross-validation tests. `fit_and_evaluate_model` now sets `cfg.cv.repeats = 1` for LOOCV (with a warning if a larger value was given). The GUI now sets the outer repeats to 1 when LOOCV is selected.

### Logistic and ordinal regression voxels that cannot be estimated
- `munilr` and `munimnr` no longer stop when the model cannot be fitted for a voxel (for example a voxel that is constant, or collinear with the covariates, after trimming, or a fit for which `glmfit`/`fitmnr`/`mnrfit` throws an error). The statistic, p-value and coefficient of that voxel are set to NaN. This applies to Wald and score statistics, and to permutation fits. Voxels with NaN statistics are excluded from multiple-comparisons corrections and cFWE thresholds, and are 0 in thresholded maps. `model_results.failed_vox` flags them.
- For `munilr` (Wald), this changes results for voxels that are exactly collinear with the covariates: `glmfit` used to drop a column and could report a statistic for such a voxel that does not correspond to the requested model; these voxels are now NaN.
- If any voxel is set to NaN, a warning is shown and `warning_failed_voxels.txt` is written to the results folder. It gives the number of voxels affected (and, for permutation testing, the number of failed permutation fits), the reasons, and the voxel indices. The file is not written when no voxel fails, and a file left by an earlier analysis is deleted when a new analysis starts.
- The analysis still stops with an error if the statistic cannot be estimated for any voxel.

### Other
- `munilr` (Wald) now also stores the voxel coefficients in `model_results.coeff`, as `munimnr` already did.
- Brunner-Munzel tests, and t-tests grouped on X, now stop with an error if X is not binary (e.g., after dTLVC or standardization of X), which would leave the lesioned/spared groups (nearly) empty. The GUI disables dTLVC for Brunner-Munzel tests, and `fit_and_evaluate_model` stops with an error before any work (or deletion of earlier results) if dTLVC is requested for Brunner-Munzel tests or t-tests grouped on X. This check does not depend on the GUI: the GUI change is only in `run_modeling_gui.m`, and `run_modeling_gui.mlapp` (which MATLAB runs in preference to the `.m` file of the same name) has not been updated since it was first added, so the GUI fixes made in `run_modeling_gui.m` need to be applied to it in App Designer.
- The results text now counts cFWE survivors in the tested direction for one-sided Brunner-Munzel tests, as the thresholded maps do (it previously counted voxels in both directions).
- Output file names use the threshold digits without exponent notation (e.g., a threshold of 1e-5 gives `_vfwe00001`; this previously caused an error).
- Removed `get_bootstrapped_cis_munilr` and `get_bootstrapped_cis_municorr`, which were not used and called a function that does not exist.

## improvements_121126

### Faster mass-univariate analyses
- Mass-univariate OLS regressions (`muniolsr`, with or without an interaction term), t-tests, proportional subtraction analyses, and correlations are now computed in vectorized form for all voxels (and blocks of permutations) at once. Permutation testing for these models is much faster; the statistics are identical to the previous per-voxel `glmfit`/`ttest2`/`corr` results (see `test/`).
- Logistic and ordinal logistic mass-univariate models (`munilr`, `munimnr`) still fit one model per voxel per permutation, but the predictor residuals are computed once and each voxel's permutations run inside a single `parfor` loop.
- The separate `*_lr`, `*_lr_int`, `*_mnr`, `*_mnr_int`, `*_olsr`, and `*_olsr_int` functions were consolidated into `run_mass_univariate_glm` and `run_perm_mass_uni_glm`.

### Changes that affect results
- **Permutation results differ from earlier versions for the same random seed.** Permutation orders are now generated up front on the client, and randomness inside model fits (e.g., SGD solvers used by `fitrlinear`/`fitclinear`) uses a random number stream specific to each permutation. In exchange, results are now reproducible for a given seed whether or not parallel processing is used.
- **cFWE maps with no valid threshold are replaced by a text file.** If a v value exceeds the number of voxels (or connections) with a defined statistic (for example, `v = 1000` with fewer than 1000 voxels), its critical value is `NaN`. Instead of the thresholded map, a `.txt` file with the same name as the map (e.g., `tstat_fwe05_vcrit_val_1000.txt`) is written, explaining that no valid critical value was obtained for that v. Previously, such maps were written with every voxel passing the threshold. The results summary text reports the same.
- **Multiple-comparisons corrections ignore undefined p-values.** Voxels whose statistic cannot be estimated (e.g., a predictor collinear with the covariates) have NaN p-values; these are now excluded from the number of tests for Holm-Bonferroni and Benjamini-Hochberg corrections and remain NaN, rather than inflating the correction for the other voxels.
- NaN permutation statistics no longer count as large values when computing cFWE thresholds.

### Changes to saved outputs
- `mse_perm` in `perm_results.mat` (SVR and regularized regression models) is now a column vector (`n_perm x 1`) instead of a row vector, matching the other models.

### Output format
- Output maps saved as NIfTI files are now written as gzip-compressed `.nii.gz` files by default. Set `cfg.nifti_format = 'nii'` to write uncompressed `.nii` files as before (set it before calling `get_default_model_cfg`, or on the cfg afterwards). Connectome `.edge`/`.node` files are unchanged.

### Other
- Serial and parallel runs share the same code (`parfor` with 0 workers runs serially), so the Parallel Computing Toolbox is still optional.
- Brunner-Munzel tests no longer print results to the command window for every voxel and permutation.
- Bootstrap and jack-knife analyses share their setup code (`get_resampling_fun`).
- Added a `test/` folder with MATLAB unit tests; run `test/run_all_tests.m`.
