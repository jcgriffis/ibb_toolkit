# Changelog

## Unreleased (improvements_121126)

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
