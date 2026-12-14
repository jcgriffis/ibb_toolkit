# Tests

MATLAB unit tests (`matlab.unittest`) for the toolkit's statistical code. They compare the vectorized
mass-univariate statistics and permutation loops with straightforward per-voxel reference
implementations (`glmfit`, `regress`, `ttest2`, `partialcorr`, ...), and check cFWE thresholds,
NaN-aware multiple-comparisons corrections, ordinal regression settings, score statistics for logistic
and ordinal models (`test_glm_score`), vectorized Brunner-Munzel tests, NaN handling in output maps,
voxel-level permutation p-values (ties, NaN and Inf statistics; `test_perm_pvals`), and the
reproducibility of permutation tests.

Run all tests from MATLAB:

```matlab
run(fullfile('<path to ibb_toolkit>', 'test', 'run_all_tests.m'))
```

or, from the `ibb_toolkit` folder, `results = runtests('test')`.

Requirements: Statistics and Machine Learning Toolbox, Bioinformatics Toolbox (`mafdr`), and Image
Processing Toolbox (`niftiwrite`), as for the toolkit itself. Tests that need `fitmnr` (R2023a+) or the Parallel Computing Toolbox are skipped
(reported as Incomplete) when these are not available.

The tests run in a temporary folder and restore the MATLAB path when they finish. Helper functions
are in `test/helpers`.
