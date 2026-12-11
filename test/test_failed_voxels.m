function tests = test_failed_voxels
% Checks that logistic and ordinal regression voxels whose statistic cannot be estimated (e.g., constant or collinear
% with the covariates) are set to NaN instead of stopping the analysis, and that warning_failed_voxels.txt
% is written only when there are such voxels, with their number
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('ibb_toolkit:failedVoxels'));
D = make_test_data(3);
% Column 1: never lesioned (constant); column 4: identical to the binary covariate (collinear)
D.Xf = [D.X(:, [1 4 5]), D.confounds(:, 2)];
testCase.TestData.D = D;
end

function setup(testCase) %#ok<INUSD>
% The working folder is shared by the tests in this file
if isfile('warning_failed_voxels.txt')
    delete('warning_failed_voxels.txt');
end
end

function test_wald_failed_voxels_are_nan_and_reported(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr = run_mass_univariate_glm(D.Xf, D.Yord, cfg, struct(), 'ordinal');
verifyTrue(testCase, all(isnan(mr.tstat([1 4]))) && all(isnan(mr.coeff([1 4]))) && all(isnan(mr.coeff_pvals([1 4]))));
verifyFalse(testCase, any(isnan(mr.tstat([2 3]))));
verifyEqual(testCase, mr.failed_vox, logical([1; 0; 0; 1]));
verifyTrue(testCase, isfile('warning_failed_voxels.txt'));
txt = fileread('warning_failed_voxels.txt');
verifySubstring(testCase, txt, '2 of 4 voxels');
verifySubstring(testCase, txt, 'rank deficient');
verifySubstring(testCase, txt, 'Voxel indices: 1, 4');
end

function test_score_failed_voxels_are_nan_and_reported(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
cfg.glm_stat = 'score';
mr = run_mass_univariate_glm(D.Xf, D.Yord, cfg, struct(), 'ordinal');
verifyTrue(testCase, all(isnan(mr.tstat([1 4]))));
verifyTrue(testCase, isfile('warning_failed_voxels.txt'));
verifySubstring(testCase, fileread('warning_failed_voxels.txt'), '2 of 4 voxels');
end

function test_no_file_without_failed_voxels(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr = run_mass_univariate_glm(D.X(:, 4:6), D.Yord, cfg, struct(), 'ordinal');
verifyFalse(testCase, any(isnan(mr.tstat)));
verifyFalse(testCase, isfile('warning_failed_voxels.txt'));
end

function test_wald_permutations_with_failed_voxels(testCase)
D = testCase.TestData.D;
n_perm = 3;
cfg = make_test_cfg(D, n_perm);
mr = run_mass_univariate_glm(D.Xf, D.Yord, cfg, struct(), 'ordinal');
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.Xf, D.Yord, cfg, mr, 'ordinal'), 't_perm');
verifyTrue(testCase, all(all(isnan(t_perm([1 4], :)))));
verifyFalse(testCase, any(any(isnan(t_perm([2 3], :)))));
end

function test_logistic_wald_failed_voxels_are_nan_and_reported(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr = run_mass_univariate_glm(D.Xf, D.Ygrp, cfg, struct(), 'binomial');
verifyTrue(testCase, all(isnan(mr.tstat([1 4]))) && all(isnan(mr.coeff([1 4]))) && all(isnan(mr.coeff_pvals([1 4]))));
verifyFalse(testCase, any(isnan(mr.tstat([2 3]))));
verifyEqual(testCase, mr.failed_vox, logical([1; 0; 0; 1]));
txt = fileread('warning_failed_voxels.txt');
verifySubstring(testCase, txt, 'munilr');
verifySubstring(testCase, txt, '2 of 4 voxels');
verifySubstring(testCase, txt, 'Voxel indices: 1, 4');
end

function test_logistic_score_failed_voxels_are_reported(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
cfg.glm_stat = 'score';
mr = run_mass_univariate_glm(D.Xf, D.Ygrp, cfg, struct(), 'binomial');
verifyTrue(testCase, all(isnan(mr.tstat([1 4]))));
verifySubstring(testCase, fileread('warning_failed_voxels.txt'), '2 of 4 voxels');
end

function test_logistic_no_file_without_failed_voxels(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr = run_mass_univariate_glm(D.X(:, 4:6), D.Ygrp, cfg, struct(), 'binomial');
verifyFalse(testCase, any(isnan(mr.tstat)));
verifyFalse(testCase, isfile('warning_failed_voxels.txt'));
end

function test_logistic_wald_permutations_with_failed_voxels(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 3);
mr = run_mass_univariate_glm(D.Xf, D.Ygrp, cfg, struct(), 'binomial');
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.Xf, D.Ygrp, cfg, mr, 'binomial'), 't_perm');
verifyTrue(testCase, all(all(isnan(t_perm([1 4], :)))));
verifyFalse(testCase, any(any(isnan(t_perm([2 3], :)))));
end

function test_report_writes_only_when_needed(testCase)
cfg = struct();
report_failed_voxels(cfg, 'test model', 'observed', false(5,1), cell(5,1));
verifyFalse(testCase, isfile('warning_failed_voxels.txt'));
report_failed_voxels(cfg, 'test model', 'permutation', logical([0 1 0 1 1]'), {}, 7, 50);
txt = fileread('warning_failed_voxels.txt');
verifySubstring(testCase, txt, 'in 3 of 5 voxels');
verifySubstring(testCase, txt, '7 of 50 permutation fits');
end
