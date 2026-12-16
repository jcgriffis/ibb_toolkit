function tests = test_cfwe_thresh
% Checks get_wholebrain_cfwe_thresh, including NaN and infinite statistics and v values with no valid threshold
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function crit = reference_crit(stat, alpha, v)
% Straightforward (full sort) implementation, ignoring NaN and infinite statistics
crit = NaN;
stat(~isfinite(stat)) = NaN;
s = sort(stat, 1, 'descend', 'MissingPlacement', 'last');
if all(sum(~isnan(stat),1) >= v)
    crit = prctile(s(v,:), 100*(1-alpha));
end
end

function test_matches_full_sort(testCase)
rng(1);
stat = randn(50, 200);
v = [1, 10, 25];
crit = get_wholebrain_cfwe_thresh(stat, 0.05, v, 200);
for i = 1:numel(v)
    verifyEqual(testCase, crit(i), reference_crit(abs(stat), 0.05, v(i)), 'AbsTol', 1e-12);
end
% scalar v and transposed input give the same answer
verifyEqual(testCase, get_wholebrain_cfwe_thresh(stat', 0.05, 10, 200), crit(2), 'AbsTol', 1e-12);
end

function test_one_sided_tails(testCase)
rng(2);
stat = randn(50, 200);
verifyEqual(testCase, get_wholebrain_cfwe_thresh(stat, 0.05, 5, 200, 'right'), reference_crit(stat, 0.05, 5), 'AbsTol', 1e-12);
verifyEqual(testCase, get_wholebrain_cfwe_thresh(stat, 0.05, 5, 200, 'left'), reference_crit(-stat, 0.05, 5), 'AbsTol', 1e-12);
end

function test_v_larger_than_number_of_voxels_is_nan(testCase)
stat = randn(50, 100);
crit = get_wholebrain_cfwe_thresh(stat, 0.05, [10, 1000], 100);
verifyTrue(testCase, isfinite(crit(1)));
verifyTrue(testCase, isnan(crit(2)));
end

function test_nan_statistics_are_ignored(testCase)
rng(3);
stat = randn(50, 200);
stat(1:10,:) = NaN; % 10 voxels with undefined statistics in every permutation -> 40 valid
crit = get_wholebrain_cfwe_thresh(stat, 0.05, [1, 10, 40, 45], 200);
verifyEqual(testCase, crit(1:3), [reference_crit(abs(stat(11:end,:)), 0.05, 1), ...
    reference_crit(abs(stat(11:end,:)), 0.05, 10), reference_crit(abs(stat(11:end,:)), 0.05, 40)], 'AbsTol', 1e-12);
% 45 <= number of voxels, but > number of defined statistics: no valid threshold (not -Inf)
verifyTrue(testCase, isnan(crit(4)));
end

function test_nan_in_single_permutation(testCase)
rng(4);
stat = randn(50, 200);
stat(1:15, 7) = NaN; % permutation 7 has only 35 defined statistics
crit = get_wholebrain_cfwe_thresh(stat, 0.05, [35, 36], 200);
verifyTrue(testCase, isfinite(crit(1)));
verifyTrue(testCase, isnan(crit(2)));
end

function test_infinite_statistics_are_ignored(testCase)
% Infinite statistics (e.g., Brunner-Munzel tests of groups that do not overlap) are left out of each
% permutation, like NaN. Without this, an infinite largest statistic in more than alpha of the permutations
% gave an infinite critical value (reported as no valid threshold)
rng(5);
stat = randn(50, 200);
stat(1, 1:20) = Inf;      % 10% of permutations have an infinite largest statistic (> alpha = 5%)
stat(2, 21:30) = -Inf;    % large in magnitude for two-sided and left-tailed tests
crit = get_wholebrain_cfwe_thresh(stat, 0.05, [1, 10, 49, 50], 200);
verifyTrue(testCase, all(isfinite(crit(1:3))));
for k = 1:3
    v = [1, 10, 49];
    verifyEqual(testCase, crit(k), reference_crit(abs(stat), 0.05, v(k)), 'AbsTol', 1e-12);
end
% Every voxel is finite in most permutations, but permutations 1-30 have only 49 finite statistics
verifyTrue(testCase, isnan(crit(4)));

% One-sided tests: infinite statistics in either direction are ignored
verifyEqual(testCase, get_wholebrain_cfwe_thresh(stat, 0.05, 5, 200, 'right'), reference_crit(stat, 0.05, 5), 'AbsTol', 1e-12);
verifyEqual(testCase, get_wholebrain_cfwe_thresh(stat, 0.05, 5, 200, 'left'), reference_crit(-stat, 0.05, 5), 'AbsTol', 1e-12);
verifyTrue(testCase, isfinite(get_wholebrain_cfwe_thresh(stat, 0.05, 1, 200, 'right')));
verifyTrue(testCase, isfinite(get_wholebrain_cfwe_thresh(stat, 0.05, 1, 200, 'left')));
end
