function tests = test_test_auc
% Per-fold AUCs are NaN (not an error) for test sets with a single class, e.g., leave-one-out CV; the per-repeat
% AUC then uses the pooled out-of-fold scores (see run_nested_cv)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_single_class_gives_nan(testCase)
verifyTrue(testCase, isnan(get_test_auc(1, 0.3)));
verifyTrue(testCase, isnan(get_test_auc([-1; -1], [0.3; 0.4])));
end

function test_matches_rank_auc(testCase)
rng(1);
y = [-ones(15,1); ones(15,1)];
s = y + randn(30,1);
r = tiedrank(s);
expected = (sum(r(y == 1)) - 15*16/2) / (15*15);
verifyEqual(testCase, get_test_auc(y, s), expected, 'AbsTol', 1e-12);
end
