function tests = test_correct_pvals
% Checks that multiple-comparisons corrections ignore NaN p-values
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_matches_uncorrected_methods_without_nans(testCase)
rng(1);
p = rand(100,1).^3;
verifyEqual(testCase, correct_pvals(p, 'fwe'), bonf_holm(p), 'AbsTol', 1e-14);
verifyEqual(testCase, correct_pvals(p, 'fdr'), mafdr(p, 'BHFDR', true), 'AbsTol', 1e-14);
end

function test_nans_are_excluded_and_preserved(testCase)
rng(2);
p = rand(100,1).^3;
p([5, 50, 77]) = NaN;
ok = ~isnan(p);
for method = {'fwe', 'fdr'}
    pc = correct_pvals(p, method{1});
    verifySize(testCase, pc, size(p));
    verifyTrue(testCase, all(isnan(pc(~ok))));
    verifyFalse(testCase, any(isnan(pc(ok))));
    if strcmp(method{1}, 'fwe')
        ref = bonf_holm(p(ok));
    else
        ref = mafdr(p(ok), 'BHFDR', true);
    end
    verifyEqual(testCase, pc(ok), ref(:), 'AbsTol', 1e-14);
end
end

function test_row_vector_and_all_nan(testCase)
p = [0.01, NaN, 0.02, 0.5];
verifySize(testCase, correct_pvals(p, 'fwe'), size(p));
verifySize(testCase, correct_pvals(p, 'fdr'), size(p));
verifyTrue(testCase, all(isnan(correct_pvals(NaN(3,1), 'fwe'))));
verifyTrue(testCase, all(isnan(correct_pvals(NaN(3,1), 'fdr'))));
end
