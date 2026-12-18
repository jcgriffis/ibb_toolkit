function tests = test_results_text_cv
% The results summary must not depend on cv_results.mat, which is only written if cfg.cv.save_cv_results == 1:
%   - CV results passed in memory are used
%   - without CV results (and no file), the cross-validation sentences are left out instead of stopping with an error
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function mr = make_model_results(out_dir)
mr.cfg = struct('model_spec', 'ridge', 'fit_explanatory_model', 1, 'bootstrap', 0, 'permutation', 0, ...
    'cross_validation', 1, 'out_dir', out_dir);
mr.cfg.cv = struct('permutation', 0, 'save_cv_results', 0);
mr.r2 = 0.3;
end

function test_cv_results_in_memory_are_used(testCase)
mr = make_model_results(pwd);
cv.all.corr = 0.42;
cv.all.corr_pval = 0.001;
cv.r2_ss = [0.1 0.2; 0.3 0.4];
txt = gen_results_text(mr, cv);
verifyFalse(testCase, isfile(fullfile(pwd, 'cv_results.mat')));
verifySubstring(testCase, txt, 'r=0.42');
verifySubstring(testCase, txt, 'average cross-validation R-squared was 0.25');
end

function test_no_cv_results_file_is_not_an_error(testCase)
mr = make_model_results(pwd);
txt = gen_results_text(mr);
verifySubstring(testCase, txt, 'explained 30% of the variance');
verifyEmpty(testCase, strfind(txt, 'cross-validation'));
end
