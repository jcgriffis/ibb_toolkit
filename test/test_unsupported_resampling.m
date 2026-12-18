function tests = test_unsupported_resampling
% Ensembles (and OLS regression) have no bootstrap, jack-knife or permutation tests:
%   - they are off by default for these models
%   - requesting them stops the analysis before any work (rather than failing after cross-validation and model
%     fitting, or silently skipping the permutation tests and then failing in the results summary)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_defaults_are_off_for_ensembles(testCase)
for m = {'rensemble', 'censemble'}
    cfg = check_and_fill_cfg_fields(struct('model_spec', m{1}));
    verifyEqual(testCase, cfg.bootstrap, 0);
    verifyEqual(testCase, cfg.permutation, 0);
end
cfg = check_and_fill_cfg_fields(struct('model_spec', 'ridge'));
verifyEqual(testCase, cfg.bootstrap, 1);
verifyEqual(testCase, cfg.permutation, 1);
end

function test_requested_resampling_stops_before_any_work(testCase)
out_dir = fullfile(pwd, 'should_not_be_created');
base = struct('model_spec', 'rensemble', 'fit_explanatory_model', 1, 'bootstrap', 0, 'jackknife', 0, ...
    'permutation', 0, 'out_dir', out_dir);
for f = {'bootstrap', 'jackknife', 'permutation'}
    cfg = base;
    cfg.(f{1}) = 1;
    verifyError(testCase, @() fit_and_evaluate_model(cfg), 'ibb_toolkit:unsupportedResampling');
end
verifyFalse(testCase, isfolder(out_dir));
end

function test_results_text_without_permutation_results(testCase)
mr.cfg = struct('model_spec', 'rensemble', 'fit_explanatory_model', 1, 'bootstrap', 0, 'permutation', 1, ...
    'cross_validation', 0, 'out_dir', pwd);
mr.r2 = 0.3;
txt = gen_results_text(mr);
verifyEmpty(testCase, strfind(txt, 'permutation'));
end
