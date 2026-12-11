function tests = test_one_sided_and_dtlvc_checks
% Checks that the results text counts cFWE survivors in the tested direction for one-sided tests (as the
% thresholded maps do), and that dTLVC is rejected up front for analyses that group observations on X
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function mr = make_results(tail)
mr.cfg.model_spec = 'bmunz';
mr.coeff = [-5; -3; 0.5; 3; 4; 6];   % bmunz statistics are stored in coeff
mr.perm.cfwe.crit_val_1 = 2;
mr.perm.tail = tail;
end

function n = n_survive(txt)
tok = regexp(txt, ', (\d+) voxels survived', 'tokens', 'once');
n = str2double(tok{1});
end

function test_results_text_counts_tested_direction(testCase)
verifyEqual(testCase, n_survive(gen_results_text(make_results('right'))), 3);
verifyEqual(testCase, n_survive(gen_results_text(make_results('left'))), 2);
verifyEqual(testCase, n_survive(gen_results_text(make_results('both'))), 5);
end

function test_dtlvc_rejected_for_grouping_on_X(testCase)
cfg.dtlvc = 1;
cfg.out_dir = fullfile(pwd, 'should_not_be_created');
cfg.model_spec = 'bmunz';
verifyError(testCase, @() fit_and_evaluate_model(cfg), ?MException);
cfg.model_spec = 'ttest';
cfg.group_var = 'X';
verifyError(testCase, @() fit_and_evaluate_model(cfg), ?MException);
verifyFalse(testCase, isfolder(cfg.out_dir)); % stops before creating output or deleting existing results
end
