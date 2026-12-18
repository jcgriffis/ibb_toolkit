function tests = test_methods_text_stratification
% The methods text names the stratification variable without comparing cfg.strat_var with the (possibly recoded or
% residualized) outcome: a categorical stratification variable used to cause an error, and a classification outcome
% coded 0/1 was described as "stratified according to ."
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function mr = make_results(strat_var)
cfg = struct('model_spec', 'logistic_ridge', 'strat_name', [], 'cat_Y', 1, 'confounds', [], 'freq_thresh', 10, ...
    'min_obs', 1, 'dtlvc', 0, 'standardize', 0, 'cross_validation', 1, 'optimize_hyperparams', 0, ...
    'fit_explanatory_model', 0);
cfg.strat_var = strat_var;
cfg.hp_opt = struct('bayes_opt', 0);
cfg.cv = struct('stacked_model', 1, 'cv_type', 'KFold', 'repeats', 5, 'folds', 5, 'permutation', 0);
mr.cfg = cfg;
mr.obs_y = [-1; -1; 1; 1; -1; 1];
end

function test_outcome_flag_from_preprocessing(testCase)
mr = make_results([0; 0; 1; 1; 0; 1]);
mr.cfg.strat_is_outcome = true; % set by preproc_input_data before the outcome is recoded to -1/1
verifySubstring(testCase, gen_methods_text(mr), 'stratified according to the outcome.');
end

function test_categorical_strat_var(testCase)
mr = make_results(categorical({'a'; 'a'; 'b'; 'b'; 'a'; 'b'}));
verifySubstring(testCase, gen_methods_text(mr), 'stratified according to [INSERT VARIABLE NAME].');
end

function test_user_name_is_used(testCase)
mr = make_results((1:6)');
mr.cfg.strat_name = "age";
verifySubstring(testCase, gen_methods_text(mr), 'stratified according to age.');
end
