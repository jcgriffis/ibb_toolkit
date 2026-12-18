function tests = test_ensemble_hp_ranges
% Ensemble hyper-parameter ranges that depend on the data (created by get_default_model_cfg before any data are
% loaded) are set from the training data, while ranges set by the user are kept
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_default_ranges_use_training_data(testCase)
rng(1);
X = randn(200, 5);
Y = X(:,1) + randn(200, 1);
params = hyperparameters('fitrensemble', [], [], 'tree'); % as in get_default_model_cfg
refreshed = refresh_ensemble_hp_ranges(params, 'fitrensemble', X, Y);
expected = hyperparameters('fitrensemble', X, Y, 'tree');
i = strcmp({refreshed.Name}, 'MinLeafSize');
verifyEqual(testCase, refreshed(i).Range, expected(strcmp({expected.Name}, 'MinLeafSize')).Range);
verifyEqual(testCase, [refreshed.Optimize], [params.Optimize]); % Optimize flags unchanged
end

function test_user_ranges_are_kept(testCase)
rng(1);
X = randn(200, 5);
Y = X(:,1) + randn(200, 1);
params = hyperparameters('fitrensemble', [], [], 'tree');
i = strcmp({params.Name}, 'MinLeafSize');
params(i).Range = [3, 17];
refreshed = refresh_ensemble_hp_ranges(params, 'fitrensemble', X, Y);
verifyEqual(testCase, refreshed(i).Range, [3, 17]);
end

function test_names_are_unchanged(testCase)
verifyEqual(testCase, refresh_ensemble_hp_ranges('auto', 'fitrensemble', randn(20,2), randn(20,1)), 'auto');
end
