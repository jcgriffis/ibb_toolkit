function tests = test_proportional_costs
% Misclassification costs proportional to class imbalance (cfg.proportional_costs = 1, the default for
% classification models) replace only the default equal costs; costs set by the user are kept
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_default_costs_become_proportional(testCase)
Y = [-1; -1; -1; 1];
cfg = struct('cat_Y', 1, 'proportional_costs', 1, 'cost', [0, 1; 1, 0]);
cfg = apply_proportional_costs(cfg, Y);
verifyEqual(testCase, cfg.cost, [0, 3; 1, 0]);
end

function test_user_costs_are_kept(testCase)
Y = [-1; -1; -1; 1];
cfg = struct('cat_Y', 1, 'proportional_costs', 1, 'cost', [0, 2.3; 1, 0]); % as in the classification ensemble tutorial
cfg = apply_proportional_costs(cfg, Y);
verifyEqual(testCase, cfg.cost, [0, 2.3; 1, 0]);
end

function test_option_off_keeps_equal_costs(testCase)
Y = [-1; -1; -1; 1];
cfg = struct('cat_Y', 1, 'proportional_costs', 0, 'cost', [0, 1; 1, 0]);
cfg = apply_proportional_costs(cfg, Y);
verifyEqual(testCase, cfg.cost, [0, 1; 1, 0]);
end
