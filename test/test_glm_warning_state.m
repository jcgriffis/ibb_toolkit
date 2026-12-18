function tests = test_glm_warning_state
% Mass-univariate logistic models turn convergence warnings off while fitting; the user's warning settings are
% restored afterwards (with serial processing, the fits run on the client)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_warning_state_restored(testCase)
rng(1);
n = 40;
X = double(rand(n, 3) > 0.5);
Y = sign(randn(n, 1));
cfg = struct('confounds', [], 'parallel', 0, 'glm_stat', 'wald', 'out_dir', pwd);
warning('on', 'stats:glmfit:IterationLimit');
before = warning('query', 'stats:glmfit:IterationLimit');
run_mass_univariate_glm(X, Y, cfg, struct(), 'binomial');
after = warning('query', 'stats:glmfit:IterationLimit');
verifyEqual(testCase, after.state, before.state);
end
