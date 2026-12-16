function tests = test_model_perm_pval
% Checks the model-level permutation p-value for regression models (run_model_permutations, metric 'mse'):
%   - the p-value does not depend on the units of Y (MSEs used to be rounded to 4 decimals, so every MSE
%     was 0 for outcomes on a small scale and p was 1 however well the model fit)
%   - permuted MSEs equal to the observed MSE up to floating-point error count as ties
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function mse = ols_mse(X, y)
% In-sample MSE of an OLS fit (stands in for a multivariate model's null fit)
D = [ones(size(X,1),1), X];
mse = mean((y - D*(D\y)).^2);
end

function test_pval_does_not_depend_on_units(testCase)
rng(0, 'twister');
n = 60;
X = randn(n, 3);
y = X*[1; 1; 1] + randn(n, 1); % strong signal: no permutation should fit as well as the observed data
cfg = make_test_cfg(struct('confounds', []), 200);
cfg.perm.save_perm_results = 0;
scales = [1, 1e-3, 1e3];
p = zeros(size(scales));
for s = 1:numel(scales)
    Y = y * scales(s);
    model_results = struct('mse', ols_mse(X, Y));
    rng(1, 'twister'); % same permutations for every scale
    model_results = run_model_permutations(X, Y, cfg, model_results, @(perm_Y) ols_mse(X, perm_Y), 'mse');
    p(s) = model_results.perm.model_pval;
end
testCase.verifyEqual(p, repmat(1/201, size(scales)));
end

function test_equal_mse_counts_as_tie(testCase)
rng(0, 'twister');
n = 30;
X = randn(n, 2);
Y = randn(n, 1) * 1e-4;
cfg = make_test_cfg(struct('confounds', []), 50);
cfg.perm.save_perm_results = 0;
mse_obs = 3.7e-9;
model_results = struct('mse', mse_obs);
% Every permuted MSE equals the observed MSE up to rounding error
model_results = run_model_permutations(X, Y, cfg, model_results, @(perm_Y) mse_obs * (1 + 4*eps), 'mse');
testCase.verifyEqual(model_results.perm.model_pval, 1);
end
