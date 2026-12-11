function tests = test_perm_reproducibility
% Checks that run_model_permutations is reproducible for a given seed, including randomness inside
% the model fits, and that it leaves the client's random number stream as expected
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.TestData.D = make_test_data(4);
end

function [perf, beta] = run_noisy_perm(D, parallel, coeff)
n_perm = 12;
n_beta = size(D.X,2);
cfg = make_test_cfg(D, n_perm);
cfg.parallel = parallel;
cfg.perm.coeff_p = coeff;
cfg.model_spec = 'ridge';
mr.mse = 0.5;
mr.coeff = zeros(n_beta,1);
fit_fun = @(perm_Y) noisy_null_fit(perm_Y, n_beta);
if isfile('perm_results.mat')
    delete('perm_results.mat');
end
run_model_permutations(D.X, D.Y, cfg, mr, fit_fun, 'mse');
S = load('perm_results.mat');
delete('perm_results.mat');
perf = S.mse_perm;
if coeff
    beta = S.beta_perm;
else
    beta = [];
end
end

function test_same_seed_gives_same_results(testCase)
D = testCase.TestData.D;
rng(11); [perf1, beta1] = run_noisy_perm(D, 0, 1);
rng(11); [perf2, beta2] = run_noisy_perm(D, 0, 1);
rng(12); perf3 = run_noisy_perm(D, 0, 1);
verifyEqual(testCase, perf1, perf2);
verifyEqual(testCase, beta1, beta2);
verifyNotEqual(testCase, perf1, perf3);
end

function test_coefficients_do_not_change_performance(testCase)
% Skipping the coefficient computation must not change the performance values
D = testCase.TestData.D;
rng(13); perf1 = run_noisy_perm(D, 0, 1);
rng(13); perf2 = run_noisy_perm(D, 0, 0);
verifyEqual(testCase, perf1, perf2);
end

function test_client_stream_is_restored(testCase)
% After the permutations, the client stream continues from where it was after drawing the
% permutation orders and the stream seed (the fits do not consume numbers from it)
D = testCase.TestData.D;
stream = RandStream.getGlobalStream;
stream_type = stream.Type;
rng(14);
run_noisy_perm(D, 0, 0);
next_value = rand;
rng(14);
get_perm_orders(D.n, 12);
randi(2^31-1);
verifyEqual(testCase, next_value, rand);
stream = RandStream.getGlobalStream;
verifyEqual(testCase, stream.Type, stream_type);
end

function test_serial_matches_parallel(testCase)
assumeTrue(testCase, license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel')), ...
    'Parallel Computing Toolbox is not available');
D = testCase.TestData.D;
rng(15); [perf_s, beta_s] = run_noisy_perm(D, 0, 1);
rng(15); [perf_p, beta_p] = run_noisy_perm(D, 1, 1);
verifyEqual(testCase, perf_p, perf_s);
verifyEqual(testCase, beta_p, beta_s);
end
