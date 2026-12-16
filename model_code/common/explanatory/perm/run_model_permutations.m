function model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, metric)

% Shared permutation-testing loop for multivariate models (PLSR/PLS-DA, regularized linear models, SVR/SVC)
%
% fit_fun - function handle [perf, beta] = fit_fun(perm_Y) that fits a null model to the permuted
%           outcome and returns its performance (MSE for regression, ROC AUC for classification)
%           and its coefficients (column vector, one per column of X). fit_fun is called with a
%           single output when coefficients are not needed, so it can skip computing them.
% metric  - 'mse' (regression; lower is better) or 'roc_auc' (classification; higher is better)
%
% Results are reproducible for a given RNG seed whether or not parallel processing is used:
%   - permutation orders are generated up front on the client
%   - any randomness inside a model fit (e.g., SGD solvers) draws from a random number stream that is
%     specific to the permutation (substream i of a stream seeded from the client RNG), rather than
%     from whichever worker happens to run the permutation
% The same parfor loop is used for serial (0 workers) and parallel processing.
% Joseph Griffis 2024

n_perm = cfg.perm.n_perm;
n_obs = length(Y);

% Only store permutation coefficients if they are needed
if cfg.perm.coeff_p == 1 || cfg.perm.coeff_cfwe == 1
    n_beta = size(X,2);
else
    n_beta = 0;
end
beta_perm = zeros(n_beta, n_perm);
perf_perm = zeros(n_perm, 1);

% Pre-generate permutation orders
perm_order = get_perm_orders(n_obs, n_perm);

% Seed for the per-permutation random number streams (drawn from the client RNG, so it is set by the user's seed)
stream_seed = randi(2^31-1);

disp(['Starting permutation tests with ' num2str(n_perm) ' permutations...']);
n_workers = get_parfor_workers(cfg);
parfor (i = 1:n_perm, n_workers)
    disp(['Permutation Test ' num2str(i) '/' num2str(n_perm)]);
    [perf, beta] = fit_with_stream(fit_fun, Y(perm_order(:,i)), stream_seed, i, n_beta > 0); %#ok<PFBNS>
    perf_perm(i) = perf;
    beta_perm(:,i) = beta; % empty (0 x 1) when coefficients are not saved
end

% Model-level p-value
switch metric
    case 'mse'
        % Permuted MSEs that equal the observed MSE up to floating-point error count as ties (at least as
        % extreme). The tolerance is relative to the observed MSE, so the p-value does not depend on the
        % units of Y (rounding to a fixed number of decimals made every MSE 0 for outcomes on a small scale,
        % giving p = 1 regardless of model fit)
        tol = 1e-10 * abs(model_results.mse);
        model_results.perm.model_pval = (sum(perf_perm <= model_results.mse + tol)+1)./(n_perm+1);
    case 'roc_auc'
        model_results.perm.model_pval = (sum(perf_perm >= model_results.roc_auc)+1)./(n_perm+1);
end

% Coefficient p-values
if n_beta > 0
    model_results = get_permutation_results(model_results, beta_perm, cfg);
end
disp('Finished permutation analysis');

% Save permutation results if indicated
results.(get_perf_name(metric)) = perf_perm;
if n_beta > 0
    results.beta_perm = beta_perm;
end
save_perm_results(cfg, results);

end

function name = get_perf_name(metric)
% Variable names used in perm_results.mat (kept from earlier versions)
if strcmp(metric, 'mse')
    name = 'mse_perm';
else
    name = 'roc_auc';
end
end

function [perf, beta] = fit_with_stream(fit_fun, perm_Y, stream_seed, i, want_beta)
% Fit a null model using a random number stream specific to permutation i, then restore the previous
% global stream (so serial runs do not alter the client's RNG state beyond drawing stream_seed).
% When want_beta is false, fit_fun is called with a single output so it can skip computing coefficients.
stream = RandStream('mrg32k3a', 'Seed', stream_seed);
stream.Substream = i;
prev_stream = RandStream.setGlobalStream(stream);
restore_stream = onCleanup(@() RandStream.setGlobalStream(prev_stream)); %#ok<NASGU>
if want_beta
    [perf, beta] = fit_fun(perm_Y);
else
    perf = fit_fun(perm_Y);
    beta = zeros(0, 1);
end
end
