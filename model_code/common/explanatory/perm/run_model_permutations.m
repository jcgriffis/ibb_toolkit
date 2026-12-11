function model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, metric)

% Shared permutation-testing loop for multivariate models (PLSR/PLS-DA, regularized linear models, SVR/SVC)
%
% fit_fun - function handle [perf, beta] = fit_fun(perm_Y) that fits a null model to the permuted
%           outcome and returns its performance (MSE for regression, ROC AUC for classification)
%           and its coefficients (column vector, one per column of X)
% metric  - 'mse' (regression; lower is better) or 'roc_auc' (classification; higher is better)
%
% Permutation orders are generated up front, so results are reproducible for a given RNG seed whether
% or not parallel processing is used, and the same parfor loop is used for serial (0 workers) and
% parallel processing.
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

disp(['Starting permutation tests with ' num2str(n_perm) ' permutations...']);
n_workers = get_parfor_workers(cfg);
parfor (i = 1:n_perm, n_workers)
    disp(['Permutation Test ' num2str(i) '/' num2str(n_perm)]);
    [perf, beta] = fit_fun(Y(perm_order(:,i))); %#ok<PFBNS>
    perf_perm(i) = perf;
    beta_perm(:,i) = beta(1:n_beta);
end

% Model-level p-value
switch metric
    case 'mse'
        model_results.perm.model_pval = (sum(round(perf_perm,4) <= round(model_results.mse,4))+1)./(n_perm+1);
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
