function [model_results] = run_perm_plsda(X, Y, cfg, model_results)

% Run permutation testing for PLSDA
% Joseph Griffis 2024

% Parallel processing is applied across permutations (not within plsregress)
options = statset('UseParallel', false);

n_comp = model_results.opt_k; % model dimensionality from CV
fit_fun = @(perm_Y) fit_null_plsda(X, perm_Y, n_comp, options);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'roc_auc');

end

function [roc_auc, beta] = fit_null_plsda(X, perm_Y, n_comp, options)
[~,~,~,~,betas] = plsregress(X, perm_Y, n_comp, 'options', options); % fit fixed effects model with opt_k
pred_y = [ones(length(perm_Y), 1) X]*betas; % get fitted perm_Y
roc_obj = rocmetrics(perm_Y, pred_y, 1);
roc_auc = roc_obj.AUC;
beta = betas(2:end);
end
