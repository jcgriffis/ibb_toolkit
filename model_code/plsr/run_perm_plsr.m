function [model_results] = run_perm_plsr(X, Y, cfg, model_results)

% Run permutation testing for PLSR
% Joseph Griffis 2024

% Parallel processing is applied across permutations (not within plsregress)
options = statset('UseParallel', false);

n_comp = model_results.opt_k; % model dimensionality from CV
y_scale = get_y_scale(model_results);
fit_fun = @(perm_Y) fit_null_plsr(X, perm_Y, n_comp, options, y_scale);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'mse');

end

function [mse, beta] = fit_null_plsr(X, perm_Y, n_comp, options, y_scale)
[~,~,~,~,betas] = plsregress(X, perm_Y, n_comp, 'options', options); % fit fixed effects model with opt_k
pred_y = [ones(length(perm_Y), 1) X]*betas; % get fitted Y
[perm_Y, pred_y] = unscale_y(perm_Y, pred_y, y_scale);
mse = get_mse(perm_Y, pred_y);
beta = betas(2:end);
end
