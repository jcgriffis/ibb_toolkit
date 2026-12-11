function [model_results] = run_perm_reglm(X, Y, cfg, model_results)

% Permutation testing for regularized linear regression models (ridge, lasso, linear SVR)
% Joseph Griffis 2023

y_scale = get_y_scale(model_results);
% (copy settings to local variables so the function handle does not capture all of cfg/model_results)
reg_type = cfg.reg_type;
Lambda = model_results.Lambda;
learner = cfg.learner;
fit_fun = @(perm_Y) fit_null_reglm(X, perm_Y, reg_type, Lambda, learner, y_scale);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'mse');

end

function [mse, beta] = fit_null_reglm(X, perm_Y, reg_type, Lambda, learner, y_scale)
null_model = fitrlinear(X,perm_Y,...
    'ObservationsIn', 'rows',...
    'Regularization', reg_type,...
    'Lambda', Lambda,...
    'Learner', learner,...
    'BetaTolerance', 0);
pred_y = predict(null_model, X, 'ObservationsIn', 'rows');
[perm_Y, pred_y] = unscale_y(perm_Y, pred_y, y_scale);
mse = get_mse(perm_Y, pred_y);
beta = null_model.Beta;
end
