function [model_results] = run_perm_svr(X, Y, cfg, model_results)

% Permutation testing for support vector regression models
% Joseph Griffis 2023

y_scale = get_y_scale(model_results);
% (copy settings to local variables so the function handle does not capture all of cfg/model_results)
kernel = cfg.kernel;
C = model_results.C;
gamma = model_results.gamma;
epsilon = model_results.epsilon;
fit_fun = @(perm_Y) fit_null_svr(X, perm_Y, kernel, C, gamma, epsilon, y_scale);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'mse');

end

function [mse, beta] = fit_null_svr(X, perm_Y, kernel, C, gamma, epsilon, y_scale)
% Refit until the model converges to a valid solution (stops with an error after 10 attempts)
null_model = fit_until_valid(@() fitrsvm(X,perm_Y,'KernelFunction', kernel,...
    'BoxConstraint', C,...
    'KernelScale', gamma,...
    'Epsilon', epsilon), @(m) ~isnan(m.Bias), 'SVR permutation fit');
pred_y = predict(null_model, X);
[perm_Y, pred_y] = unscale_y(perm_Y, pred_y, y_scale);
mse = get_mse(perm_Y, pred_y);
if nargout > 1 % coefficients are only computed if they are needed
    if strcmp(kernel, 'rbf')
        beta = (null_model.Alpha.'*null_model.SupportVectors)';
    else
        beta = null_model.Beta;
    end
end
end
