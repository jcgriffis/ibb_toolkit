function [model_results] = run_perm_svc(X, Y, cfg, model_results)

% Permutation testing for support vector classification models
% Joseph Griffis 2023

S.ClassNames = [1, -1];
S.ClassificationCosts = cfg.cost;

% (copy settings to local variables so the function handle does not capture all of cfg/model_results)
kernel = cfg.kernel;
C = model_results.C;
gamma = model_results.gamma;
max_attempts = get_max_fit_attempts(cfg);
fit_fun = @(perm_Y) fit_null_svc(X, perm_Y, kernel, C, gamma, S, max_attempts);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'roc_auc');

end

function [roc_auc, beta] = fit_null_svc(X, perm_Y, kernel, C, gamma, S, max_attempts)
% Refit until the model converges to a valid solution
null_model = [];
n_attempts = 0;
while isempty(null_model) || isnan(null_model.Bias)
    n_attempts = check_fit_attempts(n_attempts, 'The permutation SVC fit (NaN bias)', max_attempts);
    null_model = fitcsvm(X,perm_Y,'KernelFunction', kernel,...
        'BoxConstraint', C,...
        'KernelScale', gamma, ...
        'Cost', S, 'ShrinkagePeriod', 1000); % same solver settings as the observed and bootstrap fits
end
[~, pred_score] = predict(null_model, X);
roc_obj = rocmetrics(perm_Y, pred_score(:,2), 1);
roc_auc = roc_obj.AUC;
if nargout > 1 % coefficients are only computed if they are needed
    if strcmp(kernel, 'rbf')
        beta = (null_model.Alpha.'*(null_model.SupportVectors.*null_model.SupportVectorLabels))';
    else
        beta = null_model.Beta;
    end
end
end
