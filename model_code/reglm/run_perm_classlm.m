function [model_results] = run_perm_classlm(X, Y, cfg, model_results)

% Permutation testing for regularized linear classification models (logistic ridge/lasso, linear SVC)
% Joseph Griffis 2023

% Get costs
S.ClassNames = [1, -1];
S.ClassificationCosts = cfg.cost;

% (copy settings to local variables so the function handle does not capture all of cfg/model_results)
reg_type = cfg.reg_type;
Lambda = model_results.Lambda;
learner = cfg.learner;
fit_fun = @(perm_Y) fit_null_classlm(X, perm_Y, reg_type, Lambda, learner, S);
model_results = run_model_permutations(X, Y, cfg, model_results, fit_fun, 'roc_auc');

end

function [roc_auc, beta] = fit_null_classlm(X, perm_Y, reg_type, Lambda, learner, S)
null_model = fitclinear(X,perm_Y,...
    'ObservationsIn', 'rows',...
    'Regularization', reg_type,...
    'Lambda', Lambda,...
    'Learner', learner,...
    'BetaTolerance', 0,...
    'Cost', S);
[~, pred_score] = predict(null_model, X, 'ObservationsIn', 'rows');
roc_obj = rocmetrics(perm_Y, pred_score(:,2), 1);
roc_auc = roc_obj.AUC;
beta = null_model.Beta;
end
