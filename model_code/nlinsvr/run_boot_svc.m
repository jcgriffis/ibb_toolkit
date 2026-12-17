function [out] = run_boot_svc(X, Y, C, gamma, kfun, standardize, cost, method, type)

% Run bootstrap analyses
% Joseph Griffis 2024

% Standardize
if standardize == 1 || standardize == 3
    [X] = normalize(X, method, type);
    X(isnan(X))=0; % Since normalize will cause columns to become NaN if they are all 0
end

S.ClassNames = [1, -1];
S.ClassificationCosts = cost;

% Fit final model with cross-validation optimized hyper-parameters
% (refit if the model is not usable (NaN bias / no support vectors); stops with an error after 10 attempts)
fit_fun = @() fitcsvm(X,Y,'KernelFunction', kfun,...
    'BoxConstraint', C,...
    'KernelScale', gamma,...
    'Cost', S, 'ShrinkagePeriod', 1000);
mdl = fit_until_valid(fit_fun, @(m) ~isnan(m.Bias) && ~isempty(m.Alpha), 'SVC fit (bootstrap/jack-knife resample)');

% Compute betas using sensitivity mapping method (Zhang et al., 2014 - Human Brain Mapping)
if strcmp(kfun, 'rbf')
    betas(:,1) = (mdl.Alpha.'*(mdl.SupportVectors.*mdl.SupportVectorLabels));
else
    betas(:,1) = mdl.Beta;
end

% Get final model classification rates
[pred_y, pred_score] = predict(mdl, X);

% Get ROC AUC 
roc_obj = rocmetrics(Y, pred_score(:,2), 1);    

% Get optimal threshold
opt_thresh = get_optimal_threshold(Y, roc_obj, cost);

% Assign labels using optimized threshold
pred_y(:) = 0;
pred_y(pred_score(:,2) >= opt_thresh) = 1;
pred_y(pred_score(:,2) < opt_thresh) = -1;

% Compute accuracy for each group and for full sample
gof(2,1) = numel(intersect(find(pred_y==1), find(Y==1)))./numel(find(Y==1));
gof(1,1) = numel(intersect(find(pred_y==-1), find(Y==-1)))./numel(find(Y==-1));
gof(3,1) = numel(find(pred_y==Y))./numel(find(Y));
   
% Get ROC AUC 
roc_obj = rocmetrics(Y, pred_score(:,2), 1);    
gof(4,1) = roc_obj.AUC;    
    
out = [gof; betas];

end