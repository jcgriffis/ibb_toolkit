function [out] = run_boot_regmdl(X, Y, lambda, learner, reg_type, standardize, method, type)

% Run bootstrap analyses
% Joseph Griffis 2024

% Standardize
if standardize == 1
    [X] = normalize(X, method, type);
    X(isnan(X))=0; % Since normalize will cause columns to become NaN if they are all 0   
elseif standardize == 2
    Y = normalize(Y, method, type);
elseif standardize == 3
    [X] = normalize(X, method, type);
    X(isnan(X))=0; % Since normalize will cause columns to become NaN if they are all 0   
    Y = normalize(Y, method, type);
end

% Fit final model
mdl = fitrlinear(X,Y,...
    'ObservationsIn', 'rows',...
    'Regularization', reg_type,...
    'Lambda', lambda,...
    'Learner', learner,...
    'BetaTolerance',0);

% Get betas
betas = mdl.Beta;

% Get final model R-squared
y_pred = predict(mdl, X, 'ObservationsIn', 'rows');
r2 = get_model_r2(Y, y_pred);
out = [r2; betas];

end