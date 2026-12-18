function [cv_results] = run_svc_modeling_cv(x_train, y_train, x_test, y_test, i, j, cfg, cv_results, perm_flag)

% Use K-fold cross-validation to tune SVC hyper-parameters and fit model in nested CV scheme
% Joseph Griffis 2023

% Maximum number of attempts for fits that are repeated until valid (cfg.max_fit_attempts; see check_fit_attempts)
max_attempts = get_max_fit_attempts(cfg);

% Get costs
S.ClassNames = [1, -1];
S.ClassificationCosts = cfg.cost;

% Set parameters for optimization
if cfg.optimize_hyperparams == 1
    params = hyperparameters('fitcsvm', x_train, y_train);
    if cfg.hp_opt.box_constraint.optimize == 1
        params(1).Optimize = true;
        params(1).Range = cfg.hp_opt.box_constraint.range;
    else
        params(1).Optimize = false;
    end
    if cfg.hp_opt.kernel_scale.optimize == 1
        params(2).Optimize = true;
        params(2).Range = cfg.hp_opt.kernel_scale.range;
    else
        params(2).Optimize = false;
    end
    if cfg.hp_opt.kernel_function.optimize == 1
        params(3).Optimize = true;
    else
        params(3).Optimize = false;
    end
    if cfg.hp_opt.poly_order.optimize == 1
        params(4).Optimize = true;
    else
        params(4).Optimize = false;
    end
    if cfg.hp_opt.standardize.optimize == 1
        params(5).Optimize = true;
    else
        params(5).Optimize = false;
    end
end

if cfg.optimize_hyperparams == 1

    % Get hyper-parameter options and cross-validation partitions
    cv_results.hp_opt = get_hp_opts(cfg, length(y_train));
    
    % Fit model with optimization
    alpha = []; % sometimes model returns empty results despite convergence
    n_attempts = 0;
    while isempty(alpha)
        n_attempts = check_fit_attempts(n_attempts, 'The SVC fit (NaN bias)', max_attempts);
        if params(2).Optimize == true
            mdl = fitcsvm(x_train,y_train,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', cv_results.hp_opt, ...
                'Cost', S, 'ShrinkagePeriod', 1000);
        else
            mdl = fitcsvm(x_train,y_train,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', cv_results.hp_opt, ...
                'Cost', S, 'KernelScale', 'auto', 'ShrinkagePeriod', 1000);
        end
        if isnan(mdl.Bias)
            alpha = [];
        else
            alpha = mdl.Alpha;
        end
    end
    
    % Get parameters
    opt_c = mdl.BoxConstraints(1);
    opt_g = mdl.KernelParameters.Scale;

else
    
    % Fixed hyper-parameters (any of C/gamma not supplied in cfg use the MATLAB defaults; kernel scale defaults to 'auto')
    fixed_args = {'KernelScale', 'auto'};
    if isfield(cfg, 'gamma') && ~isempty(cfg.gamma)
        fixed_args = {'KernelScale', cfg.gamma};
    end
    if isfield(cfg, 'C') && ~isempty(cfg.C)
        fixed_args = [fixed_args, {'BoxConstraint', cfg.C}];
    end

    % Fit model with no optimization
    alpha = []; % sometimes model returns empty results despite convergence
    n_attempts = 0;
    while isempty(alpha)
        n_attempts = check_fit_attempts(n_attempts, 'The SVC fit (NaN bias)', max_attempts);
        mdl = fitcsvm(x_train,y_train, 'KernelFunction', cfg.kernel,...
            'Cost', S, fixed_args{:}, 'ShrinkagePeriod', 1000);
        if isnan(mdl.Bias)
            alpha = [];
        else
            alpha = mdl.Alpha;
        end
    end
    
    % Get parameters
    opt_c = mdl.BoxConstraints(1);
    opt_g = mdl.KernelParameters.Scale;

end

% Get optimal threshold from training set
[~, pred_score] = predict(mdl, x_train);
roc_obj = rocmetrics(y_train, pred_score(:,2), 1);    
opt_thresh = get_optimal_threshold(y_train, roc_obj, cfg.cost);

% Get predictions and coefficients
[pred_y, pred_score] = predict(mdl, x_test);

% Assign labels using optimized threshold
pred_y(:) = 0;
pred_y(pred_score(:,2) >= opt_thresh) = 1;
pred_y(pred_score(:,2) < opt_thresh) = -1;

% Store predicted and observed
cv_results.pred_y(cfg.test_set==1,i,j) = pred_y; % Predicted outcome for test set
cv_results.obs_y(cfg.test_set==1,i,j) = y_test; % Observed outcome for test set
cv_results.roc_auc(i,j) = get_test_auc(y_test, pred_score(:,2)); % NaN if the test set has only one class (e.g., leave-one-out)
cv_results.pred_score(cfg.test_set==1,i,j) = pred_score(:,2); % also kept for permutations (pooled AUC when per-fold AUCs are undefined)

if perm_flag == 0
    cv_results.opt_thresh(i,j) = opt_thresh; % score threshold from training set
    if strcmp(cfg.model_spec, 'kernsvc')
        cv_results.coeff(:,i,j) = (mdl.Alpha.'*(mdl.SupportVectors.*mdl.SupportVectorLabels)); % Compute betas using sensitivity mapping method (Zhang et al., 2014 - Human Brain Mapping)
    else
        cv_results.coeff(:,i,j) = mdl.Beta;
    end    
    cv_results.classrate(i,j,2) = numel(intersect(find(pred_y==1), find(y_test==1)))./numel(find(y_test==1));
    cv_results.classrate(i,j,1) = numel(intersect(find(pred_y==-1), find(y_test==-1)))./numel(find(y_test==-1));    
    cv_results.classrate(i,j,3) = numel(find(pred_y==y_test))./numel(find(y_test));
    cv_results.opt_c(i,j) = opt_c;
    cv_results.opt_g(i,j) = opt_g;
end

end