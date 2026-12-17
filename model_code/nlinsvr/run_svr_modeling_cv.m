function [cv_results] = run_svr_modeling_cv(x_train, y_train, x_test, y_test, i, j, cfg, cv_results, perm_flag)

% Use K-fold cross-validation to tune SVR hyper-parameters
% Joseph Griffis 2023

% Maximum number of attempts for fits that are repeated until valid (cfg.max_fit_attempts; see check_fit_attempts)
max_attempts = get_max_fit_attempts(cfg);

% Set parameters for optimization
if cfg.optimize_hyperparams == 1
    params = hyperparameters('fitrsvm', x_train, y_train);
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
    if cfg.hp_opt.epsilon.optimize == 1
        params(3).Optimize = true;
    else
        params(3).Optimize = false;
    end
    if cfg.hp_opt.kernel_function.optimize == 1
        params(4).Optimize = true;
    else
        params(4).Optimize = false;
    end
    if cfg.hp_opt.poly_order.optimize == 1
        params(5).Optimize = true;
    else
        params(5).Optimize = false;
    end
    if cfg.hp_opt.standardize.optimize == 1
        params(6).Optimize = true;
    else
        params(6).Optimize = false;
    end
end

if cfg.optimize_hyperparams == 1

    % Get hyper-parameter options and cross-validation partitions
    cv_results.hp_opt = get_hp_opts(cfg, length(y_train));
    
    % Fit model with optimization
    alpha = []; % sometimes model returns empty results despite convergence
    n_attempts = 0;
    while isempty(alpha)
        n_attempts = check_fit_attempts(n_attempts, 'The SVR fit (NaN bias)', max_attempts);
        if params(2).Optimize == true
            mdl = fitrsvm(x_train,y_train,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', cv_results.hp_opt, 'ShrinkagePeriod', 1000);
        else
             mdl = fitrsvm(x_train,y_train,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', cv_results.hp_opt, 'KernelScale', 'auto', 'ShrinkagePeriod', 1000);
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
        n_attempts = check_fit_attempts(n_attempts, 'The SVR fit (NaN bias)', max_attempts);
        mdl = fitrsvm(x_train,y_train, 'KernelFunction', cfg.kernel, fixed_args{:}, 'ShrinkagePeriod', 1000);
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

% Get predictions
y_pred = predict(mdl, x_test);
if isfield(cfg, 'Cy')
    y_pred = (y_pred .* cfg.Sy) + cfg.Cy;
    y_test = (y_test .* cfg.Sy) + cfg.Cy;
    y_train = (y_train .* cfg.Sy) + cfg.Cy;    
end

% Store predictions and observations
cv_results.pred_y(cfg.test_set==1,i,j) = y_pred; % Predicted outcome for test set
cv_results.obs_y(cfg.test_set==1,i,j) = y_test; % Observed outcome for test set
cv_results.mse(i,j) = get_mse(y_test, y_pred); % MSE

if perm_flag == 0
    if strcmp(cfg.model_spec, 'kernsvr')
        cv_results.coeff(:,i,j) = (mdl.Alpha.'*mdl.SupportVectors); % Compute betas using sensitivity mapping method (Zhang et al., 2014 - Human Brain Mapping)
    else
        cv_results.coeff(:,i,j) = mdl.Beta;
    end
    cv_results.explained(i,j) = get_explained_variance(y_test, y_pred); % explained variance
    cv_results.r2_ss(i,j) = get_model_r2_train(y_test, y_pred, y_train); % sum-of-squares R-squared
    cv_results.corr(i,j) = corr(y_test, y_pred); % Correlation of predicted and observed    
    cv_results.opt_c(i,j) = opt_c;
    cv_results.opt_g(i,j) = opt_g;
end

end
