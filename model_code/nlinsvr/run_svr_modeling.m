function [model_results] = run_svr_modeling(X, Y, cfg, model_results)

% Use K-fold cross-validation to tune SVR hyper-parameters
% Joseph Griffis 2023

% Maximum number of attempts for fits that are repeated until valid (cfg.max_fit_attempts; see check_fit_attempts)
max_attempts = get_max_fit_attempts(cfg);

% Set parameters for optimization
if cfg.optimize_hyperparams == 1
    params = hyperparameters('fitrsvm', X, Y);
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

% Optimize hyper-parameters if indicated
if cfg.optimize_hyperparams == 1

    % Get hyper-parameter options and cross-validation partitions
    model_results.hp_opt = get_hp_opts(cfg, length(Y));
    
    % Run optimization
    alpha = []; % sometimes model returns empty results despite convergence
    n_attempts = 0;
    while isempty(alpha)
        n_attempts = check_fit_attempts(n_attempts, 'The SVR fit (NaN bias)', max_attempts);
        if params(2).Optimize == true
            mdl_final = fitrsvm(X,Y,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', model_results.hp_opt, 'ShrinkagePeriod', 1000);
        else
            mdl_final = fitrsvm(X,Y,'KernelFunction', cfg.kernel,...
                'OptimizeHyperparameters', params,...
                'HyperparameterOptimizationOptions', model_results.hp_opt, 'KernelScale', 'auto', 'ShrinkagePeriod', 1000);       
        end
        if isnan(mdl_final.Bias)
            alpha = [];
        else
            alpha = mdl_final.Alpha;
        end
    end
else

    % Fixed hyper-parameters (any of C/gamma not supplied in cfg use the MATLAB defaults; kernel scale defaults to 'auto')
    fixed_args = {'KernelScale', 'auto'};
    if isfield(cfg, 'gamma') && ~isempty(cfg.gamma)
        fixed_args = {'KernelScale', cfg.gamma};
    end
    if isfield(cfg, 'C') && ~isempty(cfg.C)
        fixed_args = [fixed_args, {'BoxConstraint', cfg.C}];
    end

    alpha = []; % sometimes model returns empty results despite convergence
    n_attempts = 0;
    while isempty(alpha)
        n_attempts = check_fit_attempts(n_attempts, 'The SVR fit (NaN bias)', max_attempts);
        mdl_final = fitrsvm(X,Y,'KernelFunction', cfg.kernel, fixed_args{:}, 'ShrinkagePeriod', 1000);
        if isnan(mdl_final.Bias)
            alpha = [];
        else
            alpha = mdl_final.Alpha;
        end
    end

end

% Get optimal hyper-parameters
model_results.C = mdl_final.BoxConstraints(1);
model_results.epsilon = mdl_final.Epsilon;
model_results.gamma = mdl_final.KernelParameters.Scale;

% Compute betas using sensitivity mapping method (Zhang et al., 2014 - Human Brain Mapping)
if strcmp(cfg.model_spec, 'kernsvr')
    model_results.coeff(:,1) = (mdl_final.Alpha.'*mdl_final.SupportVectors);
else
    model_results.coeff(:,1) = mdl_final.Beta;
end
% Get final model R-squared
model_results.pred_y = predict(mdl_final, X); % Predicted outcome for test set

% Put predictions and observations back in original units if needed
if isfield(model_results, 'Cy')
    model_results.pred_y = (model_results.pred_y .* model_results.Sy) + model_results.Cy;
    model_results.obs_y = (Y .* model_results.Sy) + model_results.Cy;
else
    model_results.obs_y = Y;
end

% Get performance metrics
model_results.r2 = get_model_r2(model_results.obs_y, model_results.pred_y);
model_results.mse = get_mse(model_results.obs_y, model_results.pred_y);

% Save final model if indicated
if cfg.save_model_results == 1
    if isfile('model_results.mat')
       save('model_results.mat', 'mdl_final', '-append');
    else
       save('model_results.mat', 'mdl_final', '-v7.3');
    end
end

end