function [resample_fun, X, Y, cfg] = get_resampling_fun(X, Y, cfg, model_results)

% Shared setup for bootstrap and jack-knife analyses:
%   - returns X and Y to their original scale (standardization is re-applied within each resample)
%   - fills in default standardization options
%   - returns the model-specific function that refits the model to a resample and returns its statistics
% Joseph Griffis 2024

% Return variables to original scale if relevant
if isfield(model_results, 'Cx')
    X = (X .* model_results.Sx) + model_results.Cx;
end      
if isfield(model_results, 'Cy')
    Y = (Y .* model_results.Sy) + model_results.Cy;
end

% Standardization options
if cfg.standardize > 0 && ~isfield(cfg, 'standardize_method')
    cfg.standardize_method = 'zscore';
    cfg.standardize_type = 'std';
elseif cfg.standardize > 0 && isfield(cfg, 'standardize_method')
    if strcmp(cfg.standardize_method, 'range') && ~isfield(cfg, 'standardize_type')
        cfg.standardize_type = [0,1];
    elseif strcmp(cfg.standardize_method, 'zscore') && ~isfield(cfg, 'standardize_type')
        cfg.standardize_type = 'std';
    end
elseif cfg.standardize == 0 
    cfg.standardize_method = [];
    cfg.standardize_type = [];
end

% Model-specific resampling function
switch cfg.model_spec
    case 'plsr'
        resample_fun = @(IV,DV) run_boot_plsr(IV,DV,model_results.opt_k,cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case 'pls_da'
        resample_fun = @(IV,DV) run_boot_plsda(IV,DV, model_results.opt_k, cfg.cost, cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case {'ridge', 'lasso', 'rlinsvr'}
        resample_fun = @(IV, DV) run_boot_regmdl(IV, DV, model_results.Lambda, cfg.learner, cfg.reg_type, cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case {'logistic_ridge', 'logistic_lasso', 'rlinsvc'}
        resample_fun = @(IV, DV) run_boot_classmdl(IV, DV, model_results.Lambda, cfg.learner, cfg.reg_type, cfg.cost, cfg.standardize, cfg.standardize_method, cfg.standardize_type);
    case {'linsvr', 'kernsvr'}
        resample_fun = @(IV,DV) run_boot_svr(IV,DV,model_results.C,model_results.gamma,cfg.kernel,model_results.epsilon,cfg.standardize,cfg.standardize_method, cfg.standardize_type, get_max_fit_attempts(cfg)); 
    case {'linsvc', 'kernsvc'}
        resample_fun = @(IV,DV) run_boot_svc(IV,DV,model_results.C,model_results.gamma,cfg.kernel,cfg.standardize,cfg.cost,cfg.standardize_method,cfg.standardize_type,get_max_fit_attempts(cfg));
    otherwise
        error(['Bootstrap/jack-knife analysis is not supported for model_spec = ' cfg.model_spec]);
end

end
