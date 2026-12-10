function [opt_k, y_mse] = run_loocv_plsr(X,Y,cfg)
% This function identifies the optimal number of PLSR components
% Inputs:
% X: predictor matrix (Nxk)
% Y: response vector (Nx1)
% cfg: structure containing parameters/options
% Joseph Griffis 2023

[rows_x, ~] = size(X); % get size of predictor matrix 
    
% Partition data 
c = cvpartition(rows_x, 'LeaveOut');

% Max number of components (each LOO training set has rows_x-1 observations)
max_comp = min(rows_x-2, size(X,2));
if isfield(cfg.hp_opt, 'n_comp')
    n_comp = min(cfg.hp_opt.n_comp, max_comp);
else
    n_comp = max_comp;
end

% Parallel flag
if cfg.parallel == 1
    options = statset('UseParallel',true);
else
    options = statset('UseParallel',false);
end

% Fit PLS model with Kfold cross-validation
[~,~,~,~,~,~, MSE] = plsregress(X, Y, n_comp, 'cv', c, 'Options', options);

% Get MSE for outcome
y_mse = MSE(2,2:end);

% Select component number using the requested method (same rules as run_kfold_plsr)
if isfield(cfg.hp_opt, 'comp_method')
    comp_method = cfg.hp_opt.comp_method;
else
    comp_method = 'dif_mse';
end
switch comp_method
    case 'min_mse' % component with minimum CV-MSE
        [~, opt_k] = min(y_mse);
        opt_k = opt_k(1);
    otherwise % last component that decreased CV-MSE
        opt_k = find(diff(y_mse) > 0, 1);
        if isempty(opt_k) % MSE never increased, so all components decreased CV-MSE
            opt_k = n_comp;
        end
end

end