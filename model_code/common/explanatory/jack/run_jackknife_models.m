function model_results = run_jackknife_models(X, Y, cfg, model_results)

% Run jackknife analysis to get t-statistics and p-values
% Joseph Griffis 2024

% Set parallel options
if cfg.parallel == 1
    options = statset('UseParallel', true); % parallel processing
else
    options = statset('UseParallel', false); % no parallel processing
end

% Return variables to original scale if relevant (the jack-knife function re-applies standardization
% within each leave-one-out sample, as done for bootstrapping)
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

%%% Specify jack-knife analysis parameters based on modeling approach (same functions as for bootstrapping)
switch cfg.model_spec
    case 'plsr'
        jackfun = @(IV,DV) run_boot_plsr(IV,DV,model_results.opt_k,cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case 'pls_da'
        jackfun = @(IV,DV) run_boot_plsda(IV,DV, model_results.opt_k, cfg.cost, cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case {'ridge', 'lasso', 'rlinsvr'}
        jackfun = @(IV, DV) run_boot_regmdl(IV, DV, model_results.Lambda, cfg.learner, cfg.reg_type, cfg.standardize, cfg.standardize_method, cfg.standardize_type); 
    case {'logistic_ridge', 'logistic_lasso', 'rlinsvc'}
        jackfun = @(IV, DV) run_boot_classmdl(IV, DV, model_results.Lambda, cfg.learner, cfg.reg_type, cfg.cost, cfg.standardize, cfg.standardize_method, cfg.standardize_type);
    case {'linsvr', 'kernsvr'}
        jackfun = @(IV,DV) run_boot_svr(IV,DV,model_results.C,model_results.gamma,cfg.kernel,model_results.epsilon,cfg.standardize,cfg.standardize_method, cfg.standardize_type); 
    case {'linsvc', 'kernsvc'}
        jackfun = @(IV,DV) run_boot_svc(IV,DV,model_results.C,model_results.gamma,cfg.kernel,cfg.standardize,cfg.cost,cfg.standardize_method,cfg.standardize_type);
    otherwise
        error(['Jack-knife analysis is not supported for model_spec = ' cfg.model_spec]);
end
                
% Get jack-knife estimates
jackstat = jackknife(jackfun,X,Y,'Options',options);

% Drop non-coefficient statistics
if cfg.cat_Y == 0
    jackstat = jackstat(:,2:end); % drop the statistic for r-squared
elseif cfg.cat_Y == 1
    jackstat = jackstat(:,5:end); % drop the statistics for classification accuracy (3) and ROC AUC (1)
end

% Compute jack-knife t-statistics and p-values
N = length(Y);
jack_mean = mean(jackstat,1);
model_results.jack.t_coeff = (jack_mean ./ sqrt(((N-1)./N).*sum((jackstat-jack_mean).^2)))';
model_results.jack.t_coeff(isnan(model_results.jack.t_coeff))=0;
model_results.jack.p_coeff = 2 * tcdf(-abs(model_results.jack.t_coeff), N-1);

% Apply multiple comparisons corrections if indicated
if cfg.jack.coeff_fdr == 1
    model_results.jack.fdrp_coeff = mafdr(model_results.jack.p_coeff, 'BHFDR', true);
end
if cfg.jack.coeff_fwe == 1
    model_results.jack.fwep_coeff = bonf_holm(model_results.jack.p_coeff);
end

end