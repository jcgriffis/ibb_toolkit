function model_results = run_jackknife_models(X, Y, cfg, model_results)

% Run jackknife analysis to get t-statistics and p-values
% Joseph Griffis 2024

% Set parallel options
if cfg.parallel == 1
    options = statset('UseParallel', true); % parallel processing
else
    options = statset('UseParallel', false); % no parallel processing
end

% Return X/Y to original scale (the jack-knife function re-applies standardization within each
% leave-one-out sample, as done for bootstrapping), set standardization defaults, and get the
% model-specific function (same functions as for bootstrapping)
[jackfun, X, Y, cfg] = get_resampling_fun(X, Y, cfg, model_results);
                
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
    model_results.jack.fdrp_coeff = correct_pvals(model_results.jack.p_coeff, 'fdr');
end
if cfg.jack.coeff_fwe == 1
    model_results.jack.fwep_coeff = correct_pvals(model_results.jack.p_coeff, 'fwe');
end

end