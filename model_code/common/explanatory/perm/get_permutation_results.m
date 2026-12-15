function model_results = get_permutation_results(model_results, perm_coeff, cfg)

% Get coefficient p-values and apply corrections if indicated

% Joseph Griffis 2024

% Directional (one-sided) tests are only used for the Brunner-Munzel test, which supports a test direction
tail = 'both';
if strcmp(cfg.model_spec, 'bmunz') && isfield(cfg, 'direction')
    if strcmp(cfg.direction, 'pos')
        tail = 'right';
    elseif strcmp(cfg.direction, 'neg')
        tail = 'left';
    end
end
model_results.perm.tail = tail;

% Compute whole-brain continuous FWE-corrected p-values
disp('Computing permutation p-values...')
if cfg.perm.coeff_cfwe == 1
    disp('Computing whole-brain cFWE p-value thresholds...')
    model_results = get_permutation_coefficient_pvalues(model_results, 'cfwe', perm_coeff, cfg.fwe_thresh, cfg.perm.n_perm, tail);
end

% Compute voxel-level p-values
if cfg.perm.coeff_p == 1
    disp('Computing voxel-level permutation p-values...')
    if ~any(strcmp(cfg.model_spec, {'ttest', 'municorr', 'munilr', 'munimnr', 'muniolsr'}))
        model_results.perm.p_coeff = get_perm_beta_pvals(model_results.coeff, perm_coeff, cfg.perm.n_perm, tail);            
    else
        model_results.perm.p_coeff = get_perm_beta_pvals(model_results.tstat, perm_coeff, cfg.perm.n_perm, tail);            
    end        
    if cfg.perm.coeff_fwe == 1
        model_results.perm.fwep_coeff = correct_pvals(model_results.perm.p_coeff, 'fwe');
    end
    if cfg.perm.coeff_fdr == 1
        model_results.perm.fdrp_coeff = correct_pvals(model_results.perm.p_coeff, 'fdr');
    end
end

end
