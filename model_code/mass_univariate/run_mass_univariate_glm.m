function model_results = run_mass_univariate_glm(X, Y, cfg, model_results, family)

% Run mass-univariate GLMs (one model per column of X), with confounds as nuisance covariates
%
% family:
%   'normal'   - OLS regression (muniolsr); computed in closed form for all voxels at once
%   'binomial' - logistic regression (munilr); glmfit per voxel
%   'ordinal'  - ordinal logistic regression (munimnr); fitmnr/mnrfit per voxel
%
% If cfg.test_interaction exists, the model includes X(:,i).*cfg.confounds(:,cfg.int_term) and the
% statistic of interest is the interaction coefficient; otherwise it is the X(:,i) coefficient.
%
% Joseph Griffis 2024

confounds = cfg.confounds;
test_int = isfield(cfg, 'test_interaction');
if test_int
    int_term = confounds(:, cfg.int_term);
else
    int_term = [];
end
n_vox = size(X,2);

switch family

    case 'normal'
        [tstat, pval] = mass_uni_ols_tstats(X, Y, confounds, int_term);

    case {'binomial', 'ordinal'}

        if strcmp(family, 'binomial')
            % glmfit requires Y to be in range [0,1]
            if min(Y) ~= 0
                Y(Y < 0) = 0;
            end
        end
        fit_opts = get_mass_uni_glm_opts(family, Y, cfg);

        % Preallocate outputs
        pval = zeros(n_vox,1);
        tstat = zeros(n_vox,1);
        coeff = zeros(n_vox,1);

        % parfor with 0 workers runs serially on the client
        n_workers = get_parfor_workers(cfg);
        parfor (i = 1:n_vox, n_workers)
            set_mass_uni_glm_warnings();
            xi = X(:,i);
            if test_int
                des = [xi.*int_term, xi, confounds];
            else
                des = [xi, confounds];
            end
            [t_i, p_i, b_i] = fit_mass_uni_glm(des, Y, fit_opts);
            tstat(i) = t_i;
            pval(i) = p_i;
            coeff(i) = b_i;
        end

        if strcmp(family, 'ordinal')
            model_results.coeff = coeff;
        end

    otherwise
        error(['Unsupported mass-univariate GLM family: ' family]);
end

% Correct voxel-level p-values 
model_results.coeff_vfwe_pvals = correct_pvals(pval, 'fwe');
model_results.coeff_vfdr_pvals = correct_pvals(pval, 'fdr');

% Store results
model_results.coeff_pvals = pval;
model_results.tstat = tstat;
model_results.obs_y = Y;

end
