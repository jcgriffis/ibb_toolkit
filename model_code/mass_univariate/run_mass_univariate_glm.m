function model_results = run_mass_univariate_glm(X, Y, cfg, model_results, family)

% Run mass-univariate GLMs (one model per column of X), with confounds as nuisance covariates
%
% family:
%   'normal'   - OLS regression (muniolsr); computed in closed form for all voxels at once
%   'binomial' - logistic regression (munilr)
%   'ordinal'  - ordinal logistic regression (munimnr)
%   For these, cfg.glm_stat selects the statistic: 'wald' (default; full model fitted per voxel with
%   glmfit or fitmnr/mnrfit) or 'score' (score/Rao statistic from the nuisance-only model; see
%   mass_uni_glm_score). For ordinal models, positive statistics (and coefficients) mean that higher
%   voxel values are associated with higher outcome levels.
%
% If cfg.test_interaction exists, the model includes X(:,i).*cfg.confounds(:,cfg.int_term) and the
% statistic of interest is the interaction coefficient; otherwise it is the X(:,i) coefficient.
%
% Joseph Griffis 2024

% set_mass_uni_glm_warnings turns some convergence warnings off; with serial processing the parfor loops run on
% the client, so restore the user's warning settings when this function returns
warn_state = warning;
restore_warnings = onCleanup(@() warning(warn_state)); %#ok<NASGU>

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
            Y = double(Y > 0); % glmfit requires Y in [0,1] (outcomes are coded -1/1 by check_Y_data)
        end
        fit_opts = get_mass_uni_glm_opts(family, Y, cfg);
        n_workers = get_parfor_workers(cfg); % parfor with 0 workers runs serially on the client

        if strcmp(fit_opts.stat, 'score')
            % Score (Rao) statistics from the null model (see mass_uni_glm_score); approximately standard
            % normal under H0. No coefficients are estimated.
            P = mass_uni_ols_prep(X, confounds, int_term);
            tstat = mass_uni_glm_score(X, Y, confounds, int_term, fit_opts, P, [], n_workers);
            pval = 2 * normcdf(-abs(tstat));
            fail_msg = repmat({'no information about the voxel beyond the covariates (voxel constant or collinear with the covariates), or the null model could not be fitted'}, n_vox, 1);
        else
            % Wald statistics from fitting the full model for each voxel
            pval = zeros(n_vox,1);
            tstat = zeros(n_vox,1);
            coeff = zeros(n_vox,1);
            fail_msg = cell(n_vox,1); % reason, for models that could not be fitted (see fit_mass_uni_glm)
            parfor (i = 1:n_vox, n_workers)
                set_mass_uni_glm_warnings();
                xi = X(:,i);
                if test_int
                    des = [xi.*int_term, xi, confounds];
                else
                    des = [xi, confounds];
                end
                [t_i, p_i, b_i, msg_i] = fit_mass_uni_glm(des, Y, fit_opts);
                tstat(i) = t_i;
                pval(i) = p_i;
                coeff(i) = b_i;
                fail_msg{i} = msg_i;
            end
            % Ordinal models: report positive values for associations with higher outcome levels
            tstat = fit_opts.sign .* tstat;
            model_results.coeff = fit_opts.sign .* coeff;
        end
        model_results.glm_stat = fit_opts.stat;

        % Voxels whose statistic could not be estimated are NaN (rather than stopping the analysis); report
        % them in warning_failed_voxels.txt (only written if there are any)
        failed = isnan(tstat);
        if n_vox > 0 && all(failed)
            error(['The ' glm_model_label(family, fit_opts) ' statistic could not be estimated for any voxel. First reason: ' ...
                fail_msg{find(~cellfun(@isempty, fail_msg), 1)}]);
        end
        model_results.failed_vox = failed;
        report_failed_voxels(cfg, glm_model_label(family, fit_opts), 'observed', failed, fail_msg);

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
