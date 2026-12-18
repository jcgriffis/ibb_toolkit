function model_results = run_perm_mass_uni_glm(X, Y, cfg, model_results, family)

% Permutation tests for mass-univariate GLMs (see run_mass_univariate_glm)
%
% family = 'normal' (OLS): Freedman-Lane procedure (Winkler et al., 2014) - Y is residualized on the
%   nuisance terms (reduced model) and the residuals are permuted. All voxels and permutations are
%   computed in closed form (vectorized), which is orders of magnitude faster than per-voxel glmfit calls.
%
% family = 'binomial' (logistic) or 'ordinal' (ordinal logistic): the predictor of interest is
%   residualized on the nuisance terms and the residuals are permuted (Potter et al., 2005 - Statistics in Medicine).
%   The residuals are computed once for all voxels. With cfg.glm_stat = 'score', the score statistics for all
%   voxels and permutations are computed from the null model with matrix products (see mass_uni_glm_score);
%   with 'wald' (default), the full model is fitted for every voxel and permutation (parfor loop over voxels).
%
% cFWE thresholds (cfg.perm.coeff_cfwe) and voxel-level permutation p-values of the statistics
% (cfg.perm.coeff_p, with FWE/FDR correction if cfg.perm.coeff_fwe / cfg.perm.coeff_fdr) are computed
% with get_permutation_results, as for the other mass-univariate models.
% Joseph Griffis 2024

% set_mass_uni_glm_warnings turns some convergence warnings off; with serial processing the parfor loops run on
% the client, so restore the user's warning settings when this function returns
warn_state = warning;
restore_warnings = onCleanup(@() warning(warn_state)); %#ok<NASGU>

n_perm = cfg.perm.n_perm;
[n_obs, n_vox] = size(X);
confounds = cfg.confounds;
test_int = isfield(cfg, 'test_interaction');
if test_int
    int_term = confounds(:, cfg.int_term);
else
    int_term = [];
end

% Permutation orders (generated up front so results are reproducible for a given seed)
perm_order = get_perm_orders(n_obs, n_perm);

% Parts of the model that depend only on X and the nuisance terms (computed once and re-used for all
% permutations): nuisance basis Q, voxel residuals Xr, and the predictor of interest W residualized on
% all other terms (see mass_uni_ols_prep)
P = mass_uni_ols_prep(X, confounds, int_term);
Q = P.Q;
Xr = P.Xr;

disp(['Running ' num2str(n_perm) ' permutations for ' num2str(n_vox) ' voxels...'])

switch family

    case 'normal'

        t_perm = zeros(n_vox, n_perm);
        blocks = get_perm_blocks(n_perm, n_vox);

        if ~test_int
            % Freedman-Lane: permute residuals of Y from the reduced (confound-only) model
            Yr = Y - Q*(Q'*Y);
            for b = 1:numel(blocks)
                t_perm(:, blocks{b}) = mass_uni_ols_tstats(X, reshape(Yr(perm_order(:, blocks{b})), n_obs, []), confounds, [], P);
            end
        else
            % Freedman-Lane for interaction: residuals of Y from the reduced model (confounds + voxel main effect)
            % are voxel-specific, so the t-statistics are computed directly here
            sxx = P.sxx;
            W = P.W;                             % interaction residualized on nuisance terms and voxel main effect
            sww = P.sww';
            df = P.df;
            bad_vox = P.bad_vox';
            Yr = Y - Q*(Q'*Y);
            R = Yr - Xr .* ((Yr'*Xr) ./ sxx);    % n_obs x n_vox reduced-model residuals
            ssr = sum(R.^2, 1);                  % permutation invariant
            for j = 1:n_perm
                Rp = R(perm_order(:,j), :);
                num = sum(W.*Rp, 1);
                rss = ssr - sum((Q'*Rp).^2, 1) - (sum(Xr.*Rp, 1).^2) ./ sxx - (num.^2) ./ sww;
                t_j = num ./ sqrt((max(rss, 0) ./ df) .* sww);
                t_j(bad_vox) = NaN;
                t_perm(:,j) = t_j';
            end
        end

    case {'binomial', 'ordinal'}

        if strcmp(family, 'binomial')
            Y = double(Y > 0); % glmfit requires Y in [0,1] (outcomes are coded -1/1 by check_Y_data)
        end
        fit_opts = get_mass_uni_glm_opts(family, Y, cfg);
        n_workers = get_parfor_workers(cfg);

        if strcmp(fit_opts.stat, 'score')
            t_perm = mass_uni_glm_score(X, Y, confounds, int_term, fit_opts, P, perm_order, n_workers);
        else
            % Predictor of interest residualized on the remaining terms (computed once for all voxels):
            % the voxel residuals (Xr), or the interaction term residualized on the nuisance terms and voxel main effect
            res = P.W;
            t_perm = zeros(n_vox, n_perm);
            parfor (i = 1:n_vox, n_workers)
                set_mass_uni_glm_warnings();
                res_i = res(:,i);
                if test_int
                    nuisance = [X(:,i), confounds];
                else
                    nuisance = confounds;
                end
                t_i = zeros(1, n_perm);
                for j = 1:n_perm
                    t_i(j) = fit_mass_uni_glm([res_i(perm_order(:,j)), nuisance], Y, fit_opts);
                end
                t_perm(i,:) = t_i;
                if mod(i, 1000) == 0
                    disp(['Finished permutations for ' num2str(i) ' voxels']);
                end
            end
            t_perm = fit_opts.sign .* t_perm; % same sign convention as the observed statistics
        end

        % Permutation fits that failed are NaN (see fit_mass_uni_glm). Report voxels with failed permutations
        % whose observed statistic was estimated (voxels that already failed for the observed data are
        % reported by run_mass_univariate_glm); nothing is written if there are none
        if isfield(model_results, 'tstat') && numel(model_results.tstat) == n_vox
            obs_ok = ~isnan(model_results.tstat(:));
        else
            obs_ok = true(n_vox, 1);
        end
        failed = any(isnan(t_perm), 2) & obs_ok;
        report_failed_voxels(cfg, glm_model_label(family, fit_opts), 'permutation', failed, {}, ...
            nnz(isnan(t_perm(failed, :))), n_vox * n_perm);

    otherwise
        error(['Unsupported mass-univariate GLM family: ' family]);
end

% Get cFWE thresholds for different numbers of voxels and, if requested, voxel-level permutation p-values
% (these were previously not computed for these models, even when cfg.perm.coeff_p = 1)
model_results = get_permutation_results(model_results, t_perm, cfg);

% Save permutation results if indicated
save_perm_results(cfg, struct('t_perm', t_perm));

disp('Finished permutation analysis');

end
