function model_results = run_perm_mass_uni_glm(X, Y, cfg, model_results, family)

% Permutation tests for mass-univariate GLMs (see run_mass_univariate_glm)
%
% family = 'normal' (OLS): Freedman-Lane procedure (Winkler et al., 2014) - Y is residualized on the
%   nuisance terms (reduced model) and the residuals are permuted. All voxels and permutations are
%   computed in closed form (vectorized), which is orders of magnitude faster than per-voxel glmfit calls.
%
% family = 'binomial' (logistic) or 'ordinal' (ordinal logistic): the predictor of interest is
%   residualized on the nuisance terms and the residuals are permuted (Potter et al., 2005 - Statistics in Medicine).
%   The residuals are computed once for all voxels (rather than once per voxel per permutation) and each
%   voxel's permutations are run within a single parfor loop over voxels.
%
% Only cFWE thresholds are computed for these models (as before).
% Joseph Griffis 2024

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

% Nuisance design (orthonormal basis for intercept + confounds)
Q = orth([ones(n_obs,1), confounds]);
Xr = X - Q*(Q'*X); % voxel residuals on nuisance terms (identical to regress residuals)

disp(['Running ' num2str(n_perm) ' permutations for ' num2str(n_vox) ' voxels...'])

switch family

    case 'normal'

        t_perm = zeros(n_vox, n_perm);
        blocks = get_perm_blocks(n_perm, n_vox);

        if ~test_int
            % Freedman-Lane: permute residuals of Y from the reduced (confound-only) model
            Yr = Y - Q*(Q'*Y);
            for b = 1:numel(blocks)
                t_perm(:, blocks{b}) = mass_uni_ols_tstats(X, reshape(Yr(perm_order(:, blocks{b})), n_obs, []), confounds);
            end
        else
            % Freedman-Lane for interaction: residuals of Y from the reduced model (confounds + voxel main effect)
            % are voxel-specific, so the t-statistics are computed directly here
            sxx = sum(Xr.^2, 1);
            sxx(sxx <= 1e-10 .* max(sum(X.^2, 1), realmin)) = Inf; % voxel main effect (numerically) explained by nuisance terms
            Yr = Y - Q*(Q'*Y);
            R = Yr - Xr .* ((Yr'*Xr) ./ sxx);    % n_obs x n_vox reduced-model residuals
            ssr = sum(R.^2, 1);                  % permutation invariant
            Wraw = X .* int_term;
            W = Wraw - Q*(Q'*Wraw);
            W = W - Xr .* (sum(Xr.*W, 1) ./ sxx); % interaction residualized on nuisance terms and voxel main effect
            sww = sum(W.^2, 1);
            df = n_obs - size(Q,2) - 2;
            bad_vox = sww <= 1e-10 .* max(sum(Wraw.^2, 1), realmin);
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
            % glmfit requires Y to be in range [0,1]
            if min(Y) ~= 0
                Y(Y < 0) = 0;
            end
        end
        fit_opts = get_mass_uni_glm_opts(family, Y, cfg);

        % Residualize the predictor of interest on the remaining terms (computed once for all voxels)
        if test_int
            sxx = sum(Xr.^2, 1);
            sxx(sxx <= 1e-10 .* max(sum(X.^2, 1), realmin)) = Inf; % voxel main effect (numerically) explained by nuisance terms
            Wraw = X .* int_term;
            res = Wraw - Q*(Q'*Wraw);
            res = res - Xr .* (sum(Xr.*res, 1) ./ sxx);
        else
            res = Xr;
        end

        t_perm = zeros(n_vox, n_perm);
        n_workers = get_parfor_workers(cfg);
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

    otherwise
        error(['Unsupported mass-univariate GLM family: ' family]);
end

% Get cFWE thresholds for different numbers of voxels
if cfg.perm.coeff_cfwe == 1
    model_results = get_permutation_coefficient_pvalues(model_results, 'cfwe', t_perm, cfg.fwe_thresh, n_perm);
end

% Save permutation results if indicated
save_perm_results(cfg, struct('t_perm', t_perm));

disp('Finished permutation analysis');

end
