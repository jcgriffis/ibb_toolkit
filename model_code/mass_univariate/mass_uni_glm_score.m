function z = mass_uni_glm_score(X, Y, confounds, int_term, fit_opts, P, perm_order, n_workers)

% Score (Rao) statistics for mass-univariate logistic / ordinal logistic models, for the observed data
% (perm_order empty) or for permutations of the predictor of interest (Potter, 2005)
%
% The predictor of interest is P.W (see mass_uni_ols_prep): the voxel residualized on the nuisance terms,
% or the interaction term residualized on the nuisance terms and the voxel main effect. Its score statistic
% only depends on the null model, which is the same for every permutation:
%   - main effects: a single null model (Y ~ confounds) is fitted, and all voxels and permutations are
%     computed with matrix products
%   - interactions: one null model (Y ~ voxel + confounds) is fitted per voxel
%
% Output: n_vox x n_perm statistics (n_vox x 1 without perm_order), multiplied by fit_opts.sign;
% NaN for voxels whose predictor of interest is collinear with the nuisance terms.
% Joseph Griffis 2024

[n, n_vox] = size(X);
if nargin < 7 || isempty(perm_order)
    perm_order = (1:n)';
end
if nargin < 8
    n_workers = 0;
end
n_perm = size(perm_order, 2);

if isempty(int_term)
    S = get_glm_score_null(Y, confounds, fit_opts);
    m = size(S.A, 1);
else
    disp('Fitting null models (voxel main effect + confounds) for score tests of interaction terms...');
    S = get_glm_score_null_voxelwise(X, Y, confounds, fit_opts, n_workers);
    m = size(S.A, 3);
end

z = zeros(n_vox, n_perm);
blocks = get_perm_blocks(n_perm, n_vox * (m + 3));
for b = 1:numel(blocks)
    idx = blocks{b};
    if n_perm > 1
        disp(['Computing score statistics for permutations ' num2str(idx(1)) '-' num2str(idx(end))]);
    end
    z(:, idx) = glm_score_stat(S, P.W, perm_order(:, idx));
end

z(P.bad_vox, :) = NaN;
z = fit_opts.sign .* z;

end
