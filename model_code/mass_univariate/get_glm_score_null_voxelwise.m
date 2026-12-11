function S = get_glm_score_null_voxelwise(X, Y, confounds, fit_opts, n_workers)

% Null models for score tests of interaction terms: the null model for voxel i contains the voxel main
% effect X(:,i) and the confounds, so one null model is fitted per voxel (n_vox fits, rather than one fit
% per voxel per permutation). See get_glm_score_null and glm_score_stat.
%
% Output struct S: g and d are n x n_vox, A is n x n_vox x m.
% Joseph Griffis 2024

[n, n_vox] = size(X);
G = zeros(n, n_vox);
D = zeros(n, n_vox);
% Number of null-model parameters (rows of S.A): intercept (binomial) or cut-points (ordinal), voxel, confounds
if strcmp(fit_opts.family, 'binomial')
    m = 1 + 1 + size(confounds, 2);
else
    m = numel(unique(Y)) - 1 + 1 + size(confounds, 2);
end
A = zeros(n, n_vox, m);
parfor (i = 1:n_vox, n_workers)
    set_mass_uni_glm_warnings();
    try
        S_i = get_glm_score_null(Y, [X(:,i), confounds], fit_opts);
    catch
        % Null model could not be fitted for this voxel: zero information gives a NaN statistic (see
        % glm_score_stat), which is reported by run_mass_univariate_glm
        S_i = struct('g', zeros(n,1), 'd', zeros(n,1), 'A', zeros(m, n));
    end
    G(:,i) = S_i.g;
    D(:,i) = S_i.d;
    A(:,i,:) = reshape(S_i.A', n, 1, m);
end
S.g = G;
S.d = D;
S.A = A;

end
