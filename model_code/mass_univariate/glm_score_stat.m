function z = glm_score_stat(S, R, perm_order)

% Vectorized score (Rao) statistics for mass-univariate logistic / ordinal logistic models
%
% z(v,j) is the score statistic for adding R(perm_order(:,j), v) to the null model described by S
% (see get_glm_score_null). Without perm_order, z(v) is the statistic for R(:,v).
%
% Two forms of S are accepted:
%   - a single null model shared by all columns of R (S.g and S.d are n x 1, S.A is m x n). All voxels and
%     permutations are then computed with a few matrix products: permuting the rows of R is equivalent to
%     applying the inverse permutation to g, d and the columns of A, which do not depend on the voxel.
%   - one null model per column of R (e.g., interaction models, whose null model includes the voxel main
%     effect): S.g and S.d are n x n_vox and S.A is n x n_vox x m.
%
% Inputs:
%   S          - null model quantities
%   R          - n x n_vox candidate predictors (e.g., voxel values residualized on the nuisance terms)
%   perm_order - (optional) n x n_perm permutation orders
% Output:
%   z          - n_vox x n_perm (or n_vox x 1) score statistics; NaN where the efficient information is
%                (numerically) zero, i.e., the predictor is collinear with the nuisance terms
%
% Joseph Griffis 2024

[n, n_vox] = size(R);
if nargin < 3 || isempty(perm_order)
    perm_order = (1:n)';
end
n_perm = size(perm_order, 2);
shared = size(S.g, 2) == 1;

if shared
    m = size(S.A, 1);
    % Inverse permutations: (row-permuted R)'*v = R'*(v(iperm))
    iperm = zeros(n, n_perm);
    for j = 1:n_perm
        iperm(perm_order(:,j), j) = (1:n)';
    end
    R2 = R.^2;
    U = R' * S.g(iperm);                                      % n_vox x n_perm
    V1 = R2' * S.d(iperm);
    Ap = reshape(permute(reshape(S.A(:, iperm), m, n, n_perm), [1 3 2]), m*n_perm, n);
    proj = reshape(sum(reshape(Ap * R, m, n_perm*n_vox).^2, 1), n_perm, n_vox)';
    V = V1 - proj;
else
    m = size(S.A, 3);
    U = zeros(n_vox, n_perm);
    V1 = zeros(n_vox, n_perm);
    V = zeros(n_vox, n_perm);
    for j = 1:n_perm
        Rp = R(perm_order(:,j), :);
        U(:,j) = sum(Rp .* S.g, 1)';
        V1(:,j) = sum(Rp.^2 .* S.d, 1)';
        proj = zeros(1, n_vox);
        for q = 1:m
            proj = proj + sum(Rp .* S.A(:,:,q), 1).^2;
        end
        V(:,j) = V1(:,j) - proj';
    end
end

z = U ./ sqrt(V);
z(~(V > 1e-10 .* V1)) = NaN; % no information about the predictor beyond the nuisance terms

end
