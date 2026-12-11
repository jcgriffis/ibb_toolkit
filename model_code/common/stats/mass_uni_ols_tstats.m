function [tstat, pval, df] = mass_uni_ols_tstats(X, Y, confounds, int_term)

% Vectorized mass-univariate OLS t-statistics
%
% For each column X(:,i) and each column Y(:,j), returns the t-statistic (and two-sided p-value)
% for the coefficient of interest in the OLS model:
%       Y(:,j) ~ 1 + X(:,i) + confounds                        (int_term empty/omitted)
%       Y(:,j) ~ 1 + X(:,i).*int_term + X(:,i) + confounds     (int_term supplied; tests the interaction)
%
% This gives the same t-statistics/p-values as calling glmfit(..., 'normal') once per voxel, but
% uses the Frisch-Waugh-Lovell theorem so that all voxels (and all outcomes, e.g., permuted Y's)
% are handled with a few matrix multiplications instead of thousands of separate model fits.
%
% Inputs:
%   X         - n_obs x n_vox predictor matrix
%   Y         - n_obs x n_y outcome matrix (e.g., observed Y or a block of permuted Y's)
%   confounds - n_obs x n_conf nuisance covariates (can be empty)
%   int_term  - (optional) n_obs x 1 variable multiplied with X to form the interaction term
%
% Outputs:
%   tstat - n_vox x n_y t-statistics (NaN where the predictor of interest is collinear with the nuisance terms)
%   pval  - n_vox x n_y two-sided p-values
%   df    - residual degrees of freedom
%
% Joseph Griffis 2024

if nargin < 3
    confounds = [];
end
if nargin < 4
    int_term = [];
end

n = size(X,1);

% Orthonormal basis for the nuisance design (intercept + confounds); orth() handles rank-deficient confounds
Q = orth([ones(n,1), confounds]);

% Residualize predictors and outcomes on the nuisance design
Xr = X - Q*(Q'*X);
Yr = Y - Q*(Q'*Y);
syy = sum(Yr.^2, 1); % 1 x n_y

if isempty(int_term)
    W = Xr;          % predictor of interest
    rss = syy;       % residual SS before removing the predictor of interest
    n_terms = 1;
    x_ss_raw = sum(X.^2, 1);
else
    % Residualize the interaction term on the nuisance design and on the voxel main effect
    Wraw = X .* int_term(:);
    W = Wraw - Q*(Q'*Wraw);
    sxx = sum(Xr.^2, 1);
    sxx(sxx <= 1e-10 .* max(sum(X.^2, 1), realmin)) = Inf; % voxel main effect (numerically) fully explained by nuisance terms
    W = W - Xr .* (sum(Xr.*W, 1) ./ sxx);
    rss = syy - ((Xr'*Yr).^2) ./ sxx'; % remove the voxel main effect from the residual SS
    n_terms = 2;
    x_ss_raw = sum(Wraw.^2, 1);
end

sww = sum(W.^2, 1)';            % n_vox x 1
num = W'*Yr;                    % n_vox x n_y
df = n - size(Q,2) - n_terms;
rss = max(rss - (num.^2) ./ sww, 0);
tstat = num ./ sqrt((rss ./ df) .* sww);

% Predictor of interest is (numerically) collinear with nuisance terms -> undefined statistic (as with glmfit)
tstat(sww <= 1e-10 .* max(x_ss_raw', realmin), :) = NaN;

if nargout > 1
    pval = 2 * tcdf(-abs(tstat), df);
end

end
