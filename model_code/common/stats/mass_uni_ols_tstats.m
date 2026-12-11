function [tstat, pval, df] = mass_uni_ols_tstats(X, Y, confounds, int_term, P)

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
%   P         - (optional) output of mass_uni_ols_prep(X, confounds, int_term); pass it when calling this
%               function repeatedly with the same X (e.g., for blocks of permutations) to avoid recomputing it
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
if nargin < 5 || isempty(P)
    P = mass_uni_ols_prep(X, confounds, int_term);
end

% Residualize outcomes on the nuisance design
Yr = Y - P.Q*(P.Q'*Y);
syy = sum(Yr.^2, 1); % 1 x n_y

% Residual SS of the reduced model (all terms except the predictor of interest)
if P.n_terms == 1
    rss = syy;
else
    rss = syy - ((P.Xr'*Yr).^2) ./ P.sxx'; % remove the voxel main effect
end

num = P.W'*Yr;                  % n_vox x n_y
df = P.df;
rss = max(rss - (num.^2) ./ P.sww, 0);
tstat = num ./ sqrt((rss ./ df) .* P.sww);

% Predictor of interest is (numerically) collinear with nuisance terms -> undefined statistic (as with glmfit)
tstat(P.bad_vox, :) = NaN;

if nargout > 1
    pval = 2 * tcdf(-abs(tstat), df);
end

end
