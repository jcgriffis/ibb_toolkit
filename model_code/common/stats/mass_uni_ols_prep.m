function P = mass_uni_ols_prep(X, confounds, int_term)

% Pre-compute the parts of the vectorized mass-univariate OLS model that depend only on X and the
% nuisance terms (not on Y), so that they can be re-used for every block of permuted outcomes.
% See mass_uni_ols_tstats for the model definitions.
%
% Inputs:
%   X         - n_obs x n_vox predictor matrix
%   confounds - n_obs x n_conf nuisance covariates (can be empty)
%   int_term  - (optional) n_obs x 1 variable multiplied with X to form the interaction term
%
% Output struct P:
%   Q       - orthonormal basis for the nuisance design (intercept + confounds)
%   Xr      - X residualized on the nuisance design
%   W       - predictor of interest, residualized on all other terms (Xr, or the residualized interaction term)
%   sxx     - (interaction models only) 1 x n_vox sum of squares of Xr (Inf where the voxel main effect
%             is numerically explained by the nuisance terms); empty otherwise
%   sww     - n_vox x 1 sum of squares of W
%   bad_vox - n_vox x 1 logical, predictor of interest (numerically) collinear with the other terms
%   df      - residual degrees of freedom
%   n_terms - 1 (main effect) or 2 (interaction + main effect)
%
% Joseph Griffis 2024

if nargin < 2
    confounds = [];
end
if nargin < 3
    int_term = [];
end

n = size(X,1);

% Orthonormal basis for the nuisance design (intercept + confounds); orth() handles rank-deficient confounds
P.Q = orth([ones(n,1), confounds]);

% Residualize predictors on the nuisance design
P.Xr = X - P.Q*(P.Q'*X);

if isempty(int_term)
    P.W = P.Xr;      % predictor of interest
    P.sxx = [];
    P.n_terms = 1;
    x_ss_raw = sum(X.^2, 1);
else
    % Residualize the interaction term on the nuisance design and on the voxel main effect
    Wraw = X .* int_term(:);
    W = Wraw - P.Q*(P.Q'*Wraw);
    P.sxx = sum(P.Xr.^2, 1);
    P.sxx(P.sxx <= 1e-10 .* max(sum(X.^2, 1), realmin)) = Inf; % voxel main effect (numerically) explained by nuisance terms
    P.W = W - P.Xr .* (sum(P.Xr.*W, 1) ./ P.sxx);
    P.n_terms = 2;
    x_ss_raw = sum(Wraw.^2, 1);
end

P.sww = sum(P.W.^2, 1)';
P.bad_vox = P.sww <= 1e-10 .* max(x_ss_raw', realmin);
P.df = n - size(P.Q,2) - P.n_terms;

end
