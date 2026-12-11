function S = get_glm_score_null(Y, N, fit_opts)

% Fit the null (nuisance-only) model for a score (Rao) test and return the quantities needed to compute
% score statistics for any number of candidate predictors with matrix products (see glm_score_stat)
%
% For a candidate predictor r (n x 1), the score statistic for adding r to the null model is
%       z = U / sqrt(V),   U = r'*g,   V = (r.^2)'*d - sum((A*r).^2)
% where U is the derivative of the log-likelihood with respect to the coefficient of r at the null
% estimates (coefficient of r = 0), and V is the efficient information for that coefficient (the
% information for r after accounting for estimation of the nuisance parameters). V is also the variance
% of U under the null hypothesis, so z is approximately standard normal under H0 (Rao, 1948).
%
% Inputs:
%   Y        - n x 1 outcome (binomial: 0/1; ordinal: ordered numeric levels)
%   N        - n x k nuisance covariates, not including the intercept (can be empty)
%   fit_opts - output of get_mass_uni_glm_opts ('binomial' or 'ordinal')
%
% Output struct S with fields g (n x 1), d (n x 1) and A (m x n), as in the formula above.
%
% Sign convention: z has the sign of the coefficient that the full model (glmfit / mnrfit / fitmnr) would
% estimate for r. For ordinal models (logit P(Y <= j) = alpha_j + x*b) a positive raw z therefore means r
% is associated with LOWER outcome levels; mass_uni_glm_score multiplies by fit_opts.sign (-1 for ordinal
% models) so that reported statistics, observed and permuted, are positive for higher outcome levels.
%
% Joseph Griffis 2024

Y = Y(:);
n = numel(Y);
if isempty(N)
    N = zeros(n, 0);
end

switch fit_opts.family

    case 'binomial'
        % Null model: logit(mu) = [1, N]*b
        D = [ones(n,1), N];
        if isempty(N)
            mu = repmat(mean(Y), n, 1);
        else
            b = glmfit(N, Y, 'binomial', 'Options', fit_opts.options);
            mu = 1 ./ (1 + exp(-(D*b)));
        end
        w = mu .* (1 - mu);
        S.g = Y - mu;                % score contributions
        S.d = w;                     % -d2(loglik)/d(eta)^2
        B = w .* D;                  % cross information between r and the nuisance parameters
        Info = D' * B;               % information for the nuisance parameters

    case 'ordinal'
        % Null model: logit P(Y <= j) = alpha_j + N*b  (j = 1..K-1; same parameterization as mnrfit/fitmnr)
        [~, ~, k] = unique(Y);       % level index 1..K
        K = max(k);
        if isempty(N)
            % Closed form: cut-points are the logits of the cumulative proportions
            cum_p = cumsum(accumarray(k, 1, [K 1])) ./ n;
            alpha = log(cum_p(1:K-1) ./ (1 - cum_p(1:K-1)));
            beta = zeros(0,1);
        else
            if fit_opts.use_fitmnr
                mdl = fitmnr(N, k, 'model', 'ordinal');
                theta = mdl.Coefficients.Value;
            else
                theta = mnrfit(N, k, 'model', 'ordinal');
            end
            alpha = theta(1:K-1);
            beta = theta(K:end);
        end
        eta = N*beta;

        % Each observation contributes log(F(upper) - F(lower)), upper = alpha_k + eta, lower = alpha_(k-1) + eta,
        % with alpha_0 = -Inf and alpha_K = Inf. Au/Al: derivatives of upper/lower with respect to [alpha; b]
        cut = [-Inf; alpha(:); Inf];
        Fu = logistic(cut(k+1) + eta);
        Fl = logistic(cut(k) + eta);
        fu = Fu .* (1 - Fu);   fl = Fl .* (1 - Fl);        % logistic density
        dfu = fu .* (1 - 2*Fu); dfl = fl .* (1 - 2*Fl);     % derivative of the density
        p = Fu - Fl;
        su = fu ./ p;  sl = fl ./ p;
        tu = dfu ./ p; tl = dfl ./ p;
        I = full(sparse((1:n)', k, 1, n, K));  % level indicators
        Au = [I(:, 1:K-1), N];                  % upper cut-point alpha_k (none for the top level)
        Al = [I(:, 2:K), N];                    % lower cut-point alpha_(k-1) (none for the bottom level)

        S.g = su - sl;                          % d(loglik)/d(eta) for each observation
        S.d = S.g.^2 - (tu - tl);               % -d2(loglik)/d(eta)^2
        Gm = su.*Au - sl.*Al;                   % per-observation gradient for the nuisance parameters
        B = -(tu.*Au - tl.*Al - S.g.*Gm);       % cross information between r and the nuisance parameters
        Info = Gm'*Gm - Au'*(tu.*Au) + Al'*(tl.*Al);

    otherwise
        error(['Score statistics are not available for family: ' fit_opts.family]);
end

% A = Info^(-1/2) * B' (pseudo-inverse square root, so rank-deficient nuisance designs are handled)
Info = (Info + Info') / 2;
[E, ev] = eig(Info, 'vector');
keep = ev > max(ev) * size(Info,1) * eps(class(Info));
S.A = zeros(size(Info,1), n); % fixed number of rows (zero rows for dropped directions)
S.A(1:nnz(keep), :) = (E(:, keep) ./ sqrt(ev(keep))')' * B';

end

function F = logistic(x)
F = 1 ./ (1 + exp(-x));
end
