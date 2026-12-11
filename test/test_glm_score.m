function tests = test_glm_score
% Checks the score (Rao) statistics used for munilr/munimnr with cfg.glm_stat = 'score':
%   - vectorized statistics (observed and permuted, with and without an interaction term) equal the score
%     statistic computed separately for each model from its full information matrix at the null fit
%   - ordinal score statistics equal those obtained from numerical derivatives of the log-likelihood (mnrval)
%   - ordinal statistics are reported so that positive values mean higher outcome levels (Wald and score)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.TestData.D = make_test_data(3);
end

function cfg = score_cfg(D, n_perm)
cfg = make_test_cfg(D, n_perm);
cfg.glm_stat = 'score';
end

function z = ref_logistic_score(y, N, r)
% Score statistic for adding r to the logistic model y ~ 1 + N, from the full information matrix
n = numel(y);
b0 = glmfit(N, y, 'binomial');
Dn = [ones(n,1), N];
mu = 1 ./ (1 + exp(-Dn*b0));
Dm = [Dn, r];
Iinv = inv(Dm' * ((mu .* (1-mu)) .* Dm));
z = (r' * (y - mu)) * sqrt(Iinv(end,end));
end

function test_logistic_main_effect_observed(testCase)
D = testCase.TestData.D;
mr = run_mass_univariate_glm(D.X, D.Ygrp, score_cfg(D, 0), struct(), 'binomial');
for i = 4:size(D.X,2)
    verifyEqual(testCase, mr.tstat(i), ref_logistic_score(D.Ybin, D.confounds, D.X(:,i)), 'AbsTol', 1e-6, 'RelTol', 1e-6);
end
verifyTrue(testCase, all(isnan(mr.tstat(1:2)))); % never/always lesioned voxels
verifyEqual(testCase, mr.coeff_pvals, 2*normcdf(-abs(mr.tstat)), 'AbsTol', 1e-12);
verifyEqual(testCase, mr.glm_stat, 'score');
end

function test_logistic_interaction_observed(testCase)
D = testCase.TestData.D;
cfg = score_cfg(D, 0);
cfg.test_interaction = 1;
cfg.int_term = D.int_col;
mr = run_mass_univariate_glm(D.X, D.Ygrp, cfg, struct(), 'binomial');
it = D.confounds(:, D.int_col);
for i = 4:size(D.X,2)
    zref = ref_logistic_score(D.Ybin, [D.X(:,i), D.confounds], D.X(:,i).*it);
    verifyEqual(testCase, mr.tstat(i), zref, 'AbsTol', 1e-6, 'RelTol', 1e-6);
end
end

function test_logistic_permutations(testCase)
% Permuted statistics: score test for the permuted residualized predictor (Potter, 2005)
D = testCase.TestData.D;
n_perm = 20;
for test_int = [false true]
    cfg = score_cfg(D, n_perm);
    it = [];
    if test_int
        cfg.test_interaction = 1;
        cfg.int_term = D.int_col;
        it = D.confounds(:, D.int_col);
    end
    rng(7);
    t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Ygrp, cfg, struct(), 'binomial'), 't_perm');
    rng(7);
    perm_order = get_perm_orders(D.n, n_perm);
    P = mass_uni_ols_prep(D.X, D.confounds, it);
    for i = [4 6 9]
        if test_int
            N = [D.X(:,i), D.confounds];
        else
            N = D.confounds;
        end
        for j = [1 8 n_perm]
            zref = ref_logistic_score(D.Ybin, N, P.W(perm_order(:,j), i));
            verifyEqual(testCase, t_perm(i,j), zref, 'AbsTol', 1e-6, 'RelTol', 1e-6);
        end
    end
end
end

function test_ordinal_matches_numerical_derivatives(testCase)
D = testCase.TestData.D;
[~, ~, k] = unique(D.Yord);
K = max(k);
n = D.n;
mr = run_mass_univariate_glm(D.X, D.Yord, score_cfg(D, 0), struct(), 'ordinal');
B0 = mnrfit(D.confounds, k, 'model', 'ordinal');
for i = 4:8
    Xi = [D.confounds, D.X(:,i)];
    idx = sub2ind([n K], (1:n)', k);
    loglik = @(B) sum(log(get_elements(mnrval(B, Xi, 'model', 'ordinal'), idx)));
    [g, H] = numerical_derivatives(loglik, [B0; 0], 1e-4);
    Iinv = inv(-H);
    zref = -g(end) * sqrt(Iinv(end,end)); % reported sign is flipped (positive = higher outcome levels)
    verifyEqual(testCase, mr.tstat(i), zref, 'AbsTol', 1e-4, 'RelTol', 1e-4);
end
end

function test_ordinal_permutations_match_observed_formula(testCase)
% Each permuted statistic equals the observed statistic computed for the permuted predictor
D = testCase.TestData.D;
n_perm = 10;
cfg = score_cfg(D, n_perm);
rng(3);
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Yord, cfg, struct(), 'ordinal'), 't_perm');
rng(3);
perm_order = get_perm_orders(D.n, n_perm);
P = mass_uni_ols_prep(D.X, D.confounds, []);
fit_opts = get_mass_uni_glm_opts('ordinal', D.Yord, cfg);
S = get_glm_score_null(D.Yord, D.confounds, fit_opts);
for j = [1 n_perm]
    zj = -glm_score_stat(S, P.W(perm_order(:,j), :));
    zj(P.bad_vox) = NaN;
    verifyEqual(testCase, t_perm(:,j), zj, 'AbsTol', 1e-10);
end
end

function test_ordinal_sign_convention(testCase)
% In make_test_data, voxel 4 increases the continuous outcome that Yord is derived from.
% Voxels 1-3 are left out: voxels 1 and 2 are constant (collinear with the cut-points) and voxel 3 is
% lesioned in a single subject, so the full ordinal model cannot be fitted for them (the Wald path fits it)
D = testCase.TestData.D;
X = D.X(:, 4:end);                        % column 1 of X is voxel 4
cfg = make_test_cfg(D, 0);
mr_w = run_mass_univariate_glm(X, D.Yord, cfg, struct(), 'ordinal');
cfg.glm_stat = 'score';
mr_s = run_mass_univariate_glm(X, D.Yord, cfg, struct(), 'ordinal');
verifyGreaterThan(testCase, mr_w.tstat(1), 0);
verifyGreaterThan(testCase, mr_w.coeff(1), 0);
verifyGreaterThan(testCase, mr_s.tstat(1), 0);
% Wald and score statistics agree in sign wherever either is clearly non-zero
strong = abs(mr_w.tstat) > 1.5 | abs(mr_s.tstat) > 1.5;
verifyEqual(testCase, sign(mr_w.tstat(strong)), sign(mr_s.tstat(strong)));
end

function test_wald_and_score_agree_for_logistic(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr_w = run_mass_univariate_glm(D.X, D.Ygrp, cfg, struct(), 'binomial');
cfg.glm_stat = 'score';
mr_s = run_mass_univariate_glm(D.X, D.Ygrp, cfg, struct(), 'binomial');
ok = ~isnan(mr_w.tstat) & ~isnan(mr_s.tstat) & (1:size(D.X,2))' > 3;
verifyGreaterThan(testCase, corr(mr_w.tstat(ok), mr_s.tstat(ok)), 0.95);
verifyTrue(testCase, isfield(mr_w, 'coeff')); % Wald fits store the coefficient for munilr too
end

function test_invalid_statistic_errors(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
cfg.glm_stat = 'lrt';
verifyError(testCase, @() run_mass_univariate_glm(D.X, D.Ygrp, cfg, struct(), 'binomial'), ?MException);
end

function v = get_elements(M, idx)
v = M(idx);
end

function [g, H] = numerical_derivatives(f, x, h)
% Central-difference gradient and Hessian
p = numel(x);
g = zeros(p,1);
H = zeros(p);
for a = 1:p
    ea = zeros(p,1); ea(a) = h;
    g(a) = (f(x+ea) - f(x-ea)) / (2*h);
    for b = a:p
        eb = zeros(p,1); eb(b) = h;
        H(a,b) = (f(x+ea+eb) - f(x+ea-eb) - f(x-ea+eb) + f(x-ea-eb)) / (4*h^2);
        H(b,a) = H(a,b);
    end
end
end
