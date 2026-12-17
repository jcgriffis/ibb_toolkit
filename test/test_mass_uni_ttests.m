function tests = test_mass_uni_ttests
% Checks the vectorized t-tests (mass_uni_ttest2, run_ttests) against ttest2, and the vectorized
% permutation loops for correlations and proportional subtraction against per-permutation loops
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.TestData.D = make_test_data(2);
end

%% mass_uni_ttest2

function test_ttest2_equal_and_unequal_variance(testCase)
D = testCase.TestData.D;
M = [D.Y, randn(D.n, 2)];
A = D.X(:,3:end) == 1;
B = D.X(:,3:end) == 0;
for vartype = {'equal', 'unequal'}
    [t, p, df] = mass_uni_ttest2(M, A, B, vartype{1});
    for g = 1:size(A,2)
        for k = 1:size(M,2)
            [~, p_ref, ~, st] = ttest2(M(A(:,g),k), M(B(:,g),k), 'vartype', vartype{1});
            verifyEqual(testCase, t(g,k), st.tstat, 'AbsTol', 1e-10, 'RelTol', 1e-10);
            verifyEqual(testCase, p(g,k), p_ref, 'AbsTol', 1e-10); % NaN == NaN for a group of size 1 (Welch)
            verifyEqual(testCase, df(g,k), st.df, 'AbsTol', 1e-8, 'RelTol', 1e-8);
        end
    end
end
end

%% run_ttests (observed and permutation statistics)

function test_run_ttests_group_on_x(testCase)
D = testCase.TestData.D;
n_perm = 10;
cfg = make_test_cfg(D, n_perm);
cfg.group_var = 'X';
cfg.model_spec = 'ttest';
rng(3);
mr = run_ttests(D.X, D.Y, cfg, struct());
rng(3);
t_perm = run_and_load_perm(@() run_ttests(D.X, D.Y, cfg, struct()), 't_perm');
rng(3);
perm_Y = D.Y(get_perm_orders(D.n, n_perm));
for i = 1:size(D.X,2)
    [~, p_ref, ~, st] = ttest2(D.Y(D.X(:,i)==1), D.Y(D.X(:,i)==0), 'vartype', cfg.vartype);
    verifyEqual(testCase, mr.tstat(i), st.tstat, 'AbsTol', 1e-10, 'RelTol', 1e-10);
    verifyEqual(testCase, mr.coeff_pvals(i), p_ref, 'AbsTol', 1e-10);
    for j = 1:n_perm
        [~, ~, ~, st] = ttest2(perm_Y(D.X(:,i)==1, j), perm_Y(D.X(:,i)==0, j), 'vartype', cfg.vartype);
        verifyEqual(testCase, t_perm(i,j), st.tstat, 'AbsTol', 1e-10, 'RelTol', 1e-10);
    end
end
end

function test_run_ttests_group_on_y(testCase)
D = testCase.TestData.D;
n_perm = 10;
cfg = make_test_cfg(D, n_perm);
cfg.group_var = 'Y';
cfg.model_spec = 'ttest';
cfg.vartype = 'unequal';
rng(4);
t_perm = run_and_load_perm(@() run_ttests(D.X, D.Ygrp, cfg, struct()), 't_perm');
rng(4);
mr = run_ttests(D.X, D.Ygrp, cfg, struct());
rng(4);
perm_Y = D.Ygrp(get_perm_orders(D.n, n_perm));
for i = 1:size(D.X,2)
    [~, ~, ~, st] = ttest2(D.X(D.Ygrp==1,i), D.X(D.Ygrp==-1,i), 'vartype', cfg.vartype);
    verifyEqual(testCase, mr.tstat(i), st.tstat, 'AbsTol', 1e-10, 'RelTol', 1e-10);
    for j = 1:n_perm
        [~, ~, ~, st] = ttest2(D.X(perm_Y(:,j)==1,i), D.X(perm_Y(:,j)==-1,i), 'vartype', cfg.vartype);
        verifyEqual(testCase, t_perm(i,j), st.tstat, 'AbsTol', 1e-10, 'RelTol', 1e-10);
    end
end
end

function test_run_ttests_group_on_y_recodes_outcome(testCase)
% Outcome groups coded 0/1 (or with any two values) give the same results as groups coded -1/1
% (they used to give NaN for every voxel when cfg.cat_Y = 0, the default for t-tests)
D = testCase.TestData.D;
n_perm = 10;
cfg = make_test_cfg(D, n_perm);
cfg.group_var = 'Y';
cfg.model_spec = 'ttest';
cfg.vartype = 'unequal';
rng(4);
t_perm_ref = run_and_load_perm(@() run_ttests(D.X, D.Ygrp, cfg, struct()), 't_perm');
mr_ref = run_ttests(D.X, D.Ygrp, cfg, struct());
for Y = {D.Ybin, logical(D.Ybin), 3*D.Ybin + 2}
    rng(4);
    t_perm = run_and_load_perm(@() run_ttests(D.X, Y{1}, cfg, struct()), 't_perm');
    mr = run_ttests(D.X, Y{1}, cfg, struct());
    verifyFalse(testCase, any(isnan(mr.tstat)));
    verifyEqual(testCase, mr.tstat, mr_ref.tstat, 'AbsTol', 1e-12);
    verifyEqual(testCase, mr.coeff_pvals, mr_ref.coeff_pvals, 'AbsTol', 1e-12);
    verifyEqual(testCase, t_perm, t_perm_ref, 'AbsTol', 1e-12);
    verifyEqual(testCase, mr.obs_y, D.Ygrp);
end
cfg.permutation = 0;
verifyError(testCase, @() run_ttests(D.X, mod((1:D.n)', 3), cfg, struct()), ?MException);
end

%% Correlations and proportional subtraction

function test_perm_partial_correlation_matches_loop(testCase)
D = testCase.TestData.D;
n_perm = 10;
cfg = make_test_cfg(D, n_perm);
cfg.model_spec = 'municorr';
X = D.X(:,3:end);
for cor_type = {'Pearson', 'Spearman'}
    cfg.cor_type = cor_type{1};
    rng(5);
    t_perm = run_and_load_perm(@() run_perm_mass_uni_corr(X, D.Y, cfg, struct()), 't_perm');

    % Reference: Freedman-Lane residuals as in run_perm_mass_uni_corr, one permutation at a time
    if strcmp(cor_type{1}, 'Spearman')
        mdl = fitlm(tiedrank(D.confounds), tiedrank(D.Y));
    else
        mdl = fitlm(D.confounds, D.Y);
    end
    r_y = mdl.Residuals.Raw;
    rng(5);
    perm_order = get_perm_orders(D.n, n_perm);
    k = size(D.confounds,2);
    for j = 1:n_perm
        r = partialcorr(X, r_y(perm_order(:,j)), D.confounds, 'type', cor_type{1});
        verifyEqual(testCase, t_perm(:,j), r .* sqrt((D.n-2-k) ./ (1-r.^2)), 'AbsTol', 1e-10, 'RelTol', 1e-10);
    end
end
end

function test_perm_proportional_subtraction_matches_loop(testCase)
D = testCase.TestData.D;
n_perm = 10;
cfg = make_test_cfg(D, n_perm);
cfg.model_spec = 'prop_sub';
rng(6);
dif_perm = run_and_load_perm(@() run_proportional_subtraction(D.X, D.Ygrp, cfg, struct()), 'dif_perm');
rng(6);
perm_Y = D.Ygrp(get_perm_orders(D.n, n_perm));
for j = 1:n_perm
    ref = sum(D.X(perm_Y(:,j)==1,:),1) ./ sum(perm_Y(:,j)==1) - sum(D.X(perm_Y(:,j)==-1,:),1) ./ sum(perm_Y(:,j)==-1);
    verifyEqual(testCase, dif_perm(:,j), ref', 'AbsTol', 1e-12);
end
end
