function tests = test_mass_uni_ols
% Checks the vectorized mass-univariate OLS code (mass_uni_ols_tstats / mass_uni_ols_prep and the
% permutation tests in run_perm_mass_uni_glm) against per-voxel glmfit/regress fits
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.TestData.D = make_test_data(1);
end

%% Observed statistics

function test_main_effect_matches_glmfit(testCase)
D = testCase.TestData.D;
[t, p, df] = mass_uni_ols_tstats(D.X, D.Y, D.confounds);
for i = 3:size(D.X,2)
    [~,~,st] = glmfit([D.X(:,i), D.confounds], D.Y, 'normal');
    verifyEqual(testCase, t(i), st.t(2), 'AbsTol', 1e-8, 'RelTol', 1e-8);
    verifyEqual(testCase, p(i), st.p(2), 'AbsTol', 1e-10);
    verifyEqual(testCase, df, st.dfe);
end
% never/always lesioned voxels are collinear with the intercept
verifyTrue(testCase, all(isnan(t(1:2))));
end

function test_main_effect_without_confounds_matches_glmfit(testCase)
D = testCase.TestData.D;
t = mass_uni_ols_tstats(D.X, D.Y, []);
for i = 3:size(D.X,2)
    [~,~,st] = glmfit(D.X(:,i), D.Y, 'normal');
    verifyEqual(testCase, t(i), st.t(2), 'AbsTol', 1e-8, 'RelTol', 1e-8);
end
end

function test_interaction_matches_glmfit(testCase)
D = testCase.TestData.D;
int_term = D.confounds(:, D.int_col);
[t, p, df] = mass_uni_ols_tstats(D.X, D.Y, D.confounds, int_term);
for i = 4:size(D.X,2)
    [~,~,st] = glmfit([D.X(:,i).*int_term, D.X(:,i), D.confounds], D.Y, 'normal');
    verifyEqual(testCase, t(i), st.t(2), 'AbsTol', 1e-8, 'RelTol', 1e-8);
    verifyEqual(testCase, p(i), st.p(2), 'AbsTol', 1e-10);
    verifyEqual(testCase, df, st.dfe);
end
% never/always lesioned voxels are collinear with the intercept; voxel 3 is lesioned in a single subject,
% so its interaction term is a multiple of its main effect (not estimable; glmfit drops a column instead)
verifyTrue(testCase, all(isnan(t(1:3))));
end

function test_precomputed_prep_gives_same_result(testCase)
D = testCase.TestData.D;
int_term = D.confounds(:, D.int_col);
Ymat = [D.Y, randn(D.n, 3)];
for it = {[], int_term}
    P = mass_uni_ols_prep(D.X, D.confounds, it{1});
    verifyEqual(testCase, mass_uni_ols_tstats(D.X, Ymat, D.confounds, it{1}, P), ...
        mass_uni_ols_tstats(D.X, Ymat, D.confounds, it{1}));
end
end

function test_glm_wrapper_normal(testCase)
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
mr = run_mass_univariate_glm(D.X, D.Y, cfg, struct(), 'normal');
verifyEqual(testCase, mr.tstat, mass_uni_ols_tstats(D.X, D.Y, D.confounds));
verifyTrue(testCase, all(isnan(mr.coeff_vfwe_pvals(1:2))) && all(isnan(mr.coeff_vfdr_pvals(1:2))));
verifyFalse(testCase, any(isnan(mr.coeff_vfwe_pvals(3:end))));
end

%% Permutation statistics (Freedman-Lane)

function test_perm_main_effect_matches_brute_force(testCase)
D = testCase.TestData.D;
n_perm = 15;
cfg = make_test_cfg(D, n_perm);
rng(7);
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Y, cfg, struct(), 'normal'), 't_perm');

% Reference: permute residuals of Y from the confound-only model, refit the full model per voxel
rng(7);
perm_order = get_perm_orders(D.n, n_perm);
[~,~,r] = regress(D.Y, [ones(D.n,1), D.confounds]);
for j = 1:n_perm
    for i = 3:size(D.X,2)
        [~,~,st] = glmfit([D.X(:,i), D.confounds], r(perm_order(:,j)), 'normal');
        verifyEqual(testCase, t_perm(i,j), st.t(2), 'AbsTol', 1e-8, 'RelTol', 1e-8);
    end
end
verifyTrue(testCase, all(all(isnan(t_perm(1:2,:)))));
end

function test_perm_interaction_matches_brute_force(testCase)
D = testCase.TestData.D;
n_perm = 15;
cfg = make_test_cfg(D, n_perm);
cfg.test_interaction = 1;
cfg.int_term = D.int_col;
int_term = D.confounds(:, D.int_col);
rng(8);
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Y, cfg, struct(), 'normal'), 't_perm');

% Reference: permute residuals of Y from the reduced model (confounds + voxel main effect)
rng(8);
perm_order = get_perm_orders(D.n, n_perm);
for i = 4:size(D.X,2) % voxel 3: interaction not estimable (see test_interaction_matches_glmfit)
    [~,~,r] = regress(D.Y, [ones(D.n,1), D.confounds, D.X(:,i)]);
    for j = 1:n_perm
        [~,~,st] = glmfit([D.X(:,i).*int_term, D.X(:,i), D.confounds], r(perm_order(:,j)), 'normal');
        verifyEqual(testCase, t_perm(i,j), st.t(2), 'AbsTol', 1e-8, 'RelTol', 1e-8);
    end
end
verifyTrue(testCase, all(all(isnan(t_perm(1:3,:)))));
end

function test_perm_logistic_matches_brute_force(testCase)
D = testCase.TestData.D;
n_perm = 4;
cfg = make_test_cfg(D, n_perm);
rng(9);
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Ybin, cfg, struct(), 'binomial'), 't_perm');

% Reference (Potter, 2005): permute residuals of the voxel on the confounds, refit per voxel
rng(9);
perm_order = get_perm_orders(D.n, n_perm);
opts = statset('Display', 'off', 'MaxIter', cfg.logreg.max_iter);
for i = 4:size(D.X,2)
    [~,~,res] = regress(D.X(:,i), [ones(D.n,1), D.confounds]);
    for j = 1:n_perm
        [~,~,st] = glmfit([res(perm_order(:,j)), D.confounds], D.Ybin, 'binomial', 'Options', opts);
        verifyEqual(testCase, t_perm(i,j), st.t(2), 'RelTol', 1e-6, 'AbsTol', 1e-8);
    end
end
end

function test_perm_logistic_interaction_matches_brute_force(testCase)
D = testCase.TestData.D;
n_perm = 4;
cfg = make_test_cfg(D, n_perm);
cfg.test_interaction = 1;
cfg.int_term = D.int_col;
int_term = D.confounds(:, D.int_col);
rng(10);
t_perm = run_and_load_perm(@() run_perm_mass_uni_glm(D.X, D.Ybin, cfg, struct(), 'binomial'), 't_perm');

rng(10);
perm_order = get_perm_orders(D.n, n_perm);
opts = statset('Display', 'off', 'MaxIter', cfg.logreg.max_iter);
for i = 4:size(D.X,2)
    [~,~,res] = regress(D.X(:,i).*int_term, [ones(D.n,1), D.confounds, D.X(:,i)]);
    for j = 1:n_perm
        [~,~,st] = glmfit([res(perm_order(:,j)), D.X(:,i), D.confounds], D.Ybin, 'binomial', 'Options', opts);
        verifyEqual(testCase, t_perm(i,j), st.t(2), 'RelTol', 1e-6, 'AbsTol', 1e-8);
    end
end
end
