function tests = test_brunner_munzel
% Checks that the vectorized Brunner-Munzel statistics (mass_uni_brunner_munzel) and permutation tests
% (run_brunner_munzel_test) give the same results as calling approxbrunnermunzel for every voxel and
% permutation, including tied outcomes and non-overlapping groups, and that non-binary X is rejected
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
D = make_test_data(5);
D.Yt = round(D.Y * 2) / 2;            % outcome with ties
D.Xb = D.X(:, 3:end);                 % voxels with both lesioned and spared observations
D.Xb(:, end+1) = double(D.Yt > median(D.Yt)); % groups that do not overlap
testCase.TestData.D = D;
end

function [s, p] = ref_bm(Y, X, sidedness)
s = zeros(size(X,2), 1);
p = zeros(size(X,2), 1);
for i = 1:size(X,2)
    o = approxbrunnermunzel(Y(X(:,i)==0), Y(X(:,i)==1), sidedness);
    s(i) = o.stat;
    p(i) = o.pval;
end
end

function test_matches_per_voxel_tests(testCase)
D = testCase.TestData.D;
for Y = {D.Y, D.Yt}
    for sidedness = 1:3
        [s, p] = mass_uni_brunner_munzel(Y{1}, D.Xb, sidedness);
        [s_ref, p_ref] = ref_bm(Y{1}, D.Xb, sidedness);
        verifyEqual(testCase, s, s_ref, 'AbsTol', 1e-10);
        verifyEqual(testCase, p, p_ref, 'AbsTol', 1e-10);
    end
end
end

function test_permutations_match_per_voxel_loop(testCase)
D = testCase.TestData.D;
n_perm = 25;
cfg = make_test_cfg(D, n_perm);
cfg.model_spec = 'bmunz';
cfg.direction = 'both';
rng(9);
bm_perm = run_and_load_perm(@() run_brunner_munzel_test(D.Xb, D.Yt, cfg, struct()), 'bm_perm');
rng(9);
perm_Y = D.Yt(get_perm_orders(D.n, n_perm));
ref = zeros(size(bm_perm));
for j = 1:n_perm
    ref(:,j) = ref_bm(perm_Y(:,j), D.Xb, 1);
end
verifyEqual(testCase, bm_perm, ref, 'AbsTol', 1e-10);
end

function test_non_overlapping_groups_get_exact_pvalue(testCase)
% Non-overlapping groups used to get p = 0, which survives any multiple-comparisons correction however
% small the groups. They now get the exact permutation p-value of complete separation.
n = 30;
Y = (1:n)';
ny = 4;
G = zeros(n, 3);
G(end-ny+1:end, 1) = 1;   % lesioned group entirely above the spared group
G(1:ny, 2) = 1;           % lesioned group entirely below
G([1 5 20 30], 3) = 1;    % overlapping groups
p_one = 1 / nchoosek(n, ny);
% sidedness: 1 two-sided; 2 small p for lesioned below; 3 small p for lesioned above (see run_brunner_munzel_test)
expected = {[2*p_one; 2*p_one], [1; p_one], [p_one; 1]};
for sidedness = 1:3
    [s, p] = mass_uni_brunner_munzel(Y, G, sidedness);
    verifyEqual(testCase, s(1:2), [Inf; -Inf]);
    verifyEqual(testCase, p(1:2), expected{sidedness}, 'RelTol', 1e-10);
    verifyGreaterThan(testCase, p, 0);
    [~, p_ref] = ref_bm(Y, G, sidedness);   % approxbrunnermunzel gives the same p-values
    verifyEqual(testCase, p, p_ref, 'AbsTol', 1e-12, 'RelTol', 1e-10);
end
end

function test_separation_pvalue_matches_enumeration(testCase)
% For a small sample, enumerate every assignment of ny observations to the lesioned group: the one-sided
% p-value for complete separation equals the proportion of assignments that are completely separated in
% that direction (all assignments are equally likely under H0)
n = 9;
ny = 3;
Y = [1; 2; 2; 3; 4; 5; 6; 6; 7];          % ties, but not at the boundary between the groups below
C = nchoosek(1:n, ny);
G = zeros(n, size(C,1));
for k = 1:size(C,1)
    G(C(k,:), k) = 1;
end
s = mass_uni_brunner_munzel(Y, G, 3);
G_obs = zeros(n, 1);
G_obs(end-ny+1:end) = 1;                    % observed: lesioned group entirely above
[~, p_obs] = mass_uni_brunner_munzel(Y, G_obs, 3);
verifyEqual(testCase, p_obs, nnz(s == Inf) / size(C,1), 'RelTol', 1e-10);
verifyEqual(testCase, nnz(s == Inf), 1);
end

function test_non_binary_X_is_rejected(testCase)
% e.g., after dTLVC, X == 1 / X == 0 no longer defines lesioned/spared groups
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
cfg.permutation = 0;
cfg.direction = 'both';
verifyError(testCase, @() run_brunner_munzel_test(apply_dtlvc(D.Xb), D.Y, cfg, struct()), ?MException);
cfg.group_var = 'X';
verifyError(testCase, @() run_ttests(apply_dtlvc(D.Xb), D.Y, cfg, struct()), ?MException);
end
