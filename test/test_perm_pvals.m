function tests = test_perm_pvals
% Checks voxel-level permutation p-values (get_perm_beta_pvals):
%   - permuted statistics tied with the observed statistic count as at least as extreme for every tail
%     (two-sided p-values used to count only strictly larger magnitudes, which is liberal for discrete statistics)
%   - an undefined (NaN) observed statistic gives a NaN p-value, not the smallest possible p-value
%   - an infinite observed statistic is matched by infinite permuted statistics
%   - NaN permuted statistics are left out of the denominator
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function p = reference_p(obs, perm, tail)
% Straightforward per-voxel implementation: (#{permuted at least as extreme} + 1) / (#{defined permuted} + 1)
p = NaN(numel(obs), 1);
for i = 1:numel(obs)
    if isnan(obs(i))
        continue
    end
    s = perm(i, ~isnan(perm(i,:)));
    switch tail
        case 'right'
            k = nnz(s >= obs(i));
        case 'left'
            k = nnz(s <= obs(i));
        otherwise
            k = nnz(abs(s) >= abs(obs(i)));
    end
    p(i) = (k + 1) / (numel(s) + 1);
end
end

function test_ties_count_as_extreme(testCase)
% Discrete statistics (as for proportional subtraction): ties with the observed value are frequent
perm = [0.1 -0.2 0.2 0.3 -0.1 0.2 0 -0.3 0.2 0.1];
n_perm = numel(perm);
% two-sided: |perm| >= 0.2 for 6 of 10 permutations (strictly larger: only 2)
verifyEqual(testCase, get_perm_beta_pvals(0.2, perm, n_perm, 'both'), (6+1)/(n_perm+1), 'AbsTol', 1e-12);
% one-sided
verifyEqual(testCase, get_perm_beta_pvals(0.2, perm, n_perm, 'right'), (4+1)/(n_perm+1), 'AbsTol', 1e-12);
verifyEqual(testCase, get_perm_beta_pvals(-0.2, perm, n_perm, 'left'), (2+1)/(n_perm+1), 'AbsTol', 1e-12);
% default tail is two-sided
verifyEqual(testCase, get_perm_beta_pvals(0.2, perm, n_perm), (6+1)/(n_perm+1), 'AbsTol', 1e-12);
end

function test_two_sided_matches_reference(testCase)
rng(11);
n_vox = 40; n_perm = 99;
perm = round(randn(n_vox, n_perm) * 2) / 2;   % many ties
obs = round(randn(n_vox, 1) * 2) / 2;
for tail = {'both', 'right', 'left'}
    p = get_perm_beta_pvals(obs, perm, n_perm, tail{1});
    verifyEqual(testCase, p, reference_p(obs, perm, tail{1}), 'AbsTol', 1e-12);
    % permutations x voxels input is re-oriented
    verifyEqual(testCase, get_perm_beta_pvals(obs, perm', n_perm, tail{1}), p, 'AbsTol', 1e-12);
end
end

function test_nan_observed_gives_nan(testCase)
perm = randn(3, 50);
for tail = {'both', 'right', 'left'}
    p = get_perm_beta_pvals([NaN; 0.5; NaN], perm, 50, tail{1});
    verifyTrue(testCase, isnan(p(1)) && isnan(p(3)));
    verifyTrue(testCase, isfinite(p(2)));
end
% NaN p-values are excluded from multiple-comparisons corrections rather than counted as significant
p = get_perm_beta_pvals([NaN; 3; 0.1], randn(3, 50), 50);
p_fdr = correct_pvals(p, 'fdr');
p_fwe = correct_pvals(p, 'fwe');
verifyTrue(testCase, isnan(p_fdr(1)) && isnan(p_fwe(1)));
verifyTrue(testCase, all(isfinite(p_fdr(2:3))) && all(isfinite(p_fwe(2:3))));
end

function test_infinite_observed_matched_by_infinite_permutations(testCase)
% e.g., Brunner-Munzel statistics for non-overlapping groups
perm = [randn(1, 90), Inf(1, 5), -Inf(1, 5)];
verifyEqual(testCase, get_perm_beta_pvals(Inf, perm, 100, 'both'), (10+1)/101, 'AbsTol', 1e-12);
verifyEqual(testCase, get_perm_beta_pvals(-Inf, perm, 100, 'both'), (10+1)/101, 'AbsTol', 1e-12);
verifyEqual(testCase, get_perm_beta_pvals(Inf, perm, 100, 'right'), (5+1)/101, 'AbsTol', 1e-12);
verifyEqual(testCase, get_perm_beta_pvals(-Inf, perm, 100, 'left'), (5+1)/101, 'AbsTol', 1e-12);
end

function test_nan_permutations_left_out(testCase)
perm = [1 2 3 NaN NaN 0.5 -4 NaN 0.1 0.2];   % 7 defined permuted statistics
verifyEqual(testCase, get_perm_beta_pvals(2, perm, 10, 'both'), (3+1)/(7+1), 'AbsTol', 1e-12);
verifyEqual(testCase, get_perm_beta_pvals(2, perm, 10, 'right'), (2+1)/(7+1), 'AbsTol', 1e-12);
end
