function p_vals = get_perm_beta_pvals(b_real, b_perm, n_perm, tail)

% Compute coefficient p-values based on permutation results
% tail (optional): 'both' (default, compares absolute magnitudes),
%                  'right' (tests for positive effects), or 'left' (tests for negative effects)
%
% p = (number of permuted statistics at least as extreme as the observed statistic + 1) / (number of
% permutations + 1). Ties count as at least as extreme for every tail (counting only strictly more extreme
% statistics makes the test liberal for discrete statistics, e.g., proportional subtraction, t-tests on
% binary predictors or Brunner-Munzel tests with tied outcomes). Infinite statistics are compared like any
% other value (an observed Inf is matched by permuted Infs).
%
% Undefined (NaN) statistics:
%   - observed NaN: the p-value is NaN (there is no statistic to test), rather than the smallest possible
%     p-value; NaN p-values are excluded from multiple-comparisons corrections (see correct_pvals)
%   - permuted NaN: that permutation is left out for that predictor (as in get_wholebrain_cfwe_thresh), so
%     the denominator is the number of defined permuted statistics + 1
% Joseph Griffis 2023

if nargin < 4 || isempty(tail)
    tail = 'both';
end

% Make sure permutation betas are oriented correctly
if size(b_perm,2) ~= n_perm
    b_perm = b_perm';
end
b_real = b_real(:);

switch tail
    case 'right'
        % Count permuted statistics at least as large as the observed statistic
        n_extreme = sum(b_perm >= b_real, 2);
    case 'left'
        % Count permuted statistics at least as small as the observed statistic
        n_extreme = sum(b_perm <= b_real, 2);
    otherwise
        % Count permuted statistics at least as large in magnitude as the observed statistic
        n_extreme = sum(abs(b_perm) >= abs(b_real), 2);
end

% NaN comparisons are false, so permuted NaNs are not counted as extreme; leave them out of the denominator too
n_valid = sum(~isnan(b_perm), 2);
p_vals = (n_extreme + 1) ./ (n_valid + 1);
p_vals(isnan(b_real)) = NaN;

end
