function [tstat, pval, df] = mass_uni_ttest2(M, A, B, vartype)

% Vectorized two-sample t-tests
%
% Computes two-sample t-tests comparing the values in each column of M between two groups,
% for every grouping defined by the columns of A and B:
%   tstat(g, k) = t-test of M(A(:,g)==1, k) vs. M(B(:,g)==1, k)
%
% Gives the same results as calling ttest2(..., 'vartype', vartype) for every g and k, but
% uses matrix multiplications instead of separate calls.
%
% Inputs:
%   M       - n_obs x n_val matrix of values (no NaNs)
%   A, B    - n_obs x n_group logical/0-1 matrices indicating group 1 and group 2 membership
%   vartype - 'equal' (pooled variance, default) or 'unequal' (Welch)
%
% Outputs:
%   tstat, pval, df - n_group x n_val matrices
%
% Joseph Griffis 2024

if nargin < 4 || isempty(vartype)
    vartype = 'equal';
end

A = double(A);
B = double(B);
M = M - mean(M, 1); % t-statistics are shift invariant; centering improves numerical precision

n1 = sum(A, 1)';
n2 = sum(B, 1)';

s1 = A'*M;  ss1 = A'*(M.^2);
s2 = B'*M;  ss2 = B'*(M.^2);
m1 = s1 ./ n1;
m2 = s2 ./ n2;
v1 = max(ss1 - s1.*m1, 0) ./ max(n1-1, 1); % variance of a single observation is 0 (as in ttest2)
v2 = max(ss2 - s2.*m2, 0) ./ max(n2-1, 1);

if strcmp(vartype, 'unequal')
    se2_1 = v1 ./ n1;
    se2_2 = v2 ./ n2;
    se = sqrt(se2_1 + se2_2);
    df = (se2_1 + se2_2).^2 ./ (se2_1.^2 ./ (n1-1) + se2_2.^2 ./ (n2-1));
else
    df = n1 + n2 - 2;
    sp2 = ((n1-1).*v1 + (n2-1).*v2) ./ df;
    se = sqrt(sp2 .* (1./n1 + 1./n2));
end

tstat = (m1 - m2) ./ se;

if nargout > 1
    df = df .* ones(size(tstat)); % tcdf does not expand non-scalar inputs
    pval = 2 * tcdf(-abs(tstat), df);
end

end
