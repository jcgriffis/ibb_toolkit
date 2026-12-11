function p_vals = get_perm_beta_pvals(b_real, b_perm, n_perm, tail)

% Compute coefficient p-values based on permutation results
% tail (optional): 'both' (default, compares absolute magnitudes), 
%                  'right' (tests for positive effects), or 'left' (tests for negative effects)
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
        p_vals = (sum(b_perm >= b_real, 2)+1)./(n_perm+1);
    case 'left'
        % Count permuted statistics at least as small as the observed statistic
        p_vals = (sum(b_perm <= b_real, 2)+1)./(n_perm+1);
    otherwise
        %%%%  Find negative differences between real and permuted absolute beta magnitudes
        % i.e., if a permuted beta is a larger weight than a true beta, then the difference will be negative
        % We can count the number of negative differences to generate a p-value
        p_vals = (sum((abs(b_real) - abs(b_perm)) < 0, 2)+1)./(n_perm+1);
end

end
