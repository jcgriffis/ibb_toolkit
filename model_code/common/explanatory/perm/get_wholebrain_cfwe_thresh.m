function crit_val = get_wholebrain_cfwe_thresh(beta_perm, alpha, n_vox, n_perm, tail)

% Apply whole-brain cFWE thresholding based on max permutation statistics (Mirman et al., 2018 - Neuropsychologia)
% tail (optional): 'both' (default, uses absolute values), 'right' (critical value for positive statistics), 
%                  or 'left' (critical value for negative statistics, returned as a positive magnitude)
% Joseph Griffis 2024

if nargin < 5 || isempty(tail)
    tail = 'both';
end

% Make sure permutation betas are oriented correctly
if size(beta_perm,2) ~= n_perm
    beta_perm = beta_perm';
end

% Sort permutation betas
switch tail
    case 'right'
        beta_perm = sort(beta_perm, 'descend');
    case 'left'
        beta_perm = sort(-beta_perm, 'descend');
    otherwise
        beta_perm = sort(abs(beta_perm), 'descend');
end

if n_vox > size(beta_perm,1)
    crit_val = NaN;
else
    % Get threshold for selected alpha
    crit_val = prctile(beta_perm(n_vox,:), 100.*(1-alpha));
end

end
