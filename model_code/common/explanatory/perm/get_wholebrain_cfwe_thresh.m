function crit_val = get_wholebrain_cfwe_thresh(beta_perm, alpha, n_vox, n_perm, tail)

% Apply whole-brain cFWE thresholding based on max permutation statistics (Mirman et al., 2018 - Neuropsychologia)
% n_vox can be a vector of v values, in which case a vector of critical values is returned
% (this avoids re-sorting the full permutation matrix for every v)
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

% Transform permutation statistics according to the tail of the test
switch tail
    case 'right'
        % no transformation needed
    case 'left'
        beta_perm = -beta_perm;
    otherwise
        beta_perm = abs(beta_perm);
end

% Undefined statistics (e.g., NaN from degenerate voxels) should never count as large values.
% The v-th largest statistic is only defined if every permutation has at least v defined statistics,
% so count them before NaNs are replaced
min_valid = min(sum(~isnan(beta_perm), 1));
beta_perm(isnan(beta_perm)) = -Inf;

% Only the largest max(n_vox) values in each permutation are needed, so use maxk (partial sort) rather than a full sort
max_v = min(max(n_vox), size(beta_perm,1));
beta_perm = maxk(beta_perm, max_v, 1);

% v values that exceed the number of defined statistics get NaN (no valid threshold), rather than a
% threshold of -Inf/NaN that would pass every voxel
crit_val = NaN(size(n_vox));
for i = 1:numel(n_vox)
    if n_vox(i) <= min_valid
        % Get threshold for selected alpha
        crit_val(i) = prctile(beta_perm(n_vox(i),:), 100.*(1-alpha));
    end
end
crit_val(~isfinite(crit_val)) = NaN;

end
