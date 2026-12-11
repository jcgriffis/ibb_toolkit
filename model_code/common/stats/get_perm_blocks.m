function blocks = get_perm_blocks(n_perm, n_vox, max_elements)

% Split permutation indices into blocks so that vectorized permutation tests
% never create intermediate matrices with more than ~max_elements elements
% Joseph Griffis 2024

if nargin < 3 || isempty(max_elements)
    max_elements = 1e7;
end

block_size = max(1, floor(max_elements ./ max(n_vox,1)));
starts = 1:block_size:n_perm;
blocks = cell(numel(starts), 1);
for b = 1:numel(starts)
    blocks{b} = starts(b):min(starts(b)+block_size-1, n_perm);
end

end
