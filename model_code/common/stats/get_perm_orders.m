function perm_order = get_perm_orders(n_obs, n_perm)

% Pre-generate permutation orders (n_obs x n_perm) so that permutation tests are reproducible
% for a given RNG seed regardless of whether they are run serially or in parallel
% Joseph Griffis 2024

perm_order = zeros(n_obs, n_perm);
for i = 1:n_perm
    perm_order(:,i) = randperm(n_obs)';
end

end
