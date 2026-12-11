function model_results = run_brunner_munzel_test(X, Y, cfg, model_results)

% Run Brunner-Munzel test
% Joseph Griffis 2024

% Test direction
if strcmp(cfg.direction, 'pos')
    sidedness = 3;
elseif strcmp(cfg.direction, 'neg')
    sidedness = 2;
else
    sidedness = 1;
end

% Groups are defined by the predictor values (lesioned: X == 1, spared: X == 0)
check_binary_X(X, 'The Brunner-Munzel test');
n_vox = size(X,2);

% Run tests for all voxels at once (same results as approxbrunnermunzel(Y(X(:,i)==0), Y(X(:,i)==1), sidedness))
[bmstat, pval] = mass_uni_brunner_munzel(Y, X, sidedness);

% Get voxel level multiple comparisons 
model_results.coeff_vfdr_pvals = correct_pvals(pval, 'fdr');
model_results.coeff_vfwe_pvals = correct_pvals(pval, 'fwe');
model_results.coeff = bmstat;
model_results.coeff_pvals = pval;

% Run permutations
if cfg.permutation == 1

    % Permutation orders (generated up front so results are reproducible for a given seed)
    n_perm = cfg.perm.n_perm;
    n_obs = length(Y);
    perm_order = get_perm_orders(n_obs, n_perm);
    
    % Permuting Y is equivalent to permuting the rows of X with the inverse permutation (Y fixed), so the
    % statistics for a block of permutations are computed together with matrix products
    disp(['Running ' num2str(n_perm) ' permutations for ' num2str(n_vox) ' voxels...']);
    bm_perm = zeros(n_vox, n_perm);
    blocks = get_perm_blocks(n_perm, n_vox * n_obs, 2e7); % bounds the size of Xp (statistics are computed in chunks)
    for b = 1:numel(blocks)
        idx = blocks{b};
        Xp = zeros(n_obs, n_vox * numel(idx));
        for k = 1:numel(idx)
            iperm = zeros(n_obs, 1);
            iperm(perm_order(:, idx(k))) = (1:n_obs)';
            Xp(:, (k-1)*n_vox + (1:n_vox)) = X(iperm, :);
        end
        bm_perm(:, idx) = reshape(mass_uni_brunner_munzel(Y, Xp, sidedness), n_vox, numel(idx));
    end
    
    % Compute p-values
    disp('Computing permutation p-values...');
    model_results = get_permutation_results(model_results, bm_perm, cfg);
    
    disp('Finished permutation analysis');

    % Save permutation results if indicated
    save_perm_results(cfg, struct('bm_perm', bm_perm));
end

% Store Y
model_results.obs_y = Y;

end
