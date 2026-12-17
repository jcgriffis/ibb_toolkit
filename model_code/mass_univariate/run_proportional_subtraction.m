function model_results = run_proportional_subtraction(X, Y, cfg, model_results)

% Proportional subtraction: the proportion of observations with X == 1 (e.g., lesioned) in each outcome group,
% and the difference between groups (+1 minus -1). Requires a binary (0/1) predictor matrix.

check_binary_X(X, 'Proportional subtraction');

% Get proportional overlap for each group
model_results.overlap_g0 = sum(X(Y==-1,:),1) ./ numel(Y(Y==-1));
model_results.overlap_g1 = sum(X(Y==1,:),1) ./ numel(Y(Y==1));

% Compute voxel-wise subtraction
model_results.g1_minus_g0 = model_results.overlap_g1 - model_results.overlap_g0;
model_results.coeff = model_results.g1_minus_g0(:); % statistic used for permutation p-values

% Run permutations
if cfg.permutation == 1

    % Get permuted Y (group sizes are unchanged by permutation)
    n_perm = cfg.perm.n_perm;
    perm_Y = Y(get_perm_orders(length(Y), n_perm));
    n_g0 = sum(Y==-1);
    n_g1 = sum(Y==1);
    
    % Run permutations in blocks (overlaps for all voxels/permutations in a block are a matrix product)
    dif_perm = zeros(size(X,2), n_perm);    
    blocks = get_perm_blocks(n_perm, size(X,2));
    for b = 1:numel(blocks)
        idx = blocks{b};
        disp(['Running permutation analyses: ' num2str(idx(1)) '-' num2str(idx(end))]);
        dif_perm(:,idx) = (X'*double(perm_Y(:,idx)==1)) ./ n_g1 - (X'*double(perm_Y(:,idx)==-1)) ./ n_g0;
    end
    
    % Compute p-values
    disp('Computing permutation p-values...');
    model_results = get_permutation_results(model_results, dif_perm, cfg);

    % Save permutation results if indicated
    save_perm_results(cfg, struct('dif_perm', dif_perm));
    
    disp('Finished permutation analysis');

end

% Save observed Y
model_results.obs_y = Y;

end
