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

% parfor with 0 workers runs serially on the client
n_workers = get_parfor_workers(cfg);
n_vox = size(X,2);

% Preallocate values
pval = zeros(n_vox,1);
bmstat = zeros(n_vox,1);

% Run test
parfor (i = 1:n_vox, n_workers)
    bmstats = approxbrunnermunzel(Y(X(:,i)==0), Y(X(:,i)==1), sidedness);
    bmstat(i) = bmstats.stat;
    pval(i) = bmstats.pval;
end

% Get voxel level multiple comparisons 
model_results.coeff_vfdr_pvals = mafdr(pval, 'BHFDR', true);
model_results.coeff_vfwe_pvals = bonf_holm(pval, cfg.fwe_thresh);
model_results.coeff = bmstat;
model_results.coeff_pvals = pval;

% Run permutations
if cfg.permutation == 1

    % Permuted outcomes (generated up front so results are reproducible for a given seed)
    n_perm = cfg.perm.n_perm;
    perm_Y = Y(get_perm_orders(length(Y), n_perm));
    
    % Run all permutations for each voxel within a single parfor loop over voxels
    disp(['Running ' num2str(n_perm) ' permutations for ' num2str(n_vox) ' voxels...']);
    bm_perm = zeros(n_vox, n_perm);
    parfor (j = 1:n_vox, n_workers)
        lesioned = X(:,j)==1;
        spared = X(:,j)==0;
        stat_j = zeros(1, n_perm);
        for i = 1:n_perm
            permstat = approxbrunnermunzel(perm_Y(spared,i), perm_Y(lesioned,i), sidedness);
            stat_j(i) = permstat.stat;
        end
        bm_perm(j,:) = stat_j;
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
