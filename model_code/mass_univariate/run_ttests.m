function model_results = run_ttests(X, Y, cfg, model_results)

% Run mass-univariate t-tests
% Either X or Y can be used as grouping variable
% t-tests for all voxels (and blocks of permutations) are computed at once with mass_uni_ttest2,
% which gives the same results as calling ttest2 separately for each voxel/permutation

% Joseph Griffis 2024

vartype = cfg.vartype;
group_on_x = strcmp(cfg.group_var, 'X');
if ~group_on_x && ~strcmp(cfg.group_var, 'Y')
    error('cfg.group_var must be ''X'' or ''Y''');
end

% When grouping on X, the group indicators (lesioned/spared for each voxel) do not change across
% permutations, so they are built once here rather than for every block of permutations
if group_on_x
    check_binary_X(X, 'Mass-univariate t-tests grouped on X');
    groups.A = double(X==1);
    groups.B = double(X==0);
else
    % Group on Y: the outcome groups must be coded -1 and 1 (see run_ttest_block). check_Y_data only recodes
    % outcomes when cfg.cat_Y = 1 (as set by the GUI); with any other coding (e.g., 0/1) every statistic was NaN
    Y = recode_outcome_groups(Y);
    groups = [];
end

% Run test
[tstat, pval] = run_ttest_block(X, Y, vartype, group_on_x, groups);

% Get voxel level multiple comparisons 
model_results.coeff_vfdr_pvals = correct_pvals(pval, 'fdr');
model_results.coeff_vfwe_pvals = correct_pvals(pval, 'fwe');
model_results.coeff_pvals = pval;
model_results.tstat = tstat;

% Run permutations
if cfg.permutation == 1

    % Get permutation iterations
    n_perm = cfg.perm.n_perm;
    perm_Y = Y(get_perm_orders(length(Y), n_perm));
    
    % Run permutation analyses in blocks of permutations
    t_perm = zeros(size(X,2), n_perm); 
    blocks = get_perm_blocks(n_perm, size(X,2));
    for b = 1:numel(blocks)
        idx = blocks{b};
        disp(['Running permutation analyses: ' num2str(idx(1)) '-' num2str(idx(end))]);
        t_perm(:,idx) = run_ttest_block(X, perm_Y(:,idx), vartype, group_on_x, groups);
    end
    
    % Compute p-values
    disp('Computing permutation p-values...');
    model_results = get_permutation_results(model_results, t_perm, cfg);

    % Save permutation results if indicated
    save_perm_results(cfg, struct('t_perm', t_perm));
    
    disp('Finished permutation analysis');

end

% Save observed Y
model_results.obs_y = Y;

end

function [tstat, pval] = run_ttest_block(X, Y, vartype, group_on_x, groups)

% Returns n_vox x n_y t-statistics (and p-values, if requested) for each column of Y
% groups: pre-computed group indicators (fields A and B) when grouping on X
if group_on_x
    % Group on X (e.g., lesion status): compare Y between X==1 and X==0 for each voxel
    A = groups.A;  B = groups.B;  M = Y;
else
    % Group on Y (e.g., group labels): compare X between Y==1 and Y==-1 for each column of Y
    A = Y==1;  B = Y==-1; M = X;
end

if nargout > 1
    [tstat, pval] = mass_uni_ttest2(M, A, B, vartype);
else
    tstat = mass_uni_ttest2(M, A, B, vartype); % p-values are not needed for permutations
end

if ~group_on_x
    tstat = tstat';
    if nargout > 1
        pval = pval';
    end
end

end

function Y = recode_outcome_groups(Y)

% Recode a two-group outcome to -1 (smaller value) and 1 (larger value), as check_Y_data does for categorical outcomes
Y = double(Y);
vals = unique(Y(~isnan(Y)));
if numel(vals) ~= 2
    error(['Mass-univariate t-tests grouped on Y require an outcome with exactly two groups, but Y has %d ' ...
        'distinct values.'], numel(vals));
end
if vals(1) ~= -1 || vals(2) ~= 1
    disp(['Recoding outcome groups for t-tests: ' num2str(vals(1)) ' -> -1, ' num2str(vals(2)) ' -> 1']);
    Y_recoded = Y;
    Y_recoded(Y == vals(1)) = -1;
    Y_recoded(Y == vals(2)) = 1;
    Y = Y_recoded;
end

end
