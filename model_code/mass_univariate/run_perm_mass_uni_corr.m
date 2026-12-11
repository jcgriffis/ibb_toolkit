function [model_results] = run_perm_mass_uni_corr(X, Y, cfg, model_results)
    
% Permutation tests for mass univariate correlations - Uses Freedman-Lane (Winkler et al., 2014)
% Correlations are computed for blocks of permutations at once (corr/partialcorr accept a matrix of
% outcomes), which avoids re-centering/re-ranking X for every permutation
% Joseph Griffis 2024

if ~isfield(cfg, 'cor_type')
    cor_type = 'Pearson';
else
    cor_type = cfg.cor_type;
end

% Residualize Y on confounds (Freedman-Lane)
confounds = cfg.confounds;
if ~isempty(confounds)
    if strcmp(cor_type, 'Spearman')
        mdl = fitlm(tiedrank(confounds), tiedrank(Y));
    else
        mdl = fitlm(confounds, Y);
    end
    Y = mdl.Residuals.Raw;
end

% Get permuted outcome
n_perm = cfg.perm.n_perm;
n_obs = length(Y);
perm_Y = Y(get_perm_orders(n_obs, n_perm));

% Run permutation analyses in blocks of permutations
t_perm = zeros(size(X,2), n_perm);
blocks = get_perm_blocks(n_perm, size(X,2));
for b = 1:numel(blocks)
    idx = blocks{b};
    disp(['Running permutation analyses: ' num2str(idx(1)) '-' num2str(idx(end))]);
    if isempty(confounds)
        r = corr(X, perm_Y(:,idx), 'type', cor_type);
        t_perm(:,idx) = r ./ sqrt((1-r.^2) ./ (n_obs-2));
    else
        r = partialcorr(X, perm_Y(:,idx), confounds, 'type', cor_type);
        t_perm(:,idx) = r .* sqrt((n_obs-2-size(confounds,2)) ./ (1-r.^2));
    end
end

% Get permutation results
model_results = get_permutation_results(model_results, t_perm, cfg);

% Save permutation results if indicated
save_perm_results(cfg, struct('t_perm', t_perm));

disp('Finished permutation analysis');

end
