function [model_results] = run_mass_univariate_corr(X, Y, cfg, model_results)

% Run mass-univariate correlation analyses
% Joseph Griffis 2024

% Run mass univariate correlations
if ~isfield(cfg, 'cor_type')
    cor_type = 'Pearson';
else
    cor_type = cfg.cor_type;
end
if isempty(cfg.confounds)
    disp('No confounds specified...running bivariate correlations')
    [model_results.coeff, model_results.coeff_pvals] = corr(X, Y, 'type', cor_type);
else
    disp('Confounds specified...running partial correlations')
    [model_results.coeff, model_results.coeff_pvals] = partialcorr(X, Y, cfg.confounds, 'type', cor_type);
end

% Correct voxel-level p-values if indicated
model_results.coeff_vfwe_pvals = correct_pvals(model_results.coeff_pvals, 'fwe');
model_results.coeff_vfdr_pvals = correct_pvals(model_results.coeff_pvals, 'fdr');

% Get t-statistics
if isempty(cfg.confounds)
    model_results.tstat = model_results.coeff ./ sqrt((1-model_results.coeff.^2) ./ (length(Y)-2));
else
    model_results.tstat = model_results.coeff .* sqrt((length(Y)-2-size(cfg.confounds,2)) ./ (1-model_results.coeff.^2));
end

if isempty(cfg.confounds)
    % Generate CPM model
    % Predictors whose correlation is undefined (NaN, e.g., a column that is constant after trimming) get a
    % weight of 0; otherwise a single NaN would make every summary score NaN and fitlm would fail
    model_results.obs_y = Y;
    cpm_weights = model_results.coeff;
    undefined = isnan(cpm_weights);
    if any(undefined)
        warning('ibb_toolkit:cpmUndefinedWeights', ['%d predictor(s) have undefined correlations (NaN) and were ' ...
            'given a weight of 0 in the CPM summary score.'], nnz(undefined));
        cpm_weights(undefined) = 0;
    end
    if all(undefined)
        warning('ibb_toolkit:cpmSkipped', 'No predictor has a defined correlation with the outcome; the CPM model was not fitted.');
    else
        cpm_train = X*cpm_weights;
        if numel(unique(Y)) > 2
            mdl = fitlm(cpm_train, Y);
        else
            mdl = fitlm(Y, cpm_train, 'CategoricalVars', 'x1');
        end
        model_results.cpm_mdl = mdl;
    end
end

end