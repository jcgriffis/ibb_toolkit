function [cv_results, perm_cv_results] = perm_nested_cv(X, Y, cfg_perm, cv_results)

% Runs permutation tests on nested CV results
%
% cv_results - (optional) results of the observed (unpermuted) nested CV, as returned by run_nested_cv. If
%              omitted or empty, they are loaded from cv_results.mat in cfg_perm.out_dir (which only exists if
%              cfg.cv.save_cv_results == 1).
% The permutation p-value is added to cv_results (cv_results.perm_pval), and saved to cv_results.mat if
% cfg.cv.save_cv_results == 1.
% Joseph Griffis 2024

% Observed CV results (checked before running the permutations, so that a missing file fails straight away)
if nargin < 4 || isempty(cv_results)
    cv_file = fullfile(cfg_perm.out_dir, 'cv_results.mat');
    if ~isfile(cv_file)
        error(['perm_nested_cv needs the observed cross-validation results: pass them as the 4th input ' ...
            '(cv_results = run_nested_cv(X, Y, cfg, 0)), or set cfg.cv.save_cv_results = 1 so that ' cv_file ...
            ' is written.']);
    end
    cv_results = load(cv_file, 'cv_results');
    cv_results = cv_results.cv_results;
end

% Define summary function
if strcmp(cfg_perm.cv.summary_type, 'mean')
    get_summary = @nanmean;
elseif strcmp(cfg_perm.cv.summary_type, 'median')
    get_summary = @nanmedian;
end

% Preallocate outputs
if cfg_perm.cat_Y == 0
    mse = zeros(cfg_perm.cv.n_perm,1);

elseif cfg_perm.cat_Y == 1
    roc_auc = zeros(cfg_perm.cv.n_perm,1);
end

% Run permutation analyses
for i = 1:cfg_perm.cv.n_perm

    % Run nested CV using this permutation
    temp_results = run_nested_cv(X, Y, cfg_perm, 1);

    % Get results
    if cfg_perm.cat_Y == 0
        mse(i,1) = get_summary(temp_results.avg.mse);
    elseif cfg_perm.cat_Y == 1
        roc_auc(i) = get_summary(temp_results.avg.roc_auc);
    end
end

% Compute p-values
if cfg_perm.cat_Y == 0
    mean_mse = get_summary(cv_results.avg.mse(:));
    cv_results.perm_pval = (numel(find(mse <= mean_mse))+1) ./ (cfg_perm.cv.n_perm+1);
    perm_cv_results.mse = mse;
elseif cfg_perm.cat_Y == 1
    mean_roc_auc = get_summary(cv_results.avg.roc_auc);
    cv_results.perm_pval = (numel(find(roc_auc >= mean_roc_auc))+1) ./ (cfg_perm.cv.n_perm+1);
    perm_cv_results.roc_auc = roc_auc;
end

% Save p values to CV results (only if the CV results are being saved)
if ~isfield(cfg_perm.cv, 'save_cv_results') || cfg_perm.cv.save_cv_results == 1
    cv_file = fullfile(cfg_perm.out_dir, 'cv_results.mat');
    if isfile(cv_file)
        save(cv_file, 'cv_results', '-append');
    else
        save(cv_file, 'cv_results', '-v7.3');
    end
end

% Save permutation results if indicated
if isfield(cfg_perm.cv, 'save_perm_cv_results') && cfg_perm.cv.save_perm_cv_results == 1
    perm_file = fullfile(cfg_perm.out_dir, 'perm_cv_results.mat');
    if ~isfile(perm_file)
        save(perm_file, 'perm_cv_results', '-v7.3');
    else
        save(perm_file, 'perm_cv_results', '-append');
    end
end

end
