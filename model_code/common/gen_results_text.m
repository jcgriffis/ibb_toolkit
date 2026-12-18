function result_text = gen_results_text(model_results, cv_results)

% This function automatically generates a "template" Results section describing the modeling analysis that was run by the toolkit.
% cv_results - (optional) nested cross-validation results (as returned by run_nested_cv / perm_nested_cv). If omitted
%              or empty, they are loaded from cv_results.mat in cfg.out_dir if that file exists (it is only written
%              if cfg.cv.save_cv_results == 1); if no CV results are available, the cross-validation sentences are left out.
% Joseph Griffis, 2024

% Get cfg as separate structure for convenience
cfg = model_results.cfg;

% Cross-validation results
if nargin < 2
    cv_results = [];
end
if cfg.cross_validation == 1 && isempty(cv_results)
    cv_file = fullfile(cfg.out_dir, 'cv_results.mat');
    if isfile(cv_file)
        cv_results = load(cv_file, 'cv_results');
        cv_results = cv_results.cv_results;
    end
end
has_cv = cfg.cross_validation == 1 && ~isempty(cv_results);
has_cv_perm = has_cv && isfield(cfg.cv, 'permutation') && cfg.cv.permutation == 1 && isfield(cv_results, 'perm_pval');

result_text = [''];

switch cfg.model_spec 
    case {'plsr', 'ridge', 'lasso', 'rlinsvr', 'linsvr', 'kernsvr', 'rensemble'}
        if cfg.fit_explanatory_model == 1
            if cfg.bootstrap == 0
                result_text = ['The inferential model fit to the full dataset explained ' num2str(100*model_results.r2) '% of the variance in the outcome.'];    
            elseif cfg.bootstrap == 1 && cfg.boot.get_cis == 1
                result_text = ['The inferential model fit to the full dataset explained ' num2str(100*model_results.r2) '% of the variance in the outcome ',...
                    '(' num2str(100*(1-cfg.boot.ci_alpha_thresh_model)) '% CI: [' num2str(model_results.boot.r2_ci(1)) ', ' num2str(model_results.boot.r2_ci(2)) ']).'];   
            end
            if cfg.permutation == 1
                if model_results.perm.model_pval <= 0.05
                    result_text = [result_text, ' The permutation test indicated that the model fit better than expected given the permutation null distribution (p=' num2str(model_results.perm.model_pval) ').'];
                else
                    result_text = [result_text, ' The permutation test indicated that the model did not fit better than expected given the permutation null distribution (p=' num2str(model_results.perm.model_pval) ').'];
                end
            end
            if has_cv
                if  cv_results.all.corr_pval <= 0.05
                    result_text = [result_text, ' The cross-validation test indicated that predicted out-of-fold outcomes were significantly correlated with the observed outcomes across the full dataset (r=' num2str(cv_results.all.corr) ', p=' num2str(cv_results.all.corr_pval) '), supporting the interpretation of the inferential model.'];
                else
                    result_text = [result_text, ' The cross-validation test indicated that predicted out-of-fold outcomes were not significantly correlated with the observed outcomes across the full dataset (r=' num2str(cv_results.all.corr) ', p=' num2str(cv_results.all.corr_pval) ') and did not provide support for the interpretation of the inferential model.'];
                end
            end
        end
        if has_cv
            result_text = [result_text, ' Across all folds and repeats, the average cross-validation R-squared was ' num2str(mean(cv_results.r2_ss(:))) ' (SD=' num2str(std(cv_results.r2_ss(:))) ').'];
            if has_cv_perm && cv_results.perm_pval <= 0.05
                result_text = [result_text, ' Permutation testing on the full cross-validation procedure indicated that the average cross-validation loss (MSE) was lower than expected given the permutation null distribution (p=' num2str(cv_results.perm_pval) ').'];
            elseif has_cv_perm && cv_results.perm_pval > 0.05
                result_text = [result_text, ' Permutation testing on the full cross-validation procedure indicated that the average cross-validation loss (MSE) was not lower than expected given the permutation null distribution (p=' num2str(cv_results.perm_pval) ').'];
            end
        end
    case {'pls_da', 'logistic_ridge', 'logistic_lasso', 'rlinsvc', 'linsvc', 'kernsvc', 'censemble'}
        if cfg.fit_explanatory_model == 1
            if cfg.bootstrap == 0
                result_text = ['The inferential model fit to the full dataset achieved ' num2str(100*model_results.classrate(1)) '% classification accuracy for the group labeled -1, ',...
                    num2str(100*model_results.classrate(2)) '% accuracy for the group labeled 1, and ' num2str(100*model_results.classrate(3)) '% accuracy for the combined groups.',...
                    'The area under the ROC curve for the inferential model fit to the full dataset was ' num2str(model_results.roc_auc) '.'];    
            elseif cfg.bootstrap == 1 && cfg.boot.get_cis == 1
                result_text = ['The inferential model fit to the full dataset achieved ' num2str(100*model_results.classrate(1)) '% classification accuracy for the group labeled -1 ',...
                    '(' num2str(100*(1-cfg.boot.ci_alpha_thresh_model)) '% CI: [' num2str(model_results.boot.classrate_ci(1,1)) ', ' num2str(model_results.boot.classrate_ci(2,1)) ']), ',...
                    num2str(100*model_results.classrate(2)) '% accuracy for the group labeled 1 ',...
                    '(' num2str(100*(1-cfg.boot.ci_alpha_thresh_model)) '% CI: [' num2str(model_results.boot.classrate_ci(1,2)) ', ' num2str(model_results.boot.classrate_ci(2,2)) ']), ',...
                    'and ' num2str(100*model_results.classrate(3)) '% accuracy for the combined groups ',...
                    '(' num2str(100*(1-cfg.boot.ci_alpha_thresh_model)) '% CI: [' num2str(model_results.boot.classrate_ci(1,3)) ', ' num2str(model_results.boot.classrate_ci(2,3)) ']). ',...
                    'The area under the ROC curve for the inferential model fit to the full dataset was ' num2str(model_results.roc_auc) ' (' num2str(100*(1-cfg.boot.ci_alpha_thresh_model)) '% CI: [' num2str(model_results.boot.roc_auc_ci(1)) ', ' num2str(model_results.boot.roc_auc_ci(2)) ']).'];                 
            end                 
            if cfg.permutation == 1
                if model_results.perm.model_pval <= 0.05
                    result_text = [result_text, ' The permutation test indicated that the inferential model fit the full dataset better than expected given the permutation null distribution (p=' num2str(model_results.perm.model_pval) ').'];
                else
                    result_text = [result_text, ' The permutation test indicated that the inferential model did not fit the full dataset better than expected given the permutation null distribution (p=' num2str(model_results.perm.model_pval) ').'];
                end
            end
            if has_cv
                if  cv_results.all.fisher_pval <= 0.05
                    result_text = [result_text, ' The cross-validation test indicated that predicted out-of-fold outcomes were significantly associated with the observed outcomes (OR=' num2str(cv_results.all.fisher_stat.OddsRatio) ', p=' num2str(cv_results.all.fisher_pval) '), supporting the interpretation of the inferential model.'];
                else
                    result_text = [result_text, ' The cross-validation test indicated that predicted out-of-fold outcomes were not significantly correlated with the observed outcomes (OR=' num2str(cv_results.all.fisher_stat.OddsRatio) ', p=' num2str(cv_results.all.fisher_pval)  ') and did not support interpretation of the inferential model.'];
                end
            end
        end
        if has_cv
            cv_auc = cv_results.roc_auc(:); % per-fold AUCs
            if all(isnan(cv_auc)) % undefined for single-subject test sets (leave-one-out): use the AUC pooled within each repeat
                cv_auc = cv_results.avg.roc_auc(:);
            end
            cv_auc = cv_auc(~isnan(cv_auc)); % test sets with a single class have no AUC
            result_text = [result_text, ' Cross-validation was used to estimate out-of-sample prediction performance. Across all folds and repeats, the average cross-validation area under the ROC curve was ' num2str(mean(cv_auc)) ' (SD=' num2str(std(cv_auc)) ').'];
            if has_cv_perm && cv_results.perm_pval <= 0.05
                result_text = [result_text, ' Permutation testing on the full cross-validation procedure indicated that the average cross-validation area under the ROC curve was greater than expected given the permutation null distribution (p=' num2str(cv_results.perm_pval) ').'];
            elseif has_cv_perm && cv_results.perm_pval > 0.05
                result_text = [result_text, ' Permutation testing on the full cross-validation procedure indicated that the average cross-validation area under the ROC curve was not greater than expected given the permutation null distribution (p=' num2str(cv_results.perm_pval) ').'];
            end
        end 
    case {'municorr', 'bmunz', 'olsr', 'munilr', 'ttest', 'muniolsr', 'munimnr'}
        if isfield(model_results, 'perm')
            if isfield(model_results.perm, 'cfwe')
                crit_val = string(fieldnames(model_results.perm.cfwe));
                if strcmp(model_results.cfg.model_spec, 'bmunz')
                    model_results.tstat = model_results.coeff;
                end
                for i = 1:length(crit_val)
                    crit_i = model_results.perm.cfwe.(crit_val(i));
                    v_thresh = strsplit(crit_val(i), '_');
                    if ~isfinite(crit_i)
                        % No valid critical value (v exceeds the number of voxels with a finite statistic)
                        result_text = [result_text, 'For the continuous FWE analyses, the number of surviving voxels at each voxel count threshold (v) was evaluated. At a critical voxel threshold of v=' num2str(v_thresh{end}) ', no valid critical value could be obtained because v exceeds the number of voxels with a finite test statistic (not NaN or Inf) in at least one permutation, so no voxels were thresholded at this level. '];
                    else
                        % Count voxels in the tested direction, as in the thresholded maps (one-sided tests: bmunz with cfg.direction)
                        if isfield(model_results.perm, 'tail') && strcmp(model_results.perm.tail, 'right')
                            n_survive = nnz(model_results.tstat > crit_i);
                        elseif isfield(model_results.perm, 'tail') && strcmp(model_results.perm.tail, 'left')
                            n_survive = nnz(-model_results.tstat > crit_i);
                        else
                            n_survive = nnz(abs(model_results.tstat) > crit_i);
                        end
                        result_text = [result_text, 'For the continuous FWE analyses, the number of surviving voxels at each voxel count threshold (v) was evaluated. At a critical voxel threshold of v=' num2str(v_thresh{end}) ', ' num2str(n_survive) ' voxels survived thresholding. '];
                    end
                end
            end
        end                   
end