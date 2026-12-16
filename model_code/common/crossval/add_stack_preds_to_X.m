function X = add_stack_preds_to_X(X, cfg)

% Append one full-sample predictor per set of "base" model cross-validation predictions in cfg.cv.stack_preds
% (each cell is n_observations x n_repeats, as used by run_pre_partitioned_cv) to the predictor matrix X.
% Predictions are summarized across repeats for each base model:
%   - class labels (all non-missing values are -1 or 1): majority vote across repeats (get_majority_labels)
%   - anything else (continuous predictions or scores): mean across repeats
% X can be empty (no predictors other than the base model predictions), in which case the output contains only
% the summarized base model predictions.
% Joseph Griffis 2026

stack_preds = cfg.cv.stack_preds;
n_obs = size(stack_preds{1}, 1);
if isempty(X)
    X = zeros(n_obs, 0, 'single');
end

X_stack = zeros(n_obs, numel(stack_preds));
for k = 1:numel(stack_preds)
    preds = double(stack_preds{k});
    vals = preds(~isnan(preds));
    if ~isempty(vals) && all(vals == -1 | vals == 1)
        X_stack(:,k) = get_majority_labels(struct('all', struct('pred_y', preds))); % majority vote across repeats
    else
        X_stack(:,k) = mean(preds, 2, 'omitnan'); % mean across repeats
    end
end

X = [X, X_stack];

end
