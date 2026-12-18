function auc = get_test_auc(labels, scores)

% Area under the ROC curve of out-of-sample prediction scores (positive class labeled 1, negative class -1)
% Returns NaN if the labels do not include both classes (e.g., the single-subject test sets of leave-one-out
% cross-validation, or a small test fold that contains only one class), for which the AUC is undefined.
% Joseph Griffis 2024

labels = labels(:);
scores = scores(:);
if ~(any(labels == 1) && any(labels == -1))
    auc = NaN;
    return
end
roc_obj = rocmetrics(labels, scores, 1);
auc = roc_obj.AUC;

end
