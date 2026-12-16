function labels = get_majority_labels(cv_results, rows)

% Combine the out-of-fold class labels (-1/1) of each subject across CV repeats by majority vote
%
% Ties (possible with an even number of repeats) are broken by the subject's average margin, i.e., its
% out-of-fold prediction score minus the score threshold of the fold it was tested in, averaged across
% repeats: label 1 if the average margin is >= 0, as for the labels within each fold. (mode() was used
% before, which breaks ties toward the smallest value, so every tie became -1.) If the scores or
% thresholds are not available, ties are labeled -1, as before, with a warning.
%
% Inputs:
%   cv_results - CV results with all.pred_y (n x repeats); pred_score (n x repeats x folds) and
%                opt_thresh (repeats x folds) are used to break ties
%   rows       - (optional) subjects to include (logical or indices); default all
% Output:
%   labels     - majority labels (-1/1) for the selected subjects (column vector)
%
% Joseph Griffis 2024

pred = cv_results.all.pred_y;
if nargin < 2 || isempty(rows)
    rows = true(size(pred,1), 1);
end
pred = pred(rows, :);

votes = sum(pred == 1, 2) - sum(pred == -1, 2);
labels = sign(votes);
ties = labels == 0;
if ~any(ties)
    return
end

margin = NaN(size(labels));
if isfield(cv_results, 'pred_score') && isfield(cv_results, 'opt_thresh') && ndims(cv_results.pred_score) <= 3
    thresh = reshape(cv_results.opt_thresh, [1, size(cv_results.opt_thresh)]);
    m = cv_results.pred_score - thresh; % NaN outside each subject's test fold
    m = m(rows, :, :);
    m = reshape(m, size(m,1), []);
    ok = ~isnan(m);
    m(~ok) = 0;
    margin = sum(m, 2) ./ sum(ok, 2); % NaN if no margin is available
end

labels(ties & margin >= 0) = 1;
labels(ties & margin < 0) = -1;
no_margin = ties & isnan(margin);
if any(no_margin)
    labels(no_margin) = -1;
    warning([num2str(nnz(no_margin)) ' subject(s) had tied out-of-fold labels across repeats and no prediction ' ...
        'scores/thresholds to break the tie; these were labeled -1.']);
end

end
