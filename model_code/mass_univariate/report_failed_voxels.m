function report_failed_voxels(cfg, model_label, stage, failed, reasons, n_failed_fits, n_fits)

% Report voxels whose statistics were set to NaN because the model could not be estimated
%
% Nothing is written if no voxel failed. Otherwise a warning is shown and a section is appended to
% warning_failed_voxels.txt in the results folder (cfg.out_dir, or the current folder if cfg has no
% out_dir). fit_and_evaluate_model deletes an existing warning_failed_voxels.txt before a new analysis.
%
% Inputs:
%   cfg           - analysis cfg
%   model_label   - description of the model, e.g., 'munimnr (ordinal logistic regression, Wald statistics)'
%   stage         - 'observed' or 'permutation'
%   failed        - n_vox x 1 logical: voxels with a NaN statistic (observed), or voxels with a NaN statistic
%                   for at least one permutation (permutation)
%   reasons       - (optional) n_vox x 1 cell array of reasons for failed voxels ('' or empty if unknown)
%   n_failed_fits - (permutation only) number of failed permutation fits, out of n_fits
%
% Joseph Griffis 2024

failed = logical(failed(:));
n_failed = nnz(failed);
if n_failed == 0
    return
end
n_vox = numel(failed);
if nargin < 5
    reasons = {};
end

if isfield(cfg, 'out_dir') && ~isempty(cfg.out_dir)
    out_file = fullfile(cfg.out_dir, 'warning_failed_voxels.txt');
else
    out_file = fullfile(pwd, 'warning_failed_voxels.txt');
end
new_file = ~isfile(out_file);

pct = 100 * n_failed / n_vox;
switch stage
    case 'observed'
        summary = sprintf(['Observed data: the statistic could not be estimated for %d of %d voxels (%.2f%%), ' ...
            'which were set to NaN. Their statistics, p-values and coefficients are NaN in model_results and in ' ...
            'the unthresholded map, 0 in thresholded maps, and they are excluded from multiple-comparisons corrections.'], ...
            n_failed, n_vox, pct);
    case 'permutation'
        summary = sprintf(['Permutation testing: the statistic could not be estimated for at least one permutation ' ...
            'in %d of %d voxels (%.2f%%; %d of %d permutation fits). These permutation statistics were set to NaN ' ...
            'and are ignored when computing cFWE thresholds.'], n_failed, n_vox, pct, n_failed_fits, n_fits);
    otherwise
        error('stage must be ''observed'' or ''permutation''');
end
warning('ibb_toolkit:failedVoxels', '%s: %s See %s', model_label, summary, out_file);

fid = fopen(out_file, 'a');
if fid < 0
    warning('ibb_toolkit:failedVoxels', 'Could not write %s', out_file);
    return
end
closer = onCleanup(@() fclose(fid));

if new_file
    fprintf(fid, 'WARNING: some voxels were set to NaN\n');
    fprintf(fid, 'Voxel indices refer to the columns of the analysed data (after trimming).\n');
end
fprintf(fid, '\nModel: %s\n', model_label);
fprintf(fid, '%s\n', summary);

% Reasons, with the number of voxels for each
if ~isempty(reasons)
    r = reasons(failed);
    r(cellfun(@isempty, r)) = {'reason not recorded'};
    [u, ~, k] = unique(r);
    counts = accumarray(k(:), 1);
    fprintf(fid, 'Reasons (number of voxels):\n');
    for i = 1:numel(u)
        fprintf(fid, '  %d: %s\n', counts(i), u{i});
    end
end

fprintf(fid, 'Voxel indices: %s\n', strjoin(arrayfun(@num2str, find(failed)', 'UniformOutput', false), ', '));

end
