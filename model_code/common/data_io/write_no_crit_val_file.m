function write_no_crit_val_file(out_name, crit_name, fwe_alpha, unit_name)

% Write a text file in place of a cFWE-thresholded map when no valid critical value was obtained
%
% out_name  - name the thresholded map would have had (any .nii/.nii.gz/.edge extension is replaced by .txt)
% crit_name - field name of the critical value in model_results.perm.cfwe (e.g., 'crit_val_1000')
% fwe_alpha - FWE threshold used for the cFWE procedure (cfg.fwe_thresh)
% unit_name - (optional) what the statistics are computed for: 'voxels' (default) or 'connections'
%
% A critical value is undefined when v exceeds the number of voxels (or connections) with a finite
% (not NaN or Inf) test statistic in at least one permutation; thresholding with it would pass every voxel.
% (Non-finite permutation statistics are ignored by get_wholebrain_cfwe_thresh.)
% Joseph Griffis 2024

if nargin < 4 || isempty(unit_name)
    unit_name = 'voxels';
end

v = regexprep(crit_name, '^crit_val_', '');
out_name = [regexprep(out_name, '(\.nii(\.gz)?|\.edge)$', '', 'ignorecase') '.txt'];

fid = fopen(out_name, 'w');
if fid < 0
    error(['Unable to write ' out_name]);
end
closer = onCleanup(@() fclose(fid));
fprintf(fid, 'No valid cFWE critical value was obtained for v = %s (FWE threshold = %s).\n\n', v, num2str(fwe_alpha));
fprintf(fid, ['The critical value for v = %s is the %s percentile of the v-th largest permutation statistic. ' ...
    'It is undefined because at least one permutation had fewer than %s %s with a finite test statistic ' ...
    '(statistics that are NaN or Inf are ignored; for example, v may exceed the number of %s analyzed).\n\n'], ...
    v, [num2str(100*(1-fwe_alpha)) 'th'], v, unit_name, unit_name);
fprintf(fid, 'No thresholded map was written for this v threshold.\n');

disp(['No valid cFWE critical value for v = ' v '; wrote ' out_name ' instead of a thresholded map']);

end
