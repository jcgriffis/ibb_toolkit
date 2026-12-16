function out = mask_stat_map(stat, keep, map_name)

% Values of a thresholded map: stat where keep is true, and 0 elsewhere; infinite values are capped
%
% Use this rather than stat .* keep. Statistics can be infinite (e.g., +/-Inf for Brunner-Munzel tests of
% groups that do not overlap), and Inf * 0 is NaN, so multiplying by the mask wrote NaN to thresholded
% maps for infinite statistics that did not pass the threshold.
%
% Values that do not pass, and NaN statistics, are 0. Values that pass are kept, except that +/-Inf is replaced by
% +/-(the largest finite absolute value of stat), computed over all of stat (not only the values that pass),
% so that thresholded maps contain neither NaN nor Inf. A warning is issued whenever this happens (the
% unthresholded map, written separately, keeps the infinite values). If stat has no non-zero finite value,
% infinite values that pass are set to 0, with a warning.
%
% Inputs:
%   stat     - vector of statistics (one per voxel/connection)
%   keep     - logical (or 0/1) vector with the same number of elements as stat; NaN counts as false
%   map_name - (optional) name of the map, used in the warning
% Output:
%   out      - same size and class as stat
%
% Joseph Griffis 2024

if nargin < 3 || isempty(map_name)
    map_name = 'thresholded map';
end
map_name = char(map_name);

if numel(keep) ~= numel(stat)
    error('mask_stat_map: stat and keep must have the same number of elements (%d vs. %d)', numel(stat), numel(keep));
end
keep = reshape(keep, size(stat));
keep(isnan(keep)) = 0;
keep = logical(keep) & ~isnan(stat); % undefined statistics never pass (thresholded maps contain no NaN)

out = zeros(size(stat), 'like', stat);
out(keep) = stat(keep);

% Replace infinite values that pass by the largest finite magnitude, keeping their sign
inf_pass = keep & isinf(stat);
if any(inf_pass(:))
    finite_stat = abs(stat(isfinite(stat)));
    if isempty(finite_stat)
        cap = 0;
    else
        cap = max(finite_stat);
    end
    out(inf_pass) = sign(stat(inf_pass)) .* cap;
    n_pos = nnz(inf_pass & stat > 0);
    n_neg = nnz(inf_pass & stat < 0);
    if cap > 0
        warning('ibb_toolkit:mask_stat_map:infiniteReplaced', ...
            ['%s: %d value(s) passing the threshold had infinite statistics (%d +Inf, %d -Inf; e.g., Brunner-Munzel ' ...
            'tests of groups that do not overlap). They were written as +/-%g, the largest finite absolute statistic ' ...
            'in the map, instead of +/-Inf. The unthresholded map keeps the infinite values.'], ...
            map_name, n_pos + n_neg, n_pos, n_neg, cap);
    else
        warning('ibb_toolkit:mask_stat_map:infiniteReplaced', ...
            ['%s: %d value(s) passing the threshold had infinite statistics (%d +Inf, %d -Inf), and the map has no ' ...
            'non-zero finite statistic to replace them with, so they were written as 0. The unthresholded map keeps ' ...
            'the infinite values.'], map_name, n_pos + n_neg, n_pos, n_neg);
    end
end

end
