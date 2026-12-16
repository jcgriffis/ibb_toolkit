function out = mask_stat_map(stat, keep)

% Values of a thresholded map: stat where keep is true, and 0 elsewhere
%
% Use this rather than stat .* keep. Statistics can be infinite (e.g., +/-Inf for Brunner-Munzel tests of
% groups that do not overlap), and Inf * 0 is NaN, so multiplying by the mask wrote NaN to thresholded
% maps for infinite statistics that did not pass the threshold. Values that pass are kept as they are
% (including +/-Inf); values that do not pass are 0.
%
% Inputs:
%   stat - vector of statistics (one per voxel/connection)
%   keep - logical (or 0/1) vector with the same number of elements as stat; NaN counts as false
% Output:
%   out  - same size and class as stat
%
% Joseph Griffis 2024

if numel(keep) ~= numel(stat)
    error('mask_stat_map: stat and keep must have the same number of elements (%d vs. %d)', numel(stat), numel(keep));
end
keep = reshape(keep, size(stat));
keep(isnan(keep)) = 0;
keep = logical(keep);

out = zeros(size(stat), 'like', stat);
out(keep) = stat(keep);

end
