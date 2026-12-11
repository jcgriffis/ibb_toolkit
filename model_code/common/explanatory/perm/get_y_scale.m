function y_scale = get_y_scale(model_results)

% Get the centering/scaling used to standardize Y (for use with unscale_y), or [] if Y was not standardized
% Joseph Griffis 2024

if isfield(model_results, 'Sy')
    y_scale = struct('Cy', model_results.Cy, 'Sy', model_results.Sy);
else
    y_scale = [];
end

end
