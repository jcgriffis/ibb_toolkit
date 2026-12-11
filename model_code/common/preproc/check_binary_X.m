function check_binary_X(X, model_name)

% Models that define groups from the predictor values (X == 1 vs. X == 0) require a binary predictor
% matrix. Transformations such as direct total lesion volume control (dTLVC) or standardization of X
% make X non-binary, which would leave the groups (nearly) empty for every voxel.
% Joseph Griffis 2024

if any(X(:) ~= 0 & X(:) ~= 1)
    error(['%s groups observations by predictor values (X == 1 vs. X == 0), but X contains values other ' ...
        'than 0 and 1. Do not apply dTLVC or standardize X for this analysis.'], model_name);
end

end
