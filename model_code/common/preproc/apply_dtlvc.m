function X = apply_dtlvc(X, lesion_vol)

% Transform X to have unit norm of 1 
% i.e., apply direct total lesion volume control
% see Zhang et al., 2014 (Human Brain Mapping)
% lesion_vol (optional): each subject's total lesion volume. If omitted, it is computed from X,
% which underestimates total volume if X has already been trimmed to a subset of voxels.
% Joseph Griffis 2023

if nargin < 2 || isempty(lesion_vol)
    lesion_vol = sum(X,2);
end

% Divide each subject's lesion by the square root of the sum of lesion volume
X = X ./ sqrt(lesion_vol(:));

% Remove any NaNs/Infs
X(isnan(X))=0;
X(isinf(X))=0;
    
end
