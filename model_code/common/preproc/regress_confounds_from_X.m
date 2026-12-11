function [X, b, conf_mu, conf_sigma] = regress_confounds_from_X(X, confounds)

% Regress confound variables out of each column of X
% Also returns the regression coefficients (b; [intercept; confounds] x columns of X) and the
% mean/SD used to z-score the confounds, so that the same adjustment can be applied to new data
% All columns of X are regressed in a single least-squares solve (equivalent to calling regress per column)
% Joseph Griffis 2023

[conf_z, conf_mu, conf_sigma] = zscore(confounds);
[X, b] = regress_confounds_from_X_cv(X, conf_z);

end
