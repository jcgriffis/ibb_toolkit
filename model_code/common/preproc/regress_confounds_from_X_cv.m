function [X, b] = regress_confounds_from_X_cv(X, confounds)

% Regress confound variables (plus an intercept) out of each column of X
% Returns X residuals and the regression coefficients (b; [intercept; confounds] x columns of X)
% All columns of X are handled in a single least-squares solve (equivalent to calling regress per column)
% Joseph Griffis 2023

des = [ones(size(X,1),1), confounds];
b = des \ X;
X = X - des*b; % residuals

end
