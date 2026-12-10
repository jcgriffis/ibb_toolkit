function [X, b, conf_mu, conf_sigma] = regress_confounds_from_X(X, confounds)

% Regress confound variables out of each column of X
% Also returns the regression coefficients (b; [intercept; confounds] x columns of X) and the
% mean/SD used to z-score the confounds, so that the same adjustment can be applied to new data
% Joseph Griffis 2023

[conf_z, conf_mu, conf_sigma] = zscore(confounds);
des = [ones(size(X,1),1), conf_z];
b = zeros(size(des,2), size(X,2));
for i = 1:size(X,2)
    b(:,i) = regress(X(:,i), des);
    X(:,i) = X(:,i) - des*b(:,i); % residuals
end

end
