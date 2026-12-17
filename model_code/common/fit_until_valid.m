function mdl = fit_until_valid(fit_fun, is_valid, what, max_tries)

% Refit a model until it is valid, with a limit on the number of attempts
%
% Some fits occasionally return an unusable result (e.g., fitrsvm/fitcsvm with a NaN bias, or kfoldLoss
% with NaN losses). Refitting can help when the fit involves randomness (Bayesian optimization, random
% re-partitioning, KernelScale 'auto'), but a deterministic fit (e.g., an SVM with fixed hyper-parameters)
% gives the same result every time, so an unbounded retry loop would never end. This function refits at
% most max_tries times and then stops with an error that names the fit.
%
% Inputs:
%   fit_fun   - function handle with no inputs that fits the model and returns it
%   is_valid  - function handle that returns true if the fitted model can be used
%   what      - description of the fit, used in the error message (e.g., 'SVR permutation fit')
%   max_tries - (optional) maximum number of attempts (default 10)
% Output:
%   mdl       - the first valid fitted model
%
% Joseph Griffis 2024

if nargin < 4 || isempty(max_tries)
    max_tries = 10;
end

for k = 1:max_tries
    mdl = fit_fun();
    if is_valid(mdl)
        return
    end
end

error('ibb_toolkit:fitFailed', ['%s did not return a valid model in %d attempts (e.g., NaN bias or NaN ' ...
    'cross-validation loss). Check the data (e.g., constant or nearly constant outcome in the training data) ' ...
    'and the hyper-parameters.'], what, max_tries);

end
