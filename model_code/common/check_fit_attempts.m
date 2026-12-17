function n_attempts = check_fit_attempts(n_attempts, description, max_attempts)

% Count one attempt in a "refit until the result is valid" loop, and stop with an error once max_attempts
% fits have been tried without a valid result.
%
% Some model fits are repeated until they give a valid result (e.g., SVM fits with a NaN bias, or
% hyper-parameter cross-validation with NaN losses). When the fit is deterministic (e.g., fixed
% hyper-parameters and kernel scale, or leave-one-out partitions), every refit gives the same invalid
% result, and the loop would never end. Call this at the start of each pass through the loop:
%
%   max_attempts = get_max_fit_attempts(cfg); % cfg.max_fit_attempts, or 10
%   n_attempts = 0;
%   while <result not valid>
%       n_attempts = check_fit_attempts(n_attempts, 'The SVR fit (NaN bias)', max_attempts);
%       <fit>
%   end
%
% Inputs:
%   n_attempts   - number of attempts made so far
%   description  - what was fitted and why it is invalid (used in the error message)
%   max_attempts - (optional) maximum number of attempts (default 10, also if empty). Callers pass
%                  cfg.max_fit_attempts (see get_max_fit_attempts); Inf retries without limit
% Output:
%   n_attempts   - updated number of attempts
%
% Joseph Griffis 2024

if nargin < 3 || isempty(max_attempts)
    max_attempts = 10;
end

if n_attempts >= max_attempts
    error('ibb_toolkit:fitAttemptsExhausted', ['%s did not give a valid result in %d attempts. Refitting cannot help ' ...
        'when the fit is deterministic (e.g., fixed hyper-parameters and kernel scale, or leave-one-out partitions), ' ...
        'so the analysis was stopped rather than retrying forever. Check the data (e.g., constant predictors or ' ...
        'outcome, or very small groups) and the hyper-parameters.'], description, max_attempts);
end
n_attempts = n_attempts + 1;

end
