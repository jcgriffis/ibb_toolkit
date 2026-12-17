function max_attempts = get_max_fit_attempts(cfg)

% Maximum number of attempts for model fits that are repeated until the result is valid (see check_fit_attempts):
% cfg.max_fit_attempts if set (by get_default_model_cfg / get_default_stack_cfg for SVM and regularized linear
% models), otherwise 10. Use Inf to retry without limit (the behaviour before the limit was added).
% Joseph Griffis 2024

max_attempts = 10;
if isfield(cfg, 'max_fit_attempts') && ~isempty(cfg.max_fit_attempts)
    max_attempts = cfg.max_fit_attempts;
    if ~(isnumeric(max_attempts) && isscalar(max_attempts) && max_attempts >= 1 && ...
            (isinf(max_attempts) || max_attempts == round(max_attempts)))
        error('cfg.max_fit_attempts must be a positive integer (or Inf to retry without limit).');
    end
end

end
