function fit_opts = get_mass_uni_glm_opts(family, Y, cfg)

% Options used by fit_mass_uni_glm for logistic ('binomial') and ordinal logistic ('ordinal') models
% Joseph Griffis 2024

fit_opts.family = family;
switch family
    case 'binomial'
        fit_opts.options = statset('Display', 'off', 'MaxIter', cfg.logreg.max_iter);
        fit_opts.coef_idx = 2; % first predictor (after the intercept)
    case 'ordinal'
        fit_opts.use_fitmnr = exist('fitmnr', 'file') == 2; % fitmnr was introduced in R2023a (mnrfit is used otherwise)
        fit_opts.coef_idx = numel(unique(Y)); % first predictor (after the n_levels-1 intercepts)
end

end
