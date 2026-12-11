function fit_opts = get_mass_uni_glm_opts(family, Y, cfg)

% Options used by fit_mass_uni_glm for logistic ('binomial') and ordinal logistic ('ordinal') models
%
% fit_opts.stat - test statistic, from cfg.glm_stat:
%   'wald'  (default) - Wald t-statistic of the voxel (or interaction) coefficient, from fitting the full
%                       model for every voxel (and every permutation)
%   'score' - score (Rao) statistic, computed from the null (nuisance-only) model for all voxels and
%             permutations at once (see get_glm_score_null and glm_score_stat)
% fit_opts.sign - +1, or -1 for ordinal models: mnrfit/fitmnr model logit P(Y <= j) = alpha_j + x*b, so
%   a positive coefficient means LOWER outcome levels; statistics are multiplied by fit_opts.sign so that
%   positive values mean higher outcome levels, as for the other models
% Joseph Griffis 2024

fit_opts.family = family;
fit_opts.stat = 'wald';
if isfield(cfg, 'glm_stat') && ~isempty(cfg.glm_stat)
    fit_opts.stat = lower(char(cfg.glm_stat));
end
if ~any(strcmp(fit_opts.stat, {'wald', 'score'}))
    error('cfg.glm_stat must be ''wald'' or ''score''');
end

switch family
    case 'binomial'
        max_iter = 100;
        if isfield(cfg, 'logreg') && isfield(cfg.logreg, 'max_iter')
            max_iter = cfg.logreg.max_iter;
        end
        fit_opts.options = statset('Display', 'off', 'MaxIter', max_iter);
        fit_opts.coef_idx = 2; % first predictor (after the intercept)
        fit_opts.sign = 1;
    case 'ordinal'
        fit_opts.use_fitmnr = exist('fitmnr', 'file') == 2; % fitmnr was introduced in R2023a (mnrfit is used otherwise)
        fit_opts.coef_idx = numel(unique(Y)); % first predictor (after the n_levels-1 intercepts)
        fit_opts.sign = -1;
end

end
