function [tstat, pval, coeff] = fit_mass_uni_glm(des, Y, fit_opts)

% Fit a single logistic or ordinal logistic model and return the statistics for the first predictor in des
% See get_mass_uni_glm_opts
% Joseph Griffis 2024

switch fit_opts.family
    case 'binomial'
        [B,~,stats] = glmfit(des, Y, 'binomial', 'Options', fit_opts.options);
        tstat = stats.t(fit_opts.coef_idx);
        pval = stats.p(fit_opts.coef_idx);
        coeff = B(fit_opts.coef_idx);
    case 'ordinal'
        if fit_opts.use_fitmnr
            mdl = fitmnr(des, Y, 'model', 'ordinal');
            tstat = mdl.Coefficients.tStat(fit_opts.coef_idx);
            pval = mdl.Coefficients.pValue(fit_opts.coef_idx);
            coeff = mdl.Coefficients.Value(fit_opts.coef_idx);
        else
            [B,~,stats] = mnrfit(des, Y, 'model', 'ordinal');
            tstat = stats.t(fit_opts.coef_idx);
            pval = stats.p(fit_opts.coef_idx);
            coeff = B(fit_opts.coef_idx);
        end
end

end
