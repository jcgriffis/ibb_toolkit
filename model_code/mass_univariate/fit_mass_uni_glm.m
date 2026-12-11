function [tstat, pval, coeff, fail_msg] = fit_mass_uni_glm(des, Y, fit_opts)

% Fit a single logistic or ordinal logistic model and return the statistics for the first predictor in des
% See get_mass_uni_glm_opts
%
% Ordinal models: if the model cannot be fitted (the design is rank deficient, e.g., the voxel is constant
% or collinear with the covariates, or fitmnr/mnrfit stops with an error), tstat, pval and coeff are NaN
% and fail_msg gives the reason (fail_msg is '' when the model was fitted), so that one voxel cannot stop
% the whole analysis. See report_failed_voxels.
% Joseph Griffis 2024

fail_msg = '';

switch fit_opts.family
    case 'binomial'
        [B,~,stats] = glmfit(des, Y, 'binomial', 'Options', fit_opts.options);
        tstat = stats.t(fit_opts.coef_idx);
        pval = stats.p(fit_opts.coef_idx);
        coeff = B(fit_opts.coef_idx);
    case 'ordinal'
        tstat = NaN;
        pval = NaN;
        coeff = NaN;
        % The cut-points act as intercepts, so the predictors must be linearly independent of a constant column
        if rank([ones(size(des,1),1), des]) < size(des,2) + 1
            fail_msg = 'design matrix is rank deficient (voxel constant or collinear with the covariates)';
            return
        end
        try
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
        catch err
            tstat = NaN;
            pval = NaN;
            coeff = NaN;
            fail_msg = ['model fit failed: ' err.message];
        end
end

end
