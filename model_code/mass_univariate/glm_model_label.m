function label = glm_model_label(family, fit_opts)

% Description of a mass-univariate logistic/ordinal logistic model, used in warnings and in
% warning_failed_voxels.txt (see report_failed_voxels)
% Joseph Griffis 2024

switch family
    case 'binomial'
        label = 'munilr (logistic regression';
    case 'ordinal'
        label = 'munimnr (ordinal logistic regression';
    otherwise
        label = [family ' (GLM'];
end
label = [label ', ' fit_opts.stat ' statistics)'];

end
