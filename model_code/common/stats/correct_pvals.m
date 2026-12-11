function p_corr = correct_pvals(pval, method)

% Multiple-comparisons correction that ignores undefined (NaN) p-values
%
% NaN p-values (e.g., voxels whose statistic could not be estimated because the predictor is
% collinear with the covariates) are excluded from the number of tests and are returned as NaN,
% so they neither inflate the correction for the remaining voxels nor propagate into it.
%
% method: 'fwe' - Holm-Bonferroni (bonf_holm)
%         'fdr' - Benjamini-Hochberg (mafdr with 'BHFDR')
% Output has the same size as pval.
% Joseph Griffis 2024

p_corr = NaN(size(pval));
ok = ~isnan(pval);
if ~any(ok(:))
    return
end

switch method
    case 'fwe'
        p_corr(ok) = bonf_holm(pval(ok));
    case 'fdr'
        p_corr(ok) = mafdr(pval(ok), 'BHFDR', true);
    otherwise
        error(['Unknown correction method: ' method]);
end

end
