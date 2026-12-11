function cfg = make_test_cfg(D, n_perm)

% Minimal cfg for calling the mass-univariate and permutation functions directly

cfg.permutation = 1;
cfg.parallel = 0;
cfg.fwe_thresh = 0.05;
cfg.confounds = D.confounds;
cfg.logreg.max_iter = 100;
cfg.vartype = 'equal';
cfg.model_spec = '';
cfg.perm.n_perm = n_perm;
cfg.perm.save_perm_results = 1; % the tests read the permutation statistics back from perm_results.mat
cfg.perm.coeff_cfwe = 0;
cfg.perm.coeff_p = 0;
cfg.perm.coeff_fwe = 0;
cfg.perm.coeff_fdr = 0;

end
