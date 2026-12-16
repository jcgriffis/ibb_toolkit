function model_results = run_bootstrap_plsda(X, Y, cfg, model_results)

% Run bootstrap analysis for PLS-DA
% Uses the same code path as fit_explanatory_model (run_bootstrap_models), which returns X and Y to their
% original scale, re-applies standardization within each resample, and passes all of the required
% arguments to run_boot_plsda (this function used to call run_boot_plsda without the standardization
% arguments, which stopped with "'standardize' undefined")
% Joseph Griffis 2024

model_results = run_bootstrap_models(X, Y, cfg, model_results);

end
