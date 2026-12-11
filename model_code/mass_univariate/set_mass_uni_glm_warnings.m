function set_mass_uni_glm_warnings()

% Silence convergence/conditioning warnings from mass-univariate GLM fits
% (called inside parfor loops so that the warnings are also disabled on parallel workers)
% Joseph Griffis 2024

warning('off', 'stats:glmfit:IllConditioned');
warning('off', 'stats:glmfit:IterationLimit');
warning('off', 'MATLAB:nearlySingularMatrix');
warning('off', 'stats:mnrfit:IterOrEvalLimit');

end
