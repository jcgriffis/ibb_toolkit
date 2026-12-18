function to_optimize = refresh_ensemble_hp_ranges(to_optimize, fit_fcn, X, Y)

% Set data-dependent hyper-parameter search ranges of tree ensembles from the training data
%
% get_default_model_cfg creates cfg.hp_opt.to_optimize with hyperparameters(fit_fcn, [], [], 'tree'), before
% any data are loaded. The search ranges of MinLeafSize, MaxNumSplits and NumVariablesToSample depend on the
% number of observations/predictors, so without data they are computed for an empty data set (e.g., MinLeafSize
% would only be searched between 1 and 2). For these variables, a range that is still the one obtained without
% data is replaced by the range hyperparameters gives for the training data X, Y. Ranges set by the user (that
% differ from the no-data default) are kept, as is everything else (Optimize flags, other variables).
%
% to_optimize - cfg.hp_opt.to_optimize; returned unchanged unless it is an array of optimizableVariable objects
% fit_fcn     - 'fitrensemble' or 'fitcensemble'
% Joseph Griffis 2024

if isempty(to_optimize) || ~isa(to_optimize, 'optimizableVariable')
    return
end

data_dependent = {'MinLeafSize', 'MaxNumSplits', 'NumVariablesToSample'};
no_data = hyperparameters(fit_fcn, [], [], 'tree');
with_data = hyperparameters(fit_fcn, X, Y, 'tree');

for k = 1:numel(to_optimize)
    name = to_optimize(k).Name;
    if ~any(strcmp(name, data_dependent))
        continue
    end
    i_no_data = find(strcmp({no_data.Name}, name), 1);
    i_data = find(strcmp({with_data.Name}, name), 1);
    if isempty(i_no_data) || isempty(i_data)
        continue
    end
    if isequal(to_optimize(k).Range, no_data(i_no_data).Range)
        to_optimize(k).Range = with_data(i_data).Range;
    end
end

end
