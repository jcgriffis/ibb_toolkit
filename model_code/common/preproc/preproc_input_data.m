function [X, X_inc_ind, Y, cfg, model_results] = preproc_input_data(cfg)

% This function trims input data to remove non-viable predictors, removes observations with missing data (if indicated), verifies that data are valid,
% generates frequency and lesion volume correlation maps (if indicated), applies DTLVC (if indicated), and defines stratification groups (if indicated).
% Joseph Griffis 2026

% Stacked models can use only base model CV predictions (cfg.cv.stack_preds) as predictors: if so, start from an
% empty (n_observations x 0) predictor matrix
has_stack_preds = isfield(cfg, 'cv') && isfield(cfg.cv, 'stack_preds') && ~isempty(cfg.cv.stack_preds);
if has_stack_preds && (~isfield(cfg, 'X') || isempty(cfg.X))
    cfg.X = zeros(size(cfg.cv.stack_preds{1}, 1), 0);
end

% Trim predictor data
disp(['Trimming data to retain columns with at least ' num2str(cfg.freq_thresh) ' observations greater than or equal to ' num2str(cfg.min_obs)]);
[X, X_inc_ind, Y, cfg] = trim_input_data(cfg);

% Remove subjects with no data after trimming and store data check results in results structure
if isfield(cfg, 'cv')
    if (~isfield(cfg.cv, 'stacked_model') || cfg.cv.stacked_model == 0) && ~has_stack_preds % keep rows aligned with cfg.cv.stack_preds
        [model_results.has_data, X, Y, cfg] = check_for_missing_data(X, Y, cfg);
    else
        model_results.has_data = ones(length(Y),1); % don't drop subjects to allow for model stacking
    end
else
    [model_results.has_data, X, Y, cfg] = check_for_missing_data(X, Y, cfg);
end

% Record whether the stratification variable is the outcome, before categorical outcomes are recoded to -1/1 by
% check_Y_data (used to describe the stratification in the methods text; see gen_methods_text)
if isfield(cfg, 'strat_var') && ~isempty(cfg.strat_var)
    cfg.strat_is_outcome = (isnumeric(cfg.strat_var) || islogical(cfg.strat_var)) && (isnumeric(Y) || islogical(Y)) ...
        && numel(cfg.strat_var) == numel(Y) && isequal(double(cfg.strat_var(:)), double(Y(:)));
end

% Make sure that Y is appropriate
Y = check_Y_data(X, Y, cfg);

% Get model dimensionality for OLSR
if strcmp(cfg.model_spec, 'olsr')
    % cfg.model_terms and cfg.categorical_X are optional (as in run_ols_modeling / run_ols_modeling_cv)
    fitlm_args = {};
    if isfield(cfg, 'model_terms') && ~isempty(cfg.model_terms)
        fitlm_args = [fitlm_args, {cfg.model_terms}];
    end
    if isfield(cfg, 'categorical_X') && ~isempty(cfg.categorical_X)
        fitlm_args = [fitlm_args, {"CategoricalVars", cfg.categorical_X}];
    end
    if has_stack_preds
        mdl = fitlm(add_stack_preds_to_X(X, cfg), Y, fitlm_args{:}); % CV models also include the base model predictions
    else
        mdl = fitlm(X, Y, fitlm_args{:});
    end
    cfg.mdl_dim = length(mdl.Coefficients.Estimate); clear mdl
end

% Get lesion frequency map
if cfg.gen_freq_map == 1 && ~isempty(X) % (X has no columns if a stacked model uses only base model predictions)
   get_freq_map(X, X_inc_ind, cfg);
end

% Write out lesion volume correlation map
if cfg.gen_lvol_map == 1 && ~isempty(X)
    get_lvol_map(X, X_inc_ind, cfg);
end

% Apply dTLVC to input data if indicated
if cfg.dtlvc == 1
    disp('Applying direct total lesion volume control...');
    X = apply_dtlvc(X);
end

% Stratify if indicated
if ~isempty(cfg.strat_var) && ~isfield(cfg, 'strat_groups')
    if cfg.cat_Y == 1 && isequal(cfg.strat_var, Y) % Generate dummy code for categorical outcomes if the grouping variable is the response
        cfg.strat_groups = categorical(cfg.strat_var); % just define stratification groups as a categorical data type version of stratification variable
    elseif ~iscategorical(cfg.strat_var) % if it's already categorical, just leave it as it is, otherwise get quaritle groups 
        cfg.strat_groups = get_quartile_groups(cfg.strat_var); % Get quartile groups for continuous outocmes
    elseif iscategorical(cfg.strat_var) 
        cfg.strat_groups = cfg.strat_var;
    end
elseif ~isempty(cfg.strat_var) && isfield(cfg, 'strat_groups')
    if isempty(cfg.strat_groups)
        if cfg.cat_Y == 1 && isequal(cfg.strat_var, Y) % Generate dummy code for categorical outcomes if the grouping variable is the response
            cfg.strat_groups = categorical(cfg.strat_var); % just define stratification groups as a categorical data type version of stratification variable
        elseif ~iscategorical(cfg.strat_var) % if it's already categorical, just leave it as it is, otherwise get quaritle groups 
            cfg.strat_groups = get_quartile_groups(cfg.strat_var); % Get quartile groups for continuous outocmes
        elseif iscategorical(cfg.strat_var) 
            cfg.strat_groups = cfg.strat_var;
        end
    end
end

end