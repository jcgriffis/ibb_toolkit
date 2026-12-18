function [model_results] = fit_and_evaluate_model(cfg)

% Depending on user-defined parameters in the input cfg file, this function can:
% - preprocess input data to remove missing observations and columns with insufficient data
% - generate a lesion frequency map
% - apply direct total lesion volume control to a lesion predictor matrix
% - stratify samples based on a pre-defined stratification variable
% - tune, fit, and evaluate out-of-sample performance for any of the following models through nested cross-validation:
%       - partial least squares regression/classification
%       - ridge, lasso, or linear support vector regression/classification
%       - kernel support vector regression/classification 
% - tune, fit, and evaluate in-sample explanatory power of any of the above models through cross-validation and bootstrapping/permutation tests
% - run mass univariate analyses
% - identify models and predictors with significant predictors through bootstrapping (e.g., see Griffis et al., 2019, Cell Reports; Kohoutova et al., 2020, Nature Protocols).
% - identify significant models and predictors with permutation testing 

% Joseph Griffis, 2023

%%%%%%% Inputs %%%%%%%%
% cfg - structure containing analysis parameters and input data (see documentation)

%%%%%% Outputs %%%%%%%%
% model_results - structure containing relevant results and parameters for fixed effect model and bootstrap analyses
% cv_results - structure containing relevant results for nested CV analyses

% Analyses that define groups from the predictor values (X == 1 vs. X == 0) cannot be combined with dTLVC,
% which makes X non-binary. Checked here, before any existing results are deleted, so that the analysis stops
% straight away whichever interface set up cfg (run_modeling_gui.m or the App Designer file run_modeling_gui.mlapp)
if isfield(cfg, 'dtlvc') && cfg.dtlvc == 1
    if strcmp(cfg.model_spec, 'bmunz')
        error(['Direct total lesion volume control (dTLVC) cannot be used with Brunner-Munzel tests, which group ' ...
            'observations by lesion status (X == 1 vs. X == 0). Set cfg.dtlvc = 0 (untick "Apply dTLVC" in the GUI).']);
    elseif strcmp(cfg.model_spec, 'ttest') && isfield(cfg, 'group_var') && strcmp(cfg.group_var, 'X')
        error(['Direct total lesion volume control (dTLVC) cannot be used with t-tests grouped on X, which group ' ...
            'observations by lesion status (X == 1 vs. X == 0). Set cfg.dtlvc = 0 (untick "Apply dTLVC" in the GUI).']);
    elseif strcmp(cfg.model_spec, 'prop_sub')
        error(['Direct total lesion volume control (dTLVC) cannot be used with proportional subtraction analyses, which ' ...
            'compute the proportion of observations with X == 1 in each group. Set cfg.dtlvc = 0.']);
    end
end

% Bootstrap and jack-knife analyses are only implemented for the multivariate models listed in get_resampling_fun,
% and permutation tests are not implemented for ensembles or OLS regression. Checked here, before any work, rather
% than failing after cross-validation and model fitting (or silently skipping the permutation tests)
check_resampling_support(cfg);

% Create output directory if needed
if ~isfolder(cfg.out_dir)
    mkdir(cfg.out_dir);
end
cd(cfg.out_dir);

% Delete existing results if present in output directory and analysis that generated them is being repeated
if isfile('model_results.mat') && cfg.fit_explanatory_model == 1
    delete('model_results.mat');
end
if isfile('cv_results.mat') && cfg.cross_validation == 1
    delete('cv_results.mat');
end
if isfile('perm_results.mat') && cfg.fit_explanatory_model == 1 && cfg.permutation == 1
    delete('perm_results.mat');
end
if isfile('boot_results.mat') && cfg.fit_explanatory_model == 1 && cfg.bootstrap == 1
    delete('boot_results.mat');
end
if isfile('warning_failed_voxels.txt') && cfg.fit_explanatory_model == 1
    delete('warning_failed_voxels.txt'); % written again (by report_failed_voxels) only if voxels fail in this analysis
end
if isfile('perm_cv_results.mat') && cfg.cross_validation==1 && cfg.cv.permutation == 1
    delete('perm_cv_results.mat');
end

% Start timer
tic;

% Reduce predictor data and check for missing data
if isfield(cfg, 'X')
    n_x_cols = size(cfg.X, 2); % number of columns in the original predictor matrix (before trimming)
else
    n_x_cols = 0;
end
[X, X_inc_ind, Y, cfg, model_results] = preproc_input_data(cfg);

%  Set RNG seed and save
rng(cfg.rng_seed, 'twister'); % rng seed
rng_seed = {cfg.rng_seed, 'twister'};

% If categorical outcome, and default proportional cost option is set, set misclassification costs proportional to class imbalance
if cfg.cat_Y == 1
    if isfield(cfg, 'proportional_costs') && isfield(cfg, 'cost')
        if cfg.proportional_costs == 1
           n_neg = numel(find(Y==-1));
           n_pos = numel(find(Y==1));
           cfg.cost = [0, n_neg./n_pos; 1, 0];
        end
    end
end

% Run cross-validation if indicated
if cfg.cross_validation == 1

    % Set holdout proportions if relevant
    if strcmp(cfg.cv.cv_type, 'Holdout')
        if ~isfield(cfg.cv, 'holdout') || isempty(cfg.cv.holdout)
            cfg.cv.holdout = 0.2;
            warning('cfg.cv.holdout not specified; using a 20% test set for each outer holdout split.');
        end
        if cfg.cv.holdout <= 0 || cfg.cv.holdout >= 1
            error('cfg.cv.holdout must be a proportion between 0 and 1 (e.g., 0.2 for a 20% test set).');
        end
        cfg.cv.folds = 1; % one train/test split per repeat
    elseif strcmp(cfg.cv.cv_type, 'LOOCV')
        % Leave-one-out partitions are identical on every repeat, and the CV results are preallocated for a
        % single repeat (preallocate_cv_results). Extra repeats would only duplicate the work, and they grow
        % the result arrays with zeros (not NaN), which corrupts the out-of-fold predictions summarized
        % across folds. So LOOCV always uses one repeat.
        if ~isfield(cfg.cv, 'repeats') || isempty(cfg.cv.repeats) || cfg.cv.repeats ~= 1
            if isfield(cfg.cv, 'repeats') && ~isempty(cfg.cv.repeats) && cfg.cv.repeats > 1
                warning(['cfg.cv.repeats = ' num2str(cfg.cv.repeats) ' ignored for LOOCV (leave-one-out ' ...
                    'partitions are the same on every repeat); using 1 repeat.']);
            end
            cfg.cv.repeats = 1;
        end
    end
    
    % Run cross validation for appropriate model types
    if ~contains(cfg.model_spec, {'municorr', 'munilr', 'muniolsr', 'bmunz', 'ttest', 'prop_sub', 'munimnr'})
            run_nested_cv(X, Y, cfg, 0);
        if cfg.cv.permutation == 1
            perm_nested_cv(X, Y, cfg);
        end
    else
        warning('Nested CV not supported for mass univariate analysis; skipping to full sample analysis');
    end
end

% Fit explanatory model to full sample (with bootstrapping/permutation testing if indicated)
if cfg.fit_explanatory_model == 1
    % For stacked models, add the base model CV predictions (summarized across repeats) to X as predictors
    if isfield(cfg, 'cv') && isfield(cfg.cv, 'stack_preds') && ~isempty(cfg.cv.stack_preds)
        X = add_stack_preds_to_X(X, cfg);
        X_inc_ind = [X_inc_ind(:)', n_x_cols + (1:numel(cfg.cv.stack_preds))]; % stack columns follow the original X columns
    end
    if ~isempty(cfg.confounds)
        if isfield(cfg, 'confound_opt') && strcmp(cfg.confound_opt, 'regress_both')
            if ~contains(cfg.model_spec, {'muniolsr', 'munimnr', 'municorr'})
                [model_results, X_resid, Y_resid] = fit_explanatory_model(X,Y,model_results,cfg);
                model_results.X_resid = X_resid;
                model_results.Y_resid = Y_resid;
                clear X_resid Y_resid
            else
                [model_results, ~, ~] = fit_explanatory_model(X,Y,model_results,cfg);
            end
        elseif cfg.cat_Y == 0
                [model_results, ~, Y_resid] = fit_explanatory_model(X,Y,model_results,cfg);
                model_results.Y_resid = Y_resid; 
                clear Y_resid
        elseif cfg.cat_Y == 1
                if ~contains(cfg.model_spec, {'munilr', 'prop_sub', 'municorr'})            
                    [model_results, X_resid, ~] = fit_explanatory_model(X,Y,model_results,cfg);
                    model_results.X_resid = X_resid; 
                    clear X_resid
                else
                    [model_results, ~, ~] = fit_explanatory_model(X,Y,model_results,cfg);
                end                
        end
    else
        [model_results, ~, ~] = fit_explanatory_model(X, Y, model_results, cfg);
    end
end

disp('Finished running modeling analysis');
time_to_run = toc;
disp(['Time to to complete:' num2str(round(time_to_run,1) / 60) ' minutes']);

%%%% Store other relevant results in results structure 
model_results.runtime = round(time_to_run,1) / 60;
model_results.X = X; % trimmed predictor matrix
model_results.X_ind = X_inc_ind'; % indices of included cells (i.e. to map back to original predictor matrix)
model_results.rng_seed = rng_seed; % rng seed (for reproducibility)
model_results.cfg = cfg; % append cfg file for reproducibility
if ~isfield(model_results, 'obs_y')
    model_results.obs_y = Y;
end
model_results.methods_text = gen_methods_text(model_results); % summary methods paragraph
model_results.results_text = gen_results_text(model_results); % summary results paragraph

% Save results
cd(cfg.out_dir);

% Write out boilerplate methods and results descriptions
writelines(model_results.methods_text, 'methods_summary.txt');
writelines(model_results.results_text, 'results_summary.txt');

% Save full model results
if cfg.save_model_results == 1
    if isfile('model_results.mat')  
        save('model_results.mat', 'model_results', '-append');     
    else
        save('model_results.mat', 'model_results', '-v7.3');
    end
end

end

function check_resampling_support(cfg)
% Stop with an error if bootstrap, jack-knife or permutation testing is requested for a model that does not support it
if ~isfield(cfg, 'fit_explanatory_model') || cfg.fit_explanatory_model ~= 1
    return
end
model = char(cfg.model_spec);
resampling_models = {'plsr', 'pls_da', 'ridge', 'lasso', 'rlinsvr', 'logistic_ridge', 'logistic_lasso', 'rlinsvc', ...
    'linsvr', 'kernsvr', 'linsvc', 'kernsvc'}; % see get_resampling_fun
no_perm_models = {'rensemble', 'censemble', 'olsr'}; % no permutation test in fit_explanatory_model
unsupported = {};
if isfield(cfg, 'bootstrap') && cfg.bootstrap == 1 && ~any(strcmp(model, resampling_models))
    unsupported{end+1} = 'bootstrap (cfg.bootstrap = 0; untick "Run Bootstraps" in the GUI)';
end
if isfield(cfg, 'jackknife') && cfg.jackknife == 1 && ~any(strcmp(model, resampling_models))
    unsupported{end+1} = 'jack-knife (cfg.jackknife = 0)';
end
if isfield(cfg, 'permutation') && cfg.permutation == 1 && any(strcmp(model, no_perm_models))
    unsupported{end+1} = 'permutation testing (cfg.permutation = 0; untick "Run Permutations" in the GUI)';
end
if ~isempty(unsupported)
    error('ibb_toolkit:unsupportedResampling', ['The following analyses are not available for model_spec = ''%s'': %s. ' ...
        'Turn them off and run the analysis again.'], model, strjoin(unsupported, ', '));
end
end
