function pred_y = predict_new(model_results, X_new, conf_new)

% Get model predictions for new data
% X_new    - predictor matrix for new subjects (either the full, untrimmed predictor matrix or the
%            already-trimmed matrix with the same columns as the fitted model)
% conf_new - (optional) confound values for the new subjects, in the same column order as the
%            confounds used to fit the model. Required to reproduce the confound adjustment used
%            during model fitting (X residualization and/or Y residualization).
% Joseph Griffis 2024

if nargin < 3
    conf_new = [];
end

% Apply DTLVC if done for original model (using total lesion volume when the full matrix is provided)
% (if no columns were removed during trimming, the trimmed and full matrices are identical)
no_trimming = isequal(model_results.X_ind(:)', 1:size(X_new,2));
full_width = size(X_new,2) ~= length(model_results.X_ind) || no_trimming;
if model_results.cfg.dtlvc == 1
    if full_width
        lesion_vol = sum(X_new,2);
    else
        lesion_vol = [];
        warning('X_new has already been trimmed; dTLVC will use lesion volume within the retained columns only. Pass the untrimmed predictor matrix to use total lesion volume.');
    end
end

% Subset out included predictor indices from the new predictor matrix
if full_width
    X_new = X_new(:, model_results.X_ind);
end

if model_results.cfg.dtlvc == 1
    X_new = apply_dtlvc(X_new, lesion_vol);
end

% Check whether confound adjustments were used when fitting the model
uses_x_confounds = isfield(model_results, 'coeff_confound_x');
uses_y_confounds = model_results.cfg.cat_Y == 0 && isfield(model_results, 'coeff_confound');
if (uses_x_confounds || uses_y_confounds) && isempty(conf_new)
    warning(['The model was fit with confound regression, but no confounds were provided for the new data. ' ...
        'Predictions will not include the confound adjustment (continuous predictions are on the confound-residualized scale).']);
end

% Remove confound effects from X using the coefficients estimated on the training data
if uses_x_confounds && ~isempty(conf_new)
    conf_z = (conf_new - model_results.confound_mu) ./ model_results.confound_sigma;
    X_new = X_new - [ones(size(X_new,1),1), conf_z] * model_results.coeff_confound_x;
end

% Use predict function if not a PLS model
if ~strcmp(model_results.cfg.model_spec, 'plsr') && ~strcmp(model_results.cfg.model_spec, 'pls_da')
    
    % Load final model 
    load(fullfile(model_results.cfg.out_dir, 'model_results.mat'), 'mdl_final');

    % Center and scale predictors if needed
    if isfield(model_results, 'Cx')
        X_new = (X_new - model_results.Cx) ./ model_results.Sx;
        X_new(isnan(X_new)) = 0; % zero-variance columns (set to 0 during fitting)
    end        
    
    % Generate new predictions
    if model_results.cfg.cat_Y == 0
        pred_y = predict(mdl_final, X_new);
    else
        [pred_y.labels, pred_y.scores] = predict(mdl_final, X_new);
        pred_y.scores = pred_y.scores(:,2);
        pred_y.labels(:) = -1;
        pred_y.labels(pred_y.scores >= model_results.opt_score_thresh) = 1;
    end

% Otherwise, format the model and new data and apply the model to generate predictions
else
    
    % Center and scale predictors if needed
    if isfield(model_results, 'Cx')
        X_new = (X_new - model_results.Cx) ./ model_results.Sx;
        X_new(isnan(X_new)) = 0; % zero-variance columns (set to 0 during fitting)
    end        
    
    % Generate new predictions
    if model_results.cfg.cat_Y == 0
        pred_y = [ones(size(X_new,1), 1) X_new]*[model_results.beta_0, model_results.coeff']';
    else
        pred_y.scores = [ones(size(X_new,1), 1) X_new]*[model_results.beta_0, model_results.coeff']';        
        pred_y.labels = pred_y.scores;
        pred_y.labels(:) = -1;
        pred_y.labels(pred_y.scores >= model_results.opt_score_thresh) = 1;
    end
end

% Put continuous outcomes back on original scale if original model had standardized Y
if model_results.cfg.cat_Y == 0 && isfield(model_results, 'Cy')
    pred_y = (pred_y .* model_results.Sy) + model_results.Cy;
end

% Add back the confound-predicted part of Y if the model was fit to confound-residualized Y
if uses_y_confounds && ~isempty(conf_new)
    pred_y = pred_y + [ones(size(conf_new,1),1), conf_new] * model_results.coeff_confound;
end

end
