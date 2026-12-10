function cv_results = preallocate_cv_results(row_x, col_x, cfg)

% Preallocate relevant fields to store CV results
% Joseph Griffis 2024

disp('Preallocating CV results')

% CV Outputs
if strcmp(cfg.cv.cv_type, 'LOOCV')
    cfg.cv.folds = row_x;
    cfg.cv.repeats = 1;
elseif strcmp(cfg.cv.cv_type, 'Holdout')
    cfg.cv.folds = 1; % one train/test split per repeat
end
cv_results.train_set = zeros(row_x, cfg.cv.repeats, cfg.cv.folds);
cv_results.test_set = zeros(row_x, cfg.cv.repeats, cfg.cv.folds);

% Model specific outputs
% (NaN-initialized so that a value that is never filled cannot be mistaken for a real estimate)
switch cfg.model_spec
    
    case {'plsr', 'pls_da'}
    
        % PLS-specific model outputs
        cv_results.beta_0 = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.vip = NaN(col_x, cfg.cv.repeats, cfg.cv.folds);
        cv_results.optk = NaN(cfg.cv.repeats, cfg.cv.folds);

    case {'ridge', 'lasso', 'rlinsvr', 'logistic_ridge', 'logistic_lasso', 'rlinsvc'} 
        
        % RegLM-specific model outputs
        cv_results.beta_0 = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.lambda = NaN(cfg.cv.repeats, cfg.cv.folds);

    case {'linsvr', 'kernsvr'}
        
        % SVR-specific outputs
        cv_results.C = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.epsilon = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.gamma = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.alpha = NaN(cfg.cv.repeats, cfg.cv.folds);

    case {'linsvc', 'kernsvc'}

        % SVC-specific outputs
        cv_results.C = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.gamma = NaN(cfg.cv.repeats, cfg.cv.folds);
        cv_results.alpha = NaN(cfg.cv.repeats, cfg.cv.folds);  

    case {'censemble', 'rensemble'}

        % Ensemble specific outputs
        cv_results.method = cell(cfg.cv.repeats, cfg.cv.folds);
        cv_results.n_learn = NaN(cfg.cv.repeats, cfg.cv.folds);

end
   
% Confound regression outputs
if isfield(cfg, 'confounds') && ~isempty(cfg.confounds) % Confound regression
    cv_results.avg.r2_confound = zeros(cfg.cv.repeats, 1);
    cv_results.r2_confound = NaN(cfg.cv.repeats, cfg.cv.folds);
    cv_results.coeff_confound = NaN(size(cfg.confounds,2)+1,cfg.cv.repeats, cfg.cv.folds);
end

% Coefficients for other models are indexed differently due to interactions in OLSR
if ~strcmp(cfg.model_spec, 'olsr')
    cv_results.avg.coeff = zeros(col_x, cfg.cv.repeats).*NaN;
    cv_results.coeff = NaN(col_x, cfg.cv.repeats, cfg.cv.folds);
else
        if isfield(cfg, 'mdl_dim')
            cv_results.coeff = zeros(cfg.mdl_dim, cfg.cv.repeats, cfg.cv.folds).*NaN;
            cv_results.avg.coeff = zeros(cfg.mdl_dim, cfg.cv.repeats).*NaN;
        else
            cv_results.coeff = zeros(col_x, cfg.cv.repeats, cfg.cv.folds).*NaN;
            cv_results.avg.coeff = zeros(col_x, cfg.cv.repeats).*NaN;
        end     
end

% Common outputs
cv_results.all.pred_y = zeros(row_x, cfg.cv.repeats).*NaN;
cv_results.all.obs_y = zeros(row_x, cfg.cv.repeats).*NaN;
cv_results.pred_y = zeros(row_x, cfg.cv.repeats, cfg.cv.folds).*NaN;
cv_results.obs_y = zeros(row_x, cfg.cv.repeats, cfg.cv.folds).*NaN;
if cfg.cat_Y == 1
    cv_results.all.pred_score = zeros(row_x, cfg.cv.repeats).*NaN;    
    cv_results.pred_score = zeros(row_x, cfg.cv.repeats, cfg.cv.folds).*NaN;
end

% Outputs for continuous outcomes
if cfg.cat_Y == 0
    
    % Results for full sample (collapsed across folds)
    cv_results.avg.explained = zeros(cfg.cv.repeats, 1);
    cv_results.avg.r2_ss = zeros(cfg.cv.repeats, 1);
    cv_results.avg.mse = zeros(cfg.cv.repeats, 1);
    cv_results.avg.corr = zeros(cfg.cv.repeats, 1);

    % Fold-level results
    % (NaN-initialized so that any fold that is not filled does not bias the summaries)
    cv_results.explained = NaN(cfg.cv.repeats, cfg.cv.folds);
    cv_results.r2_ss = NaN(cfg.cv.repeats, cfg.cv.folds);
    cv_results.mse = NaN(cfg.cv.repeats, cfg.cv.folds);
    cv_results.corr = NaN(cfg.cv.repeats, cfg.cv.folds);

else

    % Results for full sample (collapsed across folds)    
    cv_results.avg.classrate = zeros(cfg.cv.repeats, 3);
    cv_results.avg.roc_auc = zeros(cfg.cv.repeats, 1);

    % Fold-level results  
    cv_results.classrate = NaN(cfg.cv.repeats, cfg.cv.folds, 3);
    cv_results.roc_auc = NaN(cfg.cv.repeats, cfg.cv.folds);   
    cv_results.opt_thresh = NaN(cfg.cv.repeats, cfg.cv.folds);

end