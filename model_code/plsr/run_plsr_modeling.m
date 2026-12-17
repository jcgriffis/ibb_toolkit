function model_results = run_plsr_modeling(X, Y, cfg, model_results)

% Run hyperparamter optimization and then fit model 
% Joseph Griffis 2024
if cfg.optimize_hyperparams == 1
    disp(cfg.hp_opt.cv_type);
end

%%%% run CV hyperparameter optimmization for number of PLS components
if cfg.optimize_hyperparams == 1
    switch cfg.hp_opt.cv_type
        case 'LOOCV' % Leave-one-out
            disp('Running LOOCV optimization for PLS components...');
            [model_results.opt_k, model_results.hp_opt_mse] = run_loocv_plsr(X, Y, cfg); % loo cv to identify opt_k for fixed effects and get out-of-sample prediction
            disp(['The optimal number of PLS components is ' num2str(model_results.opt_k) '. Fitting full model with optimal components.']);
        case {'KFold', 'Holdout'} % K-Fold or repeated hold-out
            if strcmp(cfg.hp_opt.cv_type, 'Holdout')
                disp('Running repeated hold-out optimization for PLS components');
            else
                disp('Running KFold optimization for PLS component');
                disp(['Number of folds: ' num2str(cfg.hp_opt.folds)]);
            end
            disp(['Number of repeated splits: ' num2str(cfg.hp_opt.repeats)]);
            [model_results.opt_k, model_results.hp_opt_mse] = run_kfold_plsr(X, Y, cfg); % k-fold cv to identify opt_k for fixed effects and get out-of-sample prediction
            disp(['The optimal number of PLS components is ' num2str(model_results.opt_k) '. Fitting full model with optimal components.']);
        otherwise
            error(['Unsupported hyper-parameter cross-validation type for PLS models: ' char(cfg.hp_opt.cv_type) '. Use ''KFold'', ''Holdout'', or ''LOOCV''.']);
    end
else
    if isfield(cfg, 'opt_k')
        model_results.opt_k = cfg.opt_k;
    else
        model_results.opt_k = 1;
    end
    disp(['Using pre-defined model dimensionality, k=' num2str(model_results.opt_k)]);
end
   
%%%%% Get fitted model with optimal hyperparameters
[model_results.XS, model_results.coeff, model_results.pred_y, ~, model_results.vip_score, ~] = fitplsrm(X, Y, model_results.opt_k);

% Fit new model if only using positive coeffs
if isfield(cfg, 'pos_only')
    betas = model_results.coeff;
    betas(betas < 0) = 0;
    yhat = [ones(length(Y), 1) X]*betas; % get fitted Y
    mdl = fitlm(yhat, Y);
    model_results.pred_y = predict(mdl, yhat);
    model_results.mdl2 = mdl;
end

% Put predictions and observations back in original units if needed
if isfield(model_results, 'Sy')
    model_results.pred_y = (model_results.pred_y .* model_results.Sy) + model_results.Cy;
    model_results.obs_y = (Y .* model_results.Sy) + model_results.Cy;
else
    model_results.obs_y = Y;
end

% Get performance metrics
model_results.r2 = get_model_r2(model_results.obs_y, model_results.pred_y);
model_results.mse = get_mse(model_results.obs_y, model_results.pred_y);
disp(['The full model explains ' num2str(100*model_results.r2) ' % of the variance in the response.']);

% Get betas
model_results.beta_0 = model_results.coeff(1);
model_results.coeff = model_results.coeff(2:end);

end

