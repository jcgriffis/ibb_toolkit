function output = get_hp_opts(cfg, N)

% Hyperparameter Optimization Options
% Joseph Griffis 2024

% Cross-validation Settings
if cfg.hp_opt.bayes_opt == 0
    switch cfg.hp_opt.cv_type
        case 'Holdout'
            if ~isempty(cfg.strat_var)
                disp(['Running ' num2str(cfg.hp_opt.repeats) ' repeats of ' num2str(cfg.hp_opt.holdout .* 100) '% hold-out optimization for model hyperparameters']);                
                if isfield(cfg, 'train_set')
                    c = cvpartition(cfg.strat_groups(cfg.train_set==1), 'Holdout', cfg.hp_opt.holdout);
                else
                    c = cvpartition(cfg.strat_groups, 'Holdout', cfg.hp_opt.holdout);
                end
            else
                disp(['Running ' num2str(cfg.hp_opt.repeats) ' repeats of ' num2str(cfg.hp_opt.holdout .* 100) '% hold-out optimization for model hyperparameters']);                
                c = cvpartition(N, 'Holdout', cfg.hp_opt.holdout);
            end
        case 'KFold' 
            if ~isempty(cfg.strat_var) 
                disp(['Running ' num2str(cfg.hp_opt.repeats) ' repeats of '  num2str(cfg.hp_opt.folds) '-fold optimization for model hyperparameters']);
                if isfield(cfg, 'train_set')
                    c = cvpartition(cfg.strat_groups(cfg.train_set==1), 'KFold', cfg.hp_opt.folds);
                else
                    c = cvpartition(cfg.strat_groups, 'KFold', cfg.hp_opt.folds);
                end
            else
                disp(['Running ' num2str(cfg.hp_opt.repeats) ' repeats of '  num2str(cfg.hp_opt.folds) '-fold optimization for model hyperparameters']);
                c = cvpartition(N, 'KFold', cfg.hp_opt.folds);
            end
        case 'LOOCV'
            disp('Running leave-one-out optimization for model hyperparameters');            
            c = cvpartition(N, 'LeaveOut');
    end
    output = c;
else
    % Parallel processing
    if cfg.parallel == 1
        hp_opt.UseParallel=true;
    else
        hp_opt.UseParallel=false;
    end
    
    % Defaults for CLI/Plot output
    hp_opt.Verbose=0;
    hp_opt.ShowPlots=false;

    % Number of objective function evaluations and repartitioning (MATLAB defaults if not set in cfg)
    if ~isfield(cfg.hp_opt, 'opt_iter') || isempty(cfg.hp_opt.opt_iter)
        cfg.hp_opt.opt_iter = 30;
    end
    if ~isfield(cfg.hp_opt, 'repartition') || isempty(cfg.hp_opt.repartition)
        cfg.hp_opt.repartition = false;
    end
    
    % Cross-validation Settings
    % With a stratification variable, KFold and Holdout partitions are stratified (as for bayes_opt = 0) and passed
    % to the optimizer as a cvpartition object. The optimizer then uses this single partition for all objective
    % evaluations (cfg.hp_opt.repartition is not used), rather than new unstratified partitions
    stratify = ~isempty(cfg.strat_var) && any(strcmp(cfg.hp_opt.cv_type, {'KFold', 'Holdout'}));
    if stratify
        if isfield(cfg, 'train_set') && ~isempty(cfg.train_set) % nested CV: training set of the outer fold
            strat_groups = cfg.strat_groups(cfg.train_set==1);
        else
            strat_groups = cfg.strat_groups;
        end
    end
    switch cfg.hp_opt.cv_type
        case 'Holdout'
            disp('Running Holdout optimization for model hyperparameters');
            disp(['Holdout percentage: ' num2str(cfg.hp_opt.holdout .* 100)]);
            disp(['Number of optimization iterations: ' num2str(cfg.hp_opt.opt_iter)]);   
            hp_opt.MaxObjectiveEvaluations=cfg.hp_opt.opt_iter;
            if stratify
                disp('Using a single stratified holdout partition for all iterations');
                hp_opt.CVPartition = cvpartition(strat_groups, 'Holdout', cfg.hp_opt.holdout, 'Stratify', true);
            else
                hp_opt.Holdout=cfg.hp_opt.holdout;
                if cfg.hp_opt.repartition == true
                    disp('Repartitioning at each iteration');
                end
                hp_opt.Repartition=cfg.hp_opt.repartition;
            end
        case 'KFold' 
            disp('Running KFold optimization for model hyperparameters');
            disp(['Number of folds: ' num2str(cfg.hp_opt.folds)]);
            disp(['Number of optimization iterations: ' num2str(cfg.hp_opt.opt_iter)]);   
            if stratify
                disp('Using a single stratified KFold partition for all iterations');
                hp_opt.CVPartition = cvpartition(strat_groups, 'KFold', cfg.hp_opt.folds, 'Stratify', true);
            else
                if cfg.hp_opt.repartition == true
                    disp('Repartitioning at each iteration');
                end
                hp_opt.Kfold=cfg.hp_opt.folds;
                hp_opt.Repartition=cfg.hp_opt.repartition;
            end
            hp_opt.MaxObjectiveEvaluations=cfg.hp_opt.opt_iter;
        case 'LOOCV'
            disp('Running leave-one-out optimization for model hyperparameters');
            disp(['Number of optimization iterations: ' num2str(cfg.hp_opt.opt_iter)]);               
            c = cvpartition(N, 'LeaveOut');
            hp_opt.CVPartition=c;
            hp_opt.MaxObjectiveEvaluations=cfg.hp_opt.opt_iter;            
    end
    
    % Acquisition function name
    if isfield(cfg.hp_opt, 'acq_func_name')
       hp_opt.AcquisitionFunctionName=cfg.hp_opt.acq_func_name;
    end
    output = hp_opt;
end
end
