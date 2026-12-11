function model_results = run_bootstrap_models(X, Y, cfg, model_results)

% Run bootstrap analysis to get t-statistics and p-values
% Joseph Griffis 2024

% Set parallel options
if cfg.parallel == 1
    options = statset('UseParallel', true); % parallel processing
else
    options = statset('UseParallel', false); % no parallel processing
end

% Return X/Y to original scale, set standardization defaults, and get the model-specific bootstrap function
[bootfun, X, Y, cfg] = get_resampling_fun(X, Y, cfg, model_results);

% Weight observations by stratification groups if applicable
if isfield(cfg, 'strat_groups') && isfield(cfg.boot, 'weighted')

    if cfg.boot.weighted == 1

        % Get bootstrap weights
        strat_groups = unique(cfg.strat_groups);
        w = zeros(size(cfg.strat_groups));
    
        for i = 1:length(strat_groups)
    
            p = numel(cfg.strat_groups(cfg.strat_groups==strat_groups(i)))./numel(cfg.strat_groups); % prevalence of group
            w1 = (1./length(cfg.strat_groups)) ./ p; % weights for group
            w(cfg.strat_groups==strat_groups(i)) = w1./length(strat_groups); % divide by N so weights sum to 1 
    
        end
        
    else

        % Default weighting
        w = ones(length(Y),1)./length(Y);        
        
    end

else

    % Default weighting
    w = ones(length(Y),1)./length(Y);

end

% Run bootstrap analyses
if cfg.parallel == 1
    % Bootstrap distribution
    bootstat = tall(bootstrp(cfg.boot.n_boot,bootfun,X,Y,'Options',options, 'weights', w));    

    % Observed statistics
    stat = tall(bootfun(X,Y)');
else
    % Bootstrap distribution    
    bootstat = bootstrp(cfg.boot.n_boot,bootfun,X,Y,'Options',options, 'weights', w);    

    % Observed statistics
    stat = bootfun(X,Y)';  
end

% Get bootstrapped p-values/CIs/etc.
model_results = get_boot_statistics(X, Y, stat, bootstat, bootfun, model_results, cfg);

end