function [cfg, x_train, x_test, y_train, y_test] = rescale_dataset(cfg, x_train, x_test, y_train, y_test)

% Standardization method
if ~isfield(cfg, 'standardize_method')
    cfg.standardize_method = 'zscore';
    cfg.standardize_type = 'std';
end

% Standardize X (standardize = 1 or 3)
if cfg.standardize == 1 || cfg.standardize == 3
    miss_col = std(x_train,1)==0;
    [x_train, cfg.Cx, cfg.Sx] = normalize(x_train, cfg.standardize_method, cfg.standardize_type);
    x_train(:,miss_col)=0; % Since normalize will cause columns to become NaN if they are all 0
    x_test = normalize(x_test, 'center', cfg.Cx, 'scale', cfg.Sx);
    x_test(:,miss_col)=0; % Since normalize will cause columns to become NaN if they have SD = 0 in train set
end

% Standardize Y (standardize = 2 or 3)
if cfg.standardize == 2 || cfg.standardize == 3
    if cfg.cat_Y == 1
        cfg.standardize = cfg.standardize - 2; % 2 -> 0 (no standardization), 3 -> 1 (X only)
        disp(['Unable to standardize categorical Y, setting standardize flag to ' num2str(cfg.standardize)]);
    else
        [y_train, cfg.Cy, cfg.Sy] = normalize(y_train, cfg.standardize_method, cfg.standardize_type);
        y_test = normalize(y_test, 'center', cfg.Cy, 'scale', cfg.Sy);
    end
end

end
