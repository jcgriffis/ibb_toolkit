function [X_trim, X_inc_ind, Y, cfg] = trim_input_data(cfg)
    
% Remove columns from predictor matrix with insufficient observations
% Joseph Griffis 2023

% Remove subjects with missing (NaN) or infinite outcome data. These used to be
% set to 0, which silently turned missing outcomes into real observations.
if isnumeric(cfg.Y)
    bad_y = any(isnan(cfg.Y),2) | any(isinf(cfg.Y),2);
else
    bad_y = false(size(cfg.Y,1),1); % non-numeric outcomes are checked in check_Y_data
end
if any(bad_y)
    warning([num2str(sum(bad_y)) ' subjects have NaN or Inf values in the response data; removing them from the analysis. Check data processing if not expected.']);
    keep = ~bad_y;
    cfg.X = cfg.X(keep,:);
    cfg.Y = cfg.Y(keep,:);
    fields_to_subset = {'confounds', 'strat_var', 'strat_groups', 'lvol', 'include_subs', 'include_inds', 'other_predictors'};
    for f = 1:numel(fields_to_subset)
        if isfield(cfg, fields_to_subset{f}) && ~isempty(cfg.(fields_to_subset{f}))
            val = cfg.(fields_to_subset{f});
            if isvector(val) && numel(val) == numel(keep)
                cfg.(fields_to_subset{f}) = val(keep);
            elseif size(val,1) == numel(keep)
                cfg.(fields_to_subset{f}) = val(keep,:);
            end
        end
    end

    % Pre-defined CV partitions (n_subjects x repeats x folds) must stay aligned with the remaining rows
    if isfield(cfg, 'cv') && isfield(cfg.cv, 'partitions')
        part_fields = {'train_set', 'test_set'};
        for f = 1:numel(part_fields)
            if isfield(cfg.cv.partitions, part_fields{f})
                part = cfg.cv.partitions.(part_fields{f});
                if size(part,1) ~= numel(keep)
                    error(['cfg.cv.partitions.' part_fields{f} ' has ' num2str(size(part,1)) ' rows but there are ' num2str(numel(keep)) ' subjects; cannot remove subjects with missing response data.']);
                end
                cfg.cv.partitions.(part_fields{f}) = part(keep,:,:);
            end
        end
    end

    % Base model CV predictions for stacked models (n_subjects x repeats) must also stay aligned with the remaining rows
    if isfield(cfg, 'cv') && isfield(cfg.cv, 'stack_preds')
        for k = 1:numel(cfg.cv.stack_preds)
            cfg.cv.stack_preds{k} = cfg.cv.stack_preds{k}(keep,:);
        end
    end
end

% Record which of the input subjects were removed for missing/infinite response data
cfg.nan_y_inds = bad_y;

if ~strcmp(cfg.model_spec, 'olsr')
    % Set any NaN or Inf data to 0
    xnan_check = sum(isnan(cfg.X(:)));
    xinf_check = sum(isinf(cfg.X(:)));
    if xnan_check > 0
       warning('NaN values present in predictor matrix, setting NaN values to zero and proceeding with analysis. Check data processing if not expected.');
       cfg.X(isnan(cfg.X))=0;
    end
    if xinf_check > 0
       warning('Inf values present in predictor matrix, setting Inf values to zero and proceeding with analysis. Check data processing if not expected.');
       cfg.X(isinf(cfg.X))=0;
    end

    % Trim predictor data based on min_obs and freq_thresh
    if cfg.trim_X == 1
        [X_trim, X_inc_ind] = trim_X_data(single(cfg.X), cfg.min_obs, cfg.freq_thresh); % get trimmed X_trim matrix and indices for retained cells
    else
        X_trim = single(cfg.X);
        X_inc_ind = 1:size(X_trim,2);
    end
    Y = cfg.Y; % final response variable
    
    % Remove raw input data from cfg to reduce memory load
    cfg = rmfield(cfg, 'X');
    cfg = rmfield(cfg, 'Y');
else
    % Don't change X since this could break the link between the predictor matrix and the pre-specified model terms
    X_trim = cfg.X;
    Y = cfg.Y;
    X_inc_ind = 1:1:(size(X_trim,2));

    % Remove raw input data from cfg to reduce memory load
    cfg = rmfield(cfg, 'X');
    cfg = rmfield(cfg, 'Y');
end
    
end
