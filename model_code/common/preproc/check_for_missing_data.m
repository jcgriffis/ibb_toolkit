function [has_data, X_trim, Y, cfg] = check_for_missing_data(X_trim, Y, cfg)

% Checks predictor matrix for missing data after trimming, and removes any 
% subjects with no predictor data remaining after trimming
% Joseph Griffis 2023

% Check to see if any subjects have no viable lesion data after trimming X
has_data = nansum(abs(X_trim), 2) > 0;

% Remove any subjects without viable lesion data from X and Y
if ~isempty(has_data(has_data==0))
    disp([num2str(numel(has_data(has_data==0))) ' subjects have no predictor data after trimming...removing from analysis']);
    
    % Remove subjects with no predictor observations from X and Y
    X_trim = X_trim(has_data~=0,:);
    Y = Y(has_data~=0);
    
    % If there is a stratification variable, remove them from it too
    if isfield(cfg, 'strat_var') && ~isempty(cfg.strat_var)
        cfg.strat_var = cfg.strat_var(has_data);
    end
    if isfield(cfg, 'strat_groups') && ~isempty(cfg.strat_groups)
        cfg.strat_groups = cfg.strat_groups(has_data);
    end
   
    % If confound variables are included, remove subjects from them too
    if isfield(cfg, 'confounds') && ~isempty(cfg.confounds)
        cfg.confounds = cfg.confounds(has_data,:);
    end
    
    % Same for lesion volume
    if isfield(cfg, 'lvol') && ~isempty(cfg.lvol)
        cfg.lvol = cfg.lvol(has_data,:);
    end

    % Pre-defined CV partitions (n_subjects x repeats x folds) must stay aligned with the remaining rows
    % (as in trim_input_data, which does the same for subjects with missing outcome data)
    if isfield(cfg, 'cv') && isfield(cfg.cv, 'partitions')
        part_fields = {'train_set', 'test_set'};
        for f = 1:numel(part_fields)
            if isfield(cfg.cv.partitions, part_fields{f})
                part = cfg.cv.partitions.(part_fields{f});
                if size(part,1) ~= numel(has_data)
                    error(['cfg.cv.partitions.' part_fields{f} ' has ' num2str(size(part,1)) ' rows but there are ' num2str(numel(has_data)) ' subjects; cannot remove subjects with no predictor data.']);
                end
                cfg.cv.partitions.(part_fields{f}) = part(has_data,:,:);
            end
        end
        if isfield(cfg.cv.partitions, 'test_set') && any(reshape(sum(cfg.cv.partitions.test_set, 1) == 0, [], 1))
            warning('After removing subjects with no predictor data, at least one pre-defined test set is empty.');
        end
    end

    % Same for included subjects
    % (only if defined; cfg may be built without the data import functions)
    if isfield(cfg, 'include_subs') && ~isempty(cfg.include_subs)
        cfg.include_subs = cfg.include_subs(has_data);
    end
    if isfield(cfg, 'include_inds') && ~isempty(cfg.include_inds)
        cfg.include_inds = cfg.include_inds(has_data);
    end
    
else
    disp(['All subjects still have predictor data after trimming, proceding with analysis for all subjects (N=' num2str(size(X_trim,1))]);
end

end