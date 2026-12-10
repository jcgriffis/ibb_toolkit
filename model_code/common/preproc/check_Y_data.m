function Y = check_Y_data(X, Y, cfg)

% Check to make sure that Y data are appropriate given the selected modeling strategy
% Joseph Griffis 2024

if cfg.cat_Y == 1
    if numel(unique(Y)) > 2
        error('More than 2 categories in categorical outcome. Multiple category outcomes not currently supported. Please check the data and try again.');
    end
    if isnumeric(Y) || islogical(Y)
        Y = double(Y);
        % Recode from the original values so that the two recodings cannot collide
        % (e.g., Y = [-3, -1] would otherwise collapse into a single group)
        lo = min(Y);
        hi = max(Y);
        if lo ~= -1 || hi ~= 1
            disp('Recoding group with minimum value to -1 and group with maximum value to 1');
            temp_Y = Y;
            temp_Y(Y == lo) = -1;
            temp_Y(Y == hi) = 1;
            Y = temp_Y;
            clear temp_Y
        end
    elseif iscategorical(Y) || isstring(Y) || ischar(Y)
        warning('Categorical outcome not coded as -1 and 1; trying to recode. Check data to ensure correctness.')
        unique_vals = unique(Y);
        if numel(unique_vals)==2
            temp_Y = zeros(length(Y),1);
            temp_Y(Y==unique_vals(1))=-1;
            temp_Y(Y==unique_vals(2))=1;
            Y = temp_Y; 
            clear temp_Y;
        else
            error('More than 2 categories in categorical outcome. Multiple category outcomes not currently supported. Please check the data and try again.');
        end
    else
        error('Categorical outcome specified, but data are not properly formatted. Please code groups as -1 and 1 and try again.');
    end
elseif cfg.cat_Y == 0
    if isnumeric(Y)
        unique_vals_Y = unique(Y);
        if length(unique_vals_Y) == 2
            if ~contains(cfg.model_spec, {'municorr', 'bmunz', 'ttest'})
                error('Modeling approach assumes continuous outcome variable, but outcome variable only has two values. Check data and use classification approach if necessary.');
            else
                warning('Y data appear categorical. Proceeding with analysis, but make sure that the data are correct');
            end                
        end
        clear unique_vals_Y
    else
        error('Continuous modeling approach selected, but outcome data are not numeric. Please check data and try again');
    end
end
