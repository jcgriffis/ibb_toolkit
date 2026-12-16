function cfg = get_and_format_table_data(beh_table, id_col, beh_col, pred_cols, cfg, registry_flag)

if nargin < 6
    registry_flag = 0;
end

% Load behavioral csv file
if ~istable(beh_table)
    if ~contains(beh_table, '.xls')
        beh_table = readtable(beh_table, 'NumHeaderLines', 0, 'Delimiter', ',');
    else
        beh_table = readtable(beh_table);
    end
end

% Get study IDs
sub_ids = beh_table.(id_col);

if registry_flag == 1
    % Zero-pad numeric IDs to 4 digits (e.g., 5 -> '0005', 42 -> '0042', 100 -> '0100'); IDs >= 1000 are unchanged
    my_sub_ids = compose("%04d", sub_ids(:));
else 
    my_sub_ids = sub_ids;
end
sub_ids = string(my_sub_ids); % convert from char to string

% Get IDs that have behavioral data
beh_data = beh_table.(beh_col);
has_data = ~isnan(beh_data);
beh_data = beh_data(has_data);
sub_ids = sub_ids(has_data);

% Get predictor data
% (cellstr so that a single name given as a char vector, e.g. 'age', is one column rather than one per letter)
pred_cols = cellstr(pred_cols);
pred_data = zeros(height(beh_table), numel(pred_cols));
for i = 1:numel(pred_cols)
    pred_data(:,i) = beh_table.(pred_cols{i});
end

% Define outputs
cfg.X = pred_data(has_data,:);
cfg.X_names = pred_cols;
cfg.Y = beh_data;
cfg.include_subs = sub_ids;
cfg.include_inds = find(has_data); % rows of beh_table (as for the other data import functions)

end
    
