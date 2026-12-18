function cfg = apply_proportional_costs(cfg, Y)

% Set misclassification costs proportional to class imbalance for categorical outcomes, if cfg.proportional_costs == 1
%
% The cost matrix rows/columns are ordered [1, -1] (S.ClassNames = [1, -1] in the model functions), so
% cfg.cost(1,2) is the cost of misclassifying the class labeled 1. With proportional costs, it is set to
% n(-1) / n(1), and the cost of misclassifying the class labeled -1 stays 1.
%
% Only the default (equal) costs set by get_default_model_cfg, [0, 1; 1, 0], are replaced. Costs that were changed
% from the default (e.g., cfg.cost set after calling get_default_model_cfg) are kept. To use equal costs, set
% cfg.proportional_costs = 0.
% Joseph Griffis 2024

if ~isfield(cfg, 'cat_Y') || cfg.cat_Y ~= 1 || ~isfield(cfg, 'proportional_costs') || ~isfield(cfg, 'cost') ...
        || cfg.proportional_costs ~= 1
    return
end

if isequal(cfg.cost, [0, 1; 1, 0])
    n_neg = nnz(Y == -1);
    n_pos = nnz(Y == 1);
    cfg.cost = [0, n_neg ./ n_pos; 1, 0];
else
    disp(['Using the misclassification costs in cfg.cost (' mat2str(cfg.cost) ') rather than costs proportional ' ...
        'to class imbalance, because they were changed from the default [0, 1; 1, 0].']);
end

end
