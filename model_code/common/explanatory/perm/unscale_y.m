function [obs_y, pred_y] = unscale_y(obs_y, pred_y, y_scale)

% Return observed and predicted Y to their original scale if Y was standardized
% y_scale: struct with fields Cy and Sy (from model_results), or [] if Y was not standardized
% Joseph Griffis 2024

if ~isempty(y_scale)
    obs_y = (obs_y .* y_scale.Sy) + y_scale.Cy;
    pred_y = (pred_y .* y_scale.Sy) + y_scale.Cy;
end

end
