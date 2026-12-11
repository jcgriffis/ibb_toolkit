function s = get_thresh_str(thresh)

% Digits after the decimal point of a threshold, used in output file names
% (e.g., 0.05 -> '05', 0.001 -> '001', 1e-5 -> '00001')
% num2str is not used because it switches to exponent notation for small values (e.g., '1e-05')
% Joseph Griffis 2024

s = regexprep(sprintf('%.12f', thresh), '0+$', '');
s = s(find(s == '.', 1) + 1:end);
if isempty(s)
    error('Thresholds used in output file names must be between 0 and 1 (got %g)', thresh);
end

end
