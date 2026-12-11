function model_results = get_permutation_coefficient_pvalues(model_results, field, perm_stat, fwe_thresh, n_perm, tail)

% Apply whole-brain cFWE thresholding for v=[1,10,50,100,500,1000] (Mirman et al., 2018 - Neuropsychologia)
% Joseph Griffis 2024

if nargin < 6 || isempty(tail)
    tail = 'both';
end

disp('Permutation tests complete, computing whole-brain continuous FWE p-value thresholds...');
v_list = [1, 10, 50, 100, 500, 1000];
crit_vals = get_wholebrain_cfwe_thresh(perm_stat, fwe_thresh, v_list, n_perm, tail); % sorts the permutation matrix only once
for i = 1:numel(v_list)
    model_results.perm.(field).(['crit_val_' num2str(v_list(i))]) = crit_vals(i);
end

end
