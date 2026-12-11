function save_perm_results(cfg, results)

% Save permutation results to perm_results.mat (in the current directory) if indicated in cfg
% results is a struct whose fields are the variables to save (e.g., struct('t_perm', t_perm))
% Results are appended if perm_results.mat already exists
% Joseph Griffis 2024

if ~isfield(cfg, 'perm') || ~isfield(cfg.perm, 'save_perm_results') || cfg.perm.save_perm_results ~= 1
    return
end

if isfile('perm_results.mat')
    save('perm_results.mat', '-struct', 'results', '-append');
else
    save('perm_results.mat', '-struct', 'results', '-v7.3');
end

end
