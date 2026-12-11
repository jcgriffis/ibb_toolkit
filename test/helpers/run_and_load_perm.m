function stat = run_and_load_perm(run_fun, var_name)

% Run a permutation function (run_fun, a function handle with no inputs) that saves its permutation
% statistics to perm_results.mat, and return the saved variable var_name

if isfile('perm_results.mat')
    delete('perm_results.mat');
end
run_fun();
S = load('perm_results.mat', var_name);
stat = S.(var_name);
delete('perm_results.mat');

end
