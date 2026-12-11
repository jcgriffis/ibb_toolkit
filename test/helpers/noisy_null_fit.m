function [perf, beta] = noisy_null_fit(perm_Y, n_beta)

% Stand-in for a null model fit whose result depends on the global random number stream
% (as with SGD-based solvers), used to check reproducibility of run_model_permutations

perf = mean(perm_Y(1:3)) + rand;
if nargout > 1
    beta = randn(n_beta, 1);
end

end
