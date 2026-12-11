function n_workers = get_parfor_workers(cfg)

% Maximum number of workers to pass to parfor, i.e. parfor (i = 1:n, n_workers)
% n_workers = 0 makes parfor run serially on the client (identical to a for-loop), which avoids
% having to maintain separate (duplicated) parallel and serial versions of each loop
% Joseph Griffis 2024

if isfield(cfg, 'parallel') && cfg.parallel == 1
    n_workers = Inf;
else
    n_workers = 0;
end

end
