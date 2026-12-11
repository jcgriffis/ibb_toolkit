% Run all toolkit tests and display a summary
%
% Usage (from any folder):  run(fullfile('<path to ibb_toolkit>', 'test', 'run_all_tests.m'))
% or, from the ibb_toolkit folder:  results = runtests('test');
%
% Tests that need an optional toolbox or MATLAB release (fitmnr, Parallel Computing Toolbox) are
% reported as "Incomplete" (skipped) rather than failed when it is not available.

test_dir = fileparts(mfilename('fullpath'));
results = runtests(test_dir);
disp(table(results));
fprintf('\n%d passed, %d failed, %d skipped\n', sum([results.Passed]), sum([results.Failed]), sum([results.Incomplete]));
