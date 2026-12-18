function tests = test_boot_results_saved
% boot_results.mat contains every bootstrap statistic (model fit and coefficients) whether or not parallel
% processing is used (parallel runs used to save only the first column, i.e., the model fit statistic)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_all_columns_saved(testCase)
n_boot = 20;
bootstat = rand(n_boot, 6); % [R-squared, 5 coefficients]
stat = rand(1, 6);
for parallel = [0, 1]
    if isfile('boot_results.mat')
        delete('boot_results.mat');
    end
    cfg = struct('cat_Y', 0, 'parallel', parallel);
    cfg.boot = struct('get_pvals', 0, 'get_cis', 0, 'save_boot_results', 1);
    get_boot_statistics([], [], stat, bootstat, [], struct(), cfg);
    saved = load('boot_results.mat', 'bootstat');
    verifyEqual(testCase, saved.bootstat, bootstat);
end
end
