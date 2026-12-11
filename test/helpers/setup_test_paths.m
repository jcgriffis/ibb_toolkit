function setup_test_paths(testCase)

% Add the toolkit code and test helpers to the path, and run the test in a temporary working folder
% (permutation results are written to perm_results.mat in the current folder). All changes are undone
% when the test file finishes.

test_dir = fileparts(fileparts(mfilename('fullpath')));
repo_dir = fileparts(test_dir);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(repo_dir, 'model_code'), 'IncludingSubfolders', true));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(test_dir, 'helpers')));
testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);

% Convergence/rank warnings from the brute-force reference fits are expected for the degenerate voxels
testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture({ ...
    'stats:glmfit:IllConditioned', 'stats:glmfit:IterationLimit', 'stats:glmfit:PerfectSeparation', ...
    'stats:regress:RankDefDesignMat', 'MATLAB:rankDeficientMatrix', 'MATLAB:nearlySingularMatrix', ...
    'stats:mnrfit:IterOrEvalLimit'}));

end
