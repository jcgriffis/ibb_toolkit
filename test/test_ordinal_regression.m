function tests = test_ordinal_regression
% Checks the ordinal logistic regression settings used for munimnr:
%   - fitmnr accepts the 'model' name-value argument used in fit_mass_uni_glm (documented name: 'ModelType')
%   - coef_idx = number of outcome levels selects the voxel coefficient for both fitmnr and mnrfit
%     (i.e., the intercepts are listed first and both functions use the same sign convention)
% Skipped on releases without fitmnr (R2022b and earlier), where only mnrfit is used.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
testCase.TestData.D = make_test_data(3);
end

function test_fitmnr_accepts_model_argument(testCase)
assumeTrue(testCase, exist('fitmnr', 'file') == 2, 'fitmnr is not available in this MATLAB release');
D = testCase.TestData.D;
mdl = fitmnr([D.X(:,4), D.confounds], D.Yord, 'model', 'ordinal');
verifyTrue(testCase, strcmpi(string(mdl.ModelType), "ordinal"));
end

function test_coef_idx_selects_voxel_coefficient(testCase)
assumeTrue(testCase, exist('fitmnr', 'file') == 2, 'fitmnr is not available in this MATLAB release');
D = testCase.TestData.D;
cfg = make_test_cfg(D, 0);
fit_opts = get_mass_uni_glm_opts('ordinal', D.Yord, cfg);
verifyEqual(testCase, fit_opts.coef_idx, numel(unique(D.Yord)));
for i = 4:8
    des = [D.X(:,i), D.confounds];
    fit_opts.use_fitmnr = true;
    [t1, p1, b1] = fit_mass_uni_glm(des, D.Yord, fit_opts);
    fit_opts.use_fitmnr = false;
    [t2, p2, b2] = fit_mass_uni_glm(des, D.Yord, fit_opts);
    % Different optimizers, so allow for small numerical differences
    verifyEqual(testCase, b1, b2, 'RelTol', 1e-3, 'AbsTol', 1e-5);
    verifyEqual(testCase, t1, t2, 'RelTol', 1e-3, 'AbsTol', 1e-5);
    verifyEqual(testCase, p1, p2, 'RelTol', 1e-3, 'AbsTol', 1e-5);
end
end

function test_mnrfit_coefficient_is_voxel_effect(testCase)
% Independent of fitmnr: the voxel coefficient selected from mnrfit equals the coefficient
% reported for the voxel column when it is placed last instead of first
D = testCase.TestData.D;
k = numel(unique(D.Yord));
B1 = mnrfit([D.X(:,4), D.confounds], D.Yord, 'model', 'ordinal');
B2 = mnrfit([D.confounds, D.X(:,4)], D.Yord, 'model', 'ordinal');
verifyEqual(testCase, B1(k), B2(end), 'RelTol', 1e-4, 'AbsTol', 1e-6);
end
