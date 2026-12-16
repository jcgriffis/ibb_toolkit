function tests = test_map_writers
% Checks that statistics that could not be estimated (NaN) do not appear in thresholded output maps,
% that infinite statistics (Brunner-Munzel tests of groups that do not overlap) do not produce NaN in them,
% that undefined bootstrap z-statistics of multivariate models (0/0) do not produce NaN in them,
% and that thresholds are converted to file-name strings without exponent notation
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_thresh_str(testCase)
verifyEqual(testCase, get_thresh_str(0.05), '05');
verifyEqual(testCase, get_thresh_str(0.001), '001');
verifyEqual(testCase, get_thresh_str(1e-5), '00001');
verifyEqual(testCase, get_thresh_str(0.1), '1');
verifyError(testCase, @() get_thresh_str(1), ?MException);
end

function test_nan_statistics_not_in_thresholded_maps(testCase)
img = zeros(4, 4, 4, 'single');
niftiwrite(img, 'reference');
hdr = niftiinfo('reference.nii');
n_vox = 10;
tstat = linspace(-5, 5, n_vox)';
tstat([2 9]) = NaN;                       % undefined statistics (e.g., collinear voxels)

cfg.model_spec = 'muniolsr';
cfg.fwe_thresh = 0.05;
cfg.fdr_thresh = 0.05;
cfg.unc_thresh = 0.001;
cfg.mask_inds = (1:n_vox)';
cfg.out_dir = pwd;
cfg.nifti_format = 'nii';
cfg.perm.write_perm_images = 1;
cfg.perm.write_uncorrected_images = 0;
cfg.perm.coeff_cfwe = 1;
mr.cfg = cfg;
mr.X_ind = 1:n_vox;
mr.tstat = tstat;
mr.coeff_vfwe_pvals = 0.01 * ones(n_vox, 1);
mr.coeff_vfwe_pvals([2 9]) = NaN;
mr.coeff_vfdr_pvals = mr.coeff_vfwe_pvals;
mr.perm.cfwe.crit_val_1 = 1;
mr.perm.tail = 'both';

write_mass_uni_weight_maps(img, hdr, mr);
cd(cfg.out_dir);
unthresh = niftiread('tstat_map_unthresh.nii');
verifyTrue(testCase, all(isnan(unthresh([2 9]))));   % unthresholded map still shows undefined voxels
for f = {'tstat_vfwe05.nii', 'tstat_vfdr05.nii', fullfile('Permutation_Result_Images', 'tstat_fwe05_vcrit_val_1.nii')}
    m = niftiread(f{1});
    verifyFalse(testCase, any(isnan(m(:))), f{1});
    verifyEqual(testCase, m([2; 9]), single([0; 0]), f{1}); % column index -> column result (m is 3-D)
end
m = niftiread(fullfile('Permutation_Result_Images', 'tstat_fwe05_vcrit_val_1.nii'));
expected = tstat .* (abs(tstat) > 1);
expected(isnan(tstat)) = 0;
verifyEqual(testCase, double(m((1:n_vox)')), expected, 'AbsTol', 1e-5);
end

function test_mask_stat_map(testCase)
id = 'ibb_toolkit:mask_stat_map:infiniteReplaced';
stat = [Inf; -Inf; 2; NaN; -3];
keep = [true; false; true; false; false];
% values that do not pass are 0 (no NaN from Inf * 0); no warning when no infinite value passes
verifyEqual(testCase, verifyWarningFree(testCase, @() mask_stat_map(stat, [false; false; true; false; false])), [0; 0; 2; 0; 0]);
% +Inf that passes becomes the largest finite |statistic| (3), with a warning
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map(stat, keep, 'm'), id), [3; 0; 2; 0; 0]);
% -Inf keeps its sign
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map(stat, ~isnan(stat), 'm'), id), [3; -3; 2; 0; -3]);
% orientation of keep and class of stat are handled; NaN in keep counts as false
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map(stat, keep', 'm'), id), [3; 0; 2; 0; 0]);
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map(single(stat), keep, 'm'), id), single([3; 0; 2; 0; 0]));
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map(stat, [1; NaN; 1; 0; 0], 'm'), id), [3; 0; 2; 0; 0]);
% no non-zero finite statistic to cap with: infinite values become 0
verifyEqual(testCase, verifyWarning(testCase, @() mask_stat_map([Inf; NaN; 0], [true; true; true], 'm'), id), [0; 0; 0]);
verifyError(testCase, @() mask_stat_map(stat, true(4,1)), ?MException);
end

function test_infinite_statistics_in_thresholded_maps(testCase)
% Brunner-Munzel statistics are +/-Inf for groups that do not overlap. Thresholded maps used stat .* mask,
% which gave NaN (Inf * 0) for infinite statistics that did not pass the threshold, and Inf for those that
% passed. Infinite statistics that pass are now written as +/-(largest finite absolute statistic), with a warning
img = zeros(4, 4, 4, 'single');
niftiwrite(img, 'reference');
hdr = niftiinfo('reference.nii');
n_vox = 6;
bmstat = [Inf; -Inf; 2.5; -3; 0.5; NaN];

cfg.model_spec = 'bmunz';
cfg.direction = 'pos';
cfg.fwe_thresh = 0.05;
cfg.fdr_thresh = 0.05;
cfg.unc_thresh = 0.001;
cfg.mask_inds = (1:n_vox)';
cfg.out_dir = pwd;
cfg.nifti_format = 'nii';
cfg.perm.write_perm_images = 1;
cfg.perm.write_uncorrected_images = 0;
cfg.perm.coeff_cfwe = 1;
mr.cfg = cfg;
mr.X_ind = 1:n_vox;
mr.coeff = bmstat;                                  % write_mass_uni_weight_maps uses coeff as the bmunz statistic
mr.coeff_vfwe_pvals = [1e-4; 1; 0.01; 0.9; 0.5; NaN]; % -Inf: separation opposite to the tested direction (p = 1)
mr.coeff_vfdr_pvals = mr.coeff_vfwe_pvals;
mr.perm.cfwe.crit_val_1 = 2;
mr.perm.tail = 'right';

verifyWarning(testCase, @() write_mass_uni_weight_maps(img, hdr, mr), 'ibb_toolkit:mask_stat_map:infiniteReplaced');
cd(cfg.out_dir);
unthresh = niftiread('bmstat_map_unthresh.nii');
verifyEqual(testCase, double(unthresh((1:n_vox)')), bmstat);   % unthresholded map is unchanged
expected = [3; 0; 2.5; 0; 0; 0];                               % +Inf -> largest finite |statistic| (3)
for f = {'bmstat_vfwe05.nii', 'bmstat_vfdr05.nii', fullfile('Permutation_Result_Images', 'bmstat_fwe05_vcrit_val_1.nii')}
    m = niftiread(f{1});
    verifyTrue(testCase, all(isfinite(m(:))), f{1});
    verifyEqual(testCase, double(m((1:n_vox)')), expected, f{1});
end
end

function test_bootstrap_nan_zstats_not_in_thresholded_maps(testCase)
% A coefficient that is 0 in every bootstrap resample (e.g., a LASSO coefficient that is never selected) has a
% bootstrap z-statistic of 0/0 = NaN and a NaN p-value. Thresholded maps used z .* (p <= alpha), which wrote NaN
img = zeros(4, 4, 4, 'single');
niftiwrite(img, 'reference');
hdr = niftiinfo('reference.nii');
n_vox = 4;

cfg.model_spec = 'lasso';
cfg.map_summary = 'max';
cfg.direction = 'both';
cfg.fwe_thresh = 0.05;
cfg.fdr_thresh = 0.05;
cfg.unc_thresh = 0.001;
cfg.mask_inds = (1:n_vox)';
cfg.out_dir = pwd;
cfg.nifti_format = 'nii';
cfg.boot.write_boot_images = 1;
cfg.boot.get_pvals = 1;
cfg.boot.coeff_fwe = 1;
cfg.boot.coeff_fdr = 1;
cfg.boot.write_uncorrected_images = 1;
cfg.perm.write_perm_images = 0;
mr.cfg = cfg;
mr.X_ind = 1:n_vox;
mr.coeff = [0.52; 0; 0.01; -0.41];
mr.boot.z_coeff = [5.9; NaN; -0.03; -5.7];     % voxel 2: coefficient 0 in every resample
mr.boot.p_coeff = [1e-8; NaN; 0.98; 1e-8];
mr.boot.fwep_coeff = [4e-8; NaN; 0.98; 4e-8];
mr.boot.fdrp_coeff = mr.boot.fwep_coeff;

write_mlsm_weight_maps(img, hdr, mr);
cd(fullfile(cfg.out_dir, 'Bootstrap_Result_Images'));
unthresh = niftiread('zstat_unthresh.nii');
verifyTrue(testCase, isnan(unthresh(2)));          % unthresholded map still shows the undefined statistic
expected = single([5.9; 0; 0; -5.7]);
for f = {'zstat_fwep05.nii', 'zstat_fdrp05.nii', 'zstat_uncp001.nii', ...
        'coeff_max_rescaled_fwep05.nii', 'coeff_max_rescaled_fdrp05.nii', 'coeff_max_rescaled_uncp001.nii'}
    m = niftiread(f{1});
    verifyFalse(testCase, any(isnan(m(:))), f{1});
end
for f = {'zstat_fwep05.nii', 'zstat_fdrp05.nii', 'zstat_uncp001.nii'}
    m = niftiread(f{1});
    verifyEqual(testCase, m((1:n_vox)'), expected, 'AbsTol', single(1e-5), f{1});
end
cd(cfg.out_dir);
end
