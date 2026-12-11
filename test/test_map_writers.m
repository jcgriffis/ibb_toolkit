function tests = test_map_writers
% Checks that statistics that could not be estimated (NaN) do not appear in thresholded output maps,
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
