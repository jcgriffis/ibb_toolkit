function tests = test_connectome_writers
% Connectome outputs are named <map>.edge (some multivariate permutation/FDR maps used to be written as
% <map>.nii.edge)
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_extension_is_removed(testCase)
tu_mask = triu(ones(4), 1);
write_edge_file([], tu_mask, 1:6, (1:6)', 'both', 'map_a.nii');
write_edge_file([], tu_mask, 1:6, (1:6)', 'both', 'map_b.nii.gz');
write_edge_file([], tu_mask, 1:6, (1:6)', 'both', 'map_c');
verifyTrue(testCase, isfile('map_a.edge') && isfile('map_b.edge') && isfile('map_c.edge'));
verifyEmpty(testCase, dir('*.nii*'));
end

function test_multivariate_maps_have_no_nii_in_name(testCase)
n_edge = 6;
cfg = struct('fwe_thresh', 0.05, 'fdr_thresh', 0.05, 'unc_thresh', 0.001, 'map_summary', 'max', ...
    'direction', 'both', 'tu_mask', triu(ones(4), 1), 'parcel_table', [], 'out_dir', pwd);
cfg.boot.write_boot_images = 0;
cfg.perm = struct('write_perm_images', 1, 'write_uncorrected_images', 1, 'coeff_cfwe', 0);
mr.cfg = cfg;
mr.X_ind = 1:n_edge;
mr.coeff = (1:n_edge)' - 3.5;
mr.coeff_vfwe_pvals = [0.01; 0.2; 0.01; 0.2; 0.01; 0.2];
mr.coeff_vfdr_pvals = mr.coeff_vfwe_pvals;
mr.perm.p_coeff = [0.0005; 0.2; 0.0005; 0.2; 0.0005; 0.2];
mr.perm.fwep_coeff = mr.coeff_vfwe_pvals;
mr.perm.fdrp_coeff = mr.coeff_vfwe_pvals;
write_connectome_weights_mlsm(mr);
files = [dir(fullfile(pwd, '*.edge')); dir(fullfile(pwd, 'Permutation_Result_Images', '*.edge'))];
names = {files.name};
verifyNotEmpty(testCase, names);
verifyFalse(testCase, any(contains(names, '.nii')), strjoin(names, ', '));
verifyTrue(testCase, any(strcmp(names, 'coeff_max_rescaled_coeff_vfdr05.edge')));
verifyTrue(testCase, any(strcmp(names, 'coeff_max_rescaled_coeff_uncp001.edge')));
end
