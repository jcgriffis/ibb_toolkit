function tests = test_write_nifti_output
% Checks that output maps are written as .nii.gz by default and as .nii when cfg.nifti_format = 'nii'
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
rng(1);
testCase.TestData.img = single(rand(4, 5, 6));
niftiwrite(testCase.TestData.img, 'reference');
testCase.TestData.hdr = niftiinfo('reference.nii');
end

function test_default_is_compressed(testCase)
img = testCase.TestData.img;
write_nifti_output(img, 'default_cfg', testCase.TestData.hdr, struct());
write_nifti_output(img, 'no_cfg', testCase.TestData.hdr);
verifyTrue(testCase, isfile('default_cfg.nii.gz') && ~isfile('default_cfg.nii'));
verifyTrue(testCase, isfile('no_cfg.nii.gz'));
verifyEqual(testCase, niftiread('default_cfg.nii.gz'), img);
end

function test_uncompressed_option(testCase)
img = testCase.TestData.img;
for fmt = {'nii', '.nii'}
    name = ['uncompressed' strrep(fmt{1}, '.', '_')];
    write_nifti_output(img, name, testCase.TestData.hdr, struct('nifti_format', fmt{1}));
    verifyTrue(testCase, isfile([name '.nii']) && ~isfile([name '.nii.gz']));
    verifyEqual(testCase, niftiread([name '.nii']), img);
end
end

function test_existing_extension_is_replaced(testCase)
img = testCase.TestData.img;
write_nifti_output(img, 'had_ext.nii', testCase.TestData.hdr, struct('nifti_format', 'nii.gz'));
verifyTrue(testCase, isfile('had_ext.nii.gz') && ~isfile('had_ext.nii.nii.gz') && ~isfile('had_ext.nii'));
write_nifti_output(img, 'had_gz.nii.gz', testCase.TestData.hdr, struct('nifti_format', 'nii'));
verifyTrue(testCase, isfile('had_gz.nii'));
end

function test_invalid_format_errors(testCase)
verifyError(testCase, @() write_nifti_output(testCase.TestData.img, 'bad', testCase.TestData.hdr, ...
    struct('nifti_format', 'mgz')), ?MException);
end
