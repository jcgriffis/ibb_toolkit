function tests = test_write_no_crit_val_file
% Checks the text file written in place of a cFWE map when no valid critical value was obtained
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_file_name_and_contents(testCase)
write_no_crit_val_file('tstat_fwe05_vcrit_val_1000', 'crit_val_1000', 0.05);
verifyTrue(testCase, isfile('tstat_fwe05_vcrit_val_1000.txt'));
txt = fileread('tstat_fwe05_vcrit_val_1000.txt');
verifySubstring(testCase, txt, 'No valid cFWE critical value was obtained for v = 1000');
verifySubstring(testCase, txt, 'FWE threshold = 0.05');
verifySubstring(testCase, txt, 'voxels');
end

function test_map_extension_is_replaced(testCase)
write_no_crit_val_file('coeff_fwe05_vcrit_val_10.nii.gz', 'crit_val_10', 0.05);
write_no_crit_val_file('diff_fwe05_vcrit_val_10.edge', 'crit_val_10', 0.05, 'connections');
verifyTrue(testCase, isfile('coeff_fwe05_vcrit_val_10.txt'));
verifyTrue(testCase, isfile('diff_fwe05_vcrit_val_10.txt'));
verifySubstring(testCase, fileread('diff_fwe05_vcrit_val_10.txt'), 'connections');
end
