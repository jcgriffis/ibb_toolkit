function tests = test_gui_files_in_sync
% MATLAB runs run_modeling_gui.mlapp (and run_stacking_gui.mlapp) in preference to the .m file of the same name, so
% a fix made only in the exported .m file would not reach users. Check that the code stored in each .mlapp (in
% matlab/document.xml) is identical to the .m file. If this test fails, open the .mlapp in App Designer, make the
% same changes there, and export the .m file again (or the other way round).
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), 'helpers')));
setup_test_paths(testCase);
end

function test_modeling_gui(testCase)
verify_in_sync(testCase, 'run_modeling_gui');
end

function test_stacking_gui(testCase)
verify_in_sync(testCase, 'run_stacking_gui');
end

function verify_in_sync(testCase, name)
repo_dir = fileparts(fileparts(mfilename('fullpath')));
mlapp_code = read_mlapp_code(fullfile(repo_dir, [name '.mlapp']));
m_code = fileread(fullfile(repo_dir, [name '.m']));
verifyEqual(testCase, normalize_newlines(mlapp_code), normalize_newlines(m_code), ...
    sprintf('The code in %s.mlapp and %s.m differs', name, name));
end

function code = read_mlapp_code(mlapp_file)
% An .mlapp file is a zip package; the app's code is stored in CDATA sections of matlab/document.xml
tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
zip_file = fullfile(tmp, 'app.zip');
copyfile(mlapp_file, zip_file);
unzip(zip_file, tmp);
xml = fileread(fullfile(tmp, 'matlab', 'document.xml'));
parts = regexp(xml, '<!\[CDATA\[(.*?)\]\]>', 'tokens');
code = strjoin(cellfun(@(c) c{1}, parts, 'UniformOutput', false), '');
end

function s = normalize_newlines(s)
s = strrep(s, sprintf('\r\n'), newline);
end
