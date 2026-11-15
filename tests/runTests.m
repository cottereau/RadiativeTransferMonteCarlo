function results = runTests(which)
%RUNTESTS  Run the test suite of RadiativeTransferMonteCarlo.
%   results = runTests            % tests/unit: fast checks (minutes in total)
%   results = runTests('validation')  % tests/validation: physical benchmarks (hours)
%   results = runTests('all')
%   results = runTests('testLambXu2021')  % a single test file, by name
%
%   matlab.unittest files (functiontests or classdef) run as they are; any other test file
%   runs through FileTest, which fails on an error and, for a returned struct, on a false
%   'pass' or 'allPass' field.
if nargin < 1, which = 'unit'; end
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root); AddRTMCLib(root, false); addpath(here);
switch which
    case {'unit', 'validation'}, files = dir(fullfile(here, which, '**', 'test*.m'));
    case 'all',                  files = dir(fullfile(here, '**', 'test*.m'));
    otherwise,                   files = dir(fullfile(here, '**', [which '.m']));
end
files = files(~contains({files.folder}, [filesep 'private']));
if isempty(files), error('runTests:none', 'No test file matches "%s".', which); end
suite = matlab.unittest.Test.empty;
for f = files'
    file = fullfile(f.folder, f.name);
    txt = fileread(file);
    if contains(txt, 'functiontests(') || startsWith(strtrim(txt), 'classdef')
        suite = [suite, matlab.unittest.TestSuite.fromFile(file)]; %#ok<AGROW>
    else
        p = matlab.unittest.parameters.Parameter.fromData('file', struct(f.name(1:end-2), file));
        suite = [suite, matlab.unittest.TestSuite.fromClass(?FileTest, 'ExternalParameters', p)]; %#ok<AGROW>
    end
end
results = run(suite);
disp(table(results));
end
