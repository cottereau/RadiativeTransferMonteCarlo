classdef FileTest < matlab.unittest.TestCase
%FILETEST  Runs one plain test file (script or function) for runTests.
%   Fails on any error; for a function that returns false, or a struct with a false 'allPass'
%   or 'pass' field. A struct field 'expectedFailure' (text) turns a false verdict into an
%   assumption failure (known limitation, reported as Incomplete instead of Failed).
    properties (TestParameter)
        file = struct('none', '');
    end
    methods (Test)
        function runsAndPasses(tc, file)
            tc.assumeNotEmpty(file);
            out = runFile(file);
            if islogical(out), tc.verifyTrue(all(out), 'returned false'); return; end
            if ~isstruct(out), return; end
            if isfield(out, 'allPass'), ok = all([out.allPass]);
            elseif isfield(out, 'pass'), ok = all([out.pass]);
            else, return;
            end
            if ~ok && isfield(out, 'expectedFailure')
                tc.assumeFail(out(1).expectedFailure);
            end
            tc.verifyTrue(ok, 'pass/allPass is false');
        end
    end
end

function out = runFile(file)
% Own workspace, so that a script's clear/close cannot touch the runner.
out = [];
[folder, name] = fileparts(file);
addpath(folder);
txt = regexprep(fileread(file), '^(\s*%[^\n]*\n)*\s*', '');
if startsWith(txt, 'function')
    if nargout(name) ~= 0, out = feval(name); else, feval(name); end
else
    runScript(file);
end
end

function runScript(file)
% Scripts may clear their workspace: give them one of their own.
run(file);
end
