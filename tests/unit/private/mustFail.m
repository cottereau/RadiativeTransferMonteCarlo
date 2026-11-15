function mustFail(action, identifier)
%MUSTFAIL  Assert that action() errors, with the given identifier when it is not empty.
try
    action();
catch ME
    if nargin > 1 && ~isempty(identifier)
        assert(strcmp(ME.identifier, identifier), '%s', ME.message);
    end
    return
end
error('RTE:ExpectedFailure', 'Invalid input was accepted.');
end
