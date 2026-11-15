function validateFiniteRealScalar(value, name, model)
if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
    error([model ':InvalidInput'], '%s must be a finite real scalar.', name);
end
end
