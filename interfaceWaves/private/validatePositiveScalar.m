function validatePositiveScalar(value, name, model)
validateFiniteRealScalar(value, name, model);
if value <= 0
    error([model ':InvalidInput'], '%s must be a positive finite real scalar.', name);
end
end
