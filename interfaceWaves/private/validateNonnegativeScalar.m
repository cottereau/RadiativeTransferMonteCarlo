function validateNonnegativeScalar(value, name, model)
validateFiniteRealScalar(value, name, model);
if value < 0
    error([model ':InvalidInput'], '%s must be a non-negative finite real scalar.', name);
end
end
