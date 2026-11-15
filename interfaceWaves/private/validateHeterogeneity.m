function validateHeterogeneity(het, name, model)
if ~isstruct(het) || ~isscalar(het) || ~all(isfield(het, {'V', 'drho', 'n'}))
    error([model ':InvalidHeterogeneity'], ...
        '%s must be a scalar struct with fields V, drho, and n.', name);
end
validateNonnegativeScalar(het.V, [name '.V'], model);
validateFiniteRealScalar(het.drho, [name '.drho'], model);
validateNonnegativeScalar(het.n, [name '.n'], model);
validateFiniteRealScalar(het.dlam, [name '.dlam'], model);
validateFiniteRealScalar(het.dmu,  [name '.dmu'], model);
end
