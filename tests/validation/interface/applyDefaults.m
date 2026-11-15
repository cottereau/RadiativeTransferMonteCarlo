function opts = applyDefaults(opts, defaults)
%APPLYDEFAULTS  Fill in missing/empty fields of opts from defaults.
%   opts = applyDefaults(opts, defaults)
f = fieldnames(defaults);
for i = 1:numel(f)
    if ~isfield(opts, f{i}) || isempty(opts.(f{i})), opts.(f{i}) = defaults.(f{i}); end
end
end
