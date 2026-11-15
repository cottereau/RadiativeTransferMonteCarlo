function het = withLameDefaults(het)
% Optional, default zero: every existing caller keeps its cross sections.
if ~isfield(het, 'dlam') || isempty(het.dlam), het.dlam = 0; end
if ~isfield(het, 'dmu')  || isempty(het.dmu),  het.dmu  = 0; end
end
