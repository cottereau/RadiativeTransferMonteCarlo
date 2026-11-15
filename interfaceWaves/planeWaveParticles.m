function [P, geometry, tEnd] = planeWaveParticles(model, modeIn, thetaDeg, N, opts)
%PLANEWAVEPARTICLES  Plane-wave packet in medium 1 (z > 0) heading for the interface z = 0.
%   [P, geometry, tEnd] = planeWaveParticles(model, modeIn, thetaDeg, N)
%   model    LambModel (Lamb engine) or MaterialClass / {mat1, mat2} (Zoeppritz engine: one
%            material = free surface at z = 0, two = welded / solid-fluid interface)
%   modeIn   'P', 'SV' or 'SH';  thetaDeg  incidence angle from the normal
%   opts     .aperture (20) side of the square cross-section, .zCenter (80) its centre depth
%   tEnd     1.25 times the arrival time of the last particle at z = 0
arguments
    model
    modeIn (1,:) char
    thetaDeg (1,1) double
    N (1,1) double {mustBeInteger, mustBePositive}
    opts.aperture (1,1) double = 20
    opts.zCenter (1,1) double = 80
end
dIn = [sind(thetaDeg), 0, -cosd(thetaDeg)];
uv = null(dIn);
x = [0 0 opts.zCenter] + (rand(N,1) - 0.5)*opts.aperture.*uv(:,1).' ...
                       + (rand(N,1) - 0.5)*opts.aperture.*uv(:,2).';
if any(x(:,3) <= 0)
    error('planeWaveParticles:aperture', 'Particles start past z = 0; increase zCenter or reduce aperture.');
end
dir = repmat(dIn, N, 1);
[eSV, eSH] = svshBasisRows(dir, [0 0 1]);
switch upper(modeIn)
    case 'P',  isP = true;   perp = eSH;
    case 'SV', isP = false;  perp = eSV;
    case 'SH', isP = false;  perp = eSH;
    otherwise, error('planeWaveParticles:mode', 'Unknown incident mode "%s". Use P, SV or SH.', modeIn);
end
if isa(model, 'LambModel')
    med = model.iface.lower;  c = [med.alpha med.beta];
    P = struct('x', x, 'dir', dir, 'perp', perp, 'mode', (2 - isP)*ones(N,1), 'side', ones(N,1), ...
               't', zeros(N,1), 'E', ones(N,1)/N, 'alive', true(N,1), 'N', N);
    geometry = struct('dimension', 3);
else
    if ~iscell(model), model = {model}; end
    c = [model{1}.vp model{1}.vs];
    P = struct('d', 3, 'N', N, 'x', x, 'dir', dir, 'perp', perp, 'p', repmat(isP, N, 1), ...
               'alive', true(N,1), 't', zeros(N,1), 'matIdx', ones(N,1));
    geometry = struct('dimension', 3, 'frame', 'cartesian');
    if isscalar(model)
        geometry.bnd = struct('dir', 3, 'val', 0, 'type', 'reflective');
    else
        geometry.bnd = struct('dir', 3, 'val', 0, 'type', '', 'mat', [1 2]);
    end
end
tEnd = 1.25*max(x(:,3))/(c(2 - isP)*cosd(thetaDeg));
end
