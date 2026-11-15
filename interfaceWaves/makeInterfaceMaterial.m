function mat = makeInterfaceMaterial(vp, vs, rho, mfp)
%MAKEINTERFACEMATERIAL  Homogeneous 3D elastic material for the interface examples.
%
%   mat = makeInterfaceMaterial(vp, vs, rho) has no volume scattering (meanFreeTime = Inf),
%   so the only thing that can change a particle's mode or direction is a boundary or an
%   interface. Pass vs = 0 for a fluid.
%   mat = makeInterfaceMaterial(vp, vs, rho, mfp) scatters isotropically in every channel,
%   with mean free path mfp (sigma = 1/(4 pi mfp) per channel).

mat = MaterialClass();
mat.d = 3;
mat.acoustics = false;
mat.vp = vp;
mat.vs = vs;
mat.rho = rho;
mat.timeSteps = 0;
if nargin > 3
    c = 1/(4*pi*mfp);
    iso = @(th) c*ones(size(th));
    mat.sigma = {iso, iso; iso, iso};
    mat = MaterialClass.prepareSigma(mat, 3);
    return
end
zeroSigma = @(theta) zeros(size(theta));     % no volume scattering (prepareSigma -> Inf)
mat.sigma = {zeroSigma, zeroSigma; zeroSigma, zeroSigma};
mat.meanFreeTime = [Inf; Inf];
mat.P2P = 1;
mat.S2S = 1;
zeroInv = @(u) zeros(size(u));
mat.invcdf = {zeroInv, zeroInv; zeroInv, zeroInv};
end
