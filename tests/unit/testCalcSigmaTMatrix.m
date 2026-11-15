%% MaterialClass with SpectralLaw = 'tmatrix' through the whole pipeline
%
% Checks that, changing only the cross-section, everything downstream works
% unchanged: prepareSigma -> Sigma, Sigmapr, invcdf, meanFreeTime, P2P, S2S
% -> export_rtmc_config -> HDF5 read by the C++ engine.
% The structure factor comes from the sphere-centre files of the packing when they are
% present (external data); otherwise S(q) = 1 (uncorrelated spheres), same pipeline.

clear; clc
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root,false);

freqs = [300e3 500e3 800e3];
a     = 4e-3;
phi   = 0.4003484;

host = struct('lam',1.1229e10,'mu',1.0378e10,'rho',2050);
incl = struct('lam',2.5774e10,'mu',2.8322e10,'rho',2450);

% structure factor of the real packing (10 realizations), when available
raw = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/Raw/';
arqs = arrayfun(@(i) sprintf('%ssphere_centers_45P_LSMETHOD_R%d.dat',raw,i), ...
                1:10,'UniformOutput',false);
if all(cellfun(@isfile, arqs))
    fprintf('building S(q) of the packing...\n');
    [qg,Sg] = TMatrix.structureFactor(arqs,2*pi/0.15,5000,80,200);
    Sfun = @(q) interp1(qg,Sg,min(max(q,qg(1)),qg(end)),'linear','extrap');
    fprintf('S(q) ready, peak = %.2f\n\n',max(Sg));
else
    fprintf('packing files not found: S(q) = 1 (uncorrelated spheres)\n\n');
    Sfun = @(q) ones(size(q));
end

fprintf('%8s %12s %12s %10s %10s %12s\n', ...
        'f (kHz)','mft_P (us)','mft_S (us)','P2P','S2S','D (m2/s)');
for f = freqs
    mat = MaterialClass;
    mat.acoustics = false;
    mat.SpectralLaw = 'tmatrix';
    mat.vp = 4814.4; mat.vs = 2962.1; mat.rho = 2210;   % effective, for transport
    mat.Frequency = f;
    mat.SpectralParam = struct('SphereRadius', a, 'SphereVolumeFraction', phi, ...
        'HostPhase', host, 'InclusionPhase', incl, 'StructureFactor', Sfun);

    mat = MaterialClass.prepareSigma(mat,3);

    fprintf('%8.0f %12.3f %12.3f %10.3f %10.3f %12.2f\n', ...
            f/1e3,mat.meanFreeTime(1)*1e6,mat.meanFreeTime(2)*1e6, ...
            mat.P2P,mat.S2S,mat.Diffusivity);

    % the invcdf must be usable: sample angles
    for i = 1:2
        for j = 1:2
            th = mat.invcdf{i,j}(rand(1000,1));
            assert(all(th >= 0 & th <= pi),'invcdf{%d,%d} outside [0,pi]',i,j);
        end
    end
end

%% export for the C++ engine
fprintf('\n--- export_rtmc_config with the tmatrix material ---\n');
mat = MaterialClass;
mat.acoustics = false; mat.SpectralLaw = 'tmatrix';
mat.vp = 4814.4; mat.vs = 2962.1; mat.rho = 2210; mat.Frequency = 500e3;
mat.SpectralParam = struct('SphereRadius', a, 'SphereVolumeFraction', phi, ...
    'HostPhase', host, 'InclusionPhase', incl, 'StructureFactor', Sfun);
mat = MaterialClass.prepareSigma(mat,3);
mat.timeSteps = 0;

geometry = struct('dimension',3,'frame','cylindrical');
geometry.bnd(1) = struct('dir',3,'val',0,'axis',0);
geometry.bnd(2) = struct('dir',3,'val',-0.23,'axis',0);
geometry.bnd(3) = struct('dir',4,'val',0.055,'axis',3);
source = struct('numberParticles',1e4,'type','point','position',[1e-4 0 0], ...
                'direction','outgoing','polarization','P');
observation = struct('x',[0 2.5e-3:5e-4:5.5e-2],'y',[-pi pi], ...
                     'z',-0.23:5e-4:0,'directions',[0 pi],'time',0:0.5e-6:2e-4);

arq = [tempname '.h5'];
export_rtmc_config(geometry,source,mat,observation,arq);
info = h5info(arq,'/config');
nomes = {info.Datasets.Name};
for c = {'invcdf_PP_x','invcdf_PS_x','invcdf_SP_x','invcdf_SS_x','P2P','S2S'}
    assert(any(strcmp(nomes,c{1})),'%s missing in the HDF5 file',c{1});
end
fprintf('HDF5 written with the four invcdf, P2P and S2S. Pipeline complete.\n');
delete(arq)
