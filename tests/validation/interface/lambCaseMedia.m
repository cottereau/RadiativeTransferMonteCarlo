function c = lambCaseMedia(kind)
%LAMBCASEMEDIA  Media, incidence angles and source depths of the testInterfacePlaneWave* / testInterfacePointSource* tests.
%   free surface: granite;  solid-fluid: soft rock / water;  solid-solid: aluminium / tungsten
switch kind
    case 'free'
        c.name = 'FreeSurface_Rayleigh';
        c.media = struct('rho1', 2700, 'vp1', 5500, 'vs1', 3200);
        c.thetas = struct('P', [15 30 45 60], 'SV', [10 20 30]);
        c.depths = [0.05 0.25 1 2];
    case 'solid-fluid'
        c.name = 'SolidFluid_Scholte';
        c.media = struct('rho1', 2400, 'vp1', 2200, 'vs1', 1100, 'rho2', 1000, 'vp2', 1500);
        c.thetas = struct('P', [10 25 40 60], 'SV', [10 20 30]);
        c.depths = [0.05 0.25 1];
    case 'solid-solid'
        c.name = 'TwoSolid_Stoneley';
        c.media = struct('rho1', 2700, 'vp1', 6420, 'vs1', 3040, 'rho2', 19300, 'vp2', 5220, 'vs2', 2890);
        c.thetas = struct('P', [10 20 35 50], 'SV', [10 20 30]);
        c.depths = [0.05 0.25 1];
    otherwise
        error('lambCaseMedia:kind', 'Unknown interface kind "%s".', kind);
end
end
