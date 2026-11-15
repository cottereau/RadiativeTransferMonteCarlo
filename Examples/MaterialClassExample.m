close all
clear variables
clc
legendToggle                               % click a legend entry to hide/show it
%% define an acoustics material
for d = 2:3
    % geometry
    geometry = struct( 'dimension', d );

    SpectralLaw_def = {'exp','power_law','gaussian','triangular','low_pass'};
    for id = 1:5
        freq = 10; % in Hz
        matAcus = MaterialClass( geometry, ...
            freq, ...
            true, ...          % true for acoustics
            1, ...             % average wave velocity
            [0.1 0.2], ...     % coefficients of variation of kappa and rho.
            -0.5, ...          % correlation coefficient of kappa/rho
            SpectralLaw_def{id}, ...         % autocorrelation function
            0.1 );            % correlation length

        %% define an elastic material
        geometry = struct( 'dimension', d );
        freq = 10; % in Hz
        matElas = MaterialClass( geometry, ...
            freq, ...
            false, ...            % true for acoustics
            [6 6/sqrt(3)], ...    % defines the velocity of pressure waves and the shear waves
            [0.8 0.8 0.], ...     % defines the coefficients of variation of lambda, mu (Lamé coefficients) and rho (density), respectively.
            [0.1 0. 0.], ...      % defines the correlation coefficient between (lambda,mu), (lambda,rho), and (mu,rho), respectively
            SpectralLaw_def{id}, ...            % defines the autocorrelation function
            0.1);                 % defines the correlation length
        %% calc sigma and all the properties from the materials

        matAcus = matAcus.prepareSigma(matAcus,geometry.dimension);
        matElas = matElas.prepareSigma(matElas,geometry.dimension);

        disp(['Diffusion coefficient in Acoustic material: ', num2str(matAcus.Diffusivity)])
        disp(['Diffusion coefficient in Elastic material: ', num2str(matElas.Diffusivity)])
    end
end
%% diffusion coefficient vs frequency, one line per spectral law
% Same media as above. Acoustic k*lc = 2*pi*f*lc/v spans 0.6-63 (Rayleigh to
% forward scattering); elastic k_P*lc spans 0.1-10. Click a legend entry to
% hide/show its line.
freqs = logspace(0, 2, 25);                                  % Hz
Dif   = zeros(numel(freqs), numel(SpectralLaw_def), 2, 2);   % f x law x (acoustic, elastic) x (2D, 3D)
for d = 2:3
    geometry = struct('dimension', d);
    for id = 1:numel(SpectralLaw_def)
        for jf = 1:numel(freqs)
            mA = MaterialClass(geometry, freqs(jf), true, 1, [0.1 0.2], -0.5, SpectralLaw_def{id}, 0.1);
            mE = MaterialClass(geometry, freqs(jf), false, [6 6/sqrt(3)], [0.8 0.8 0.], [0.1 0. 0.], SpectralLaw_def{id}, 0.1);
            mA = mA.prepareSigma(mA, d);
            mE = mE.prepareSigma(mE, d);
            Dif(jf, id, 1, d-1) = mA.Diffusivity;
            Dif(jf, id, 2, d-1) = mE.Diffusivity;
        end
    end
end
kind = {'Acoustic', 'Elastic'};
figure('Position', [100 100 1000 720]);
for d = 2:3
    for m = 1:2
        subplot(2, 2, 2*(d-2) + m);
        loglog(freqs, Dif(:,:,m,d-1), 'LineWidth', 1.5); grid on; box on;
        xlabel('Frequency [Hz]'); ylabel('Diffusion coefficient');
        title(sprintf('%s, %dD, l_c = 0.1', kind{m}, d));
        legend(SpectralLaw_def, 'Location', 'best', 'Interpreter', 'none');
    end
end
%% plots

% sigma
a = figure;
matAcus.plotpolarsigma(a);
b = figure;
matElas.plotpolarsigma(b);

% PSDF
matAcus.PlotPSD;
matElas.PlotPSD;

% autocorrelation function
matAcus.PlotCorrelation;
matElas.PlotCorrelation;

% sigma not in polar
matAcus.plotsigma;
matElas.plotsigma;

%% create material with VonKarman ACF

matVK = MaterialClass();

matVK.d = 3;
matVK.acoustics = true;
matVK.v = 20;
matVK.rho = 10;
matVK.Frequency = 50;
matVK.coefficients_of_variation = [0.1 0.2];
matVK.correlation_coefficients =0;

matVK.SpectralLaw   = 'VonKarman';
matVK.SpectralParam = struct('nu',0.2);
matVK.CorrelationLength = matVK.v/matVK.Frequency;
matVK.getPSDF %it builds the power spectral density function
matVK.PlotCorrelation;
matVK.PlotPSD;
matVK = matVK.prepareSigma(matVK,matVK.d);
%% create material with monodisperse sphere/disk/rod ACF

% 3D - spheres
matMD3 = MaterialClass();
matMD3.d = 3;
matMD3.acoustics = true;
matMD3.v = 20;
matMD3.rho = 10;
matMD3.Frequency = 50;
matMD3.coefficients_of_variation = [0.1 0.2];
matMD3.correlation_coefficients = 0;
matMD3.SpectralLaw   = 'monodispersesphere';
Dsphere = matMD3.v/matMD3.Frequency;
phi3 = 0.15;
matMD3.SpectralParam = struct('rhoS',phi3,'Diam',Dsphere);
matMD3.getPSDF;   % calls MonoDisperseSphere internally (sets obj.R, obj.Phi, obj.CorrelationLength)
matMD3 = matMD3.prepareSigma(matMD3, matMD3.d);

L1 = [20 20 20]*Dsphere;   % 160^3 voxels at D/8; 50 D at D/10 needs > 8 GB
centersSphere = MaterialClass.CreateSphereComposite(L1,Dsphere,phi3);
MaterialClass.plot_map(centersSphere, Dsphere, L1);

resolution = Dsphere/8;

M3D = MaterialClass.VoxelizeDomain(centersSphere, Dsphere, L1, resolution);
fprintf('3D phi_vox = %.4f\n', mean(M3D(:)));

% 3D — spheres
mat3D = MaterialClass();
mat3D.d = 3;
mat3D.GetPSDFromImage(M3D, resolution);



% compare in physical units (each model has its own Lc): r/D and k*D
r = linspace(0, 6, 500)*Dsphere;
figure; hold on; grid on; box on
plot(r/Dsphere, matMD3.R(r/matMD3.CorrelationLength), 'k-', 'LineWidth', 2)
plot(r/Dsphere, mat3D.R(r/mat3D.CorrelationLength), 'r--', 'LineWidth', 2)
xlabel('r / D'); ylabel('R(r)'); legend('Analytical (PY)', 'Microstructure')
title('3D: autocorrelation')

kD = linspace(1e-3, 20, 500);
figure; hold on; grid on; box on
plot(kD, (matMD3.CorrelationLength/Dsphere)^3*matMD3.Phi(kD/Dsphere*matMD3.CorrelationLength), 'k-', 'LineWidth', 2)
plot(kD, (mat3D.CorrelationLength/Dsphere)^3*mat3D.Phi(kD/Dsphere*mat3D.CorrelationLength), 'r--', 'LineWidth', 2)
xlabel('k \cdot D'); ylabel('\Phi(k) / D^3'); legend('Analytical (PY)', 'Microstructure')
title('3D: power spectral density')

%%

% 2D - disks
matMD2 = MaterialClass();
matMD2.d = 2;
matMD2.acoustics = true;
matMD2.v = 20;
matMD2.rho = 10;
matMD2.Frequency = 50;
matMD2.coefficients_of_variation = [0.1 0.2];
matMD2.correlation_coefficients = 0;
matMD2.SpectralLaw   = 'monodispersesphere';
Dsphere = matMD2.v/matMD2.Frequency;
phi2 = 0.1;
matMD2.SpectralParam = struct('rhoS',phi2,'Diam',Dsphere);
matMD2.getPSDF;   % 2D PY OZ solver; also produces g(r)/S(k)/S2(r)/chi(r) figure
matMD2 = matMD2.prepareSigma(matMD2, matMD2.d);


L2 = [50 50]*Dsphere;
centersSphere = MaterialClass.CreateSphereComposite(L2,Dsphere,phi2);
MaterialClass.plot_map(centersSphere, Dsphere, L2);

resolution = Dsphere/20;

M2D = MaterialClass.VoxelizeDomain(centersSphere, Dsphere, L2, resolution);
fprintf('2D phi_vox = %.4f\n', mean(M2D(:)));

% 2D — spheres
clear mat2D
mat2D = MaterialClass();
mat2D.d = 2;
mat2D.GetPSDFromImage(M2D, resolution);


% compare in physical units (each model has its own Lc): r/D and k*D
r = linspace(0, 6, 500)*Dsphere;
figure; hold on; grid on; box on
plot(r/Dsphere, matMD2.R(r/matMD2.CorrelationLength), 'k-', 'LineWidth', 2)
plot(r/Dsphere, mat2D.R(r/mat2D.CorrelationLength), 'r--', 'LineWidth', 2)
xlabel('r / D'); ylabel('R(r)'); legend('Analytical (PY)', 'Microstructure')
title('2D: autocorrelation')

kD = linspace(1e-3, 20, 500);
figure; hold on; grid on; box on
plot(kD, (matMD2.CorrelationLength/Dsphere)^2*matMD2.Phi(kD/Dsphere*matMD2.CorrelationLength), 'k-', 'LineWidth', 2)
plot(kD, (mat2D.CorrelationLength/Dsphere)^2*mat2D.Phi(kD/Dsphere*mat2D.CorrelationLength), 'r--', 'LineWidth', 2)
xlabel('k \cdot D'); ylabel('\Phi(k) / D^2'); legend('Analytical (PY)', 'Microstructure')
title('2D: power spectral density')
