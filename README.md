# Radiative Transfer Monte Carlo

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

Monte Carlo approximation of the radiative transfer equation for acoustic and elastic waves in random media. This code computes wave energy evolution and propagation in complex scattering environments, with applications to seismology, ultrasonics, and wave physics.

## What It Does

This code solves radiative transfer equations using Monte Carlo particle tracing. It is designed for acoustic and elastic wave-energy transport in random scattering media.
- **Acoustic and elastic wave propagation** in both two- and three-dimensional media.
- **Bounded and unbounded media** with multiple scattering.
- **Wave energy density evolution** as a function of space, propagation direction, and time.
- **Validated against published results** in the radiative transfer literature.

The code supports multiple geometries (Cartesian, spherical, cylindrical) and wave types (acoustic, elastic), making it suitable for seismic wave modeling, ultrasonic testing, and wave physics research.

## Why Use This Code

- **Validated approach**: Results compared against five key papers in radiative transfer theory
- **Flexible geometry**: 2D/3D isotropic and anisotropic scattering operators
- **Efficient computation**: Parallel processing support via MATLAB Parallel Computing Toolbox
- **Research-ready**: Used in peer-reviewed publications and academic research

## Quick Start

### Prerequisites

- MATLAB R2022a or later
- (Optional) MATLAB Parallel Computing Toolbox for faster execution

### Installation

```matlab
% Option 1: Add to path with full path argument
AddRTMCLib('/path/to/RadiativeTransferMonteCarlo')

% Option 2: Run from within the repository folder
cd RadiativeTransferMonteCarlo
AddRTMCLib
```

`AddRTMCLib` adds the repository and all its subfolders to the MATLAB path and saves it (`savepath`). Packages (`+TMatrix`, `+Comparison`, `lamb/+lamb`) and class folders (`@MaterialClass`, `lamb/@LambModel`) are found through their parent folders. Scripts and tests call `AddRTMCLib(root, false)`, which adds the same folders without saving the path:

```matlab
AddRTMCLib('/path/to/RadiativeTransferMonteCarlo', false)   % this session only
```

`AddRTMCLib` also makes legend entries clickable in every figure (click to hide/show a line; `legendToggle`). The examples write their animated GIFs to `Examples/tempdirGif/` (`gifPath`); set `makeMovie = false` at the top of an example to skip them.

Parallel runs (`parfor`) resolve classes through the saved path and the current folder. If another folder on your saved path also defines a `MaterialClass`, run the simulations from the repository root or remove that folder from the saved path.

### Basic Example: Acoustic Wave Propagation

See [Examples/mainAcoustics.m](Examples/mainAcoustics.m) for a complete example. Here is the essential workflow:

```matlab
% Note : The following example uses a simple consistent unit system for illustration 
% in physical simulations, all lengths, velocities, times, frequencies, and 
% correlation lengths must be expressed in compatible units.

% Define geometry: 3D unbounded domain, spherical observation frame
geometry = struct('dimension', 3, 'frame', 'spherical');

% Define initial energy distribution: isotropic point source at the origin
source = struct('numberParticles', 1e6, ...
                'type', 'point', ...
                'position', [0 0 0], ...
                'direction', 'uniform', ...
                'lambda', 0.05);

% Define observation grid and time
% In the spherical frame: x = radius, y = azimuth, z = elevation.
% We resolve the radial coordinate and integrate over angles and directions.
observation = struct('x', 0:0.05:6, ...
                     'y', [-pi pi], ...
                     'z', [-pi/2 pi/2], ...
                     'directions', [0 pi], ...
                     'time', 0:0.02:5);

% Create acoustic material
freq = 10;          % frequency
acoustics = true;   % acoustic waves
v = 1;              % sound speed
cv = [0.05 0.05];   % coefficients of variation of compressibility and density
corr = 0.0;         % correlation coefficient between compressibility and density
acf = 'exp';        % autocorrelation model
lc = 0.1;           % correlation length

material = MaterialClass(geometry, freq, acoustics, v, cv, corr, acf, lc);

% No intrinsic attenuation
material.Q = Inf; % default value

% Run simulation
obs = radiativeTransfer(geometry, source, material, observation);

% Check the total recorded energy
figure;
plot(obs.t, obs.energy, 'LineWidth', 1.5);
xlabel('Time');
ylabel('Recorded energy');
title('Energy conservation check');
grid on;

% Check the energy density
figure;
semilogy(obs.t, squeeze(obs.energyDensity(10,:,:)), 'LineWidth', 1.5);
xlabel('Time');
ylabel('Recorded energy density');
title('Energy density at a given point');
grid on;
```

## Project Structure

```
├── Examples/                 # Example cases (comparisons with theory live in tests/)
│   ├── tmatrix/              # T-matrix medium study
│   ├── tempdirGif/           # Animated GIFs written by the examples (created on demand, not tracked)
│   ├── LambSEMvsRTE/         # Lamb engine against a 2-D spectral-element solution
│   ├── mainAcoustics.m       # Acoustic wave quick start
│   └── mainElastics.m        # Elastic wave quick start
├── @MaterialClass/           # Material properties, scattering cross-sections, Zoeppritz coefficients
├── +TMatrix/                 # Exact sphere scattering (SpectralLaw 'tmatrix', spheres only)
├── +Comparison/              # Comparison functions against literature
├── solver/                   # Particle initialization, propagation, observation, sources
├── postprocessing/           # Plots and movies: energy diagnostics, channel energies, density surfaces, GIFs,
│                             # meridian-plane snapshots (plotMeridianSlices), clickable legends (legendToggle)
├── export/                   # Configuration export for the C++ engine (export_rtmc_config)
├── interfaceWaves/           # Rayleigh, Scholte and Stoneley interface-wave models (Xu et al. 2021);
│                             # interface channel energies, plane-wave packets (planeWaveParticles)
├── lamb/                     # Near-interface (Lamb) Monte Carlo engine
│   ├── +lamb/                # f-k Green's functions of a planar interface, energy partition, DWN
│   ├── @LambModel/           # Lamb Monte Carlo model (tables, emission, transport, observation)
│   ├── studies/              # Case studies built on the Lamb engine
│   └── doc/                  # Formulation (LambFK_Formulation.tex) and architecture notes
├── tests/
│   ├── unit/                 # Fast checks (sources, solver, T-matrix, interface waves, Lamb tables, +lamb)
│   ├── validation/           # Physical benchmarks (Lamb equipartition, Xu 2021, Milne, examples vs literature)
│   │   ├── interface/        # Interface channels vs Zoeppritz / plane-wave / point-source theory, both engines
│   │   └── source/           # Ballistic source radiation vs the exact P/S cells
│   └── runTests.m            # runTests('unit' | 'validation' | 'all' | <test name>)
├── AddRTMCLib.m              # Setup and path configuration (adds all subfolders)
└── radiativeTransfer.m       # Main solver
```

## Main Functions

| Function | Purpose |
|----------|---------|
| `radiativeTransfer()` | Solver for bounded and unbounded domains, single or multiple materials |
| `MaterialClass()` | Material specification and scattering properties |
| `sourcePointForce()`, `sourceMomentTensor()`, `sourceAcoustic()` | Physical point sources (force, moment tensor, acoustic) |
| `sourceTimeFunction()`, `sourceEnergySpectrum()`, `radiativeTransferBroadband()` | Physical energy of a source with a time function |
| `LambModel()` | Near-interface Lamb Monte Carlo model |
| `runTests()` | Run the test suite (`tests/unit`, `tests/validation`) |

## Input Data Format

The main solver is called as

```matlab
obs = radiativeTransfer(geometry, source, material, observation);
```

where `geometry`, `source`, and `observation` are MATLAB structures, and `material` is a `MaterialClass` object (or a cell array of materials, see *Several materials*). An optional fifth argument sets solver options:

```matlab
opts = struct('eventTime', 0, ...             % source emission time; earlier output times are empty
              'packetSize', 1e5, ...          % particles per packet
              'scatteringAngleNodes', 1e6, ...% nodes of the scattering-angle CDFs
              'binAverage', false, ...        % average over each output time bin (timeSteps = 1 or polarized)
              'polarized', false, ...         % unbounded 3-D Born pure-state transport
              'keepParticles', false, ...     % return the final particle state in obs.particles
              'maxStep', Inf, ...             % sub-step of the Lamb and Rayleigh engines
              'fsbc', 'modeconv');            % free-surface condition of the Rayleigh engine
obs = radiativeTransfer(geometry, source, material, observation, opts);
```

Besides `obs.energyDensity` and `obs.energy` (captured energy, one column per mode), the output contains `obs.aliveEnergy` (surviving energy, including what lies outside the receiver grid), `obs.outsideObservationEnergy`, `obs.age` (time since the event), `obs.launchModeFraction` and `obs.modeLabels`.

#### Given initial particles, custom observables and other engines

Every simulation, including the examples, is solved by `radiativeTransfer`; the following inputs cover the cases that need more than a source and histogram bins:

```matlab
% start from a given particle set (rows: particles; p = true for P waves)
P0 = struct('x', x0, 'dir', d0, 'perp', e0, 'p', isP, 'matIdx', ones(N,1));
src = struct('type', 'particles', 'particles', P0);

% record a row of per-particle SUMS at every output time
observation = struct('time', t, 'observer', @(P,t) [nnz(P.matIdx==1), nnz(P.matIdx==2)]);

obs = radiativeTransfer(geometry, src, material, observation, struct('keepParticles', true));
obs.observed      % time x columns, divided by the number of particles
obs.particles     % final particle state
```

With an observer, the histogram fields of `observation` (`x`, `y`, `z`, `directions`) are optional. The material also selects the propagation engine: a `MaterialClass` (or a cell array of them) for the radiative transfer of body waves, a `LambModel` for the near-interface Lamb engine (`source.type = 'lamb'` emits from a `lamb.PointSource`), or a model from `RayleighModel` for coupled body/Rayleigh waves (Xu et al. 2021). The Lamb and Rayleigh engines are observed through an observer and advance between output times in sub-steps of at most `opts.maxStep`; `opts.fsbc` selects the free-surface condition of the Rayleigh engine (`'modeconv'` or `'mirror'`).

### Geometry

```matlab
geometry = struct('dimension', 3, 'frame', 'cylindrical');
```

Available fields:

| Field       | Type                   | Description                                                                                                    |
| ----------- | ---------------------- | -------------------------------------------------------------------------------------------------------------- |
| `dimension` | integer                | Spatial dimension, `2` or `3`. For elastic 2D simulations, the implemented model corresponds to the in-plane P-SV case.|
| `frame`     | char                   | Observation frame: `'spherical'` (default), `'cylindrical'`, or `'cartesian'`. |
| `bnd`       | struct array (optional)| Boundary definitions. By default the domain is unbounded.                                                     |

The boundary structure has the form

```matlab
geometry.bnd(i) = struct('dir', dir, 'val', val, 'type', type);
```

where:

| Field     | Meaning                                                                     |
| --------- | --------------------------------------------------------------------------- |
| `dir = 1` | Plane boundary normal to the `x` direction, located at `x = val`.           |
| `dir = 2` | Plane boundary normal to the `y` direction, located at `y = val`.           |
| `dir = 3` | Plane boundary normal to the `z` direction, located at `z = val`.           |
| `dir = 4` | Cylindrical boundary of radius `val` around the `z` axis.                   |
| `dir = 5` | Spherical boundary of radius `val` around the origin.                       |
| `val`     | Boundary coordinate or radius.                                              |
| `type`    | `'reflective'` (default) or `'absorbing'`. |

Example:

```matlab
geometry.bnd(1) = struct('dir', 3, 'val', 0);
```

defines a reflective plane boundary at `z = 0`. For elastic waves a reflective boundary uses the Zoeppritz coefficients of the material against air (`MaterialClass.ZoeppritzVsAir`); the small energy transmitted into the air is given to the converted reflected mode, so the boundary conserves energy.

Propagation engine (`material.timeSteps = 0`, the default): an unbounded single material goes through `propagateParticleSmallDt` (small time steps, scattering and intrinsic attenuation, no boundary code; exact free flight when there is neither scattering nor attenuation); any boundary or several materials go through `propagateParticleMultiMaterial`. `timeSteps = 1` uses the event-driven `propagateParticle` (unbounded only).

#### Several materials

Pass a cell array of materials and tag the interfaces with the two material indices they separate:

```matlab
material = {matCore, matShell};                     % particles start in material{1}
geometry.bnd(1) = struct('dir', 5, 'val', 0.5, 'type', 'reflective', 'mat', [1 2]);   % sphere r = 0.5
geometry.bnd(2) = struct('dir', 5, 'val', 1.0, 'type', 'reflective', 'mat', []);      % outer surface
obs = radiativeTransfer(geometry, source, material, observation);
```

For elastic waves `obs.energy` has one row per time and two columns, P and S energy; `sum(obs.energy, 2)` is the total, which stays equal to 1 without absorbing boundaries or intrinsic attenuation.

`dir` = 1, 2 or 3 gives a plane normal to x, y or z (layered media), 4 a cylinder around z, 5 a sphere (concentric shells). P, SV and SH particles are reflected or transmitted, with mode conversion, by the solid-solid or solid-fluid Zoeppritz coefficients. Boundaries without `mat` behave as in the single-material case.

#### Interface channels

Energies at a planar interface z = 0 are split into channels named by mode and medium, the same for the Zoeppritz engine (`MaterialClass`) and the Lamb engine (`LambModel`):

| Channel | Meaning |
|---|---|
| `P1`, `SV1`, `SH1` | P, SV and SH energy in medium 1 (z > 0, the incidence or source side) |
| `P2`, `SV2`, `SH2` | P, SV and SH energy in a solid medium 2 (z < 0) |
| `Pf` | energy in a fluid medium (no shear) |
| `iw` | interface wave: Rayleigh (free surface), Scholte (solid-fluid), Stoneley (solid-solid) |
| `leaky` | leaky interface waves |

SV and SH are the projections of the S polarization on the plane of incidence (normal z) and on its normal. Plane-wave theory: `lamb.energy.rtCoefficients`; point-source channel powers: `lamb.rte.channelQ`. `channelEnergies`, `energyTimeSeries`, `energyDensity` and `planeWaveParticles` (interfaceWaves/) measure them with this convention; tests/validation/interface checks them against theory for both engines.

### Source

Available fields:

| Field             | Type                            | Description                                                                                                 |
| ----------------- | ------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `numberParticles` | integer                         | Number of Monte Carlo particles.                                                                            |
| `type`            | char                            | `'point'` (default), `'plane'`, or `'disk'`. Disk sources are available in 3D only.                          |
| `position`        | vector                          | Source position in Cartesian coordinates. In 2D, `[x y]` is accepted and internally converted to `[x y 0]`. |
| `lambda`          | float                           | Width of the Gaussian initial spatial distribution. For plane and disk sources, the standard deviation along the source normal is `lambda/2`. |
| `direction` | char, numeric vector, or scalar axis index | For point sources, use `'uniform'` (default), `'outgoing'`, or `'upper'`. For plane and disk sources, this defines both the source normal and propagation direction. Use a 3-component vector such as `[0 0 1]`, or an axis index `±1`, `±2`, or `±3`. |
| `radial`          | function/distribution, optional | User-defined radial distribution for point sources.                                                         |
| `extent` | scalar or vector | Source aperture size. For a rectangular plane source, use `[L1 L2]`. For a circular plane aperture or disk source, use a scalar radius `R`. |
| `aperture`        | char, optional                  | Plane-source aperture: `'rectangle'` (default) or `'circle'`.                                 |
| `polarization` | char, elastic only | Initial wave mode for elastic simulations. Use `'P'` (default) for compressional-wave particles or `'S'` for shear-wave particles. |

Despite its historical name, `source.lambda` is a source-packet width, not
the physical wavelength. For a single-frequency elastic calculation, the
physical wavelengths are `vp/freq` and `vs/freq`; frequency enters the
frequency-dependent scattering and attenuation operators.

For a point source, `source.direction` can be:

| Value                  | Meaning                                                                                                    |
| ---------------------- | ---------------------------------------------------------------------------------------------------------- |
| `'uniform'` (default) | Isotropic source direction.                                                                                |
| `'outgoing'`           | Initial propagation direction is aligned with the initial particle position relative to the source center. |
| `'upper'`              | Isotropic source over the upper hemisphere. In 3D, the finite-width initial source packet is also confined to the upper half-space, allowing its center to lie on a lower boundary at `z = 0`. |

A disk source is a plane wave with a circular aperture. Particle positions
are sampled uniformly over a disk of radius `source.extent`, centered at
`source.position` and normal to `source.direction`. Every particle propagates
along `source.direction`; no additional radiation parameter is required.

```matlab
source = struct('numberParticles', 1e6, ...
                'type', 'disk', ...
                'position', [0 0 0], ...
                'extent', 1, ...
                'direction', 3, ...
                'lambda', 0.05);
```

#### Physical sources: point force, moment tensor, acoustic source

`sourcePointForce`, `sourceMomentTensor` and `sourceAcoustic` build 3-D point sources with the exact far-field radiation of a force, a seismic moment tensor (Aki & Richards 2002, Ch. 4) or an acoustic volume injection and/or force:

```matlab
opts   = struct('position', [0 0 0], 'numberParticles', 1e6);       % optional 'lambda' (default 0)
source = sourcePointForce([0 0 1], vp, vs, rho, opts);                  % force vector F [N]
source = sourceMomentTensor(M, vp, vs, rho, opts);                      % symmetric 3x3 M [N m]
source = sourceMomentTensor([strike dip rake M0], vp, vs, rho, opts);   % double couple (degrees, N m), x north, y east, z down
source = sourceAcoustic(Q, F, c, rho, opts);                            % volume rate Q [m^3/s] and/or force F [N]
obs = radiativeTransfer(geometry, source, material, observation);
```

`source.fP` and `source.fS` are the energy fractions radiated in P and S by the physical source. `opts.launchMode` selects `'mixed'` (default: each particle is P or S with these fractions), `'P'` or `'S'` (conditional launch of one mode with its own angular law). Directions follow the energy radiation pattern of the launched mode, S particles are polarized along the far-field S amplitude, and `lambda` is an optional numerical position jitter (default `0`, the point-source limit). The acoustic source radiates as `(rho c Q + n.F)^2`: monopole, dipole, or their cardioid. Several sources can be combined as a cell array with `.fraction` fields; the particle counts are allocated once over all sources and modes before packetization.

#### Broadband (physical energy)

A monochromatic run is a unit-energy response. The physical P and S energy of a source with a time function follows from `sourceTimeFunction` (`'ricker'`, `'ormsby'`, `'toneburst'`, `'sampled'`), `sourceEnergySpectrum` (absolute energy per angular frequency) and `radiativeTransferBroadband`, which composes monochromatic responses over frequency bands (`materialFactory(f_Hz)` returns the material at each frequency):

```matlab
wave     = sourceTimeFunction('ricker', struct('f0', 10, 'delay', 0));
spectrum = sourceEnergySpectrum(source, wave);
out      = radiativeTransferBroadband(geometry, spectrum, @(f) makeMaterial(f), observation, opts);
```

`Examples/BroadbandSourcesElastic3D.m` (explosion + double couple in a Gaussian medium, checked against the P/S conversion ODE `modalRelaxation`) and `Examples/BroadbandSourcesAcoustic3D.m` (monopole + dipole in an exponential medium) combine a Ricker and an external sampled waveform.

### Observation

The observation structure defines the histogram bins used to record particle energy.

| Field        | Description                                                                               |
| ------------ | ----------------------------------------------------------------------------------------- |
| `x`          | First spatial bin coordinate. Its meaning depends on `geometry.frame`.                    |
| `y`          | Second spatial/angular bin coordinate.                                                    |
| `z`          | Third spatial/angular bin coordinate, used in 3D.                                  |
| `directions` | Bins for the angle between the propagation direction and the position vector. When resolved, the density is per unit of cos(angle) in 3D and per radian in 2D. |
| `time`       | Observation times.                                                                        |

Only two variables among `x`, `y`, `z`, and `directions` should have more than one bin, because the code stores two-dimensional histograms. `directions` is an angle in `[0, pi]`. Use `directions = [0 pi]` when you want to integrate over all propagation directions.

Frame conventions:

| Frame           | Meaning of `x` | Meaning of `y`               | Meaning of `z`                     |
| --------------- | -------------- | ---------------------------- | ---------------------------------- |
| `'cartesian'`   | Cartesian `x`  | Cartesian `y`                | Cartesian `z`                      |
| `'cylindrical'` | Radius `r`     | Azimuth angle in `[-pi, pi]` | Cartesian `z`                      |
| `'spherical'`   | Radius `r`     | Azimuth angle in `[-pi, pi]` | Elevation angle in `[-pi/2, pi/2]` |

### Material

Materials are created with

```matlab
material = MaterialClass(geometry, freq, acoustics, v, cv, corr, acf, lc);
```

where:

| Argument / field | Description                                                                                                                            |
| ---------------- | -------------------------------------------------------------------------------------------------------------------------------------- |
| `geometry`       | Geometry structure.                                                                                                                    |
| `freq`           | Frequency in Hz.                                                                                                                       |
| `acoustics`      | `true` for acoustic waves, `false` for elastic waves.                                                                                  |
| `v`              | Sound speed for acoustics, or `[vp vs]` for elastics.                                                                                  |
| `cv`             | Coefficients of variation of the fluctuating material parameters.                                                                      |
| `corr`           | Correlation coefficient(s) between fluctuating material parameters.                                                                    |
| `acf`            | Autocorrelation model.                                                                                                                 |
| `lc`             | Correlation length.                                                                                                                    |
| `material.Q` | Intrinsic quality factor. Default: `Inf`, meaning no intrinsic attenuation. For acoustics, use a scalar. For elastic waves, use either a scalar value for both modes or `[QP QS]`. |

`material.scatteringModel` identifies how the DSCS is constructed. Its default
is `'parameterFluctuations'`; `MaterialClass.polycrystal3D` selects
`'polycrystal'` automatically. `material.correlationStructure` describes the
directional structure of the correlation statistics and is currently
`'isotropic'`. The future `'anisotropic'` option refers to direction-dependent
correlation structure, not merely to angle-dependent scattering.

For acoustic waves,

```matlab
cv   = [CV_kappa, CV_rho]; % coefficients of variation of compressibility and density
corr = corr_kappa_rho;     % correlation coefficient between compressibility and density
```

where `kappa` and `rho` are compressibility and mass density, respectively.

For elastic waves,

```matlab
cv   = [CV_lambda, CV_mu, CV_rho];                     % coefficients of variation of Lamé parameters and density
corr = [corr_lambda_mu, corr_lambda_rho, corr_mu_rho]; % mutual correlation coefficients
```

where `lambda` and `mu` are Lamé coefficients. The code uses direct fluctuations of `lambda`, `mu`, and `rho`.

### User-Defined Differential Scattering Cross Sections

Elastic scattering operators can be supplied directly before calling the solver:

```matlab
material.sigma = {sigmaPP, sigmaPS; ...
                  sigmaSP, sigmaSS};
obs = radiativeTransfer(geometry, source, material, observation);
```

Rows identify the incident mode and columns identify the scattered mode. Each
entry must be a vectorized function handle of the scattering angle `theta` in
radians. The operator unit is inverse time, and its angular integral is the
Poisson scattering rate used by the random walk. If a model provides a spatial
differential cross section `OmegaIJ` in inverse length, convert it with

```matlab
sigmaIJ = @(theta) velocityIncident .* OmegaIJ(theta);
```

### Homogeneous Media

Zero material-property fluctuations are valid inputs. For example, use
`[0 0]` for the compressibility and density coefficients of variation in an
acoustic medium, or `[0 0 0]` for the Lamé-parameter and density coefficients
of variation in an elastic medium. The resulting differential and total
scattering cross-sections are zero, while the mean free times and paths are
infinite. Particles therefore propagate ballistically, with any prescribed
boundary interactions and intrinsic attenuation still applied.

The solver reports this case once at the beginning of a run. An exactly zero
user-defined DSCS channel is also accepted, allowing mode conversion to be
disabled without introducing an artificial small scattering rate.

### 3-D Polycrystals

`MaterialClass.polycrystal3D` creates a ready-to-use elastic material. It
implements the generalized Weaver framework, uses the validated
Kube-Turner inner products in `@MaterialClass/InnerProducts.m`, and collapses the two
degenerate shear polarizations into the solver's S mode:

```matlab
frequency = 5e6;
a = 50e-6;

% Names and symbols are case-insensitive: 'Al', 'aluminum', and
% 'ALUMINIUM' are equivalent, for example.
material = MaterialClass.polycrystal3D( ...
    geometry,frequency,'alphaIron','exp',a);
obs = radiativeTransfer(geometry,source,material,observation);
```

The exponential parameter `a` is the decay length scale in
`eta(r)=exp(-r/a)`. The resulting dimensional spectral TPCF uses the
`(2*pi)^(-3)` factor of our Fourier convention. The selected TPCF is stored in
`material.TPCF`, while the single-crystal data are stored in
`material.singleCrystal`.

The available 3-D polycrystal TPCF models are:

| Model | Parameter | Description |
| --- | --- | --- |
| `'exp'` or `'exponential'` | Correlation length `a` | `eta(r)=exp(-r/a)` |
| `'spherical'` | Grain diameter `D` | Spherical grains of the same diameter |
| `'Arguelles'` | GSD structure | Exponential kernel averaged over the GSD (Poisson statistics) |
| `'Sha'` | GSD structure | Spherical kernel averaged over the GSD (spherical grains) |
| `'ShengKhazaie'` or `'SK'` | GSD structure | Volume-weighted spherical kernel averaged over the GSD |

The canonical stored model name is `ShengKhazaie`. Model names supplied by
the user are case-insensitive. For the Arguelles model, the exponential
kernel is `exp(-2*r/D)`; consequently, its zero-width GSD limit is the
existing exponential model with `a=D/2`.

The GSD-dependent models accept lognormal, Gamma, Weibull, and
truncated-normal diameter distributions. All four use the same input fields:

```matlab
grainSizeDistribution = struct( ...
    'type','gamma', ...
    'meanDiameter',100e-6, ...
    'standardDeviation',35e-6);

material = MaterialClass.polycrystal3D( ...
    geometry,frequency,'alphaIron', ...
    'ShengKhazaie',grainSizeDistribution);
```

Set `type` to `'lognormal'`, `'gamma'`, `'weibull'`, or
`'truncatedNormal'`. Spaces, hyphens, underscores, and capitalization in the
distribution name are ignored. The specified mean and standard deviation
always describe the final positive diameter distribution. In the
truncated-normal case, the code calculates the parameters of an underlying
Gaussian conditioned on `D > 0`; consequently, its coefficient of variation
must be smaller than one.

These models evaluate the spectral TPCF directly using moment-weighted
diameter quadrature. They do not first sample the real-space TPCF and therefore
require neither a lag-distance grid nor a Fourier-transform cutoff. The
quadrature is constructed once with the material and does not run for every
Monte Carlo particle.

`MaterialClass.singleCrystalProperties` returns the named material as one
structure containing its name, symmetry, density, 6-by-6 stiffness
matrix in [Pa], and independent stiffness constants:

```matlab
crystal = MaterialClass.singleCrystalProperties('alphaIron');
```

A custom single-crystal structure containing at least `rho` and `C` can be
supplied in place of the name. A user-defined dimensional spectral TPCF is
also accepted directly:

```matlab
etaTilde = @(q) myPolycrystalSpectrum(q);
material = MaterialClass.polycrystal3D( ...
    geometry,frequency,crystal,etaTilde);
```

The `polycrystal3D` method calculates only the differential operators stored in `material.sigma`.
The `radiativeTransfer` preparation then calculates the 2-by-2 total
cross-section matrix `material.Sigma`, its inverse angular CDFs, and the P- and
S-wave mean free times and paths.

`Examples/PolycrystalElastic3D.m` is a complete bounded case study (without
considering the surface (Rayleigh) mode). It uses a compact P-wave point 
source in a 3 mm diameter by 3 mm long cylindrical alpha-iron sample. 
From the repository root, run:

```matlab
run('Examples/PolycrystalElastic3D.m')
```

Additional grain-size distribution families can be added independently of
the TPCF kernel and of the general random-parameter spectra described below.

### Autocorrelation and Power Spectral Density Models

The argument `acf` selects the autocorrelation / power spectral density model used to compute the differential scattering cross-sections.

Currently supported options include:

| `acf` value            | Description                                                         |
| ---------------------- | ------------------------------------------------------------------- |
| `'exp'`                | Exponential correlation model.                                      |
| `'gaussian'`           | Gaussian correlation model.                                         |
| `'power_law'`          | Power-law correlation model.                                        |
| `'VonKarman'`          | von Kármán correlation model. Requires `material.SpectralParam.nu`. |
| `'triangular'`         | Triangular spectral model (2D and 3D only).                         |
| `'low_pass'`           | Low-pass spectral model (2D and 3D only).                           |
| `'monodispersesphere'` | Randomly placed hard spheres/disks (Percus-Yevick). Parameters `SpectralParam.rhoS` (volume fraction) and `SpectralParam.Diam`. In 3D the PSDF is built directly in wavenumber space, so `Phi(0) = 1/(6 pi^2)`. |
| `'image'`              | Spectrum estimated from an image or binary microstructure.          |
| `'Imported'`           | User-imported autocorrelation function, `material.ImportPSDF(R, r)`; `Lc` and `Phi` follow from `CalcLc` and `CalcPhi` in `material.d` dimensions. |
| `'tmatrix'`            | Exact scattering by spheres (partial-wave T-matrix) instead of Born. See below. |

#### Spheres: `'tmatrix'`

For spherical inclusions with strong contrast, the DSCS can be computed from exact single-sphere scattering (`+TMatrix`) instead of the Born approximation:

```matlab
material.SpectralLaw   = 'tmatrix';
material.SpectralParam = struct('SphereRadius', a, 'SphereVolumeFraction', phi, ...
    'HostPhase',      struct('lam', lam1, 'mu', mu1, 'rho', rho1), ...
    'InclusionPhase', struct('lam', lam2, 'mu', mu2, 'rho', rho2), ...
    'StructureFactor', Sq);                % optional handle S(q); omitted = 1 (independent spheres)
material.CalcSigma;
```

`sigma_ij(theta) = v_i n0 |f_ij(theta)|^2 S(q_ij)` with `n0` the number density of spheres. `TMatrix.structureFactor` estimates `S(q)` from files of sphere centres. The second and third outputs of `TMatrix.calcSigma(material)` are the effective velocities and scattering attenuations from Foldy's formula `K^2 = k^2 + 4 pi n0 f(0)`; they are informative only, transport uses `material.vp` and `material.vs`. Elastic media only.

### Autocorrelation Normalization

The code assumes that the random medium is statistically homogeneous and isotropic. Therefore, the normalized autocorrelation function depends only on the lag distance `r`:

```text
R = R(r),     with R(0) = 1.
```

The analytical ACF models are written in terms of the normalized lag distance `s = r / Lc` where `Lc` is the correlation length. The correlation length is defined from the dimensional ACF as follows:

```text
1D:  Lc   = 2 * int_0^inf R(r) dr

2D:  Lc^2 = 2 * int_0^inf r * R(r) dr

3D:  Lc^3 = 3 * int_0^inf r^2 * R(r) dr
```

Equivalently, if the ACF is written as a dimensionless function of `s = r/Lc`, then the normalized models satisfy

```text
1D:  1 = 2 * int_0^inf R(s) ds

2D:  1 = 2 * int_0^inf s * R(s) ds

3D:  1 = 3 * int_0^inf s^2 * R(s) ds
```

### Intrinsic Attenuation

Intrinsic attenuation can be included through the quality factor `material.Q`.

```matlab
material.Q = Inf;       % default: no intrinsic attenuation
material.Q = 100;       % for acoustic waves
material.Q = [200 100]; % for elastic waves: [QP QS]
```

For acoustic waves, intrinsic attenuation is applied deterministically to the estimated energy at each observation time:

```text
E(t) = E_without_attenuation(t) * exp(-omega*t/Q)
```

This avoids the additional Monte Carlo variance that would result from randomly removing acoustic particles.

For elastic waves, intrinsic attenuation is modeled by stochastic killing of particles during propagation because P and S waves can have different quality factors. For a time step `dt`, particles are removed with probability

```text
pKill = 1 - exp(-omega*dt/Q)
```

where `omega = 2*pi*material.Frequency` is the angular frequency.

## Theoretical Background

The code implements the radiative transfer equation approach described in:

- **Ryzhik, L., Papanicolaou, G. and Keller, J.B.**, 1996. *Transport equations for elastic and other waves in random media*. Wave Motion, 24(4), pp. 327-370. [DOI](https://doi.org/10.1016/S0165-2125(96)00021-2)

Results are validated against these key papers:

1. **Paasschens, J.C.J.**, 1997. *Solution of the time-dependent Boltzmann equation*. Physical Review E, 56(1), pp. 1135-1141. [DOI](https://doi.org/10.1103/PhysRevE.56.1135)
2. **Yoshimoto, K.**, 2000. *Monte Carlo simulation of seismogram envelopes in scattering media*. Journal of Geophysical Research: Solid Earth, 105(B3), pp. 6153-6161. [DOI](https://doi.org/10.1029/1999JB900437)
3. **Nakahara, H. and Yoshimoto, K.**, 2011. *Radiative transfer of elastic waves in two-dimensional isotropic scattering media: Semi-analytical approach for isotropic source radiation*. Earth, Planets and Space, 63, pp. 459-468. [DOI](https://doi.org/10.5047/eps.2011.03.006)
4. **Hoshiba, M.**, 1991. *Simulation of multiple-scattered coda wave excitation based on the energy conservation law*. Physics of the Earth and Planetary Interiors, 67(1-2), pp. 123-136. [DOI](https://doi.org/10.1016/0031-9201(91)90066-Q)
5. **Sato, H.**, 1994. *Multiple isotropic scattering model including P-S conversions for the seismogram envelope formation*. Geophysical Journal International, 117(2), pp. 487-494. [DOI](https://doi.org/10.1111/j.1365-246X.1994.tb03946.x)

Other models implemented in the code:

- **Foldy, L.L.**, 1945. *The multiple scattering of waves. I. General theory of isotropic scattering by randomly distributed scatterers*. Physical Review, 67, pp. 107-119. [DOI](https://doi.org/10.1103/PhysRev.67.107)
- **Linton, C.M. and Martin, P.A.**, 2006. *Multiple scattering by multiple spheres: a new proof of the Lloyd-Berry formula for the effective wavenumber*. SIAM Journal on Applied Mathematics, 66(5), pp. 1649-1668. [DOI](https://doi.org/10.1137/050636401)
- **Xu, Z., Margerin, L. and Mikesell, T.D.**, 2021. *Monte Carlo simulations of coupled body- and Rayleigh-wave multiple scattering in elastic media*. Geophysical Journal International, 228, pp. 1213-1236. [DOI](https://doi.org/10.1093/gji/ggab370)
- **Aki, K. and Richards, P.G.**, 2002. *Quantitative Seismology*, 2nd ed. University Science Books (ISBN 978-0-935702-96-5).

### Monte Carlo Method References

The implementation is based on the Monte Carlo method. Additional details on this methodology can be found in:

- **Gomez, C. and Pinaud, O.**, 2018. *Monte Carlo methods for radiative transfer with singular kernels*. SIAM Journal on Scientific Computing, 40(3), pp. A1714-A1741. [DOI](https://doi.org/10.1137/17M1134755)
- **Lapeyre, B., Pardoux, E. and Sentis, R.**, 2003. *Introduction to Monte Carlo methods for transport and diffusion equations*. Vol. 6. OUP Oxford. [DOI](https://doi.org/10.1093/oso/9780198525929.001.0001)
- **Margerin, L., Campillo, M. and Van Tiggelen, B.**, 2000. *Monte Carlo simulation of multiple scattering of elastic waves*. Journal of Geophysical Research: Solid Earth, 105(B4), pp. 7873-7892. [DOI](https://doi.org/10.1029/1999JB900359)

## Publications

- **de Abreu Corrêa, L., Khazaie, S., Gomez, C. and Cottereau, R.**, 2026. *Quantitative error assessment of radiative transfer approximations of acoustic wave energies in unbounded and bounded random media*. Wave Motion, p.103715. [DOI](https://doi.org/10.1016/j.wavemoti.2026.103715)

## How to Cite

If you use this code in your research, please cite the following paper:

```bibtex
@article{CorreaKhazaieGomezCottereau2026,
  title   = {Quantitative error assessment of radiative transfer approximations of acoustic wave energies in unbounded and bounded random media},
  author  = {de Abreu Corr{\^e}a, L. and Khazaie, S. and Gomez, C. and Cottereau, R.},
  journal = {Wave Motion},
  pages   = {103715},
  year    = {2026},
  doi     = {10.1016/j.wavemoti.2026.103715}
}
```

This helps us track the use of the code and supports further development.

## Support & Documentation

- **Examples**: See [Examples/](Examples/) directory for complete workflows
- **Validation**: run `runTests('validation')` ([tests/runTests.m](tests/runTests.m)); `tests/validation/testExamples.m` reproduces the published isotropic/anisotropic results

## Contributing & Support

For questions, bug reports, or contributions:

- **Lead Maintainer:** [Régis Cottereau](mailto:cottereau@lma.cnrs-mrs.fr) — Laboratoire de Mécanique et d'Acoustique (LMA), CNRS, Marseille
- **Contributors:** 
  - [Lúcio de Abreu Corrêa](mailto:de-abreu-correa@lma.cnrs-mrs.fr) — Laboratoire de Mécanique et d'Acoustique (LMA), CNRS, Marseille
  - [Shahram Khazaie](mailto:Shahram.Khazaie@univ-nantes.fr) — Institut de Recherche en Génie Civil et Mécanique (GeM), Nantes Université

## License

This project is licensed under the **GNU General Public License v3.0** — see [LICENSE](LICENSE) for details.
