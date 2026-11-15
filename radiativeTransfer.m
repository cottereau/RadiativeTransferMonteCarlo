function obs = radiativeTransfer( geometry, source, material, observation, opts )
%RADIATIVETRANSFER  Monte Carlo solution of the radiative transfer equation.
%   obs = radiativeTransfer(geometry, source, material, observation)
%   obs = radiativeTransfer(geometry, source, material, observation, opts)
%
%   Monochromatic unit-energy response to a source event. material is a
%   MaterialClass object, or a cell array {mat1, mat2, ...} for several regions
%   separated by geometry.bnd(k).mat = [i j] interfaces (particles start in
%   material{1}, which also supplies acoustics, Frequency and Q).
%   material can also be a LambModel (near-interface Lamb engine) or a model
%   from RayleighModel (coupled body/Rayleigh waves, Xu et al. 2021).
%   source is a source structure (point, plane, disk, or a physical source from
%   sourcePointForce / sourceMomentTensor / sourceAcoustic) or a cell array of
%   sources with .fraction fields. source.type = 'particles' starts from a given
%   particle set (source.particles, fields x, dir, perp, p and any per-particle
%   field such as matIdx, mode or E); source.type = 'lamb' emits from a
%   lamb.PointSource (source.pointSource, options in source.options) with the
%   Lamb engine.
%
%   observation.observer = @(P,t) returns a row vector of per-particle SUMS at
%   each output time t (e.g. energy per channel); obs.observed (time x columns)
%   is their total over all packets divided by the number of particles. With an
%   observer the histogram fields of observation are optional. The Lamb and
%   Rayleigh engines are observed only through an observer.
%
%   opts (all optional):
%     eventTime            source emission time; earlier observation times are empty (0)
%     packetSize           particles per packet (1e5)
%     scatteringAngleNodes nodes of the scattering-angle CDFs (1e6)
%     polarized            unbounded 3-D Born pure-state transport (false)
%     maxPolarizedParticles particle budget of the polarized path (1e6)
%     binAverage           record at each output time the average over its time bin
%                          (midpoints between output times, clipped at the event);
%                          each particle is observed at its own uniform random time
%                          in the bin. Requires polarized transport or timeSteps = 1 (false)
%     keepParticles        return the final particle state in obs.particles (false)
%     maxStep              largest propagation sub-step of the Lamb and Rayleigh engines (Inf)
%     fsbc                 free-surface condition of the Rayleigh engine: 'modeconv' or 'mirror'
%
%   obs.energy is the captured energy [time, mode] (modes P, S for elastic waves);
%   obs.aliveEnergy also counts the surviving energy outside the receiver grid.

simulationTimer = tic;
% multi-material: material = {mat1, mat2, ...} with geometry.bnd(k).mat = [i j]
% interfaces (propagateParticleMultiMaterial); particles start in material{1};
% material{1} also supplies acoustics/Frequency/Q/timeSteps below.
matArray = {};
if iscell(material)
    matArray = material;
    material = matArray{1};
end
% propagation engine, chosen by the material
if isa(material,'LambModel')
    engine = 'lamb';
elseif isstruct(material) && isfield(material,'rateRtot')
    engine = 'rayleigh';
else
    engine = 'rte';
end
isRTE = strcmp(engine,'rte');

% options
if nargin < 5, opts = struct; end
if ~isstruct(opts) || ~isscalar(opts), error('RTE:Options','Options must be a scalar structure.'); end
defaults = struct('eventTime',0,'packetSize',1e5,'scatteringAngleNodes',1e6, ...
    'polarized',false,'maxPolarizedParticles',1e6,'binAverage',false, ...
    'keepParticles',false,'maxStep',Inf,'fsbc','modeconv');
names = fieldnames(defaults);
if any(~ismember(fieldnames(opts),names)), error('RTE:Options','Unknown solver option.'); end
for j = 1:numel(names)
    if ~isfield(opts,names{j}), opts.(names{j}) = defaults.(names{j}); end
end
validateattributes(opts.eventTime,{'numeric'},{'real','finite','scalar'});
validateattributes(opts.packetSize,{'numeric'},{'real','finite','scalar','integer','positive','<=',flintmax});
validateattributes(opts.scatteringAngleNodes,{'numeric'},{'real','finite','scalar','integer','>=',16});
if ~islogical(opts.binAverage) || ~isscalar(opts.binAverage)
    error('RTE:Options','binAverage must be a logical scalar.');
end
if ~islogical(opts.polarized) || ~isscalar(opts.polarized)
    error('Source:PolarizedOptions','polarized must be a logical scalar.');
end
validateattributes(opts.maxPolarizedParticles,{'numeric'}, ...
    {'real','finite','scalar','integer','positive'});
if ~islogical(opts.keepParticles) || ~isscalar(opts.keepParticles)
    error('RTE:Options','keepParticles must be a logical scalar.');
end
validateattributes(opts.maxStep,{'numeric'},{'real','scalar','positive'});

% user observer
observer = [];
if isfield(observation,'observer')
    observer = observation.observer;
    observation = rmfield(observation,'observer');
    if ~isa(observer,'function_handle')
        error('RTE:Observer','observation.observer must be a function handle @(P,t).');
    end
end
if ~isRTE && isempty(observer)
    error('RTE:Observer','The %s engine is observed through observation.observer.', engine);
end

% physics
d = geometry.dimension;
validateattributes(d,{'numeric'},{'scalar','integer','>=',2,'<=',3});
if ~isfield(geometry,'frame')
    geometry.frame = 'spherical'; % default frame is spherical
end
if isRTE
    acoustics = material.acoustics;
else
    acoustics = false;
    if opts.polarized || opts.binAverage
        error('RTE:Options','polarized and binAverage apply to the MaterialClass engine only.');
    end
end
observation = defaultObservationBins(observation, geometry, d);
hasBoundaries = isfield(geometry,'bnd') && ~isempty(geometry.bnd);
if isRTE && opts.polarized && (d~=3 || acoustics || material.d~=3 || ~isempty(matArray) || ...
        ~strcmp(material.scatteringModel,'parameterFluctuations') || ...
        ~strcmp(material.correlationStructure,'isotropic') || ...
        ~isa(material.Phi,'function_handle') || material.timeSteps~=1 || hasBoundaries || ...
        (~isempty(material.Q) && any(isfinite(material.Q))))
    error('Source:PolarizedScope', ['Polarized transport currently requires an unbounded ', ...
        '3D elastic single material with timeSteps=1 and no intrinsic attenuation.']);
end

% sources
if iscell(source), sourceList = source; else, sourceList = {source}; end
if isempty(sourceList), error('Source:InvalidSource','At least one source is required.'); end
for j = 1:numel(sourceList)
    s = sourceList{j};
    if ~isstruct(s) || ~isscalar(s), error('Source:InvalidSource','Sources must be scalar structures.'); end
    if isfield(s,'type') && any(strcmp(s.type,{'point_force','moment_tensor','acoustic'}))
        physicalSourceForContext(s,d,acoustics,material);
    end
end
if isfield(sourceList{1},'numberParticles')
    N = sourceList{1}.numberParticles;
elseif isfield(sourceList{1},'type') && strcmp(sourceList{1}.type,'particles')
    N = size(sourceList{1}.particles.x,1);
elseif iscell(source)
    N = 1e5;
else
    error('Source:MissingSourceField','Source requires numberParticles.');
end
validateattributes(N,{'numeric'},{'real','finite','scalar','integer','positive','<=',flintmax});
N = double(N);
if opts.polarized && N>opts.maxPolarizedParticles
    error('Source:PolarizedBudget','Polarized particle count exceeds the explicit budget.');
end

% material checks (MaterialClass engine)
useAcousticAttenuation = false;
if isRTE
if ~isempty(material.Frequency)
    validateattributes(material.Frequency,{'numeric'},{'real','finite','scalar','nonnegative'});
end
validateattributes(material.timeSteps,{'numeric'},{'scalar','integer','>=',0,'<=',1});
if ~isempty(material.Q)
    validateattributes(material.Q,{'numeric'},{'real','positive','vector','nonnan'});
    if ~(isscalar(material.Q) || (~acoustics && numel(material.Q)==2))
        error('RTE:QualityFactor','Q must be scalar or an elastic [QP QS] pair.');
    end
end
useAcousticAttenuation = acoustics && ~isempty(material.Q) && isfinite(material.Q(1));
if ~isempty(material.Q) && any(isfinite(material.Q)) && isempty(material.Frequency)
    error('RTE:FrequencyRequired','Finite Q requires a material frequency.');
end
if ~acoustics && isscalar(material.Q) && isfinite(material.Q)
    warning(['Only one quality factor was provided for an elastic simulation. ', ...
             'The same value Q = %g will be used for both P and S waves.'], material.Q);
end
if isempty(matArray) && material.timeSteps==1
    if hasBoundaries
        error('RTE:UnsupportedBoundary','Boundary propagation requires timeSteps=0.');
    end
    if ~acoustics && ~isempty(material.Q) && any(isfinite(material.Q))
        error('RTE:UnsupportedAttenuation','Elastic attenuation requires timeSteps=0.');
    end
end
if opts.binAverage && (~isempty(matArray) || (~opts.polarized && material.timeSteps~=1))
    error('RTE:BinAverage','binAverage requires polarized transport or timeSteps=1 (single material).');
end
end

% source populations allocated once, then cut into packets
plan = sourcePacketPlan(source,N,d,acoustics);
packets = zeros(0,3);                       % [plan group, particle count, row offset]
for g = 1:numel(plan)
    remaining = plan(g).count;  offset = 0;
    while remaining > 0
        count = min(double(opts.packetSize),remaining);
        packets(end+1,:) = [g count offset]; %#ok<AGROW>
        remaining = remaining - count;  offset = offset + count;
    end
end
Np = size(packets,1);

% observation
[obs,E,bins,ibins,vals,Nt,t] = initializeObservation(geometry,acoustics,observation,N);
E = double(E);  nmodes = 1+~acoustics;
age = t - double(opts.eventTime);
aliveCounts = zeros(Nt,nmodes);  launched = zeros(1,nmodes);
% time bins for binAverage: midpoints between output times, symmetric at the ends
a = age(:);  edges = [a(1); (a(1:end-1)+a(2:end))/2; a(end)];
if Nt>1, edges([1 end]) = [a(1)-(a(2)-a(1))/2; a(end)+(a(end)-a(end-1))/2]; end

% prepare scattering cross sections (only needed after the event)
prepared = isRTE && any(age>0);
if prepared
    if isempty(matArray)
        material = MaterialClass.prepareSigma(material,d,opts.scatteringAngleNodes);
    else
        for k = 1:numel(matArray)
            matArray{k} = prepareRegion(matArray{k},d,opts.scatteringAngleNodes);
        end
        material = matArray{1};
    end
end

hasParallelToolbox = ~isempty(ver('parallel'));
if isRTE
    printSimulationSummary(geometry,source,material,matArray,N,Np);
else
    fprintf('\nRadiative Transfer Monte Carlo simulation (%s engine): %d particles in %d packets\n', ...
        engine, N, Np);
end
observed = 0;  Pfinal = cell(1,Np);
packetFraction = zeros(1,Np);  nextReport = 0.05;  progressTimer = [];

% no source particle is visible before the common emission event
if any(age>=0)
    szE = size(E);
    if hasParallelToolbox
        % =================================================================
        % PARALLEL EXECUTION (PARFOR)
        % =================================================================
        % Workers get the client path, so they resolve the same classes even
        % when another folder of the saved path defines a MaterialClass.
        pool = gcp;
        wait(parfevalOnAll(pool, @path, 0, path));

        % 'material' and 'geometry' are sent to the workers only once.
        cMaterial = parallel.pool.Constant(material);
        cGeometry = parallel.pool.Constant(geometry);

        % progress: each packet reports the fraction of its output times done
        parQueue = parallel.pool.DataQueue;
        afterEach(parQueue, @updateProgress_);

        progressTimer = tic;               % after the pool start-up
        parfor ip = 1:Np
            [Ek,Ak,Lk,Ok,Pk] = runPacket(plan(packets(ip,1)).source, packets(ip,2), packets(ip,3), ...
                d, acoustics, cMaterial.Value, matArray, cGeometry.Value, bins, ibins, vals, ...
                age, edges, opts, szE, engine, observer, @(f) send(parQueue, [ip f]));
            E = E + Ek;
            aliveCounts = aliveCounts + Ak;
            launched = launched + Lk;
            observed = observed + Ok;
            Pfinal{ip} = Pk;
        end
    else
        % =================================================================
        % SERIAL EXECUTION (FOR)
        % =================================================================
        progressTimer = tic;
        for ip = 1:Np
            [Ek,Ak,Lk,Ok,Pk] = runPacket(plan(packets(ip,1)).source, packets(ip,2), packets(ip,3), ...
                d, acoustics, material, matArray, geometry, bins, ibins, vals, ...
                age, edges, opts, szE, engine, observer, @(f) updateProgress_([ip f]));
            E = E + Ek;
            aliveCounts = aliveCounts + Ak;
            launched = launched + Lk;
            observed = observed + Ok;
            Pfinal{ip} = Pk;
        end
    end
end

% intrinsic attenuation applied deterministically to acoustic energies
if useAcousticAttenuation
    attenuation = exp(-2*pi*material.Frequency*max(age,0)/material.Q(1));
    E = E.*reshape(attenuation,1,1,Nt,1);
    aliveCounts = aliveCounts.*attenuation(:);
end

% Direction-integrated cells use the spatial volume; resolved directions also
% divide by their angle/cosine width. Infinite spatial intervals are marginals.
obs.energyDensity = E./(N*obs.cellMeasure);
obs.energy = reshape(sum(sum(E,1),2),Nt,nmodes)/N;
obs.capturedEnergy = obs.energy;
obs.aliveEnergy = aliveCounts/N;
obs.outsideObservationEnergy = max(0,sum(obs.aliveEnergy,2)-sum(obs.energy,2));
obs.emittedEnergy = double(age(:)>=0);
obs.eventTime = double(opts.eventTime);
obs.age = age;
obs.launchModeFraction = launched/N;
obs.unitInjectedEnergy = true;
obs.scatteringPrepared = prepared;
obs.options = opts;
obs.modeLabels = {'P','S'};
if acoustics, obs.modeLabels = {'A'}; end
obs.engine = engine;
if ~isempty(observer), obs.observed = observed/N; end
if opts.keepParticles, obs.particles = catParticles(Pfinal); end

fprintf('Radiative Transfer Monte Carlo simulation completed in %.2f s.\n\n', ...
    toc(simulationTimer));

    % -----------------------------------------------------------------
    % Progress over all packets (serial calls, or afterEach of the parallel
    % DataQueue): msg = [packet, fraction of its output times done]. Prints at
    % every 5 % of the whole run, so the ETA moves while the packets run.
    function updateProgress_( msg )
        packetFraction(msg(1)) = msg(2);
        done = mean(packetFraction);
        if done < nextReport && done < 1, return; end
        nextReport = floor(done/0.05)*0.05 + 0.05;
        elapsed = toc(progressTimer);
        eta = elapsed/max(done,eps)*(1 - done);
        fprintf('  Progress %3.0f%% | Elapsed: %.1f s | ETA: %.1f s (%.1f min)\n', ...
            100*done, elapsed, eta, eta/60);
    end

end % radiativeTransfer

% -------------------------------------------------------------------------
function [E,aliveCounts,launched,observed,P] = runPacket(src, count, offset, d, acoustics, ...
        material, matArray, geometry, bins, ibins, vals, age, edges, opts, szE, engine, observer, progress)
% One packet: draw the particles, advance them through the output times and
% record what each time sees; progress(f) reports the fraction f of output
% times done, in steps of at least 5 %.
Nt = numel(age);  nmodes = 1+~acoustics;
E = zeros(szE);  aliveCounts = zeros(Nt,nmodes);  launched = zeros(1,nmodes);  observed = 0;
P = drawParticles(src, count, offset, d, acoustics, material);
isRTE = strcmp(engine,'rte');
if isRTE
    launched(1) = nnz(P.p);
    if ~acoustics, launched(2) = nnz(~P.p); end
end
tNow = 0;  reported = 0;
for it = 1:Nt
    if age(it) < 0, continue; end
    if ~isRTE
        P = advanceEngine(engine, material, P, age(it)-tNow, opts);  tNow = age(it);  Q = P;
    elseif opts.binAverage
        lo = max(edges(it),0);
        P = advance(material,matArray,geometry,P,lo,opts);
        Q = advance(material,matArray,geometry,P,lo+rand(count,1)*(edges(it+1)-lo),opts);
    else
        P = advance(material,matArray,geometry,P,age(it),opts);  Q = P;
    end
    if isRTE
        E(:,:,it,:) = E(:,:,it,:) + observeTime(geometry,acoustics, ...
            Q.x,Q.p,Q.dir,bins,ibins,vals,Q.alive);
        aliveCounts(it,1) = nnz(Q.alive & Q.p);
        if ~acoustics, aliveCounts(it,2) = nnz(Q.alive & ~Q.p); end
    end
    if ~isempty(observer)
        o = observer(Q, age(it));
        if isscalar(observed), observed = zeros(Nt, numel(o)); end
        observed(it,:) = observed(it,:) + o(:).';
    end
    if it == Nt || it/Nt - reported >= 0.05
        reported = it/Nt;  progress(reported);
    end
end
if ~opts.keepParticles, P = []; end
end

% -------------------------------------------------------------------------
function P = drawParticles(src, count, offset, d, acoustics, material)
% Initial particles of one packet.
type = 'point';
if isfield(src,'type') && ~isempty(src.type), type = src.type; end
switch type
    case 'particles'
        P = sliceParticles(src.particles, offset+(1:count), d);
    case 'lamb'
        o = {};  if isfield(src,'options'), o = src.options; end
        P = initializeParticlesLamb(material, src.pointSource, count, o{:});
    otherwise
        P = initializeParticle(count,d,acoustics,src);
end
end

% -------------------------------------------------------------------------
function P = sliceParticles(S, rows, d)
% Rows of a user particle set; per-particle fields are the fields with one
% row per particle, the others are copied.
Ntot = size(S.x,1);
P = struct();
f = fieldnames(S);
for k = 1:numel(f)
    v = S.(f{k});
    if size(v,1) == Ntot && ~ischar(v), P.(f{k}) = v(rows,:); else, P.(f{k}) = v; end
end
n = numel(rows);
P.N = n;
if ~isfield(P,'d'), P.d = d; end
if ~isfield(P,'t'), P.t = zeros(n,1); end
if ~isfield(P,'alive'), P.alive = true(n,1); end
if ~isfield(P,'dir0') && isfield(P,'dir'), P.dir0 = P.dir; end
end

% -------------------------------------------------------------------------
function P = catParticles(C)
% Concatenate the final particle states of all packets.
% Rows are counted from P.x: the Lamb engine emits and cancels particles, so
% a stored P.N need not match.
C = C(~cellfun('isempty',C));
if isempty(C), P = []; return, end
P = C{1};
n = size(P.x,1);
f = fieldnames(P);
for j = 2:numel(C)
    Q = C{j};  m = size(Q.x,1);
    for k = 1:numel(f)
        v = P.(f{k});  w = Q.(f{k});
        if size(v,1) == n && size(w,1) == m && ~ischar(v)
            P.(f{k}) = [v; w];
        end
    end
    n = n + m;
end
P.N = n;
end

% -------------------------------------------------------------------------
function P = advance(material,matArray,geometry,P,T,opts)
% MaterialClass engines: propagate to time T (scalar, or per particle for
% timeSteps=1 / polarized).
if all(T<=0), return; end
if ~isempty(matArray)
    P = propagateParticleMultiMaterial(matArray,geometry,P,T);
elseif opts.polarized
    P = propagatePolarizedParticle(material,P,T);
elseif material.timeSteps==0 && isfield(geometry,'bnd') && ~isempty(geometry.bnd)
    P = propagateParticleMultiMaterial({material},geometry,P,T);
elseif material.timeSteps==0
    P = propagateParticleSmallDt(material,P,T);
else
    P = propagateParticle(material,P,T);
end
end

% -------------------------------------------------------------------------
function P = advanceEngine(engine, M, P, dt, opts)
% Lamb and Rayleigh engines: advance by dt in sub-steps of at most opts.maxStep.
if dt <= 0, return; end
n = max(1, ceil(dt/opts.maxStep));
for k = 1:n
    switch engine
        case 'lamb'
            if ~isempty(M.geom)
                P = propagateParticleCylinder(M, P, dt/n);
            else
                P = propagateParticleLamb(M, P, dt/n);
            end
        case 'rayleigh'
            P = propagateParticleRayleigh(M, P, dt/n, opts.fsbc);
    end
end
end

% -------------------------------------------------------------------------
function observation = defaultObservationBins(observation, geometry, d)
% Histogram bins are optional when an observer is used: missing ones cover
% the whole domain as single integrated intervals.
switch geometry.frame
    case 'cartesian',   def = {[-Inf Inf], [-Inf Inf], [-Inf Inf]};
    case 'cylindrical', def = {[0 Inf], [-pi pi], [-Inf Inf]};
    otherwise,          def = {[0 Inf], [-pi pi], [-pi/2 pi/2]};
end
names = {'x','y','z'};
for k = 1:3
    if ~isfield(observation,names{k}), observation.(names{k}) = def{k}; end
end
if ~isfield(observation,'directions'), observation.directions = [0 pi]; end
if d == 2 && ~isfield(observation,'z'), observation.z = def{3}; end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function printSimulationSummary(geometry,source,material,matArray,Ntotal,Npackets)
% Problem, source and boundaries once; then every material (one block per
% region of a multi-material run).
physics = 'elastic';
if material.acoustics
    physics = 'acoustic';
end
if isempty(matArray), matArray = {material}; end

sourceType = 'point';
if isfield(source,'type') && ~isempty(source.type)
    sourceType = char(source.type);
end
if ~material.acoustics
    polarization = 'P';
    if isfield(source,'polarization') && ~isempty(source.polarization)
        polarization = char(source.polarization);
    end
    sourceType = sprintf('%s, initially %s polarized',sourceType,polarization);
end

sourcePosition = [0 0 0];
if isfield(source,'position') && ~isempty(source.position)
    sourcePosition = source.position;
end

sourceDirection = 'isotropic';
if isfield(source,'direction') && ~isempty(source.direction)
    if isnumeric(source.direction)
        sourceDirection = mat2str(source.direction,6);
    else
        sourceDirection = char(source.direction);
        if strcmpi(sourceDirection,'upper')
            sourceDirection = 'upper hemisphere';
        end
    end
end

fprintf('\n------------------------------------------------------------\n');
fprintf('Radiative Transfer Monte Carlo simulation\n');
fprintf('  Problem               : %d-D %s, %s observation coordinates\n', ...
    geometry.dimension,physics,geometry.frame);
fprintf('  Source type           : %s\n',sourceType);
fprintf('  Source position       : %s m\n',mat2str(sourcePosition,6));
fprintf('  Source direction      : %s\n',sourceDirection);
if isfield(source,'lambda') && ~isempty(source.lambda)
    fprintf('  Source spatial width  : %.6g m\n',source.lambda);
end
fprintf('  Particles             : %d in %d packets\n',Ntotal,Npackets);

if ~isfield(geometry,'bnd') || isempty(geometry.bnd)
    fprintf('  Boundaries            : none (unbounded medium)\n');
else
    isInterface = false(1,numel(geometry.bnd));
    if isfield(geometry.bnd,'mat')
        isInterface = ~cellfun('isempty',{geometry.bnd.mat});
    end
    nInterface = nnz(isInterface);
    outer = geometry.bnd(~isInterface);
    boundaryType = 'reflective';
    if ~isempty(outer) && isfield(outer,'type')
        specifiedTypes = {outer.type};
        specifiedTypes = specifiedTypes(~cellfun('isempty',specifiedTypes));
        if ~isempty(specifiedTypes) && all(strcmpi(specifiedTypes{1},specifiedTypes))
            boundaryType = lower(specifiedTypes{1});
        elseif ~isempty(specifiedTypes)
            boundaryType = 'mixed';
        end
    end
    fprintf('  Boundaries            : %d %s',numel(outer),boundaryType);
    if nInterface > 0, fprintf(', %d material interfaces',nInterface); end
    fprintf('\n');
end

for k = 1:numel(matArray)
    if numel(matArray) > 1
        fprintf('  Material %d\n',k);
    end
    printMaterial(matArray{k});
end
fprintf('------------------------------------------------------------\n\n');
end

% -------------------------------------------------------------------------
function printMaterial(material)
% Velocities, scattering (DSCS or correlation model, frequency), attenuation
% and free scales of one material.
scatteringModel = material.scatteringModel;
if strcmpi(scatteringModel,'parameterFluctuations')
    scatteringModel = 'material-parameter fluctuations';
end
userDSCS = isempty(material.SpectralLaw) && ~isempty(material.sigma) && ...
    ~(strcmpi(material.scatteringModel,'polycrystal') && ~isempty(material.TPCF));
correlationModel = material.SpectralLaw;
if strcmpi(material.scatteringModel,'polycrystal') && ~isempty(material.TPCF)
    correlationModel = material.TPCF.model;
end
if isempty(correlationModel)
    correlationModel = 'not specified';
end
homogeneous = ~isempty(material.Sigma) && all(material.Sigma(:) == 0);

if material.acoustics
    fprintf('  Wave velocity         : %.6g m/s\n',material.v);
elseif material.vs == 0
    fprintf('  Wave velocities       : Vp = %.6g m/s, fluid (Vs = 0)\n',material.vp);
else
    fprintf('  Wave velocities       : Vp = %.6g m/s, Vs = %.6g m/s\n', ...
        material.vp,material.vs);
end
if ~isempty(material.rho)
    fprintf('  Density               : %.6g kg/m^3\n',material.rho);
end
if homogeneous
    fprintf('  Scattering            : none (homogeneous medium)\n');
elseif userDSCS
    fprintf('  Scattering            : user-defined DSCS (material.sigma, frequency-independent)\n');
else
    fprintf('  Scattering model      : %s\n',scatteringModel);
    fprintf('  Correlation structure : %s\n',material.correlationStructure);
    fprintf('  Correlation model     : %s\n',correlationModel);
end
if ~userDSCS && ~homogeneous
    if isempty(material.Frequency)
        fprintf('  Frequency             : not specified\n');
    else
        fprintf('  Frequency             : %.6g Hz\n',material.Frequency);
    end
elseif ~isempty(material.Frequency)
    fprintf('  Frequency             : %.6g Hz\n',material.Frequency);
end

if isempty(material.Q) || all(isinf(material.Q(:)))
    fprintf('  Intrinsic attenuation : none\n');
elseif material.acoustics
    fprintf('  Intrinsic attenuation : Q = %.6g\n',material.Q(1));
elseif isscalar(material.Q)
    fprintf('  Intrinsic attenuation : Qp = Qs = %.6g\n',material.Q);
else
    fprintf('  Intrinsic attenuation : Qp = %.6g, Qs = %.6g\n', ...
        material.Q(1),material.Q(2));
end

if isempty(material.Sigma) && ~userDSCS
    fprintf('  Scattering            : not prepared (no output time after the event)\n');
end
if isempty(material.meanFreeTime) || homogeneous
    % nothing to report
elseif material.acoustics
    fprintf('  Acoustic mean free time          : %.6g s\n', ...
        material.meanFreeTime);
    fprintf('  Acoustic mean free path          : %.6g m\n', ...
        material.meanFreePath);
    fprintf('  Acoustic transport mean free time: %.6g s\n', ...
        material.transportMeanFreeTime);
    fprintf('  Acoustic transport mean free path: %.6g m\n', ...
        material.transportMeanFreePath);
elseif material.vs == 0
    fprintf('  P mean free time / path          : %.6g s, %.6g m\n', ...
        material.meanFreeTime(1),material.meanFreePath(1));
else
    fprintf('  P and S mean free times          : %.6g s, %.6g s\n', ...
        material.meanFreeTime);
    fprintf('  P and S mean free paths          : %.6g m, %.6g m\n', ...
        material.meanFreePath);
    fprintf('  P and S transport mean free times: %.6g s, %.6g s\n', ...
        material.transportMeanFreeTime);
    fprintf('  P and S transport mean free paths: %.6g m, %.6g m\n', ...
        material.transportMeanFreePath);
end
end

% -------------------------------------------------------------------------
function mat = prepareRegion( mat, d, Nth )
% A region with zero coefficients of variation (e.g. a homogeneous water
% layer) does not scatter: prepareSigma cannot build a CDF from sigma == 0,
% so it gets an infinite mean free time directly.
if isempty(mat.sigma) && mat.acoustics && ~any(mat.coefficients_of_variation)
    mat.vp = mat.v; mat.vs = 0;
    mat.Sigma = 0; mat.Sigmapr = 0;
    mat.meanFreeTime = Inf; mat.meanFreePath = Inf;
    mat.invcdf = @(u) zeros(size(u)); % never drawn
else
    mat = MaterialClass.prepareSigma( mat, d, Nth );
end
end

% -------------------------------------------------------------------------
function plan = sourcePacketPlan(source,N,d,acoustics)
% Allocate source and physical mode populations once, before packetization.
if iscell(source)
    sources = source; counts = sourceParticleCounts(sources,N);
else
    sources = {source}; counts = N;
end
plan = struct('source',{},'count',{},'sourceIndex',{});
for j = 1:numel(sources)
    s = sources{j};
    if isfield(s,'type') && any(strcmp(s.type,{'point_force','moment_tensor','acoustic'}))
        s = physicalSourceForContext(s,d,acoustics);
        if strcmp(s.launchMode,'mixed')
            np = unbiasedRound(s.fP*counts(j)); ns = counts(j)-np;
            s.launchMode = 'p'; append(s,np,j);
            s.launchMode = 's'; append(s,ns,j);
        else
            append(s,counts(j),j);
        end
    else
        append(s,counts(j),j);
    end
end

    function append(s,n,j)
        if n>0
            plan(end+1) = struct('source',s,'count',n,'sourceIndex',j);
        end
    end
end
