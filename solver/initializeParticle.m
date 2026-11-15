function P = initializeParticle( N, d, acoustics, source )

validateattributes(N, {'numeric'}, ...
    {'real','finite','scalar','integer','nonnegative','<=',flintmax});
N = double(N);
if ~isstruct(source) || ~isscalar(source)
    error('Source:InvalidSource', 'Source must be a scalar structure.');
end
% default source
if ~isfield(source,'type')
    source.type = 'point';
end
% physical sources (sourcePointForce, sourceMomentTensor, sourceAcoustic) draw
% their own particles
if any(strcmp(source.type, {'point_force','moment_tensor','acoustic'}))
    src = physicalSourceForContext(source,d,acoustics);
    P = src.sampleParticles(N);
    return
end
if ~isfield(source,'position')
    source.position = [0 0 0];
end
if d==2 && length(source.position)==2
    source.position = [source.position 0];
end

% initial position of each particle
switch source.type

    % point source
    case 'point'
        % radius follows a Gaussian law with standard deviation lambda, and
        % angle follows a uniform law. If radial option is used, a
        % user-defined function (of the radius) is used instead.
        if ~isfield(source,'radial') || isempty(source.radial)
            r = abs(randn(N,1)*source.lambda);
        else
            Rmax = source.radial.GridVectors{1}(end);
            invcdfsource = inverseCDF(source.radial,d,Rmax);
            r = invcdfsource(rand(N,1));
        end

        % initial angles and directions
        if d==2
            phi0 = (pi/2)*ones(N,1);
            phi = (pi/2)*ones(N,1);
        elseif d==3
            phi0 = acos(-1+2*rand(N,1));
            phi = acos(-1+2*rand(N,1));
        end
        theta0 = 2*pi*rand(N,1);
        theta = 2*pi*rand(N,1);
        if isfield(source,'direction') && strcmp(source.direction,'outgoing')
            theta = theta0;
            phi = phi0;
        elseif isfield(source,'direction') && strcmp(source.direction,'upper')
            % Sample propagation directions uniformly over the +z
            % hemisphere. For a 3-D finite-width point source, also sample
            % its initial positions in that hemisphere; otherwise a source
            % centered at z = 0 would put half its packet outside the domain.
            phi   = acos(rand(N,1));   % cos(phi) uniform over [0,1]
            if d==3
                phi0 = acos(rand(N,1)); % initial position has z >= source z
            end
        end
        dir = [cos(theta).*sin(phi) sin(theta).*sin(phi) cos(phi)];
        perp = [-sin(theta) cos(theta) zeros(N,1)];
        % random rotation of the perp vector in 3D
        if d==3
            alpha = 2*pi*rand(N,1);
            perp = perp.*cos(alpha) + cross(dir,perp,2).*sin(alpha);
        end

        % initial positions in cartesian coordinates
        x = source.position + ...
            r.*[cos(theta0).*sin(phi0) sin(theta0).*sin(phi0) cos(phi0)];

        % plane waves and disk sources
    case {'plane','disk'} % only in 3D
        isDiskSource = strcmp(source.type,'disk');
        if isDiskSource && d ~= 3
            error('Disk sources are only implemented in 3D.');
        end

        % A disk source is a plane wave with a circular aperture.
        if isDiskSource
            source.aperture = 'circle';
        elseif ~isfield(source,'aperture') || isempty(source.aperture)
            source.aperture = 'rectangle';
        end

        % source direction
        if isscalar(source.direction)
            if source.direction == 1
                n = [1 0 0];
            elseif source.direction == 2
                n = [0 1 0];
            elseif source.direction == 3
                n = [0 0 1];
            elseif source.direction == -1
                n = [-1 0 0];
            elseif source.direction == -2
                n = [0 -1 0];
            elseif source.direction == -3
                n = [0 0 -1];
            else
                error('For a scalar plane or disk source direction, use ±1, ±2, or ±3.');
            end
        else
            n = source.direction(:)';
            if numel(n) ~= 3
                error(['For a plane or disk source, source.direction must be a ' ...
                    '3-component vector or a scalar axis ±1, ±2, ±3.']);
            end
        end
        
        n = n / norm(n);

        % generate random positions (gaussian)
        c_long = randn(N,1) * source.lambda/2;

        % create an orthonormal basis (u,v) for plane transverse to n
        % null(n) returns an orthonormal basis for the null space of n
        uv = null(n);
        u = uv(:,1)';
        v = uv(:,2)';

        switch lower(source.aperture)

            case 'rectangle'

                % rectangular aperture (current behavior)
                if isscalar(source.extent)
                    L1 = source.extent;
                    L2 = source.extent;
                else
                    L1 = source.extent(1);
                    L2 = source.extent(2);
                end

                c_trans1 = (rand(N,1)-0.5) * L1;
                c_trans2 = (rand(N,1)-0.5) * L2;

                % positions
                x = source.position + c_long.*n + c_trans1.*u + c_trans2.*v;

            case 'circle'

                % circular aperture, uniform over a disk of radius R
                if ~isscalar(source.extent)
                    error(['For a disk source or source.aperture = ''circle'', ' ...
                        'source.extent must be a scalar radius.']);
                end
                R = source.extent;

                rho   = R * sqrt(rand(N,1));   % uniform area distribution
                alpha = 2*pi*rand(N,1);

                c_trans1 = rho .* cos(alpha);
                c_trans2 = rho .* sin(alpha);

                % positions
                x = source.position + c_long.*n + c_trans1.*u + c_trans2.*v;

            otherwise
                error('Unknown plane-wave aperture: use ''rectangle'' or ''circle''.');
        end

        % set directions (constant for all particles)
        dir = repmat(n,N,1);

        % set perpendicular/polarization vectors
        theta = rand(N,1)*2*pi;
        perp = cos(theta).*u + sin(theta).*v;

    otherwise
        error('Source:UnknownSourceType', 'Unknown source type.');
end

% Optional half-space folding. A source sitting on a free surface radiates
% into the solid only: the surface sends back down whatever went up, and
% for a source much shallower than a wavelength its image coincides with
% it, so folding the outer half onto the inner one is the leading-order
% answer. Without this, every particle born on the wrong side of the plane
% is pushed away by the reflective boundary and its energy is simply lost.
% source.halfspace = [dir val side]: mirror about x(:,dir) = val, keeping
% the particles on the side given by sign(side).
% ponytail: a mirror, so it misses the P-SV conversion at oblique
% incidence; the exact statement is the halfspace Green's function.
if isfield(source,'halfspace') && ~isempty(source.halfspace)
    hs = source.halfspace;
    idir = hs(1); val = hs(2); sgn = sign(hs(3));
    out = sgn*(x(:,idir)-val) > 0;
    if any(out)
        x(out,idir)    = 2*val - x(out,idir);
        dir(out,idir)  = -dir(out,idir);
        perp(out,idir) = -perp(out,idir);
    end
end

% current time for the particle
t = zeros(N,1);

% initial polarisation of each particle
% in acoustics, this variable is unused (and set always to true)
% in elastics, true corresponds to P waves (default), and false to S waves
p = true(N,1);
if ~acoustics && isfield(source,'polarization') && source.polarization=='S'
    p = false(N,1);
end

% initialize structure
P = struct( 'd', d, ...         % dimension of the problem
    'N', N, ...                 % number of particles
    'x', x, ...                 % cartesian coordinates
    'dir', dir, ...             % direction of propagation
    'perp', perp, ...           % orthogonal to direction of propagation
    'p', p, ...                 % polarization (used only in elasticity)
    't', t, ...                 % current time for the particle
    'alive', true(N,1), ...     % active particles
    'dir0', dir );              % initial takeoff direction
end

% compute the cumulative distribution radial function corresponding to a
% given (positive) function to draw randomly from it
function invcdf = inverseCDF(f,d,Rmax)
Nth = 10000;
xth = linspace(0,Rmax,Nth);
intF = trapz(xth,(xth.^(d-1)).*f(xth));
pdf = (xth.^(d-1)).*f(xth)/intF;
cdf = cumsum(pdf)*mean(diff(xth));
cdf(1) = 0;
cdf(end) = 1;
ind = find(diff(cdf)>0);
ind = unique([ind ind+1]);

% [~,ind] = unique(sort(cdf(ind)));
%invcdf = griddedInterpolant(sort(cdf(ind)),sort(xth(ind)),'linear','nearest');

% Sort and remove duplicates
[unique_cdf, idx] = unique(sort(cdf(ind)));
ds = sort(xth(ind));
unique_xth = ds(idx);

% Ensure monotonicity
if ~issorted(unique_cdf)
    [unique_cdf, sort_idx] = sort(unique_cdf);
    unique_xth = unique_xth(sort_idx);
end

% Create the interpolant
invcdf = griddedInterpolant(unique_cdf, unique_xth, 'linear', 'nearest');

end
