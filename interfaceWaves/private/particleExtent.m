function ext = particleExtent(P)
%PARTICLEEXTENT  [xmin xmax zmin zmax] of the alive particles.
xz = P.x(P.alive, [1 3]);
ext = [min(xz(:,1)) max(xz(:,1)) min(xz(:,2)) max(xz(:,2))];
end
