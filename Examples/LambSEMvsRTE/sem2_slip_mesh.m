function [mesh, tie] = sem2_slip_mesh(mesh, fluidElem)
%SEM2_SLIP_MESH  Give the fluid elements their own nodes on the solid-fluid interface, so the
%   tangential displacement can slip (inviscid fluid) while the normal one stays continuous.
%
%   [mesh, tie] = sem2_slip_mesh(mesh, fluidElem)
%
%   fluidElem  logical per element (row of mesh.conn)
%   mesh       same mesh, with one extra node (same coordinates) per interface node, appended
%              after the original ones, and the fluid elements' connectivity pointing to them
%   tie        K-by-2 [original copy]: sem2_solve_pml ties ONLY the normal (z) component of each
%              pair (sum of forces, sum of masses); x is free on each side
%
%   With shared nodes (the first version) the water was dragged along by the rock's tangential
%   motion; since that motion varies along x it compressed the first fluid layer and sent about
%   twice the theoretical energy into the water.
%
%   See also SEM2_ASSEMBLE, SEM2_SOLVE_PML, SEM_STONELEY_RICKER_2D.
fluidNodes = unique(mesh.conn(fluidElem, :));
solidNodes = unique(mesh.conn(~fluidElem, :));
shared = intersect(fluidNodes, solidNodes);                 % the interface nodes
nn = size(mesh.nodes, 1);
copy = nn + (1:numel(shared)).';
map = zeros(nn, 1);  map(shared) = copy;
conn = mesh.conn;
sub = conn(fluidElem, :);
hit = map(sub) > 0;
sub(hit) = map(sub(hit));
conn(fluidElem, :) = sub;
mesh.conn = conn;
mesh.nodes = [mesh.nodes; mesh.nodes(shared, :)];
tie = [shared(:), copy];
end
