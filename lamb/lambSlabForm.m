function H = lambSlabForm(L, sense, b, k, a)
%LAMBSLABFORM  Scattering form at (k, |z|) from the slab tables L, bilinear on the table nodes,
%   clamped, double precision. sense 1: incoming, else outgoing; b: cell.
if sense == 1, T = L.Hin; else, T = L.Hout; end
az = abs(L.z);  a = min(max(a, az(1)), az(end));  k = min(max(k, L.k(1)), L.k(end));
ik = min(find(L.k <= k, 1, 'last'), numel(L.k) - 1);  fk = (k - L.k(ik))/(L.k(ik+1) - L.k(ik));
iz = min(find(az <= a, 1, 'last'), numel(az) - 1);    fz = (a - az(iz))/(az(iz+1) - az(iz));
H = double((1 - fk)*(1 - fz)*T(:, :, ik, iz, b) + fk*(1 - fz)*T(:, :, ik+1, iz, b) + ...
           (1 - fk)*fz*T(:, :, ik, iz+1, b) + fk*fz*T(:, :, ik+1, iz+1, b));
end
