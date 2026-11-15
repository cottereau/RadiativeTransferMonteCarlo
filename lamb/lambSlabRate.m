function r = lambSlabRate(L, sense, b, k, a)
%LAMBSLABRATE  Signed local scattering rate per unit path at (k, |z|) from the slab tables L
%   (lambLocalTables), bilinear on the table nodes, clamped. sense 1: incoming, else outgoing; b: cell.
if sense == 1, R = L.rin(:, :, b); else, R = L.rout(:, :, b); end
az = abs(L.z);  k = min(max(k, L.k(1)), L.k(end));
r = interp2(az, L.k, R, min(max(a, az(1)), az(end)), k, 'linear');
r(isnan(r)) = 0;
end
