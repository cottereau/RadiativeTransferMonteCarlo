function r = lambSlabFlip(L, sense, b, k, a)
%LAMBSLABFLIP  Mirror-flip rate per unit path at (k, |z|) from the slab tables L (in -> out for
%   sense 1), bilinear on the table nodes, clamped; 0 when the tables have no flip part.
r = 0;  if ~isfield(L, 'fin'), return, end
if sense == 1, R = L.fin(:, :, b); else, R = L.fout(:, :, b); end
az = abs(L.z);  k = min(max(k, L.k(1)), L.k(end));
r = interp2(az, L.k, R, min(max(a, az(1)), az(end)), k, 'linear');
r(isnan(r)) = 0;
end
