function testSurfaceInterference()
%TESTSURFACEINTERFERENCE  Checks of surface_interference_factor (granite free surface, 500 Hz):
%   - far from the surface the coherent energy averages to the incoherent one (mean F ~ 1),
%     for P and SV, pre- and post-critical;
%   - at grazing incidence the field cancels at the surface (F(0) ~ 0, the Dirichlet-like limit).
vp = 5500; vs = 3200; w = 2*pi*500;
iface = lamb.Interface(lamb.Medium(2700, vp, vs));
z = linspace(0, 200*vs/500, 40001);                       % 200 shear wavelengths
cases = {'P', [0.1 0.5 0.9]/vp;  'SV', [0.1 0.4 0.7 0.9]/vs};   % 0.7, 0.9/vs: beyond P-critical
for c = 1:2
    F = surface_interference_factor(iface, cases{c,1}, cases{c,2}(:), w, z);
    far = z > 20*vs/500;
    m = mean(F(:, far), 2);
    fprintf('%-2s sin(theta) %s: mean F = %s, F(0) = %s\n', cases{c,1}, ...
        mat2str(cases{c,2}*(vp*(c==1) + vs*(c==2)), 2), mat2str(m.', 4), mat2str(F(:,1).', 3));
    assert(all(abs(m - 1) < 0.02), 'mean coherent/incoherent energy far from the surface is not 1');
end
for c = 1:2
    v = vp*(c == 1) + vs*(c == 2);
    Fg = surface_interference_factor(iface, cases{c,1}, 0.9999/v, w, 0);
    fprintf('%-2s grazing: F(0) = %.4f\n', cases{c,1}, Fg);
    assert(Fg < 0.05, 'grazing incidence should cancel at the free surface');
end
fprintf('testSurfaceInterference: PASS\n');
end
