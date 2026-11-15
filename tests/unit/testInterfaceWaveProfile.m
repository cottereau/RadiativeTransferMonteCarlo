function testInterfaceWaveProfile()
%TESTINTERFACEWAVEPROFILE  The interface wave's energy flux must equal its speed times its
%   depth-integrated energy density (nondispersive mode of two half-spaces): checks
%   interface_wave_profile against lamb.energy.interfaceFlux2D, for the three interfaces.
w = 2*pi*500;
cases = {'free',        lamb.Interface(lamb.Medium(2700, 5500, 3200));
         'solid-solid', lamb.Interface(lamb.Medium(2700, 6420, 3040), lamb.Medium(19300, 5220, 2890));
         'solid-fluid', lamb.Interface(lamb.Medium(2400, 2200, 1100), lamb.Medium(1000, 1500))};
for c = 1:size(cases, 1)
    iface = cases{c, 2};
    p = lamb.findPoles(iface, w);  p = p(1);
    r = lamb.poleNullVectors(iface, p.k, w);
    names = iface.unknowns();
    for i = 1:numel(names), res.(names{i}) = r(i); end
    W = lamb.energy.interfaceFlux2D(iface, p.k, w, res);
    lam = 2*pi/p.k;
    z = linspace(-30*lam, 30*lam, 120001);
    E = trapz(z, interface_wave_profile(iface, w, z));
    ratio = W/(p.c*E);
    fprintf('%-12s c = %7.1f m/s  flux / (c * int e dz) = %.6f\n', cases{c, 1}, p.c, ratio);
    assert(abs(ratio - 1) < 1e-3, 'interface-wave energy profile inconsistent with its flux');
    clear res
end
fprintf('testInterfaceWaveProfile: PASS\n');
end
