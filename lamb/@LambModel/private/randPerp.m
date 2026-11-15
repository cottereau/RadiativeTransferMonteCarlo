function p = randPerp(d)
%RANDPERP  Random unit vectors perpendicular to the rows of d.
p = cross(d, randn(size(d)), 2);
p = p./vecnorm(p, 2, 2);
end
