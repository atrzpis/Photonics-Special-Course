function e = tf_eps(fb, z, rho, dr)
% Permittivity at axial position z, averaged over each radial cell (sub-pixel
% smoothing of the core/cladding/water boundaries -> no staircase noise).
t  = tand(fb.psi/2);
rc = fb.b/2 - z*t;               % cladding radius
rk = rc*fb.a/fb.b;               % core radius (core/clad ratio constant)
lo = rho - dr/2;
fk = min(max((rk - lo)/dr, 0), 1);
fc = min(max((rc - lo)/dr, 0), 1);
e  = fk*fb.n1^2 + (fc - fk)*fb.n2^2 + (1 - fc)*fb.nw^2;
end
