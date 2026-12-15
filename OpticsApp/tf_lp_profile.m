function R = tf_lp_profile(fb, l, u, rho)
% Radial profile of LP_lm mode (un-normalised), rho in um (column vector).
k0 = 2*pi/fb.lam; ac = fb.a/2;
V  = k0*ac*sqrt(fb.n1^2 - fb.n2^2); w = sqrt(V^2 - u^2);
R  = zeros(size(rho));
core = rho <= ac;
R(core) = besselj(l, u*rho(core)/ac);
cl = ~core;
R(cl) = besselj(l, u) * exp(tf_logK(l, w*rho(cl)/ac) - tf_logK(l, w));
end
