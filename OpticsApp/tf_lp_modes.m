function [modes, V] = tf_lp_modes(fb, du)
% Roots u_lm of the weakly-guiding LP characteristic equation
%   u J_{l-1}(u) K_l(w) + w K_{l-1}(w) J_l(u) = 0,  u^2 + w^2 = V^2
% modes(i).l , modes(i).u (vector of roots, m = 1,2,...)
if nargin < 2, du = 0.05; end
k0 = 2*pi/fb.lam; ac = fb.a/2;
V  = k0*ac*sqrt(fb.n1^2 - fb.n2^2);
u  = (du:du:sqrt(V^2 - 0.02^2)).';  w = sqrt(V^2 - u.^2);
modes = struct('l', {}, 'u', {});
for l = 0:10000
    g   = charfun(l, u, w);
    idx = find(sign(g(1:end-1)) .* sign(g(2:end)) < 0);
    if isempty(idx) && l > 2, break; end
    lo = u(idx); hi = u(idx+1); glo = g(idx);
    for it = 1:45                       % vectorised bisection
        mid = 0.5*(lo + hi);
        gm  = charfun(l, mid, sqrt(max(V^2 - mid.^2, 0)));
        same = sign(gm) == sign(glo);
        lo(same) = mid(same); glo(same) = gm(same);
        hi(~same) = mid(~same);
    end
    modes(end+1).l = l;                 %#ok<AGROW>
    modes(end).u   = 0.5*(lo + hi);
end
end

function g = charfun(l, u, w)
g = u.*besselj(l-1, u) + w.*tf_kratio(l, w).*besselj(l, u);
end
