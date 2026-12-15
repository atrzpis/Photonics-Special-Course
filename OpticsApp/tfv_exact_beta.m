function beta = tfv_exact_beta(nu, n1, n2, a, lam)
% TFV_EXACT_BETA  Exact propagation constants (1/um) of the vector modes of a step-index fiber.
%
%   beta = tfv_exact_beta(nu, n1, n2, a, lam)
%
%   nu    azimuthal order (0 gives the TE and TM modes, >= 1 the hybrid HE and EH modes)
%   n1,n2 core / cladding index;  a  core radius (um);  lam  wavelength (um)
% Returns all guided roots, sorted from the largest beta down (so the HE-type and EH-type modes
% of the same order are interleaved). Used only for validation of tfv_operator / tfv_propagate.
%
% Characteristic equation (Snyder & Love), with u = a sqrt(k0^2 n1^2 - beta^2), w = a sqrt(beta^2 - k0^2 n2^2):
%   hybrid:  [J'/(uJ) + K'/(wK)] [J'/(uJ) + (n2/n1)^2 K'/(wK)] = nu^2 (beta/(k0 n1))^2 (1/u^2 + 1/w^2)^2
%   TE:      J_1/(u J_0) + K_1/(w K_0) = 0
%   TM:      n1^2 J_1/(u J_0) + n2^2 K_1/(w K_0) = 0
k0 = 2*pi/lam;  V = k0*a*sqrt(n1^2 - n2^2);
u = linspace(1e-3, V - 1e-3, 40000).';
f = char_fun(nu, u, V, n1, n2, k0, a);
beta = [];
for c = 1:size(f, 2)
    g = f(:, c);
    idx = find(sign(g(1:end-1)).*sign(g(2:end)) < 0);
    lo = u(idx);  hi = u(idx+1);  glo = g(idx);
    for it = 1:60
        mid = 0.5*(lo + hi);
        gm = char_fun(nu, mid, V, n1, n2, k0, a);  gm = gm(:, c);
        same = sign(gm) == sign(glo);
        lo(same) = mid(same);  glo(same) = gm(same);  hi(~same) = mid(~same);
    end
    ur = 0.5*(lo + hi);
    % reject spurious sign changes at poles of the equation: require a small residual
    r = abs(char_fun(nu, ur, V, n1, n2, k0, a));  r = r(:, c);
    ur = ur(r < 1e-3*max(1, max(abs(g))));
    beta = [beta; sqrt(k0^2*n1^2 - (ur/a).^2)]; %#ok<AGROW>
end
beta = sort(beta, 'descend');
end

function F = char_fun(nu, u, V, n1, n2, k0, a)
w  = sqrt(max(V^2 - u.^2, 0));
Ku = @(x) besselk(nu,   x, 1);   Kp = @(x) besselk(nu+1, x, 1);
X  = -Kp(w)./(w.*Ku(w)) + nu./w.^2;                 % K'_nu(w)/(w K_nu(w))
if nu == 0
    J0 = besselj(0, u);  J1 = besselj(1, u);
    X0 = -besselk(1, w, 1)./(w.*besselk(0, w, 1));   % K_0'/(w K_0) = -K_1/(w K_0)
    F  = [ (-J1 + u.*J0.*X0), (-n1^2*J1 + n2^2*u.*J0.*X0) ];   % TE, TM (times u J0)
else
    J  = besselj(nu, u);  Jp = 0.5*(besselj(nu-1, u) - besselj(nu+1, u));
    c  = (n2/n1)^2;
    b  = sqrt(max(k0^2*n1^2 - (u/a).^2, 0));
    lhs = (Jp + u.*J.*X).*(Jp + c*u.*J.*X);
    rhs = nu^2*(b/(k0*n1)).^2.*(1./u.^2 + 1./w.^2).^2.*(u.*J).^2;
    F = lhs - rhs;
end
end
