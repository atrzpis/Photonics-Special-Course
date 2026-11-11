function S = tf_overlaps(fb, theta_deg, modes, band, nr)
% Power carried by each LP mode for a y-polarised Gaussian beam tilted by theta
% (paper Eqs. 1-2, scalar form; Fresnel coefficients T1,T2 set to 1).
% Beam: exp(-rho^2/(2 rs^2)) exp(-i k0 rho sin(th) cos(phi)),  rs = (a/2)/sqrt(2).
% Angular integral gives 2*pi*(-i)^l J_l(k0 sin(th) rho).
% band (optional, e.g. 0.03): only evaluate modes with u near k0*sin(th)*a/2
% (needed for the NA=0.66 fiber, which has ~1e5 modes). Then S.P is NOT normalised.
if nargin < 4, band = []; end
if nargin < 5, nr = 4000; end
k0 = 2*pi/fb.lam; ac = fb.a/2; rmax = fb.b/2;
rho = ((1:nr)' - 0.5)*rmax/nr; dr = rmax/nr;
rs = ac/sqrt(2); G = exp(-rho.^2/(2*rs^2));
th = theta_deg*pi/180; u0 = k0*sin(th)*ac;
L = []; M = []; U = []; P = [];
for i = 1:numel(modes)
    l = modes(i).l;
    for m = 1:numel(modes(i).u)
        u = modes(i).u(m);
        if ~isempty(band) && abs(u - u0) > band*max(u0,10) + 5, continue; end
        R = tf_lp_profile(fb, l, u, rho);
        A = 2*pi*sum(G .* besselj(l, k0*sin(th)*rho) .* R .* rho) * dr;
        N = (2*pi*(l==0) + pi*(l>0)) * sum(R.^2 .* rho) * dr;
        L(end+1,1) = l; M(end+1,1) = m; U(end+1,1) = u; P(end+1,1) = A^2/N; %#ok<AGROW>
    end
end
S.l = L; S.m = M; S.u = U; S.P = P; S.Pn = P/sum(P);
S.kT = U/ac;                    % transverse wavenumber (1/um)
[~, o] = sort(P, 'descend'); S.order = o;
end
