function out = tf_propagate(fb, l, u, opt)
% Scalar axisymmetric envelope propagation of LP_{l,m} (u = its root) along the taper.
% Writes E = u(rho,z) exp(-i beta z) cos(l phi) with beta = beta_lm, so the wave
% equation becomes   u_zz - 2 i beta u_z + P u = 0,
%   P = d_rr + d_r/r - l^2/r^2 + k0^2 eps(r,z) - beta^2          (paper Eq. 5, scalar)
% It is marched forward in z with the wide-angle (Pade 1,1) Crank-Nicolson scheme
%   [1 + P/(4b^2) + i dz P/(4b)] u_{j+1} = [1 + P/(4b^2) - i dz P/(4b)] u_j
% |u|^2 = |E|^2 (the phase factor drops out of the modulus).
%
% opt fields (all optional): dr, dz, pad, absw, d (offsets from cladding surface, um),
%   zmax, map_stride (store |u| map every N steps), map_rmax,
%   emission (true: also return guided power and emission direction, see below),
%   flux_offset (um, default 4), pg_offset (um, default 1)
%
% Extra outputs when opt.emission = true  (used by tf_emission):
%   out.Pg        guided power  beta*int_0^{rc+pg_offset}|u|^2 rho drho   at every z step
%   out.flux_r    outward radial energy flux x radius, at rc + flux_offset, per step
%   out.flux_z    axial energy flux x radius, same place
%   (emission direction from the axis = atan2(flux_r, flux_z))
if nargin < 4, opt = struct(); end
dr   = gf(opt,'dr',0.03);   dz = gf(opt,'dz',0.5);
pad  = gf(opt,'pad',15);    absw = gf(opt,'absw',12);
d    = gf(opt,'d',0.5);     d = d(:).';
stride = gf(opt,'map_stride',0);
emis = gf(opt,'emission',false);
foff = gf(opt,'flux_offset',4);  dpg = gf(opt,'pg_offset',1);
k0 = 2*pi/fb.lam; ac = fb.a/2;
beta = sqrt(k0^2*fb.n1^2 - (u/ac)^2);
t  = tand(fb.psi/2);
zmax = gf(opt,'zmax',fb.LT);
rab = fb.b/2 + pad; rmax = rab + absw;
N = round(rmax/dr); rho = ((1:N)' - 0.5)*dr;
sig = 1.5*((rho - rab)/absw).^2 .* (rho > rab);          % absorber (imag. eps)
ur = complex(tf_lp_profile(fb, l, u, rho));
ur = ur / sqrt(sum(abs(ur).^2 .* rho)*dr);
rp = rho + dr/2; rm = rho - dr/2;
cu = rp./(rho*dr^2); cl = rm./(rho*dr^2);
cd0 = -(rp + rm)./(rho*dr^2) - l^2./rho.^2;
ns = ceil(zmax/dz); dz = zmax/ns; z = (0:ns)'*dz;
I = zeros(ns+1, numel(d));
I(1,:) = abs(interp1(rho, ur, fb.b/2 + d)).^2;
c1 = 1/(4*beta^2); c2 = 1i*dz/(4*beta); a = c1 + c2;
ii = [(1:N)'; (1:N-1)'; (2:N)'];  jj = [(1:N)'; (2:N)'; (1:N-1)'];
pw = sum(abs(ur).^2 .* rho)*dr; pz = 0;
nmap = round(gf(opt,'map_rmax',rab)/dr); map = []; zmap = [];
if emis
    Pg = zeros(ns+1,1); flux_r = zeros(ns,1); flux_z = zeros(ns,1);
    n0 = floor((fb.b/2 + dpg)/dr + 0.5);
    Pg(1) = beta*sum(abs(ur(1:n0)).^2 .* rho(1:n0))*dr;
end
for j = 1:ns
    e  = tf_eps(fb, (j - 0.5)*dz, rho, dr) - 1i*sig;
    pd = cd0 + k0^2*e - beta^2;
    Pu = pd .* ur;
    Pu(1:end-1) = Pu(1:end-1) + cu(1:end-1) .* ur(2:end);
    Pu(2:end)   = Pu(2:end)   + cl(2:end)   .* ur(1:end-1);
    rhs = ur + (c1 - c2)*Pu;
    A = sparse(ii, jj, [1 + a*pd; a*cu(1:N-1); a*cl(2:N)], N, N);
    uold = ur;
    ur = A \ rhs;
    rc = fb.b/2 - j*dz*t;
    I(j+1,:) = abs(interp1(rho, ur, rc + d)).^2;
    if emis
        rcm = fb.b/2 - (j - 0.5)*dz*t;  rr = rcm + foff;
        ic  = floor(rr/dr) + 1;                           % cell containing rc+foff
        um  = 0.5*(ur(ic-1:ic+1) + uold(ic-1:ic+1));
        dru = (um(3) - um(1))/(2*dr);
        uzc = (ur(ic) - uold(ic))/dz;
        Fr  = -imag(conj(um(2))*dru);
        Fz  = beta*abs(um(2))^2 - imag(conj(um(2))*uzc);
        flux_r(j) = Fr*rr;  flux_z(j) = Fz*rr;
        n1 = floor((rc + dpg)/dr + 0.5);
        Pg(j+1) = beta*sum(abs(ur(1:n1)).^2 .* rho(1:n1))*dr;
    end
    if mod(j,100) == 0, pw(end+1) = sum(abs(ur).^2 .* rho)*dr; pz(end+1) = j*dz; end %#ok<AGROW>
    if stride > 0 && mod(j,stride) == 0
        map(end+1,:) = single(abs(ur(1:nmap))).'; zmap(end+1) = j*dz; %#ok<AGROW>
    end
end
out.z = z; out.I = I; out.power = pw/pw(1); out.power_z = pz;
out.map = map; out.zmap = zmap; out.rho_map = rho(1:nmap); out.beta = beta;
if emis, out.Pg = Pg; out.flux_r = flux_r; out.flux_z = flux_z; end
end

function v = gf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end
