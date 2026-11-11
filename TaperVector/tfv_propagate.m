function out = tfv_propagate(fb, l, u, opt)
% TFV_PROPAGATE  FULL-VECTOR marching propagation of LP_{l,m} (u = its root) along the taper.
% Vector counterpart of tf_propagate (same arguments, same output fields).
%
% What is different from the scalar solver
%  * Both transverse field components are propagated, coupled through the dielectric interfaces
%    (normal-field jump, polarization-dependent behaviour); E_z is reconstructed from div(eps E) = 0.
%  * The y-polarised LP input is expanded in azimuthal harmonics. Two independent problems are
%    marched together, n = l-1 (input in A_+ = E_rho + i E_phi) and n = l+1 (input in A_-),
%    the harmonics -n follow by symmetry. See tfv_operator for the equations.
%  * The phi-averaged intensity returned in out.I is  I_total = sum over the two harmonics of
%    [ (|A_+|^2 + |A_-|^2)/2 + |E_z|^2 ]; it equals the scalar |u|^2 at z = 0.
%  * Emission outputs (opt.emission = true) use the true Poynting vector S = Re(E x H*)/2 with
%    H from Faraday's law, instead of the scalar proxy.
%
% Same method otherwise: wide-angle (Pade 1,1) Crank-Nicolson in z with reference constant
% beta0 (default: that of the scalar LP mode, as in the paper), absorbing ramp outside the cladding.
% NOT included: back-reflection (one-way marching) and the term E_z d(ln eps)/dz (~1 % effect).
%
% opt (all optional): dr, dz, pad, absw, d, zmax, map_stride, map_rmax (as tf_propagate),
%   coupling (true; false = scalar limit, for tests), beta0, emission, flux_offset (4 um), pg_offset (1 um),
%   map_transverse (true: the stored map holds the transverse amplitude only, for comparison with tf_propagate)
if nargin < 4, opt = struct(); end
dr = gf(opt,'dr',0.03);  dz = gf(opt,'dz',0.5);
pad = gf(opt,'pad',15);  absw = gf(opt,'absw',12);
d = gf(opt,'d',0.5);  d = d(:).';
stride = gf(opt,'map_stride',0);  emis = gf(opt,'emission',false);
foff = gf(opt,'flux_offset',4);  dpg = gf(opt,'pg_offset',1);
coupling = gf(opt,'coupling',true);
k0 = 2*pi/fb.lam;  ac = fb.a/2;
beta = sqrt(k0^2*fb.n1^2 - (u/ac)^2);  beta0 = gf(opt,'beta0',beta);
t = tand(fb.psi/2);  zmax = gf(opt,'zmax',fb.LT);
rab = fb.b/2 + pad;  rmax = rab + absw;
N = round(rmax/dr);  rho = ((1:N)' - 0.5)*dr;
sig = 1.5*((rho - rab)/absw).^2 .* (rho > rab);
R = tf_lp_profile(fb, l, u, rho);  R = R/sqrt(sum(R.^2.*rho)*dr);
nh = [l - 1, l + 1];
A = zeros(2*N, 2);
A(1:2:end, 1) = R;                     % harmonic n = l-1 : input in A_+
A(2:2:end, 2) = R;                     % harmonic n = l+1 : input in A_-
ns = ceil(zmax/dz);  dz = zmax/ns;  z = (0:ns)'*dz;
c1 = 1/(4*beta0^2);  c2 = 1i*dz/(4*beta0);  a = c1 + c2;
Id = speye(2*N);
nmap = round(gf(opt,'map_rmax',rab)/dr);  map = [];  zmap = [];
I = zeros(ns+1, numel(d));  It = I;
e0 = tf_eps(fb, 0, rho, dr);
[Isum, Itr] = intens(A, nh, e0, rho, dr, beta0);
I(1,:) = interp1(rho, sqrt(Isum), fb.b/2 + d, 'linear').^2;
It(1,:) = interp1(rho, sqrt(Itr), fb.b/2 + d, 'linear').^2;
pw = sum(Isum.*rho)*dr;  pz = 0;
if emis
    Pg = zeros(ns+1,1);  flux_r = zeros(ns,1);  flux_z = zeros(ns,1);
end
for j = 1:ns
    e0 = tf_eps(fb, (j - 0.5)*dz, rho, dr);
    e  = e0 - 1i*sig;
    Aold = A;
    for h = 1:2
        P = tfv_operator(e, e0, nh(h), rho, dr, k0, coupling) - beta0^2*Id;
        A(:,h) = (Id + a*P) \ (Aold(:,h) + (c1 - c2)*(P*Aold(:,h)));
    end
    rc = fb.b/2 - j*dz*t;
    [Isum, Itr] = intens(A, nh, e0, rho, dr, beta0);
    I(j+1,:)  = interp1(rho, sqrt(Isum), rc + d, 'linear').^2;
    It(j+1,:) = interp1(rho, sqrt(Itr),  rc + d, 'linear').^2;
    if emis
        rcm = fb.b/2 - (j - 0.5)*dz*t;
        [Sz, Sr] = poynting(Aold, A, nh, e0, rho, dr, dz, beta0, k0);
        n1 = min(N, floor((rcm + dpg)/dr + 0.5));
        Pgm = sum(Sz(1:n1).*rho(1:n1))*dr;
        if j == 1, Pg(1) = Pgm; end
        Pg(j+1) = Pgm;
        rr = rcm + foff;
        flux_r(j) = interp1(rho, Sr, rr, 'linear')*rr;
        flux_z(j) = interp1(rho, Sz, rr, 'linear')*rr;
    end
    if mod(j,100) == 0, pw(end+1) = sum(Isum.*rho)*dr; pz(end+1) = j*dz; end %#ok<AGROW>
    if stride > 0 && mod(j,stride) == 0
        if gf(opt,'map_transverse',false), mm = sqrt(Itr); else, mm = sqrt(Isum); end
        map(end+1,:) = single(mm(1:nmap)).'; zmap(end+1) = j*dz; %#ok<AGROW>
    end
end
out.z = z;  out.I = I;  out.It = It;  out.power = pw/pw(1);  out.power_z = pz;
out.map = map;  out.zmap = zmap;  out.rho_map = rho(1:nmap);  out.beta = beta;
if emis, out.Pg = Pg;  out.flux_r = flux_r;  out.flux_z = flux_z; end
end

% ------------------------------------------------------------------------------
function [Er, Ep, Ez] = fields(Av, n, e0, rho, dr, beta0)
% nodal cylindrical components from the circular amplitudes; E_z from div(eps E) = 0
N = numel(rho);
Ap = Av(1:2:end);  Am = Av(2:2:end);
Er = 0.5*(Ap + Am);  Ep = (Ap - Am)/(2i);
D  = e0.*Er;  Df = 0.5*(D(1:N-1) + D(2:N));  rf = (1:N-1)'*dr;      % faces at rho_i + dr/2
div = ([rf.*Df; 0] - [0; rf.*Df])./(rho*dr);
W  = div./e0 + 1i*n*Ep./rho;                                        % (1/eps) div(eps E_t)
Ez = -1i*W/beta0;
end

function [Isum, Itr] = intens(A, nh, e0, rho, dr, beta0)
Isum = zeros(size(rho));  Itr = Isum;
for h = 1:2
    Av = A(:,h);  Ap = Av(1:2:end);  Am = Av(2:2:end);
    [~, ~, Ez] = fields(Av, nh(h), e0, rho, dr, beta0);
    ht = 0.5*(abs(Ap).^2 + abs(Am).^2);
    Itr = Itr + ht;  Isum = Isum + ht + abs(Ez).^2;
end
end

function [Sz, Sr] = poynting(Aold, A, nh, e0, rho, dr, dz, beta0, k0)
% phi-averaged Poynting components at mid-step, summed over the two harmonics
Sz = zeros(size(rho));  Sr = Sz;
for h = 1:2
    n = nh(h);
    [Er1, Ep1] = fields(Aold(:,h), n, e0, rho, dr, beta0);
    [Er2, Ep2] = fields(A(:,h),    n, e0, rho, dr, beta0);
    [~, ~, Ezm] = fields(0.5*(Aold(:,h) + A(:,h)), n, e0, rho, dr, beta0);
    Erm = 0.5*(Er1 + Er2);  Epm = 0.5*(Ep1 + Ep2);
    dzEr = (Er2 - Er1)/dz - 1i*beta0*Erm;        % E = u exp(-i beta0 z)
    dzEp = (Ep2 - Ep1)/dz - 1i*beta0*Epm;
    dEz  = gradient(Ezm, dr);
    cr = 1i*n*Ezm./rho - dzEp;                   % (curl E)_rho
    cp = dzEr - dEz;                             % (curl E)_phi
    cz = gradient(rho.*Epm, dr)./rho - 1i*n*Erm./rho;   % (curl E)_z
    hr = 1i/k0*cr;  hp = 1i/k0*cp;  hz = 1i/k0*cz;      % eta0 H = (i/k0) curl E
    Sz = Sz + 0.5*real(Erm.*conj(hp) - Epm.*conj(hr));
    Sr = Sr + 0.5*real(Epm.*conj(hz) - Ezm.*conj(hp));
end
end

function v = gf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end
