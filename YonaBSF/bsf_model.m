function res = bsf_model(opts)
% BSF_MODEL  Beam Spread Function light model of Yona et al. (2016), with the
% ambiguities resolved the way Berling et al. (2025) did in bsf_light.
%
%   res = bsf_model()                          % defaults = bsf_light default.yml
%   res = bsf_model(struct('NA',0.22,'opt_radius',50))   % override any field
%
% Pipeline (same three steps as the MC model):
%   1. scattered PENCIL beam   k_sc(z,rho) = int_tau (1-e^{-mu_s z}) e^{-mu_a (z+c tau)}
%                                              * G(z,tau) * h(z,rho,tau) dtau
%      (Yona Eqs. 1-3). The unscattered part is the delta term of Eq. 4 and is
%      handled analytically in the cone (step 2).
%   2. angular convolution over the fiber opening angle -> light CONE from one
%      point (direct part analytic, scattered part by a Riemann sum).
%   3. spatial convolution with the fiber-tip DISK.
%
% Units: um, fs. Output arrays are (depth x radius) = (Nz x Nrho), the
% transpose of the Python code's (rho, z) layout. Intensity is relative to a
% unit irradiance over the fiber face, so res.combined is "transmission".
%
% IMPORTANT (see notes in the reply): with coneWeights = 'as_published' the
% scattered cone is weighted by sum(sin(theta) dtheta dphi)/(2 pi) = 1-cos(theta_div),
% while the direct cone is normalized to 1. That is what the published
% software and bsf_light do, and what the fit to the experiment rests on.
% 'unit_solid_angle' normalizes the scattered weights to 1 as well.

if nargin < 1, opts = struct(); end
P = defaults();
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end
P.c         = P.c0 / P.n_tissue;                 % speed of light in tissue [um/fs]
P.theta_div = asin(P.NA / P.n_tissue);           % half-angle of divergence

% ---------------- 1. scattered pencil beam ---------------------------------
[rhoMaxP, zMaxP] = pencil_extent(P.theta_div, P.xymax, P.zmax);
if P.reproduceError
    % Berling et al. Fig. 2e: pencil-beam volume too small (fixed), samples outside
    % it make the whole cone value invalid (NaN -> 0), disk sums use a cone table
    % truncated radially. Mirrors calc_I_fiber_reproduce_error / run_error.py.
    rhoMaxP = P.errPencilRho;  zMaxP = P.errPencilZ;
    rhosP = [0, exp(linspace(log(P.rhoexpmin), log(rhoMaxP), P.n_rhosmpls - 1))];
    fillP = NaN;
else
    rhosP = exp(linspace(log(P.rhoexpmin), log(rhoMaxP + P.rhoexpmin), P.n_rhosmpls)) - P.rhoexpmin;
    fillP = 0;
end
zsP   = arange(1, zMaxP + P.dz, P.dz);
taus  = exp(linspace(log(P.taumin), log(P.taumax), P.n_tausmpls));   % fs
[RHOP, ZP] = meshgrid(rhosP, zsP);
pen = zeros(size(RHOP));
for k = 1:numel(taus) - 1                         % left Riemann sum over tau
    pen = pen + pencil_scattered(ZP, RHOP, taus(k), P) * (taus(k+1) - taus(k));
end

% ---------------- 2. light cone from one point -----------------------------
rhos = arange(0, P.xymax + P.dxy, P.dxy);
zs   = arange(1, P.zmax + P.dz, P.dz);
[RHO, Z] = meshgrid(rhos, zs);

thetas = linspace(0, P.theta_div, P.nstepstheta);   % endpoints included
dth  = thetas(2) - thetas(1);
phis = (0:P.nstepsphi-1) * 2*pi / P.nstepsphi;
dphi = 2*pi / P.nstepsphi;

cone = zeros(size(RHO));
wsum = 0;
for i = 1:numel(thetas)
    b = thetas(i);
    for j = 1:numel(phis)
        a = phis(j);
        % rotate (rho,0,z) into the frame where this pencil beam lies on +z
        x_ = cos(a)*cos(b)*RHO + sin(b)*Z;
        y_ = -sin(a)*RHO;
        z_ = -cos(a)*sin(b)*RHO + cos(b)*Z;
        rr = sqrt(x_.^2 + y_.^2);
        v  = interp2(rhosP, zsP, pen, abs(rr), z_, 'linear', fillP);
        w  = sin(b) * dth * dphi / (2*pi);
        cone = cone + v * w;
        wsum = wsum + w;
    end
end
if P.reproduceError
    cone(isnan(cone)) = 0;
end
if strcmp(P.coneWeights, 'unit_solid_angle')
    cone = cone / wsum;                  % weights sum to 1, like the direct cone
elseif ~strcmp(P.coneWeights, 'as_published')
    error('coneWeights must be ''as_published'' or ''unit_solid_angle''');
end

% ---------------- 3. disk convolution ---------------------------------------
if P.reproduceError
    nrm = floor(P.errDiskRm / P.dxy);              % radial cone columns dropped
    scatFun = @(r, z) interp2(rhos(1:end-nrm), zs, cone(:, 1:end-nrm), r, z, 'linear', 0);
else
    scatFun = @(r, z) interp2(rhos, zs, cone, r, z, 'linear', NaN);
end
directFun = @(r, z) direct_cone(r, z, P);
scattered = disk_conv(RHO, Z, scatFun,   P.opt_radius, P.dxy_scattered_disk);
direct    = disk_conv(RHO, Z, directFun, P.opt_radius, P.dxy_direct_disk);

res.rho = rhos;   res.z = zs;
res.pencil = pen; res.pencil_rho = rhosP; res.pencil_z = zsP;
res.cone = cone;
res.scattered = scattered;
res.direct = direct;
res.combined = direct + scattered;
res.coneWeightSum = wsum;
res.P = P;
fprintf('scattered-cone weight sum = %.4f (1 - cos theta_div = %.4f)\n', ...
        wsum, 1 - cos(P.theta_div));
end

function P = defaults()
% bsf_light params/default.yml (Berling et al. 2025, Table 1)
P.c0 = 0.299792458;       % um/fs
P.n_tissue = 1.36;
P.mu_a = 0.00006;         % um^-1  (0.6 cm^-1)
P.mu_s = 0.0211;          % um^-1  (211 cm^-1)
P.g    = 0.86;
P.NA = 0.37;              % numerical aperture
P.opt_radius = 100;       % um
P.xymax = 700;  P.dxy = 5;  P.zmax = 700;  P.dz = 5;
P.rhoexpmin = 1;  P.n_rhosmpls = 20;           % log radial sampling of the pencil
P.taumin = 5;  P.taumax = 10000;  P.n_tausmpls = 100;   % fs, log sampling
P.mu_tau = 'eq4';         % 'eq4' | 'table1_Lutomirski' | 'table1_vandeHulst'
P.nstepstheta = 24;  P.nstepsphi = 24;
P.dxy_direct_disk = 3;  P.dxy_scattered_disk = 10;
P.coneWeights = 'as_published';   % or 'unit_solid_angle'
P.reproduceError = false;         % true: reproduce the small-volume artifact (Fig. 2e)
P.errPencilRho = 500;  P.errPencilZ = 750;   % um, run_error.py
P.errDiskRm = 100;                           % um, run_error.py
end

function a = arange(lo, hi, step)
% numpy.arange: lo, lo+step, ... strictly below hi
a = lo + step * (0 : ceil((hi - lo) / step) - 1);
end

function [rhoP, zP] = pencil_extent(theta, xmax, zmax)
% pencil volume large enough for the rotations (Berling et al.)
if abs(theta) > pi/4, theta = pi/4; end
zP   = sqrt(xmax^2 + zmax^2);
rhoP = xmax*cos(theta) + zmax*sin(theta);
end

function v = pencil_scattered(z, rho, tau, P)
% Yona Eq. 1: k_sc = e^{-mu_a(z + c tau)} * G * h, times the scattered fraction
scat = 1 - exp(-P.mu_s * z);
notabs = exp(-P.mu_a * (z + P.c * tau));
v = scat .* notabs .* G_tau(z, tau, P) .* h_spatial(z, rho, tau, P.c);
end

function v = h_spatial(z, rho, tau, c)
% Yona Eq. 2
q = 3 ./ (4 * tau * c .* z);
v = q / pi .* exp(-q .* rho.^2);
end

function v = G_tau(z, tau, P)
% Yona Eq. 3: gamma density with first moment mu and mu^2/sigma^2 = k
[mu, k] = tau_moments(z, P);
mu_by_s2 = k ./ mu;
x = mu_by_s2 * tau;
v = mu_by_s2 ./ gamma(k) .* x.^(k - 1) .* exp(-x);
end

function [mu, k] = tau_moments(z, P)
% Moments of the multipath time (McLean et al. 1998); Yona does not say which.
switch P.mu_tau
    case 'eq4'                      % precise mu, sigma tied to mu by Lutomirski ratio
        bzv = P.mu_s * z * (1 - P.g);
        mu = (z / P.c) .* (1 - (1 - exp(-bzv)) ./ bzv);
        k  = (1/4)^2 / (1/24);
    case 'table1_Lutomirski'
        mu = (z / P.c) * (1/4) .* P.mu_s .* z * (2*(1 - P.g));
        k  = (1/4)^2 / (1/24);
    case 'table1_vandeHulst'
        mu = (z / P.c) * (1/12) .* P.mu_s .* z * (2*(1 - P.g));
        k  = (1/12)^2 / (7/720);
    otherwise
        error('unknown mu_tau option');
end
end

function I = direct_cone(rho, z, P)
% Unscattered light of a cone from a point: analytic angular convolution
on = atan(rho ./ z) <= P.theta_div;
R  = sqrt(rho.^2 + z.^2);
I  = exp(-(P.mu_a + P.mu_s) * R) .* on ./ ((1 - cos(P.theta_div)) * 2*pi * R.^2);
end

function out = disk_conv(RHO, Z, fun, R, dxy)
% Sum over the disk x^2 + y^2 <= R^2 (y >= 0 half, times 2 for symmetry)
xs = arange(-R, R + dxy, dxy);
ys = arange(0, R + dxy, dxy);
[XX, YY] = meshgrid(xs, ys);
in = (XX.^2 + YY.^2) <= R^2;
xo = XX(in);  yo = YY(in);
out = zeros(size(RHO));
for k = 1:numel(xo)
    rs = sqrt((RHO - xo(k)).^2 + yo(k)^2);
    out = out + fun(rs, Z);
end
out = out * 2 * dxy^2;
end