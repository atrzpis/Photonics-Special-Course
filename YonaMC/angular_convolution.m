function outb = angular_convolution(pb, opts)
% ANGULAR_CONVOLUTION  Step (b) of Yona et al. (2016): turn the pencil-beam
% response into the light cone emitted from ONE point of the fiber tip.
%
%   pb   = pencil_beam_mc(...);            % step (a)
%   outb = angular_convolution(pb);        % step (b)
%
% Yona: the 3D pencil-beam response is rotated about its entry point over
% 64 inclination angles in [0, theta_div] and, for each, over 64 azimuth
% angles in [0, 2*pi); all rotated copies are summed.
%
% How it is evaluated here: rotating the field by (theta, phi) and reading
% it at a point P is the same as reading the un-rotated pencil beam at the
% coordinates P has relative to the tilted beam axis d:
%       axial depth   z_p = P . d
%       axis distance r_p = sqrt(|P|^2 - z_p^2)
% The full azimuth sum makes the result axisymmetric, so it is evaluated on
% the half-plane y = 0 only, giving the same (depth x radius) table layout.
% (Equivalent to rotating a 3D grid, but without building one.)
%
% Assumptions (the paper does not specify them; see notes in the reply):
%  * Each ray is weighted by sin(theta) (uniform over the spherical cap),
%    following Berling et al. (2025), Eqs. 14 and 16. Angles use midpoints.
%  * The pencil table is resampled to a uniform 5 um radial grid by
%    volume-conserving (annulus-area) averaging.
%  * The tissue surface rotates with the beam: where z_p < 0 the rotated
%    response is zero (literal reading of "rotate the response and sum").

if nargin < 2, opts = struct(); end
P = defaults();
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end

theta_div = asin(P.NA / P.n_tissue);              % half-angle of divergence

% --- 1. resample pencil table onto a uniform dr x dz grid ----------------
dr = P.dr;  dz = pb.P.dz;
nU = floor(pb.redges(end) / dr);
ra = (0:nU-1) * dr;  rb = ra + dr;                % uniform cell edges
W  = overlap_weights(ra, rb, pb.redges(1:end-1), pb.redges(2:end));
PhiU = pb.(P.field) * W';                               % Nz x nU, cell averages
rcU = ra + dr/2;
zcU = pb.zc;

% pad with the nearest value so lookups at r < dr/2 or z < dz/2 are defined
rg = [0, rcU];            zg = [0, zcU];
Pg = [PhiU(:,1), PhiU];   Pg = [Pg(1,:); Pg];
rgMax = rcU(end);         zgMax = zcU(end);

% --- 2. output grid ------------------------------------------------------
rho = (dr/2 : dr : P.rho_max);
zz  = (dz/2 : dz : P.z_max);
[RHO, Z] = meshgrid(rho, zz);                     % Nz x Nrho
R2 = RHO.^2 + Z.^2;

% --- 3. angular sum ------------------------------------------------------
Nt = P.Ntheta;  Np = P.Nphi;
theta = ((1:Nt) - 0.5) * theta_div / Nt;          % midpoints in [0, theta_div]
phi   = (0:Np-1) * 2*pi / Np;                     % full circle
wth   = sin(theta) / sum(sin(theta)) / Np;        % solid-angle weights, sum = 1

Phi = zeros(size(RHO));
nLook = 0;  nOut = 0;
for i = 1:Nt
    for j = 1:Np
        zp = RHO*sin(theta(i))*cos(phi(j)) + Z*cos(theta(i));
        rp = sqrt(max(0, R2 - zp.^2));
        inside = zp >= 0;                         % zp < 0: outside rotated tissue
        out = inside & (zp > zgMax | rp > rgMax); % beyond the precomputed volume
        nLook = nLook + nnz(inside);
        nOut  = nOut + nnz(out);
        v = interp2(rg, zg, Pg, rp, zp, 'linear', 0);
        v(~inside) = 0;
        Phi = Phi + wth(i) * v;
    end
end
if nOut > 0
    warning(['%.2f%% of lookups fell outside the pencil-beam volume (treated as 0). ' ...
             'Shrink rho_max/z_max or rerun step (a) with larger rmax/zmax.'], ...
             100*nOut/nLook);
end

outb.Phi      = Phi;          % Nz x Nrho, fluence per photon [um^-2]
outb.rc       = rho;
outb.zc       = zz;
outb.theta_div = theta_div;
outb.outFrac  = nOut / nLook;
outb.P        = P;
end

function P = defaults()
P.NA       = 0.22;     % Fig. 3 fiber (the experimental fiber has NA 0.37)
P.n_tissue = 1.36;     % paper
P.Ntheta   = 64;       % paper
P.Nphi     = 64;       % paper
P.field    = 'Phi';    % which pencil table to rotate: 'Phi' (fluence), 'Jfwd', 'Jnet'
P.dr       = 5;        % um, uniform grid of the paper
P.rho_max  = 500;      % um, output radius (must be covered by pencil volume)
P.z_max    = 600;      % um, output depth
end

function W = overlap_weights(ra, rb, rc, rd)
% W(i,k): fraction of the annulus-area of uniform cell i [ra,rb] that lies in
% log bin k [rc,rd]. Averaging a piecewise-constant fluence over a cell then
% conserves volume integrals.
ra = ra(:); rb = rb(:); rc = rc(:)'; rd = rd(:)';
lo = max(bsxfun(@times, ra, ones(size(rc))), bsxfun(@times, ones(size(ra)), rc));
hi = min(bsxfun(@times, rb, ones(size(rd))), bsxfun(@times, ones(size(rb)), rd));
ov = max(0, hi.^2 - lo.^2);
W  = bsxfun(@rdivide, ov, rb.^2 - ra.^2);
end