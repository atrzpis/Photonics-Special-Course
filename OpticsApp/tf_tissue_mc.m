function R = tf_tissue_mc(E, fb, tis, opts)
% Monte Carlo light transport in scattering tissue around a tapered-fiber source.
% Photons start on the taper surface at the positions and directions given by
% tf_emission (tip face: Lambertian within the NA cone), then random-walk with
% Henyey-Greenstein scattering in an infinite homogeneous medium. Photons that re-enter
% the fiber body or leave the domain are discarded.
%
% ABSORPTION BY RE-WEIGHTING: photons are propagated with NO absorption; the fluence for
% every absorption coefficient in tis.mua is tallied from the SAME paths,
%     Phi_k += ds * exp(-mua_k * s)      (s = path length so far).
% This is valid because the states change only mu_a, not mu_s or g. It makes the
% difference between states essentially noise-free.
%
%   tis: mus, g, n, mua (vector)   -- all in um^-1 (preset_model_params .mc fields)
%   opts: N, Rmax (um), zspan, zpad, drho, dzb, dirModel ('wave'|'normal'|'hemisphere'),
%         tipConeDeg, seed
% R.Phi{k}(rho, zt): fluence per unit emitted power (um^-2). zt = distance from the tip
% along the taper (positive toward the input end).
if nargin < 4, opts = struct(); end
N = gf(opts,'N',5e5);  Rmax = gf(opts,'Rmax',1500);  zpad = gf(opts,'zpad',1000);
zspan = min(gf(opts,'zspan',3000), E.LT);
drho = gf(opts,'drho',10);  dzb = gf(opts,'dzb',20);
dirModel = gf(opts,'dirModel','wave');  seed = gf(opts,'seed',1);
tipCone = gf(opts,'tipConeDeg', asind(min(1, fb.NA/tis.n)));
rng(seed);
t = tand(fb.psi/2);  LT = E.LT;  mus = tis.mus;  g = tis.g;  mua = tis.mua(:).';  K = numel(mua);
if any(mua <= 0), error('tf_tissue_mc: every mu_a must be > 0 (re-weighting divides by mu_a)'); end
rcf = @(z) fb.b/2 - z*t;

% ---- source sampling ----
n = numel(E.z);
if sum(E.em) > 0, p = E.em(:)/sum(E.em)*(1 - E.tip); else, p = zeros(n,1); end
pe = [p; max(E.tip, 0)];  if sum(pe) == 0, pe(end) = 1; end;  pe = pe/sum(pe);
cdf = (cumsum(pe) + (1:n+1)'*1e-12) / (1 + (n+1)*1e-12);
idx = interp1(cdf, (1:n+1)', rand(N,1), 'next');  idx(isnan(idx)) = 1;
isTip = idx == n+1;
z  = E.z(min(idx, n)) + (rand(N,1) - 0.5)*E.dz;
z(isTip) = LT;  z = min(max(z, 0), LT);
ph = 2*pi*rand(N,1);
r0 = rcf(z) + 0.01;  r0(isTip) = 0;
x = r0.*cos(ph);  y = r0.*sin(ph);
switch dirModel
    case 'wave',       al = interp1(E.z, E.alpha, z, 'linear', 'extrap');
    case 'normal',     al = (pi/2)*ones(N,1);            % radially outward
    case 'hemisphere', al = acos(rand(N,1));             % uniform over the forward hemisphere
    otherwise, error('dirModel must be wave | normal | hemisphere');
end
ux = sin(al).*cos(ph);  uy = sin(al).*sin(ph);  uz = cos(al);
k = nnz(isTip);
if k > 0
    a = asin(sqrt(rand(k,1))*sind(tipCone));  b = 2*pi*rand(k,1);   % Lambertian in the cone
    ux(isTip) = sin(a).*cos(b);  uy(isTip) = sin(a).*sin(b);  uz(isTip) = cos(a);
end

% ---- transport ----
nr = floor(Rmax/drho);  nzb = floor((zspan + zpad)/dzb);
Tl = zeros(nr, nzb, K);  s = zeros(N,1);  ia = (1:N)';
smax = 12/min(mua);  it = 0;
while ~isempty(ia) && it < 20000
    it = it + 1;
    st = -log(rand(numel(ia),1))/mus;
    xa = x(ia); ya = y(ia); za = z(ia); sa = s(ia);
    xn = xa + ux(ia).*st;  yn = ya + uy(ia).*st;  zn = za + uz(ia).*st;
    rm = hypot(0.5*(xa+xn), 0.5*(ya+yn));  zt = LT - 0.5*(za+zn);
    ib = floor(rm/drho) + 1;  jb = floor((zt + zpad)/dzb) + 1;
    ok = ib >= 1 & ib <= nr & jb >= 1 & jb <= nzb;
    if any(ok)
        for kk = 1:K
            wk = exp(-mua(kk)*sa(ok)) .* (-expm1(-mua(kk)*st(ok))) / mua(kk);
            Tl(:,:,kk) = Tl(:,:,kk) + accumarray([ib(ok) jb(ok)], wk, [nr nzb]);
        end
    end
    rn = hypot(xn, yn);  ztn = LT - zn;
    inside = (rn < rcf(zn)) & zn >= 0 & zn <= LT;
    out = (rn >= Rmax) | (ztn > zspan) | (ztn < -zpad) | inside | ((sa + st) > smax);
    x(ia) = xn;  y(ia) = yn;  z(ia) = zn;  s(ia) = sa + st;
    ia = ia(~out);
    if isempty(ia), break; end
    [ux(ia), uy(ia), uz(ia)] = hg_scatter(ux(ia), uy(ia), uz(ia), g);
end
rc = ((1:nr)' - 0.5)*drho;  vol = 2*pi*rc*drho*dzb;
R.Phi = cell(1, K);
for kk = 1:K, R.Phi{kk} = Tl(:,:,kk) ./ (N*vol*ones(1,nzb)); end
R.rho = rc;  R.zt = ((1:nzb) - 0.5)*dzb - zpad;  R.iterations = it;  R.mua = mua;
R.dirModel = dirModel;  R.N = N;  R.drho = drho;  R.dzb = dzb;  R.zpad = zpad;
end

function [nx, ny, nz] = hg_scatter(ux, uy, uz, g)
n = numel(ux);  xi = rand(n,1);
if abs(g) < 1e-6, ct = 2*xi - 1;
else, ct = (1 + g^2 - ((1 - g^2)./(1 - g + 2*g*xi)).^2)/(2*g); end
st = sqrt(max(0, 1 - ct.^2));  ph = 2*pi*rand(n,1);  cp = cos(ph);  sp = sin(ph);
den = sqrt(max(1e-12, 1 - uz.^2));  big = abs(uz) > 0.99999;
nx = st.*(ux.*uz.*cp - uy.*sp)./den + ux.*ct;
ny = st.*(uy.*uz.*cp + ux.*sp)./den + uy.*ct;
nz = -st.*cp.*den + uz.*ct;
nx(big) = st(big).*cp(big);  ny(big) = st(big).*sp(big);  nz(big) = sign(uz(big)).*ct(big);
nrm = sqrt(nx.^2 + ny.^2 + nz.^2);  nx = nx./nrm;  ny = ny./nrm;  nz = nz./nrm;
end

function v = gf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end
