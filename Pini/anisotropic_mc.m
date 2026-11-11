function out = anisotropic_mc(opts)
% ANISOTROPIC_MC  Monte Carlo for a semi-infinite medium with a TENSOR scattering
% coefficient, recording time- and space-resolved diffuse reflectance.
% Model of Pini et al. (2025), with the photon-transport rules of PyXOpto:
%
%   * step length  s = -ln(xi) / mu_s(u),  with  mu_s(u) = u' * diag(mu_s) * u
%     = mu_sx*ux^2 + mu_sy*uy^2 + mu_sz*uz^2  (tensor projected on the photon's
%     current direction u);
%   * continuous absorption: weight *= exp(-mu_a * s)  (scalar mu_a);
%   * Henyey-Greenstein scattering with a SCALAR g (Pini: tensor mu_s, scalar g);
%   * optical path length = sum n*s, time t = OPL / c;
%   * Fresnel reflection / escape at the surface z = 0 (n inside, n_ext outside);
%   * photons whose time exceeds tmax are discarded (cannot reach the detector).
%
%   out = anisotropic_mc()
%   out = anisotropic_mc(struct('Nphotons',2e6))
%
% Geometry: medium fills z > 0; the pencil beam enters at the origin along +z.
% Axes: y is PARALLEL to the axon fibers (fast diffusion), x and z perpendicular.
% Units: mm, ps.
%
% Outputs (time bins of width dt starting at 0; bin k has centre (k-0.5)*dt):
%   out.Rt            reflected weight per time bin (per launched photon)
%   out.Sw, out.Sxx, out.Syy   weighted sums for MSD:  MSD = S../Sw
%   out.maps          pixel x pixel x Nt maps of exit position (weighted)
%
% Not specified by the paper (assumptions here): illumination at normal
% incidence (the experiment uses 13 deg off-axis); all escaping photons are
% detected regardless of exit angle; exterior index n_ext = 1.

if nargin < 1, opts = struct(); end
P = defaults();
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end

c  = 0.299792458;                       % mm/ps, speed of light in vacuum
mu = P.mus(:)';                         % [mu_sx mu_sy mu_sz]  (mm^-1)
nB = round(P.tmax / P.dt);              % number of time bins
npx = round(2 * P.frameHalfWidth / P.pixel);
rng(P.seed);

Rt  = zeros(nB, 1);  Sw = zeros(nB, 1);
Sxx = zeros(nB, 1);  Syy = zeros(nB, 1);  Sxy = zeros(nB, 1);
maps = zeros(npx, npx, nB);
Nesc = 0;

nBatch = ceil(P.Nphotons / P.batchSize);
t0 = tic;
for b = 1:nBatch
    n = min(P.batchSize, P.Nphotons - (b-1)*P.batchSize);
    x = zeros(n,1); y = x; z = x; t = x;
    ux = x; uy = x; uz = ones(n,1); w = ones(n,1);

    while ~isempty(w)
        m = numel(w);
        % --- free path: tensor projected on the current direction
        mus_u = mu(1)*ux.^2 + mu(2)*uy.^2 + mu(3)*uz.^2;
        s = -log(rand(m,1)) ./ mus_u;
        % --- surface z = 0 reached before the next interaction?
        d = inf(m,1);
        up = uz < 0;
        d(up) = -z(up) ./ uz(up);
        hit = s >= d;
        s(hit) = d(hit);
        % --- move, time of flight, continuous absorption
        x = x + ux.*s;  y = y + uy.*s;  z = z + uz.*s;
        z(hit) = 0;
        t = t + P.n * s / c;
        w = w .* exp(-P.mua * s);
        late = t > P.tmax;

        % --- boundary: Fresnel reflection or escape
        refl = false(m,1);  esc = false(m,1);
        ih = find(hit & ~late);
        if ~isempty(ih)
            R = fresnel_R(abs(uz(ih)), P.n, P.n_ext);
            r = rand(numel(ih),1) < R;
            refl(ih(r))  = true;
            esc(ih(~r))  = true;
        end
        if any(esc)
            we = w(esc);  xe = x(esc);  ye = y(esc);  te = t(esc);
            it = floor(te / P.dt) + 1;
            it = min(max(it, 1), nB);
            Rt  = Rt  + accumarray(it, we, [nB 1]);
            Sw  = Sw  + accumarray(it, we, [nB 1]);       % kept separately for clarity
            Sxx = Sxx + accumarray(it, we.*xe.^2, [nB 1]);
            Syy = Syy + accumarray(it, we.*ye.^2, [nB 1]);
            Sxy = Sxy + accumarray(it, we.*xe.*ye, [nB 1]);
            ix = floor((xe + P.frameHalfWidth) / P.pixel) + 1;
            iy = floor((ye + P.frameHalfWidth) / P.pixel) + 1;
            ok = ix >= 1 & ix <= npx & iy >= 1 & iy <= npx;
            if any(ok)
                maps = maps + accumarray([ix(ok) iy(ok) it(ok)], we(ok), [npx npx nB]);
            end
            Nesc = Nesc + nnz(esc);
        end
        uz(refl) = -uz(refl);

        % --- scattering for photons that interacted inside the medium
        isc = find(~hit & ~late);
        if ~isempty(isc)
            k = numel(isc);
            if abs(P.g) < 1e-6
                cost = 2*rand(k,1) - 1;
            else
                tmp  = (1 - P.g^2) ./ (1 - P.g + 2*P.g*rand(k,1));
                cost = (1 + P.g^2 - tmp.^2) / (2*P.g);
            end
            cost = max(-1, min(1, cost));
            sint = sqrt(1 - cost.^2);
            phi  = 2*pi*rand(k,1);  cphi = cos(phi);  sphi = sin(phi);
            a = ux(isc); bb = uy(isc); cc = uz(isc);
            near = abs(cc) > 0.99999;
            den = sqrt(1 - cc.^2);  den(near) = 1;
            uxn = sint.*(a.*cc.*cphi - bb.*sphi)./den + a.*cost;
            uyn = sint.*(bb.*cc.*cphi + a.*sphi)./den + bb.*cost;
            uzn = -sint.*cphi.*den + cc.*cost;
            uxn(near) = sint(near).*cphi(near);
            uyn(near) = sint(near).*sphi(near);
            uzn(near) = sign(cc(near)).*cost(near);
            nrm = sqrt(uxn.^2 + uyn.^2 + uzn.^2);       % limit rounding drift
            ux(isc) = uxn./nrm;  uy(isc) = uyn./nrm;  uz(isc) = uzn./nrm;
        end

        alive = ~late & ~esc;
        x = x(alive); y = y(alive); z = z(alive); t = t(alive);
        ux = ux(alive); uy = uy(alive); uz = uz(alive); w = w(alive);
    end
    el = toc(t0);
    fprintf('batch %d/%d, %.0f s elapsed, ~%.0f s remaining\n', b, nBatch, el, el/b*(nBatch-b));
end

N = P.Nphotons;
out.t   = ((1:nB)' - 0.5) * P.dt;
out.Rt  = Rt / N;
out.Sw  = Sw;  out.Sxx = Sxx;  out.Syy = Syy;  out.Sxy = Sxy;
out.MSDx = Sxx ./ Sw;   out.MSDy = Syy ./ Sw;
out.maps = maps / N;
out.xpix = ((1:npx) - 0.5) * P.pixel - P.frameHalfWidth;
out.Nesc = Nesc;
out.P = P;
end

function P = defaults()
% Best-fit values reported by Pini et al. for human white matter (820 nm).
% mu_s,i = mu~'_s,i / (1 - g):  4.3/(0.03) and 3.0/(0.03)  (our conversion).
P.g   = 0.97;
P.mus = [4.3 3.0 4.3] / (1 - P.g);    % mm^-1, [x y z]; y parallel to the fibers
P.mua = 0.022;                        % mm^-1
P.n   = 1.39;                         % effective refractive index
P.n_ext = 1.0;                        % assumed exterior index (air)
P.Nphotons = 1e7;
P.tmax = 16;  P.dt = 1;               % ps: 16 frames, 0.5 ... 15.5 ps
P.frameHalfWidth = 2.7;               % mm (Fig. 3 frames cover 5.4 x 5.4 mm^2)
P.pixel = 0.05;                       % mm
P.batchSize = 5e5;
P.seed = 1;
end

function R = fresnel_R(cosi, ni, nt)
% Unpolarized Fresnel reflectance; total internal reflection returns 1.
sini = sqrt(max(0, 1 - cosi.^2));
sint = ni / nt * sini;
R = ones(size(cosi));
ok = sint < 1;
cost = sqrt(1 - sint(ok).^2);
ci = cosi(ok);
rs = (ni*ci - nt*cost) ./ (ni*ci + nt*cost);
rp = (ni*cost - nt*ci) ./ (ni*cost + nt*ci);
R(ok) = 0.5 * (rs.^2 + rp.^2);
end