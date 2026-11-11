function out = pencil_beam_mc(opts)
% PENCIL_BEAM_MC  Step (a) of Yona et al. (2016): 3D pencil-beam response of
% homogeneous scattering tissue, stored as a (depth x radius) table.
%
%   out = pencil_beam_mc()            % run with the paper's values
%   out = pencil_beam_mc(struct('Nphotons',1e6))   % override any field of P
%
% Geometry : tissue fills z > 0 (z = depth). A pencil beam enters at the
%            origin travelling in +z. Tissue is uniform, so the response
%            depends only on depth z and radius r = sqrt(x^2 + y^2).
% Transport: Henyey-Greenstein scattering, Fresnel reflection at z = 0 (set
%            P.n_ext), continuous absorption (weight
%            decays as exp(-mu_a*s) along each step), Russian roulette.
% Scoring  : fluence by the collision estimator (see notes below).
% Units    : micrometres internally (1 cm^-1 = 1e-4 um^-1).
%
% Output table: out.Phi(iz, ir) = fluence per launched photon [um^-2],
%               rows = 5 um depth bins, columns = log-spaced radial bins.
%
% NOTE: Yona et al. used Fang's MMC v0.9.5. This script reproduces the
% transport physics on an analytic slab, not MMC's tetrahedral ray tracing.

if nargin < 1, opts = struct(); end
P = defaults();
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end

rng(P.seed);
mu_t_scat = P.mu_s;                    % step length is sampled with mu_s only
redges = log_radial_edges(P.rmax, P.w_center, P.w_edge);
Nr = numel(redges) - 1;
zedges = 0:P.dz:P.zmax;
Nz = numel(zedges) - 1;

tally = zeros(Nz, Nr);                 % sum of weight/mu_s at collisions
tallyF = zeros(Nz, Nr);                % same, weighted by max(uz,0): forward axial flux
tallyN = zeros(Nz, Nr);                % same, weighted by uz: net axial flux
hits  = zeros(Nz, Nr);                 % unweighted collision counts
Rd = 0;                                % weight escaping through z = 0
Aall = 0;                              % weight absorbed anywhere
Alost = 0;                             % weight leaving a finite volume (killOutside)

nBatch = ceil(P.Nphotons / P.batchSize);
t0 = tic;
for b = 1:nBatch
    n = min(P.batchSize, P.Nphotons - (b-1)*P.batchSize);
    x = zeros(n,1); y = x; z = x;
    ux = x; uy = x; uz = ones(n,1);
    w = ones(n,1);

    while ~isempty(w)
        m = numel(w);
        s = -log(rand(m,1)) / P.mu_s;          % free path to next interaction
        znew = z + uz .* s;

        % photons that reach the surface z = 0: Fresnel reflection or escape
        crossed = znew < 0;
        esc = crossed;
        refl = false(m,1);
        if any(crossed)
            ic = find(crossed);
            cosi = abs(uz(ic));                 % cosine of incidence angle
            R = fresnel_R(cosi, P.n_tissue, P.n_ext);
            refl(ic) = rand(numel(ic),1) < R;
            esc(ic(refl(ic))) = false;             % reflected photons stay in
            ie = find(esc);
            if ~isempty(ie)
                sp = -z(ie) ./ uz(ie);          % distance to the plane z = 0
                wexit = w(ie) .* exp(-P.mu_a * sp);
                Rd   = Rd   + sum(wexit);
                Aall = Aall + sum(w(ie) - wexit);
            end
        end
        % reflected photons: mirror the straight-line endpoint about z = 0
        znew(refl) = -znew(refl);
        uz(refl)   = -uz(refl);
        keep = ~esc;
        x = x(keep) + ux(keep) .* s(keep);
        y = y(keep) + uy(keep) .* s(keep);
        z = znew(keep);
        ux = ux(keep); uy = uy(keep); uz = uz(keep);
        wold = w(keep);
        s = s(keep);

        % continuous absorption along the step
        w = wold .* exp(-P.mu_a * s);
        Aall = Aall + sum(wold - w);

        % score fluence at the collision site: weight / mu_s
        r  = sqrt(x.^2 + y.^2);
        if P.killOutside                         % finite simulated volume
            gone = (r > P.rmax) | (z > P.zmax);
            if any(gone)
                Alost = Alost + sum(w(gone));
                w(gone) = 0;                     % removed below with the dead
            end
        end
        iz = floor(z / P.dz) + 1;
        [~, ir] = histc(r, redges);
        ok = (iz >= 1) & (iz <= Nz) & (ir >= 1) & (ir <= Nr) & (w > 0);
        if any(ok)
            idx = [iz(ok), ir(ok)];
            tally = tally + accumarray(idx, w(ok) / mu_t_scat, [Nz Nr]);
            hits  = hits  + accumarray(idx, 1, [Nz Nr]);
            tallyF = tallyF + accumarray(idx, w(ok).*max(uz(ok),0) / mu_t_scat, [Nz Nr]);
            tallyN = tallyN + accumarray(idx, w(ok).*uz(ok) / mu_t_scat, [Nz Nr]);
        end

        % Henyey-Greenstein scattering (polar angle) + uniform azimuth
        m = numel(w);
        if abs(P.g) < 1e-6
            cost = 2*rand(m,1) - 1;
        else
            tmp  = (1 - P.g^2) ./ (1 - P.g + 2*P.g*rand(m,1));
            cost = (1 + P.g^2 - tmp.^2) / (2*P.g);
        end
        cost = max(-1, min(1, cost));
        sint = sqrt(1 - cost.^2);
        phi  = 2*pi*rand(m,1);
        cphi = cos(phi); sphi = sin(phi);

        near = abs(uz) > 0.99999;              % direction ~ parallel to z axis
        den  = sqrt(1 - uz.^2);
        den(near) = 1;
        uxn = sint .* (ux.*uz.*cphi - uy.*sphi) ./ den + ux.*cost;
        uyn = sint .* (uy.*uz.*cphi + ux.*sphi) ./ den + uy.*cost;
        uzn = -sint .* cphi .* den + uz.*cost;
        uxn(near) = sint(near) .* cphi(near);
        uyn(near) = sint(near) .* sphi(near);
        uzn(near) = sign(uz(near)) .* cost(near);
        ux = uxn; uy = uyn; uz = uzn;

        % Russian roulette: survive with probability 1/m_roul, weight x m_roul
        low = w < P.w_min;
        if any(low)
            surv = rand(nnz(low),1) < 1/P.m_roul;
            wl = w(low);
            wl(surv)  = wl(surv) * P.m_roul;
            wl(~surv) = 0;
            w(low) = wl;
        end
        alive = w > 0;
        x = x(alive); y = y(alive); z = z(alive);
        ux = ux(alive); uy = uy(alive); uz = uz(alive); w = w(alive);
    end
    el = toc(t0);
    fprintf('batch %d/%d done, %.1f s elapsed, ~%.1f s remaining\n', ...
            b, nBatch, el, el/b*(nBatch-b));
end

% fluence = tally / (N * bin volume); bins are annuli, volume = pi(r2^2-r1^2)dz
Vbin = pi * (redges(2:end).^2 - redges(1:end-1).^2) * P.dz;   % 1 x Nr
out.Phi    = tally ./ (P.Nphotons * Vbin);                    % Nz x Nr
out.Jfwd   = tallyF ./ (P.Nphotons * Vbin);                   % forward axial flux
out.Jnet   = tallyN ./ (P.Nphotons * Vbin);                   % net axial flux
out.tally  = tally;
out.hits   = hits;
out.relerr = 1 ./ sqrt(hits);          % rough: unweighted-count estimate
out.zc     = 0.5*(zedges(1:end-1) + zedges(2:end));
out.rc     = 0.5*(redges(1:end-1) + redges(2:end));
out.zedges = zedges;
out.redges = redges;
out.Rd     = Rd / P.Nphotons;
out.Aall   = Aall / P.Nphotons;
out.Alost  = Alost / P.Nphotons;
out.P      = P;
fprintf('Rd = %.4f, total absorbed = %.4f, sum = %.4f (should be ~1)\n', ...
        out.Rd, out.Aall, out.Rd + out.Aall);
end

function P = defaults()
% Values below are from Yona et al. (2016) unless marked "assumed".
P.mu_s   = 168.6e-4;   % um^-1  (Fig. 3 top; use 120e-4 for Fig. 3 bottom)
P.mu_a   = 0.6e-4;     % um^-1  (0.6 cm^-1)
P.g      = 0.88;       % Henyey-Greenstein anisotropy
P.n_tissue = 1.36;     % refractive index of tissue (paper)
P.n_ext    = 1.36;     % assumed: index beyond z = 0. Equal to n_tissue = matched
                       % boundary (no reflection). Set e.g. 1.0 for air.
P.Nphotons = 1e8;      % paper: 1e8 (use 1e6 for a first test run)
P.dz       = 5;        % um, axial resolution (paper)
P.w_center = 1.2;      % um, radial bin width at the beam (paper)
P.w_edge   = 47;       % um, radial bin width at the edge (paper)
P.rmax     = 700;      % um, assumed: extent must cover rotation + disk shift
P.zmax     = 800;      % um, assumed: see rmax
P.w_min    = 1e-4;     % assumed: roulette threshold, check Fang's code
P.m_roul   = 10;       % assumed: roulette size, check Fang's code
P.killOutside = false; % true: photons leaving the r<rmax, z<zmax box are discarded
P.batchSize = 1e6;
P.seed      = 1;
end

function edges = log_radial_edges(rmax, w0, wN)
% Bin widths grow geometrically from w0 (at r = 0) to about wN (at rmax).
% The paper gives only the two endpoint widths; this construction is ours.
q0 = (rmax - w0) / (rmax - wN);                 % from sum = (wN*q - w0)/(q-1)
N  = round(1 + log(wN/w0) / log(q0));
fun = @(q) w0 * (q.^N - 1) ./ (q - 1) - rmax;
q = fzero(fun, [1 + 1e-6, 2]);
edges = [0, w0 * (q.^(1:N) - 1) / (q - 1)];
end

function R = fresnel_R(cosi, ni, nt)
% Unpolarized Fresnel reflectance for incidence from index ni onto nt.
% Total internal reflection returns 1. Equal indices return 0.
sini = sqrt(max(0, 1 - cosi.^2));
sint = ni / nt * sini;
R = ones(size(cosi));
ok = sint < 1;
cost = sqrt(1 - sint(ok).^2);
ci = cosi(ok);
rs = (ni*ci - nt*cost) ./ (ni*ci + nt*cost);   % s-polarized amplitude
rp = (ni*cost - nt*ci) ./ (ni*cost + nt*ci);   % p-polarized amplitude
R(ok) = 0.5 * (rs.^2 + rp.^2);
end