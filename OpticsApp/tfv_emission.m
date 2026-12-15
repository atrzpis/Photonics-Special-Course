function E = tfv_emission(fb, theta_deg, modes, opts)
% TFV_EMISSION  Emission of the tapered fiber from the FULL-VECTOR solver.
% Same arguments and the same output structure as your tf_emission, so tf_tissue_mc works unchanged.
%
%   fb.nw must be the refractive index of the surrounding tissue (e.g. preset n = 1.36).
%
% Differences from tf_emission (scalar):
%   * the fields come from tfv_propagate (two coupled transverse components, E_z from div(eps E) = 0);
%   * guided power Pg is the axial Poynting flux  int_0^{rc+pg_offset} S_z rho drho  (not beta*int|u|^2);
%   * emission direction = angle of the true Poynting vector, atan2(S_rho, S_z), at rc + flux_offset.
% Everything else (smoothing, weighting by outward flux, clamping 0..60 deg, tip fraction) is as in tf_emission.
% opts: dr (0.03), dz (0.5), smooth_um (40), flux_offset (4), band ([], for NA 0.66), coupling (true)
if nargin < 4, opts = struct(); end
dr = gf(opts,'dr',0.03);  dz = gf(opts,'dz',0.5);  win_um = gf(opts,'smooth_um',40);
foff = gf(opts,'flux_offset',4);  band = gf(opts,'band',[]);
S = tf_overlaps(fb, theta_deg, modes, band, 2500);  [~, i] = max(S.P);
o = tfv_propagate(fb, S.l(i), S.u(i), struct('dr',dr,'dz',dz,'emission',true, ...
                  'flux_offset',foff,'d',0.5,'coupling',gf(opts,'coupling',true)));
z = o.z;  ns = numel(z) - 1;  dzs = z(2) - z(1);
win = max(1, round(win_um/dzs));
Pn  = o.Pg / o.Pg(1);
Ps  = movmean(Pn, win);
em  = max(-gradient(Ps, z), 0);
tip = max(Pn(end), 0);
ang = atan2(o.flux_r, o.flux_z);   w = max(o.flux_r, 0);
if sum(w) > 0, a0 = sum(ang.*w)/sum(w); else, a0 = 0; end
num = movmean(ang.*w, win);  den = movmean(w, win);
alpha = a0*ones(ns,1);
good = den > 1e-3*max(den);
alpha(good) = num(good)./den(good);
alpha = min(max([alpha; alpha(end)], 0), 60*pi/180);
E.z = z;  E.em = em;  E.tip = tip;  E.alpha = alpha;  E.LT = fb.LT;
E.mode = [S.l(i) S.m(i)];  E.theta = theta_deg;  E.dz = dzs;  E.Pg = Pn;  E.method = 'vector';
if sum(em) > 0, E.centroid_um = fb.LT - sum(em.*z)/sum(em); else, E.centroid_um = 0; end
end

function v = gf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end
