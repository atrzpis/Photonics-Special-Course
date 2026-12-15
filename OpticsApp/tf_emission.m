function E = tf_emission(fb, theta_deg, modes, opts)
% Light emitted by the tapered fiber for an input angle theta: where it leaves the taper,
% how much, and in which direction. This is the SOURCE description for a tissue model.
%
%   fb.nw must be the refractive index of the surrounding tissue (e.g. preset n = 1.36).
%
% Method (all from the envelope solution of the dominant LP mode):
%   emission per unit length = -d(Pg)/dz, with Pg the power guided inside rho <= rc + 1 um
%                              (smoothed over smooth_um);
%   power left at the tip    = Pg(tip)/Pg(0)  (leaves through the tip face);
%   emission direction       = angle from the fiber axis of the energy flux
%                              (radial vs axial) at rc + flux_offset, weighted by the
%                              outward flux and smoothed along the taper.
% opts: dr (0.03), dz (0.5), smooth_um (40), flux_offset (4), band ([], for NA 0.66)
if nargin < 4, opts = struct(); end
dr = gf(opts,'dr',0.03);  dz = gf(opts,'dz',0.5);  win_um = gf(opts,'smooth_um',40);
foff = gf(opts,'flux_offset',4);  band = gf(opts,'band',[]);
S = tf_overlaps(fb, theta_deg, modes, band, 2500);  [~, i] = max(S.P);
o = tf_propagate(fb, S.l(i), S.u(i), struct('dr',dr,'dz',dz,'emission',true, ...
                 'flux_offset',foff,'d',0.5));
z = o.z;  ns = numel(z) - 1;  dzs = z(2) - z(1);
win = max(1, round(win_um/dzs));
Pn  = o.Pg / o.Pg(1);
Ps  = movmean(Pn, win);
em  = max(-gradient(Ps, z), 0);
tip = max(Pn(end), 0);
% emission direction
ang = atan2(o.flux_r, o.flux_z);   w = max(o.flux_r, 0);
if sum(w) > 0, a0 = sum(ang.*w)/sum(w); else, a0 = 0; end
num = movmean(ang.*w, win);  den = movmean(w, win);
alpha = a0*ones(ns,1);
good = den > 1e-3*max(den);
alpha(good) = num(good)./den(good);
alpha = min(max([alpha; alpha(end)], 0), 60*pi/180);        % ns+1 values, matching z
E.z = z;  E.em = em;  E.tip = tip;  E.alpha = alpha;  E.LT = fb.LT;
E.mode = [S.l(i) S.m(i)];  E.theta = theta_deg;  E.dz = dzs;  E.Pg = Pn;
if sum(em) > 0, E.centroid_um = fb.LT - sum(em.*z)/sum(em); else, E.centroid_um = 0; end
end

function v = gf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end
