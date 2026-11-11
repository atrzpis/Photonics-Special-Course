% VALIDATION 2: propagation solver self-consistency (stand-in for paper Fig. 2).
clear; clc;
fb = tf_fibers(1); [modes, ~] = tf_lp_modes(fb);

% (a) Flat fiber: an exact mode must keep a constant envelope and constant power.
fl = fb; fl.psi = 1e-9;                         % (almost) zero taper
l = 2; u = modes(l+1).u(5);                     % LP_{2,5}
rho_pts = [3 8 12 16 20];                       % points inside the core (um)
for r = [struct('dr',0.04,'dz',1.0), struct('dr',0.02,'dz',0.5)]
    o = tf_propagate(fl, l, u, struct('dr',r.dr,'dz',r.dz,'zmax',1000,'d',rho_pts - fl.b/2));
    v = std(o.I)./mean(o.I);
    fprintf('Flat fiber dr=%.2f dz=%.1f: power drift %.1e, envelope variation (std/mean) max %.4f -> %s\n', ...
        r.dr, r.dz, o.power(end)-1, max(v), tern(max(v) < 0.01, 'PASS', 'CHECK'));
end

% (b) Grid convergence of the paper's output metric (centroid from tip), NA 0.22 fiber.
fprintf('\nGrid convergence, NA0.22 (centroid from tip, mm):\n');
grids = [0.04 1.0; 0.03 0.5; 0.02 0.25];
for th = [3 6 12]
    S = tf_overlaps(fb, th, modes); i = S.order(1);
    row = zeros(1, size(grids,1));
    for g = 1:size(grids,1)
        o = tf_propagate(fb, S.l(i), S.u(i), struct('dr',grids(g,1),'dz',grids(g,2)));
        row(g) = tf_metrics(o.z, o.I, fb).centroid_mm;
    end
    fprintf('  theta=%2d  mode(%d,%d):  %s\n', th, S.l(i), S.m(i), sprintf('%.3f  ', row));
end
fprintf('Reference run (Python port of this solver): 3deg 0.098/0.108/0.113, 6deg 0.214/0.229/0.225, 12deg 0.555/0.573/0.580\n');
fprintf('Use dr=0.02, dz=0.25 for production results. Differences <~3%% between the last two grids = converged.\n');

function s = tern(c, a, b), if c, s = a; else, s = b; end, end
