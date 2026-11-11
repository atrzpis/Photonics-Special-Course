% VALIDATION 3 (analog of paper Fig. 2d): marching solver vs the elliptic envelope solve,
% at the paper's geometry and in the paper's layout.
%
% Paper, Fig. 2d: mode l = 2, m = 5 of the NA 0.22 fiber, tapered at psi_T = 20 deg, on a
% segment of length L = 150*lambda0 whose input core diameter is reduced to a = 20 um
% (cladding scaled with it, b = 50 um) so the full-wave solve fits in memory.
% Reported: envelope vs full-wave difference < 2.5 %, average 0.05-0.3 %.
%
% What this script compares: the one-way MARCHING solver (tf_propagate) against the exact
% two-way ELLIPTIC envelope solve (tf_elliptic), both scalar. This tests how much the
% marching shortcut loses, not the envelope method itself. The paper's own comparison
% (full-wave vs envelope) needs the full-wave solve of tf_elliptic(..., bref = 0), which at
% this geometry is far beyond a laptop; set runFullWave = true only on a large machine.
clear; clc;
runFullWave = false;

fb = tf_fibers(1);  fb.a = 20;  fb.b = 50;  fb.psi = 20;
modes = tf_lp_modes(fb);  l = 2;  u = modes(l+1).u(5);          % LP_{2,5}
k0 = 2*pi/fb.lam;  ac = fb.a/2;  beta = sqrt(k0^2*fb.n1^2 - (u/ac)^2);
dr = 0.03;  dzE = 0.2;  nr = round(fb.b/2/dr);
% IMPORTANT: L must be an exact multiple of dzE. tf_propagate silently rounds its step to
% zmax/ceil(zmax/dz); if that differs from tf_elliptic's fixed dz, the two z-grids drift apart
% (0.25 um by the top for L=150*lam, dz=0.4) and the difference map shows spurious fringes.
% dz = 0.2 um also resolves the fast envelope oscillation of the 20-deg taper (dz = 0.4 is too coarse).
L = round(150*fb.lam/dzE)*dzE;

tic; [zE, ~, Ue, nE] = tf_elliptic(fb, l, u, L, dr, dzE, beta, 4, 4, 4); tE = toc;
fprintf('Elliptic envelope : %d DOF, %.2f s\n', nE, tE);
o = tf_propagate(fb, l, u, struct('dr',dr,'dz',dzE,'zmax',L,'pad',4,'absw',4, ...
                                  'map_stride',1,'map_rmax',fb.b/2));
nn = size(o.map, 1);
Ae = abs(Ue(2:nn+1, 1:nr));  Ae = Ae/max(Ae(:));              % rows = z, columns = rho
Ab = double(o.map(:, 1:nr));  Ab = Ab/max(Ab(:));
D  = abs(Ae - Ab);
fprintf('Marching vs elliptic envelope: mean |diff|/peak = %.4f, max = %.4f\n', mean(D(:)), max(D(:)));
fprintf('Paper (envelope vs full-wave): mean 0.0005-0.003, max < 0.025.\n');
fprintf('Python reference for this script (dz=0.2 and 0.1 agree): mean 0.0007, max 0.024.\n');

% How the marching error depends on the taper angle (the paper's 20 deg is extreme;
% the real tapers are 2.2 and 3.7 deg)
fprintf('\nMarching vs elliptic envelope as a function of the taper angle:\n');
for psi = [20 10 5 2.2]
    fq = fb;  fq.psi = psi;
    [~, ~, Uq] = tf_elliptic(fq, l, u, L, dr, dzE, beta, 4, 4, 4);
    oq = tf_propagate(fq, l, u, struct('dr',dr,'dz',dzE,'zmax',L,'pad',4,'absw',4, ...
                                       'map_stride',1,'map_rmax',fq.b/2));
    a1 = abs(Uq(2:size(oq.map,1)+1, 1:nr));  a1 = a1/max(a1(:));
    b1 = double(oq.map(:, 1:nr));  b1 = b1/max(b1(:));
    fprintf('  psi = %4.1f deg: mean %.4f, max %.4f\n', psi, mean(abs(a1(:)-b1(:))), max(abs(a1(:)-b1(:))));
end

if runFullWave
    dzF = 0.04;                                                % 5+ points per wavelength in the glass
    [zF, ~, Uf, nF] = tf_elliptic(fb, l, u, L, dr, dzF, 0, 4, 4, 4);
    idx = round(zE(2:nn+1)/dzF) + 1;
    Af = abs(Uf(idx, 1:nr));  Af = Af/max(Af(:));
    fprintf('Full-wave (%d DOF) vs envelope: mean %.4f, max %.4f\n', nF, mean(abs(Af(:)-Ae(:))), max(abs(Af(:)-Ae(:))));
end

% ---- figure in the paper's layout: z vertical, mirrored about the axis, hot colormap ----
rho = ((1:nr) - 0.5)*dr;   x = [-fliplr(rho), rho];   z = zE(2:nn+1);
figure('Name', 'Fig 2d analog', 'Position', [100 100 900 420]);
panels = {[fliplr(Ae) Ae], 'elliptic envelope |u|/max', [0 1]; ...
          [fliplr(Ab) Ab], 'marching |u|/max', [0 1]; ...
          [fliplr(D) D],   '\Delta|u|/max', [0 0.025]};
for k = 1:3
    subplot(1, 3, k);
    imagesc(x, z, panels{k, 1});  set(gca, 'YDir', 'normal');
    colormap(hot);  caxis(panels{k, 3});  colorbar('southoutside');
    title(panels{k, 2});  xlabel('\rho (\mum)');
    if k == 1, ylabel('z (\mum)'); end
    if k == 3                                                   % 10 um scale bar
        hold on;  plot([10 20], [z(end)*0.05 z(end)*0.05], 'w', 'LineWidth', 3);
    end
end