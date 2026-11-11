% RUN_PINI_REPLICATION  Monte Carlo side of Pini et al. (2025) Figs. 3 and 4.
%
% Simulates the best-fit white-matter parameters (tensor mu_s, scalar g) in a
% semi-infinite medium and produces
%   Fig. 3b analogue : 16 normalized frames of reflected intensity (0.5-15.5 ps)
%   Fig. 4a analogue : MSD growth along and across the fibers + linear fits
%   Fig. 4b analogue : time-resolved reflectance
%   the diffusion constants and OFA, printed next to the paper's values.
%
% The measured data are not public ("available on request"), so only the MC
% curves are drawn; compare them with the published figures and numbers.
% Start with Nphotons = 1e6 for a quick look; 1e7 or more for tight numbers
% (each 1e6 photons takes roughly a minute or two).

Nphotons = 1e7;

out = anisotropic_mc(struct('Nphotons', Nphotons));
A   = pini_analysis(out);                              % moment-based MSD
% A = pini_analysis(out, struct('useGaussFit', true)); % per-frame Gaussian fits
save('pini_mc_results.mat', 'out', 'A');

figure('Position', [100 100 1100 800]);

% ---- Fig. 3b: frames, each normalized to its maximum, 5.4 x 5.4 mm^2 ----
for k = 1:16
    subplot(4, 8, k);                                    % 16 frames in the top two rows
    M = out.maps(:, :, k)';                              % rows = y, columns = x
    imagesc(out.xpix, out.xpix, M / max(M(:)));
    set(gca, 'YDir', 'normal', 'XTick', [], 'YTick', []);
    axis equal tight;
    if k == 1, title('MC frames (y: fibers)'); end
end

% ---- Fig. 4a: MSD ----
subplot(2, 2, 3); hold on;
plot(A.t, A.MSDx, 'o', 'Color', [0.85 0.33 0.1]);
plot(A.t, A.MSDy, 's', 'Color', [0 0.45 0.74]);
tt = [10 16];
plot(tt, polyval(A.px, tt), '-', 'Color', [0.85 0.33 0.1]);
plot(tt, polyval(A.py, tt), '-', 'Color', [0 0.45 0.74]);
xlabel('t [ps]');  ylabel('MSD [mm^2]');
legend('MC \perp', 'MC ||', 'Location', 'northwest');
title(sprintf('D_\\perp = %.2f, D_{||} = %.2f (x10^{-2} mm^2/ps)', 100*A.Dperp, 100*A.Dpar));

% ---- Fig. 4b: time-resolved reflectance (normalized) ----
subplot(2, 2, 4);
plot(out.t, out.Rt / max(out.Rt), 'o-');
xlabel('t [ps]');  ylabel('R(t) normalized');
title('time-resolved reflectance');

saveas(gcf, 'pini_replication.png');