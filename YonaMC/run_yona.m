% RUN_YONA_FIG3  Replicate the MC panels of Fig. 3 in Yona et al. (2016).
%
% Fiber: 100 um diameter, NA 0.22. Tissue: mu_a = 0.6 cm^-1, g = 0.88,
% n = 1.36. Two scattering coefficients:
%   top    : mu_s = 168.6 cm^-1  (Al-Juboori et al. 2013)
%   bottom : mu_s = 120   cm^-1  (Yaroslavsky et al. 2002)
% Contours at 50, 20, 5 and 1 % of the maximum, plus the on-axis curve.
%
% The paper uses 1e8 photons. Start with 1e7 to see the shape quickly, then
% raise Nphotons. Each case runs step (a) once; that is the slow part.

Nphotons  = 1e7;          % paper: 1e8
makePlots = true;

mu_s_list = [168.6, 120] * 1e-4;          % cm^-1 -> um^-1
labels    = {'\mu_s = 168.6 cm^{-1}', '\mu_s = 120 cm^{-1}'};
levels    = [0.01 0.05 0.2 0.5];

res = cell(1, 2);
for c = 1:2
    pb = pencil_beam_mc(struct('Nphotons', Nphotons, 'mu_s', mu_s_list(c)));
    ob = angular_convolution(pb, struct('NA', 0.22, 'n_tissue', 1.36, ...
                                        'rho_max', 350, 'z_max', 500));
    oc = disk_convolution(ob, struct('R', 50));
    res{c}.pb = pb;  res{c}.ob = ob;  res{c}.oc = oc;
end
save('yona_fig3_results.mat', 'res');

if makePlots
    figure('Position', [100 100 900 700]);
    for c = 1:2
        oc  = res{c}.oc;
        Phi = oc.Phi / max(oc.Phi(:));          % fraction of maximum
        rr  = [-fliplr(oc.rc), oc.rc] / 1000;   % mm, mirrored
        zz  = oc.zc / 1000;                     % mm
        PP  = [fliplr(Phi), Phi];

        subplot(2, 2, 2*c - 1);
        [C, h] = contour(rr, zz, PP, levels, 'LineWidth', 1.2);
        clabel(C, h);                           % label each contour with its level
        set(gca, 'YDir', 'reverse');
        xlim([-0.15 0.15]);  ylim([0 0.5]);
        xlabel('r (mm)');  ylabel('z (mm)');
        title(['MC: ' labels{c}]);

        subplot(2, 2, 2*c);
        plot(zz, 100 * Phi(:, 1) / max(Phi(:, 1)), 'LineWidth', 1.5);
        xlim([0 0.5]);  ylim([0 100]);
        xlabel('z (mm)');  ylabel('light transmission (%)');
        title('on-axis');
    end
    saveas(gcf, 'yona_fig3_replication.png');
end