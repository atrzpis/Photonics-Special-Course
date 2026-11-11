% RUN_BSF_FIG2  Reproduce Berling et al. (PLOS ONE 2025) Fig. 2, panels a-f.
%
%   a  transmission vs depth (absolute)
%   b  normalized radial profile at z = 300 um
%   c  normalized radial profile at z = 600 um
%   d  2D map (radius x depth), ORIGINAL MATLAB app output
%   e  2D map, replication with deliberately small volumes (reproduces the
%      original's artifact: edge at r ~ 350 um and darker "corners")
%   f  2D map, replication with adequately large volumes
%
% Needs, in the same folder or on the path:
%   bsf_model.m, depth_profile.csv, BSF_model_radial_curve_300.csv/600.csv
% and, for panel d and the blue solid curves, the original app output from
%   github.com/CSNG-MFF/bsf_light  ->  matlab_original/output3D_26_08_2024.mat
% (26 MB; set matFile below). Without it, panels d and the solid blue curves
% are skipped.

matFile = 'output3D_26_08_2024.mat';

% ---------------- model runs ------------------------------------------------
F = bsf_model();                                          % panel f, orange
E = bsf_model(struct('xymax', 400, 'mu_tau', 'table1_Lutomirski', ...
                     'reproduceError', true));            % panel e, red

% ---------------- data from the original publication / app ------------------
fDepth = which('depth_profile.csv');  haveDepth = ~isempty(fDepth);
if haveDepth
    dp = csvread(fDepth, 1, 0);                           % x [mm], transmission [%]
    pubZ = dp(:, 1) * 1000;  pubT = dp(:, 2) / 100;
end
f300 = which('BSF_model_radial_curve_300.csv');
f600 = which('BSF_model_radial_curve_600.csv');
haveRad = ~isempty(f300) && ~isempty(f600);
if haveRad
    r300 = csvread(f300);
    r600 = csvread(f600);
end
haveMat = exist(matFile, 'file') == 2;
if haveMat
    S = load(matFile);                                    % variable "out", 161 x 161 x 140
    out = S.out;
    M = squeeze(out(81:161, 81, :));                      % x >= 0, y = 0 plane: 81 x 140
    Mx = 0:5:400;   Mz = 0:5:695;
end

% ---------------- magma_r colormap (matplotlib 'magma', reversed) ------------
mag = [0.0015 0.0005 0.0139; 0.1131 0.0655 0.2768; 0.3167 0.0717 0.4854; ...
       0.5128 0.1482 0.5076; 0.7164 0.2150 0.4753; 0.9043 0.3196 0.3881; ...
       0.9867 0.5356 0.3822; 0.9969 0.7696 0.5349; 0.9871 0.9914 0.7495];
cmap = flipud(interp1(linspace(0, 1, 9), mag, linspace(0, 1, 256)));

figure('Position', [100 100 1000 650]);

% ---------------- a: depth ----------------------------------------------------
subplot(2, 3, 1); hold on;
if haveDepth, plot(pubZ, pubT, 'b--', 'LineWidth', 1.2); end
if haveMat,   plot(Mz, M(2, :), 'b-', 'LineWidth', 1.2); end
plot(F.z, F.combined(:, 2), '-.', 'Color', [1 0.65 0], 'LineWidth', 1.2);
plot(E.z, E.combined(:, 2), ':', 'Color', 'r', 'LineWidth', 1.5);
xlim([0 700]);  ylim([0 0.33]);
xlabel('Depth [\mum]');  ylabel('Transmission');  title('a');

% ---------------- b, c: radial profiles ---------------------------------------
zl = [300 600];
for p = 1:2
    subplot(2, 3, 1 + p); hold on;
    zt = zl(p);
    if haveRad
        if p == 1, rc = r300; else, rc = r600; end
        plot(rc(:, 1) * 1000, rc(:, 2) / 100, 'b--', 'LineWidth', 1.2);
    end
    if haveMat
        iz = round(zt / 5) + 1;                           % Python index z/5 (0-based)
        plot(Mx, M(:, iz) / M(1, iz), 'b-', 'LineWidth', 1.2);
    end
    iz = round(zt / F.P.dz) + 1;                          % depth sample z = 1 + 5*(zt/5)
    plot(F.rho, F.combined(iz, :) / F.combined(iz, 1), '-.', 'Color', [1 0.65 0], 'LineWidth', 1.2);
    plot(E.rho, E.combined(iz, :) / E.combined(iz, 1), ':', 'Color', 'r', 'LineWidth', 1.5);
    xlim([0 500]);  ylim([0 1.1]);
    xlabel('Radial distance [\mum]');
    if p == 1, ylabel('Normalized transmission'); end
    title(sprintf('%s  depth = %d \\mum', char('a' + p), zt));
end
legend({'Original (publication)', 'Original (matlab app)', 'Replication', ...
        'Replication, small-volume'}, 'Location', 'northeast');

% ---------------- d, e, f: 2D maps ----------------------------------------------
maps = {};   titles = {};
if haveMat
    maps{end+1} = struct('x', Mx, 'z', Mz, 'A', M');      % M is (x,z) -> (z,x)
    titles{end+1} = 'd  Original (matlab app)';
end
Ee = E.combined;  Ee(Ee == 0) = 1e-9;                     % avoid white gaps on log scale
maps{end+1} = struct('x', E.rho, 'z', E.z, 'A', Ee);
titles{end+1} = 'e  Replication, small-volume convolutions';
maps{end+1} = struct('x', F.rho, 'z', F.z, 'A', F.combined);
titles{end+1} = 'f  Replication';

slot = 4 + (numel(maps) < 3);                            % keep e, f in columns 2, 3
for m = 1:numel(maps)
    subplot(2, 3, slot + m - 1);
    d = maps{m};
    xm = [-fliplr(d.x(2:end)), d.x];                     % mirror about the axis
    Am = [fliplr(d.A(:, 2:end)), d.A];
    imagesc(xm, d.z, log10(max(Am, 1e-9)), [-4 0]);
    %set(gca, 'YDir', 'normal');                          % z grows upward, as in the paper
    colormap(gca, cmap);
    axis equal;  xlim([-400 400]);  ylim([0 700]);
    set(gca, 'XTick', [], 'YTick', []);  box off;
    hold on;
    % arrows marking the underestimation at the "corners"
    quiver(-230, 580, -100, 100, 0, 'k', 'MaxHeadSize', 2, 'LineWidth', 1);
    quiver(-230, 280, -100, -100, 0, 'k', 'MaxHeadSize', 2, 'LineWidth', 1);
    plot([200 300], [-20 -20], 'k', 'LineWidth', 3, 'Clipping', 'off');   % 100 um scale bar
    text(250, -50, '100 \mum', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    title(titles{m});
end
cb = colorbar('Position', [0.93 0.12 0.012 0.32]);
set(cb, 'Ticks', -4:0, 'TickLabels', {'10^{-4}', '10^{-3}', '10^{-2}', '10^{-1}', '10^{0}'});
ylabel(cb, 'Transmission');

saveas(gcf, 'bsf_fig2_replication.png');