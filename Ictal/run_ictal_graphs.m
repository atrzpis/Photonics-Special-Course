% RUN_PRESET_GRAPHS  Preset -> absorption -> model -> graphs.
%
% Pick a tissue preset, a wavelength, a list of states and a model, then run.
%   model = 'bsf'    beam-spread model (deterministic, ~6 s per state). Best for
%                    comparing states: small absorption changes are not drowned in noise.
%   model = 'mc'     isotropic Monte Carlo + angular + disk convolution
%                    (pencil_beam_mc -> angular_convolution -> disk_convolution).
%                    Statistical noise is about 1/sqrt(N): changes of a few percent
%                    need very large N (the paper used 1e8). Use 'bsf' for those.
%   model = 'aniso'  tensor Monte Carlo (anisotropic_mc + pini_analysis); needs a
%                    preset with a scattering tensor (the white-matter preset).
%
% Requires on the path: tissue_presets, preset_model_params, hb_mu_a, the CSV
% hemoglobin_extinction_prahl.csv, and the model files of each branch
% (bsf_model | pencil_beam_mc, angular_convolution, disk_convolution | anisotropic_mc, pini_analysis).

% ------------------------- configuration -------------------------------------
presetId  = 'mouse_cortex_473';
lambda    = 473;                               % nm (must equal the preset's lambda_ref
                                               % unless popts.mode = 'hemoglobin_only')
states    = { 'baseline', 'ictal focus, rat cortex', 'ictal surround, rat cortex' };
model     = 'bsf';                             % 'bsf' | 'mc' | 'aniso'
popts     = struct();                          % e.g. struct('mode','hemoglobin_only')
NA        = 0.37;   fiberRadius = 100;         % um, Yona's experimental fiber
mcPhotons = 2e6;                               % 'mc' and 'aniso' branches
makePlots = true;
% -----------------------------------------------------------------------------

P = tissue_presets();
T = P(strcmp({P.id}, presetId));
if isempty(T), error('unknown preset id %s', presetId); end
popts.NA = NA;  popts.opt_radius = fiberRadius;
nS = numel(states);
col = lines(max(nS, 3));
G = struct();                                  % results kept for inspection

switch model
% =============================== BSF =========================================
case 'bsf'
    R = cell(1, nS);  mua = zeros(1, nS);
    for i = 1:nS
        o = preset_model_params(T, states{i}, lambda, popts);
        mua(i) = o.mua_mm;
        R{i} = bsf_model(o.bsf);
        fprintf('%-30s mu_a = %.4f mm^-1\n', states{i}, mua(i));
    end
    iRho = 2;                                  % rho = 5 um, as in Berling et al.
    z = R{1}.z;   rho = R{1}.rho;
    G.z = z;  G.rho = rho;  G.mua = mua;
    G.onaxis = cell2mat(cellfun(@(r) r.combined(:, iRho), R, 'UniformOutput', false));
    G.rel = 100 * (G.onaxis ./ repmat(G.onaxis(:, 1), 1, nS) - 1);
    iz300 = round((300 - z(1)) / R{1}.P.dz) + 1;
    G.radial300 = cell2mat(cellfun(@(r) (r.combined(iz300, :) / r.combined(iz300, 1))', R, 'UniformOutput', false));
    mapState = min(2, nS);                     % state shown in the difference map
    G.diffmap = 100 * (R{mapState}.combined ./ R{1}.combined - 1);

    if makePlots
        figure('Position', [100 100 1000 750]);
        subplot(2, 2, 1); hold on;
        plot(z, G.onaxis(:, 1), 'k-', 'LineWidth', 2.8);                 % baseline: thick black
        for i = 2:nS, plot(z, G.onaxis(:, i), '--', 'Color', col(i, :), 'LineWidth', 1.6); end
        xlim([50 700]);  ylim([0 0.35]);
        xlabel('depth (\mum)');  ylabel('transmission');  title('on-axis');
        legend(states, 'Location', 'northeast');

        subplot(2, 2, 2); hold on;
        plot(z, zeros(size(z)), 'k-', 'LineWidth', 2.8);                 % baseline = 0 by definition
        for i = 2:nS, plot(z, G.rel(:, i), 'Color', col(i, :), 'LineWidth', 1.6); end
        xlim([50 700]);  xlabel('depth (\mum)');  ylabel('change vs baseline (%)');
        title('relative change, on-axis');
        legend(states, 'Location', 'best');

        subplot(2, 2, 3); hold on;
        plot(rho, G.radial300(:, 1), 'k-', 'LineWidth', 2.8);
        for i = 2:nS, plot(rho, G.radial300(:, i), '--', 'Color', col(i, :), 'LineWidth', 1.6); end
        xlim([0 500]);  ylim([0 1.05]);
        xlabel('radial distance (\mum)');  ylabel('normalized transmission');
        title('radial profile, z = 300 \mum');

        subplot(2, 2, 4);
        imagesc(rho(rho <= 600), z, G.diffmap(:, rho <= 600));
        ylim([50 700]);  colorbar;
        m = max(abs(G.diffmap(isfinite(G.diffmap) & repmat(z(:) > 50, 1, numel(rho)))));
        caxis([-m m]);
        nb = 128;                                                        % blue-white-red colormap
        colormap([linspace(0,1,nb)' linspace(0,1,nb)' ones(nb,1); ones(nb,1) linspace(1,0,nb)' linspace(1,0,nb)']);
        xlabel('\rho (\mum)');  ylabel('z (\mum)');
        title(['uniform-tissue change (%): ' states{mapState}]);
        saveas(gcf, 'preset_graphs_bsf.png');
    end

% ============================ isotropic MC ===================================
case 'mc'
    warning('MC noise ~1/sqrt(N): state differences of a few percent are not resolved at N = %g.', mcPhotons);
    OC = cell(1, nS);  mua = zeros(1, nS);
    for i = 1:nS
        o = preset_model_params(T, states{i}, lambda, popts);
        mua(i) = o.mua_mm;
        fprintf('%-30s mu_a = %.4f mm^-1  -> MC (%g photons)\n', states{i}, mua(i), mcPhotons);
        pb = pencil_beam_mc(struct('Nphotons', mcPhotons, 'mu_s', o.mc.mu_s, 'mu_a', o.mc.mu_a, ...
                                   'g', o.mc.g, 'seed', 1));
        ob = angular_convolution(pb, struct('NA', NA, 'n_tissue', o.n, ...
                                            'rho_max', 350, 'z_max', 500));
        OC{i} = disk_convolution(ob, struct('R', fiberRadius));
    end
    G.rc = OC{1}.rc;  G.zc = OC{1}.zc;  G.mua = mua;
    ref = max(OC{1}.Phi(:));                   % common normalization: baseline maximum
    G.Phi = cellfun(@(c) c.Phi / ref, OC, 'UniformOutput', false);
    G.onaxis = cell2mat(cellfun(@(c) 100 * c(:, 1), G.Phi, 'UniformOutput', false));

    if makePlots
        figure('Position', [100 100 1000 420]);
        subplot(1, 2, 1); hold on;
        levels = [0.01 0.05 0.2 0.5];
        rr = [-fliplr(G.rc), G.rc] / 1000;  zz = G.zc / 1000;
        for i = 1:nS
            PP = [fliplr(G.Phi{i}), G.Phi{i}];
            contour(rr, zz, PP, levels, 'Color', col(i, :), 'LineWidth', 1.1);
        end
        set(gca, 'YDir', 'reverse');  xlim([-0.15 0.15]);  ylim([0 0.5]);
        xlabel('r (mm)');  ylabel('z (mm)');
        title('contours at 50, 20, 5, 1 % of baseline maximum');
        subplot(1, 2, 2); hold on;
        for i = 1:nS, plot(G.zc / 1000, G.onaxis(:, i), 'Color', col(i, :), 'LineWidth', 1.4); end
        xlim([0 0.5]);  xlabel('z (mm)');  ylabel('on-axis (% of baseline max)');
        legend(states, 'Location', 'northeast');
        saveas(gcf, 'preset_graphs_mc.png');
    end

% ============================== tensor MC ====================================
case 'aniso'
    AN = cell(1, nS);  AA = cell(1, nS);  mua = zeros(1, nS);
    for i = 1:nS
        o = preset_model_params(T, states{i}, lambda, popts);
        if isempty(o.aniso), error('preset %s has no scattering tensor', presetId); end
        mua(i) = o.mua_mm;
        fprintf('%-30s mu_a = %.4f mm^-1  -> tensor MC (%g photons)\n', states{i}, mua(i), mcPhotons);
        a = o.aniso;
        AN{i} = anisotropic_mc(struct('Nphotons', mcPhotons, 'mus', a.mus, 'mua', a.mua, ...
                                      'g', a.g, 'n', a.n));
        AA{i} = pini_analysis(AN{i});
    end
    G.mua = mua;  G.A = AA;

    if makePlots
        figure('Position', [100 100 1000 420]);
        subplot(1, 2, 1); hold on;
        for i = 1:nS
            plot(AA{i}.t, AA{i}.MSDx, 'o', 'Color', col(i, :));
            plot(AA{i}.t, AA{i}.MSDy, 's', 'Color', col(i, :));
        end
        xlabel('t (ps)');  ylabel('MSD (mm^2)');
        title('circles: perpendicular, squares: parallel to fibers');
        subplot(1, 2, 2); hold on;
        for i = 1:nS
            plot(AN{i}.t, AN{i}.Rt / max(AN{1}.Rt), 'Color', col(i, :), 'LineWidth', 1.4);
        end
        xlabel('t (ps)');  ylabel('R(t), normalized to baseline maximum');
        legend(states, 'Location', 'northeast');
        saveas(gcf, 'preset_graphs_aniso.png');
    end

otherwise
    error('model must be ''bsf'', ''mc'' or ''aniso''');
end