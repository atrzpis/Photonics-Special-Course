% RUN_ICTAL_TAPER  Tapered-fiber counterpart of run_ictal_graphs (bsf branch).
%   preset -> absorption per state -> taper emission (tf_emission) -> tissue Monte Carlo
%   (tf_tissue_mc) -> graphs of the baseline-vs-state change.
%
% A tapered fiber is a DISTRIBUTED side-emitting source, so the collimated-fiber beam-spread
% model cannot be reused: here the source is the emission profile of the taper itself
% (where it leaves, how much, which direction), propagated through tissue by Monte Carlo.
% Absorption states are done by re-weighting ONE set of photon paths (see tf_tissue_mc), so
% the differences between states are smooth even with few photons.
%
% Put the whole tapered_fiber_matlab folder (tf_*.m) next to your Ictal files, or addpath it.
% Needs: tissue_presets, preset_model_params, hb_mu_a, hemoglobin_extinction_prahl.csv.
% Optional: bsf_model (overlays the collimated-fiber result for comparison).

% ------------------------- configuration -------------------------------------
presetId  = 'mouse_cortex_473';
lambda    = 473;                               % nm
states    = { 'baseline', 'ictal focus, rat cortex', 'ictal surround, rat cortex' };
popts     = struct();                          % e.g. struct('mode','hemoglobin_only')
fiberId   = 1;                                 % 1: NA 0.22 taper   2: NA 0.66 taper
thetas    = [0 6 12];                          % input angles (deg); each excites a different zone
mcPhotons = 5e5;
dirModel  = 'wave';                            % emission direction: 'wave' | 'normal' | 'hemisphere'
dirSensitivity    = false;                     % true: repeat one angle with all three direction models
compareCollimated = true;                      % overlay BSF collimated fiber (if bsf_model exists)
NA = 0.37;  fiberRadius = 100;                 % collimated fiber, only for the overlay
dists     = [100 300 500];                     % um from the taper surface, printed table
makePlots = true;
% -----------------------------------------------------------------------------

P = tissue_presets();
T = P(strcmp({P.id}, presetId));
if isempty(T), error('unknown preset id %s', presetId); end
popts.NA = NA;  popts.opt_radius = fiberRadius;
nS = numel(states);  col = lines(max(nS, 3));

% ---- optical properties of every state ----
o = cell(1, nS);
for i = 1:nS
    o{i} = preset_model_params(T, states{i}, lambda, popts);
    fprintf('%-30s mu_a = %.4f mm^-1\n', states{i}, o{i}.mua_mm);
end
for i = 2:nS
    if abs(o{i}.mus_mm - o{1}.mus_mm) > 1e-9 || abs(o{i}.g - o{1}.g) > 1e-9
        error('States differ in scattering: the re-weighting trick needs mu_s and g identical.');
    end
end
tis = struct('mus', o{1}.mc.mu_s, 'g', o{1}.g, 'n', o{1}.n, ...
             'mua', cellfun(@(c) c.mc.mu_a, o));            % um^-1

% ---- taper ----
fb = tf_fibers(fiberId);  fb.nw = tis.n;                    % surrounding medium = tissue
cache = sprintf('modes_%s.mat', fb.name);
if exist(cache, 'file'), load(cache, 'modes'); else
    fprintf('Solving LP modes for %s ...\n', fb.name); modes = tf_lp_modes(fb); save(cache, 'modes');
end
band = [];  if fiberId == 2, band = 0.03; end
mopts = struct('N', mcPhotons, 'dirModel', dirModel);

% ---- optional collimated-fiber reference (existing BSF model) ----
Cc = [];
if compareCollimated
    if exist('bsf_model', 'file') == 2
        Rc = cell(1, nS);  for i = 1:nS, Rc{i} = bsf_model(o{i}.bsf); end
        Cc.z = Rc{1}.z(:);
        Cc.rel = cell2mat(cellfun(@(r) 100*(r.combined(:,2) ./ Rc{1}.combined(:,2) - 1), Rc, 'UniformOutput', false));
    else
        warning('bsf_model not found: collimated overlay skipped.');
    end
end

% ---- run every input angle ----
nT = numel(thetas);  Es = cell(1, nT);  Rs = cell(1, nT);  As = cell(1, nT);
fprintf('\n%6s %8s %10s %14s %10s\n', 'theta', 'mode', 'tip frac', 'centroid (mm)', 'alpha (deg)');
for it = 1:nT
    Es{it} = tf_emission(fb, thetas(it), modes, struct('band', band));
    E = Es{it};
    fprintf('%6g (%2d,%3d) %10.3f %14.3f %10.1f\n', thetas(it), E.mode(1), E.mode(2), E.tip, ...
            E.centroid_um/1000, 180/pi*median(E.alpha));
    fprintf('   tissue Monte Carlo (%g photons) ...\n', mcPhotons);
    Rs{it} = tf_tissue_mc(E, fb, tis, mopts);
    As{it} = analyze(Rs{it}, E, fb, dists);
end

% ---- printed table (compare run_ictal.m) ----
fprintf('\nChange in fluence relative to baseline (%%), at distance from the taper surface\n');
fprintf('(taken at the emission centroid along the taper):\n%-34s', 'distance (um)');
fprintf('%9d', dists);  fprintf('\n');
for it = 1:nT
    for i = 2:nS
        fprintf('%-34s', sprintf('%s, theta=%g', strtrunc(states{i}, 22), thetas(it)));
        fprintf('%+9.2f', As{it}.tab(i, :));  fprintf('\n');
    end
end
if ~isempty(Cc)
    for i = 2:nS
        fprintf('%-34s', ['collimated BSF, ' strtrunc(states{i}, 14)]);
        fprintf('%+9.2f', interp1(Cc.z, Cc.rel(:, i), dists));  fprintf('\n');
    end
end

% ---- direction-model sensitivity ----
if dirSensitivity
    it = find(thetas > 0, 1);  if isempty(it), it = 1; end
    fprintf('\nDirection-model sensitivity, theta = %g deg (change %% at the table distances):\n', thetas(it));
    for dm = {'wave', 'normal', 'hemisphere'}
        mo = mopts;  mo.dirModel = dm{1};
        Ad = analyze(tf_tissue_mc(Es{it}, fb, tis, mo), Es{it}, fb, dists);
        for i = 2:nS
            fprintf('%-12s %-26s', dm{1}, strtrunc(states{i}, 24));  fprintf('%+9.2f', Ad.tab(i, :));  fprintf('\n');
        end
    end
end

% ---- graphs ----
if makePlots
    figure('Name', 'Emission', 'Position', [60 60 1000 380]);
    for it = 1:nT
        E = Es{it};  zt = (E.LT - E.z)/1000;
        subplot(1, 2, 1); hold on;
        plot(zt, E.em/max(E.em + eps), 'LineWidth', 1.4, 'DisplayName', sprintf('%g^\\circ (tip %.0f%%)', thetas(it), 100*E.tip));
        subplot(1, 2, 2); hold on;
        ang = 180/pi*E.alpha;  ang(E.em < 0.02*max(E.em + eps)) = NaN;   % hide the fallback value outside the emission zone
        plot(zt, ang, 'LineWidth', 1.4);
    end
    subplot(1, 2, 1); xlabel('distance from tip (mm)'); ylabel('emission per length (norm.)');
    title('where the taper emits'); legend('Location', 'northeast');
    subplot(1, 2, 2); xlabel('distance from tip (mm)'); ylabel('emission angle from axis (deg)');
    title('emission direction (energy flux)');  saveas(gcf, 'preset_graphs_taper_emission.png');

    for it = 1:nT
        A = As{it};  Rr = Rs{it};  E = Es{it};
        figure('Name', sprintf('taper theta = %g', thetas(it)), 'Position', [100 100 1000 750]);
        sel = A.d >= 30 & A.d <= 700;  d = A.d(sel);
        ref = interp1(A.d, A.prof(:, 1), 50);

        subplot(2, 2, 1); hold on;
        plot(d, A.prof(sel, 1)/ref, 'k-', 'LineWidth', 2.8);
        for i = 2:nS, plot(d, A.prof(sel, i)/ref, '--', 'Color', col(i, :), 'LineWidth', 1.6); end
        xlim([50 700]);  xlabel('distance from taper surface (\mum)');  ylabel('fluence (norm. to baseline at 50 \mum)');
        title(sprintf('radial, at emission centroid (\\theta_{in} = %g^\\circ)', thetas(it)));
        legend(states, 'Location', 'northeast');

        subplot(2, 2, 2); hold on;
        plot(d, zeros(size(d)), 'k-', 'LineWidth', 2.8);
        for i = 2:nS, plot(d, A.rel(sel, i), 'Color', col(i, :), 'LineWidth', 1.6); end
        if ~isempty(Cc)
            for i = 2:nS, plot(Cc.z, Cc.rel(:, i), ':', 'Color', col(i, :), 'LineWidth', 1.4); end
        end
        xlim([50 700]);  xlabel('distance from light-emitting surface (\mum)');  ylabel('change vs baseline (%)');
        title('relative change (solid: taper, dotted: collimated BSF)');
        legend(states, 'Location', 'best');

        subplot(2, 2, 3); hold on;
        i0 = floor(150/Rr.drho) + 1;  zt = Rr.zt/1000;
        b1 = Rr.Phi{1}(i0, :);  m0 = max(b1);
        plot(zt, b1/m0, 'k-', 'LineWidth', 2.8);
        for i = 2:nS, plot(zt, Rr.Phi{i}(i0, :)/m0, '--', 'Color', col(i, :), 'LineWidth', 1.6); end
        xlim([-1 3]);  xlabel('distance from tip along taper (mm)');  ylabel('fluence at \rho = 150 \mum (norm.)');
        title('along the taper, 150 \mum from the axis');

        subplot(2, 2, 4);
        mS = min(2, nS);  M = 100*(Rr.Phi{mS} ./ Rr.Phi{1} - 1);
        M(Rr.Phi{1} < 1e-5*max(Rr.Phi{1}(:))) = NaN;                        % poorly sampled
        rcZ = fb.dT/2 + max(Rr.zt, 0)*tand(fb.psi/2);                       % fiber radius at each zt
        M(bsxfun(@lt, Rr.rho, rcZ + Rr.drho)) = NaN;                         % inside the fiber
        imagesc(Rr.zt/1000, Rr.rho, M, 'AlphaData', ~isnan(M));  set(gca, 'YDir', 'normal');
        set(gca, 'Color', [0.15 0.15 0.15]);  xlim([-1 3]);  ylim([0 600]);  colorbar;
        mm = max(abs(M(isfinite(M))));  if isempty(mm) || mm == 0, mm = 1; end;  caxis([-mm mm]);
        nb = 128;  colormap([linspace(0,1,nb)' linspace(0,1,nb)' ones(nb,1); ones(nb,1) linspace(1,0,nb)' linspace(1,0,nb)']);
        xlabel('distance from tip (mm)');  ylabel('\rho (\mum)');
        title(['uniform-tissue change (%): ' states{mS}]);
        saveas(gcf, sprintf('preset_graphs_taper_theta%g.png', thetas(it)));
    end

    if nS >= 2    % summary: how the angle (emission zone) changes the sensitivity
        figure('Name', 'Summary', 'Position', [120 120 520 420]);  hold on;
        for it = 1:nT
            A = As{it};  sel = A.d >= 30 & A.d <= 700;
            plot(A.d(sel), A.rel(sel, 2), 'LineWidth', 1.6, 'DisplayName', sprintf('taper %g^\\circ', thetas(it)));
        end
        if ~isempty(Cc), plot(Cc.z, Cc.rel(:, 2), 'k--', 'LineWidth', 1.8, 'DisplayName', 'collimated BSF'); end
        xlim([50 700]);  xlabel('distance from light-emitting surface (\mum)');  ylabel('change vs baseline (%)');
        title(states{2});  legend('Location', 'best');  saveas(gcf, 'preset_graphs_taper_summary.png');
    end
end

% =============================== helpers =====================================
function A = analyze(R, E, fb, dists)
t  = tand(fb.psi/2);  zc = E.centroid_um;                % emission centroid, um from the tip
rsurf = fb.dT/2 + zc*t;                                  % taper radius there
jc = floor((zc + R.zpad)/R.dzb) + 1;  jw = max(jc-1, 1):min(jc+1, numel(R.zt));
K = numel(R.Phi);  prof = zeros(numel(R.rho), K);
for k = 1:K, prof(:, k) = mean(R.Phi{k}(:, jw), 2); end
A.d = R.rho - rsurf;  A.prof = prof;  A.rsurf = rsurf;  A.zc = zc;
A.rel = 100*(prof ./ repmat(prof(:, 1), 1, K) - 1);
A.tab = zeros(K, numel(dists));
for k = 1:K, A.tab(k, :) = interp1(A.d, A.rel(:, k), dists); end
end

function s = strtrunc(s, n)
if numel(s) > n, s = s(1:n); end
end