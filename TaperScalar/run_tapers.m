function R = run_tapers(quick, fibers, avg_lines)
% Main run: centroid distance and starting emission diameter vs input angle
% (paper Figs. 5b and 6), compared to the paper's reference values.
%   quick = true  : coarse grids (DEFAULT when called as plain run_tapers; under-converged, qualitative)
%   quick = false : production grids (dr=0.02, dz=0.25; much slower)
%   fibers: [1 2] by default
if nargin < 1, quick = true; end
if nargin < 2, fibers = [1 2]; end
if nargin < 3, avg_lines = false; end   % true: average 21 lines 0-2 um from the surface, as the paper does
ref = tf_reference();
for f = fibers
    fb = tf_fibers(f);
    if f == 1, theta = 0:2:12; band = [];   else, theta = 0:5:30; band = 0.03; end
    if quick, dr = 0.04; dz = 1.0; else, dr = 0.02; dz = 0.25; end
    if f == 2 && quick, dr = 0.03; dz = 0.5; end
    fprintf('\n=== %s: dr=%.3f um, dz=%.2f um (%s grid), %s ===\n', fb.name, dr, dz, tern(quick,'QUICK','FULL'), tern(avg_lines,'21-line average','single line at 0.5 um'));
    cache = sprintf('modes_%s.mat', fb.name);
    if exist(cache, 'file'), load(cache, 'modes'); else
        fprintf('Solving LP modes for %s ...\n', fb.name); modes = tf_lp_modes(fb); save(cache, 'modes');
    end
    cen = zeros(size(theta)); fed = cen; med = cen; sd = cen; lm = zeros(numel(theta), 2);
    for k = 1:numel(theta)
        S = tf_overlaps(fb, theta(k), modes, band, 2500);
        [~, i] = max(S.P);  lm(k,:) = [S.l(i) S.m(i)];
        dl = 0.5; if avg_lines, dl = 0:0.1:2; end
        o = tf_propagate(fb, S.l(i), S.u(i), struct('dr',dr,'dz',dz,'d',dl));
        m = tf_metrics(o.z, mean(o.I,2), fb);
        cen(k) = m.centroid_mm; fed(k) = m.fed_um; med(k) = m.median_mm; sd(k) = m.std_mm;
        fprintf('%s theta=%4.1f mode(%d,%d)  centroid %.3f mm  FED %.1f um  power left %.2f\n', ...
            fb.name, theta(k), lm(k,1), lm(k,2), cen(k), fed(k), o.power(end));
    end
    R(f).name = fb.name; R(f).theta = theta; R(f).centroid = cen; R(f).fed = fed; %#ok<AGROW>
    R(f).median = med; R(f).std = sd; R(f).mode = lm;

    figure('Name', [fb.name ' centroid (Fig 6 analog)']); hold on;
    fill([theta fliplr(theta)], [cen-sd fliplr(cen+sd)], 'r', 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(theta, cen, 'r^--', 'DisplayName', 'this model');
    r = ref.fiber(f);
    plot(r.anchor_theta, r.anchor_centroid_num, 'kp', 'MarkerSize', 12, 'DisplayName', 'paper numerical (approx.)');
    plot(r.anchor_theta, r.anchor_centroid_exp, 'bs', 'MarkerSize', 9,  'DisplayName', 'paper experiment (approx.)');
    d = r.digitised;
    if ~isempty(d.theta)
        plot(d.theta, d.centroid_num, 'k.', 'DisplayName', 'paper numerical (digitised)');
        plot(d.theta, d.centroid_exp, 'b.', 'DisplayName', 'paper experiment (digitised)');
    end
    xlabel('\theta_{in} (deg)'); ylabel('centroid distance from tip (mm)'); legend('Location','northwest'); grid on;

    figure('Name', [fb.name ' FED (Fig 5b analog)']); hold on;
    plot(theta, fed, 'ro-', 'DisplayName', 'this model');
    plot(r.anchor_theta, r.anchor_fed, 'kp', 'MarkerSize', 12, 'DisplayName', 'paper (approx.)');
    if ~isempty(d.theta) && ~isempty(d.fed), plot(d.theta, d.fed, 'k.', 'DisplayName', 'paper (digitised)'); end
    xlabel('\theta_{in} (deg)'); ylabel('starting emission diameter (\mum)'); legend('Location','northwest'); grid on;

    cm = interp1(theta, cen, r.anchor_theta); fm = interp1(theta, fed, r.anchor_theta);
    fprintf('\n[%s] at %g deg: centroid model %.3f vs paper-num %.2f (%+.0f%%), FED model %.1f vs paper %.0f (%+.0f%%)\n\n', ...
        fb.name, r.anchor_theta, cm, r.anchor_centroid_num, 100*(cm/r.anchor_centroid_num-1), ...
        fm, r.anchor_fed, 100*(fm/r.anchor_fed-1));
    p = polyfit(theta, cen, 1); fprintf('[%s] linear fit of centroid: %.4f mm/deg, R^2 = %.4f\n', fb.name, p(1), corr(theta(:), cen(:))^2);
end
save results.mat R
end

function s = tern(c, a, b), if c, s = a; else, s = b; end, end