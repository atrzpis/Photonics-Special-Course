function tool_plot(R, axs)
% TOOL_PLOT  Draw the result R of tool_run into four axes (axs: 1x4 array or cell of axes/uiaxes).
%   tool_plot(R, [ax1 ax2 ax3 ax4])
if iscell(axs), a = axs; else, a = num2cell(axs); end
for k = 1:4, reset_ax(a{k}); end
col = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.47 0.67 0.19; 0.30 0.75 0.93];
st = R.states;  nS = numel(st);
switch R.kind
    case 'bsf_collimated', p_bsf_coll(R, a, col, st, nS);
    case 'mc_collimated',  p_mc_coll(R, a, col, st, nS);
    case 'bsf_point',      p_bsf_point(R, a, col, st, nS);
    case 'mc_point',       p_mc_point(R, a, col, st, nS);
    case 'aniso',          p_aniso(R, a, col, st, nS);
    case 'tapered',        p_tapered(R, a, col, st, nS);
    otherwise, error('tool_plot: unknown result kind %s', R.kind);
end
end

% ---------------------------------------------------------------------------
function reset_ax(ax)
cla(ax, 'reset');
try, colorbar(ax, 'off'); catch, end
hold(ax, 'on');  box(ax, 'on');
end

function lines_states(ax, x, Y, col, st, base_zero)
% baseline thick black, other states dashed in colour
nS = size(Y, 2);
for i = 1:nS
    if i == 1
        if base_zero, plot(ax, x, zeros(size(x)), 'k-', 'LineWidth', 2.8);
        else, plot(ax, x, Y(:,1), 'k-', 'LineWidth', 2.8); end
    else
        plot(ax, x, Y(:,i), '--', 'Color', col(mod(i-2, size(col,1))+1, :), 'LineWidth', 1.7);
    end
end
legend(ax, st(1:nS), 'Location', 'best', 'Interpreter', 'none');
end

function setcm_div(ax)
nb = 128;
colormap(ax, [linspace(0,1,nb)' linspace(0,1,nb)' ones(nb,1); ones(nb,1) linspace(1,0,nb)' linspace(1,0,nb)']);
end

function p_bsf_coll(R, a, col, st, nS)
z = R.z;  rho = R.rho;
lines_states(a{1}, z, R.onaxis, col, st, false);
xlim(a{1}, [50 700]);  ylim(a{1}, [0 0.35]);  xlabel(a{1}, 'depth (\mum)');  ylabel(a{1}, 'transmission');  title(a{1}, 'on-axis transmission (BSF)');
if nS >= 2, lines_states(a{2}, z, R.rel, col, st, true); else, text(a{2}, 0.1, 0.5, 'select a second state to see changes', 'Units', 'normalized'); end
xlim(a{2}, [50 700]);  xlabel(a{2}, 'depth (\mum)');  ylabel(a{2}, 'change vs baseline (%)');  title(a{2}, 'relative change, on-axis');
lines_states(a{3}, rho, R.radial300, col, st, false);
xlim(a{3}, [0 500]);  ylim(a{3}, [0 1.05]);  xlabel(a{3}, 'radial distance (\mum)');  ylabel(a{3}, 'normalized transmission');  title(a{3}, 'radial profile at z = 300 \mum');
sel = rho <= 600;
if ~isempty(R.diffmap)
    imagesc(a{4}, rho(sel), z, R.diffmap(:, sel));  m = max(abs(R.diffmap(isfinite(R.diffmap) & repmat(z > 50, 1, numel(rho)))));
    if isempty(m) || m == 0, m = 1; end
    caxis(a{4}, [-m m]);  setcm_div(a{4});  title(a{4}, ['change (%): ' st{2} ' (uniform tissue)']);
else
    imagesc(a{4}, rho(sel), z, log10(max(R.map0(:, sel), 1e-4)));  title(a{4}, 'baseline transmission, log10');
end
ylim(a{4}, [50 700]);  colorbar(a{4});  xlabel(a{4}, '\rho (\mum)');  ylabel(a{4}, 'z (\mum)');
end

function p_mc_coll(R, a, col, st, nS)
rr = [-fliplr(R.rc.'), R.rc.']/1000;  zz = R.zc/1000;  lev = [0.01 0.05 0.2 0.5];
for i = 1:nS
    PP = [fliplr(R.Phi{i}), R.Phi{i}];
    if i == 1, c = [0 0 0]; else, c = col(mod(i-2, size(col,1))+1, :); end
    contour(a{1}, rr, zz, PP, lev, 'LineColor', c, 'LineWidth', 1.4 + (i==1));
end
set(a{1}, 'YDir', 'reverse');  xlim(a{1}, [-0.15 0.15]);  ylim(a{1}, [0 0.5]);
xlabel(a{1}, 'r (mm)');  ylabel(a{1}, 'z (mm)');  title(a{1}, 'contours at 50, 20, 5, 1 % of baseline max');
lines_states(a{2}, R.zc/1000, R.onaxis, col, st, false);
xlim(a{2}, [0 0.5]);  xlabel(a{2}, 'z (mm)');  ylabel(a{2}, 'on-axis (% of baseline max)');  title(a{2}, 'on-axis, Monte Carlo');
if nS >= 2
    rel = 100*(R.onaxis ./ repmat(R.onaxis(:,1), 1, nS) - 1);  rel(R.onaxis(:,1) < 1, :) = NaN;
    lines_states(a{3}, R.zc/1000, rel, col, st, true);
end
xlim(a{3}, [0 0.4]);  xlabel(a{3}, 'z (mm)');  ylabel(a{3}, 'change vs baseline (%)');  title(a{3}, 'ratio to baseline (noisy: see warning)');
imagesc(a{4}, rr, zz, log10(max([fliplr(R.Phi{1}), R.Phi{1}], 1e-4)));  ylim(a{4}, [0 0.5]);  xlim(a{4}, [-0.3 0.3]);
colorbar(a{4});  xlabel(a{4}, 'r (mm)');  ylabel(a{4}, 'z (mm)');  title(a{4}, 'baseline fluence, log10 (fraction of max)');
end

function p_bsf_point(R, a, col, st, nS)
lines_states(a{1}, R.zp, R.onaxis, col, st, false);
set(a{1}, 'YScale', 'log');  xlabel(a{1}, 'depth (\mum)');  ylabel(a{1}, 'scattered pencil beam, on axis');  title(a{1}, 'scattered part, \rho = 0');
for i = 1:nS
    plot(a{2}, R.zp, R.direct(:,i), 'Color', [0 0 0] + (i>1)*col(mod(i-2,size(col,1))+1,:), 'LineWidth', 1.6);
end
xlabel(a{2}, 'depth (\mum)');  ylabel(a{2}, 'unscattered fraction');  title(a{2}, 'ballistic part exp(-(\mu_a+\mu_s) z)');  legend(a{2}, st(1:nS), 'Location', 'best', 'Interpreter', 'none');
if nS >= 2, lines_states(a{3}, R.zp, R.rel, col, st, true); end
xlabel(a{3}, 'depth (\mum)');  ylabel(a{3}, 'change vs baseline (%)');  title(a{3}, 'relative change, scattered part');
contourf(a{4}, R.rp, R.zp, log10(max(R.pen{1}, 1e-12)), 20, 'LineStyle', 'none');  set(a{4}, 'YDir', 'reverse');
colorbar(a{4});  xlabel(a{4}, '\rho (\mum)');  ylabel(a{4}, 'z (\mum)');  title(a{4}, 'baseline scattered pencil beam, log10');
end

function p_mc_point(R, a, col, st, nS)
contourf(a{1}, R.rc, R.zc, log10(max(R.Phi{1}, 1e-12)), 20, 'LineStyle', 'none');  set(a{1}, 'YDir', 'reverse');
colorbar(a{1});  xlabel(a{1}, 'r (\mum)');  ylabel(a{1}, 'z (\mum)');  title(a{1}, 'baseline fluence per photon, log10 (\mum^{-2})');
lines_states(a{2}, R.zc, R.planar, col, st, false);  set(a{2}, 'YScale', 'log');
xlabel(a{2}, 'depth (\mum)');  ylabel(a{2}, 'planar fluence (per \mum)');  title(a{2}, 'integrated over the plane');
if nS >= 2, lines_states(a{3}, R.zc, R.rel, col, st, true); end
xlabel(a{3}, 'depth (\mum)');  ylabel(a{3}, 'change vs baseline (%)');  title(a{3}, 'relative change, planar fluence');
lines_states(a{4}, R.zc, R.axis, col, st, false);  set(a{4}, 'YScale', 'log');
xlabel(a{4}, 'depth (\mum)');  ylabel(a{4}, 'fluence near the axis');  title(a{4}, 'near-axis fluence (r < 12 \mum)');
end

function p_aniso(R, a, col, st, nS)
for i = 1:nS
    c = (i==1)*[0 0 0] + (i>1)*col(mod(i-2,size(col,1))+1,:);
    plot(a{1}, R.t, R.MSDx(:,i), 'o', 'Color', c);  plot(a{1}, R.t, R.MSDy(:,i), 's', 'Color', c);
    tt = [10 16];  plot(a{1}, tt, polyval(R.px{i}, tt), '-', 'Color', c);  plot(a{1}, tt, polyval(R.py{i}, tt), '-', 'Color', c);
end
xlabel(a{1}, 't (ps)');  ylabel(a{1}, 'MSD (mm^2)');  title(a{1}, 'circles: \perp to fibers, squares: || to fibers');
for i = 1:nS
    c = (i==1)*[0 0 0] + (i>1)*col(mod(i-2,size(col,1))+1,:);
    plot(a{2}, R.t, R.Rt(:,i)/max(R.Rt(:,1)), '-', 'Color', c, 'LineWidth', 1.6);
end
xlabel(a{2}, 't (ps)');  ylabel(a{2}, 'R(t) / baseline max');  title(a{2}, 'time-resolved reflectance');  legend(a{2}, st(1:nS), 'Location', 'best', 'Interpreter', 'none');
imagesc(a{3}, R.xpix, R.xpix, R.frame/max(R.frame(:)));  set(a{3}, 'YDir', 'normal');  axis(a{3}, 'equal');  axis(a{3}, 'tight');
colorbar(a{3});  xlabel(a{3}, 'x (mm, \perp)');  ylabel(a{3}, 'y (mm, || to fibers)');  title(a{3}, sprintf('baseline frame at t = %.1f ps', R.frame_t));
bar(a{4}, 100*[R.D(1,:); R.D(2,:)].');  set(a{4}, 'XTickLabel', st(1:nS));
legend(a{4}, {'D_\perp', 'D_{||}'}, 'Location', 'best');  ylabel(a{4}, 'D (10^{-2} mm^2/ps)');  title(a{4}, sprintf('OFA = %.3f (baseline)', R.D(3,1)));
end

function p_tapered(R, a, col, st, nS)
E = R.E;  zt = (E.LT - E.z)/1000;  em = E.em/max(E.em + eps);
ang = 180/pi*E.alpha;  ang(E.em < 0.02*max(E.em + eps)) = NaN;
plot(a{1}, zt, em, 'k-', 'LineWidth', 1.8);  plot(a{1}, zt, ang/60, '--', 'Color', col(2,:), 'LineWidth', 1.4);
xlim(a{1}, [0 min(max(zt(E.em > 0.01*max(E.em + eps))) * 1.5 + 0.1, 3.5)]);
xlabel(a{1}, 'distance from tip (mm)');  ylabel(a{1}, 'normalized');  legend(a{1}, {'emission per length', 'emission angle / 60 deg'}, 'Location', 'best');
title(a{1}, sprintf('%s solver: tip %.0f %%, centroid %.2f mm', R.fb.name, 100*E.tip, E.centroid_um/1000));
sel = R.d >= 30 & R.d <= 700;
if nS >= 2, lines_states(a{2}, R.d(sel), R.rel(sel,:), col, st, true);
else, plot(a{2}, R.d(sel), R.prof(sel,1)/R.prof(find(sel,1),1), 'k-', 'LineWidth', 2.4); end
xlim(a{2}, [50 700]);  xlabel(a{2}, 'distance from the taper surface (\mum)');  ylabel(a{2}, 'change vs baseline (%)');  title(a{2}, 'relative change at the emission centroid');
sz = R.zt >= -1000 & R.zt <= 3000;  b = R.along(:,1);  m0 = max(b);
lines_states(a{3}, R.zt(sz)/1000, R.along(sz,:)/m0, col, st, false);
xlim(a{3}, [-1 3]);  xlabel(a{3}, 'distance from tip along the taper (mm)');  ylabel(a{3}, 'fluence at \rho = 150 \mum (norm.)');  title(a{3}, 'along the taper');
if ~isempty(R.map)
    imagesc(a{4}, R.mapz/1000, R.rho, R.map, 'AlphaData', ~isnan(R.map));  set(a{4}, 'YDir', 'normal', 'Color', [0.15 0.15 0.15]);
    mm = max(abs(R.map(isfinite(R.map))));  if isempty(mm) || mm == 0, mm = 1; end
    caxis(a{4}, [-mm mm]);  setcm_div(a{4});  colorbar(a{4});  xlim(a{4}, [-1 3]);  ylim(a{4}, [0 600]);
    title(a{4}, ['uniform-tissue change (%): ' st{2}]);
else
    text(a{4}, 0.1, 0.5, 'select a second state for the change map', 'Units', 'normalized');
end
xlabel(a{4}, 'distance from tip (mm)');  ylabel(a{4}, '\rho (\mum)');
end
