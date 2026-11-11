function run_fieldmap(quick)
% Field maps |E| near the tip for both fibers (analog of paper Fig. 4).
% Layout like the paper: top row NA 0.22 (theta = 0:2:12 deg, z = 2.5 mm .. tip),
% bottom row NA 0.66 (theta = 0:5:30 deg, z = 1.3 mm .. tip).
% Each panel is normalised to its OWN brightness scale (99.8th percentile of the plotted
% window, so a single hot pixel at the tip cannot darken the rest), and the maps are
% max-pooled before display so thin bright lines are not lost when MATLAB subsamples.
% quick=true (default) uses coarse grids; the NA 0.66 row needs modes_NA0.66.mat (made by run_tapers).
if nargin < 1, quick = true; end
cfg(1) = struct('f',1,'theta',0:2:12, 'z0',2500,'rw',40, 'dr',0.04,'dz',1.0,'band',[]);
cfg(2) = struct('f',2,'theta',0:5:30, 'z0',1300,'rw',100,'dr',0.03,'dz',0.5,'band',0.03);
if ~quick, cfg(1).dr = 0.02; cfg(1).dz = 0.25; cfg(2).dr = 0.02; cfg(2).dz = 0.25; end
figure('Name','Field maps (Fig 4 analog)','Position',[50 50 1400 900]);
for c = 1:2
    fb = tf_fibers(cfg(c).f);  cache = sprintf('modes_%s.mat', fb.name);
    if exist(cache,'file'), load(cache,'modes'); else, modes = tf_lp_modes(fb); save(cache,'modes'); end
    nth = numel(cfg(c).theta);
    for k = 1:nth
        th = cfg(c).theta(k);
        S = tf_overlaps(fb, th, modes, cfg(c).band, 2500);  [~, i] = max(S.P);
        stride = max(1, round(2/cfg(c).dz));                       % store one row per ~2 um of z
        o = tf_propagate(fb, S.l(i), S.u(i), struct('dr',cfg(c).dr,'dz',cfg(c).dz, ...
                         'map_stride',stride,'map_rmax',cfg(c).rw));
        sel = o.zmap >= cfg(c).z0;
        M = o.map(sel, :);  M = [fliplr(M) M];                      % mirror about the axis
        M = maxpool(M, 2, max(1, round(0.12/cfg(c).dr)));            % pool ~0.12 um columns
        v = sort(M(:));  p = v(max(1, round(0.998*numel(v))));  M = min(M/p, 1);
        subplot(2, 7, (c-1)*7 + k);
        imagesc([-cfg(c).rw cfg(c).rw], [cfg(c).z0 fb.LT]/1000, M);
        colormap(hot); caxis([0 1]);
        title({sprintf('%g^\\circ', th), sprintf('(%d,%d)', S.l(i), S.m(i))}, 'FontSize', 8);
        if k == 1, ylabel('z (mm)'); end
        xlabel('\rho (\mum)');
    end
end
end

function B = maxpool(A, pr, pc)
r = floor(size(A,1)/pr)*pr;  c = floor(size(A,2)/pc)*pc;
A = A(1:r, 1:c);
B = squeeze(max(max(reshape(A, pr, r/pr, pc, c/pc), [], 1), [], 3));
end