% VALIDATION 1: mode math (paper Sec. II, Fig. 1) and geometry numbers.
clear; clc;
fb = tf_fibers(1);
fprintf('--- Geometry / basic numbers (NA 0.22 fiber) ---\n');
fprintf('Acceptance angle asin(NA):  %.2f deg   (paper: 12.7)\n', asind(fb.NA));
fb2 = tf_fibers(2);
fprintf('Taper length NA0.22: %.3f mm (paper 3.242)\n', fb.LT/1000);
fprintf('Taper length NA0.66: %.3f mm (paper 3.553)\n', fb2.LT/1000);

[modes, V] = tf_lp_modes(fb);
fprintf('V = %.2f, LP modes found (cos-type) = %d\n\n', V, sum(arrayfun(@(s) numel(s.u), modes)));

angles = [0 3 6 9 12];                          % the paper's Fig. 1d also shows 9 deg
% paper values: top mode, l range, m range (95% of power); [] = not stated
% paper values (text of Sec. II): 0 deg -> 3 modes (l=0, m=1..3); 3 deg -> top mode (2,5), l 0-16, m 1-6;
% 12 deg -> l 0-63, m 1-23. No numbers are stated for 6 and 9 deg (only plotted in Fig. 1d).
figure('Name','Fig 1b analog'); figure('Name','Fig 1d analog');
fprintf('%5s | %-10s | %-5s | %-9s | %-9s\n','theta','top (l,m)','n95','l range','m range');
for k = 1:numel(angles)
    S = tf_overlaps(fb, angles(k), modes);
    o = S.order; Pn = S.Pn(o);
    n95 = find(cumsum(Pn) >= 0.95, 1); top = o(1:n95);
    fprintf('%5d | (%2d,%2d)    | %5d | %2d - %2d   | %2d - %2d\n', angles(k), ...
        S.l(o(1)), S.m(o(1)), n95, min(S.l(top)), max(S.l(top)), min(S.m(top)), max(S.m(top)));
    figure(1); subplot(numel(angles),1,k); plot(1:min(100,numel(Pn)), Pn(1:min(100,numel(Pn))), 'k.');
    ylabel(sprintf('P_{lm}, %d^\\circ',angles(k))); if k==numel(angles), xlabel('mode #'); end
    figure(2); subplot(1,2,1); hold on;
    scatter(S.l(top), S.m(top), 6+60*S.Pn(top)/max(S.Pn(top)), 'filled');
    subplot(1,2,2); hold on; scatter(S.l(top), S.kT(top)*1e6, 6+60*S.Pn(top)/max(S.Pn(top)), 'filled');
end
figure(2); subplot(1,2,1); xlabel('l'); ylabel('m'); subplot(1,2,2); xlabel('l'); ylabel('k_T (1/m)');
legend(arrayfun(@(a) sprintf('%d^\\circ',a), angles, 'uni', 0));
fprintf('\nPaper (Fig.1 / text): 0 deg -> 3 modes (l=0, m=1..3); 3 deg -> top mode (2,5), l 0-16, m 1-6;\n');
fprintf('12 deg -> l 0-63, m 1-23. (Reference run of this code gave 64 vs 63 at 12 deg: 95%%-cutoff edge.)\n');