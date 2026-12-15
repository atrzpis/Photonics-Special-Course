function R = tool_run(cfg, prog)
% TOOL_RUN  Run one configuration of the optics tool and return plot-ready results.
%
%   cfg = tool_defaults();  R = tool_run(cfg);          % see tool_defaults for every field
%   R = tool_run(cfg, @(frac, msg) disp(msg));            % optional progress callback
%
% Beam x model combinations
%   collimated + bsf   Yona/Berling beam-spread function, collimated fiber on a semi-infinite medium
%   collimated + mc    Yona Monte Carlo: pencil beam -> angular convolution -> fiber disk
%   point + bsf        pencil-beam part of the beam-spread function
%   point + mc         pencil-beam Monte Carlo (isotropic); with cfg.aniso.enable: Pini's tensor MC
%   tapered + mc       tapered fiber: emission from the scalar or vector solver -> tissue Monte Carlo
%   (tapered + bsf is not defined: the BSF describes a collimated beam)
% Every state in cfg.states (baseline first) is run; hemoglobin states change only mu_a.
%
% R.kind selects the plot layout of tool_plot; R.text holds a printable summary;
% R.warnings collects every warning raised on the way. R.ok is true on success.
if nargin < 2 || isempty(prog), prog = @(f, m) []; end
R = struct('ok', false, 'kind', '', 'warnings', {{}}, 'text', {{}});
if strcmp(cfg.beam, 'tapered') && strcmp(cfg.model, 'bsf')
    error('tool_run: the beam-spread model describes a collimated beam; choose Monte Carlo for the tapered fiber.');
end
miss = tool_check_deps(cfg);
if ~isempty(miss), error('tool_run: missing files on the path: %s', strjoin(miss, ', ')); end

% ---------------- tissue, states, per-state parameters ----------------
[T, states, popts, W] = build_tissue(cfg);
nS = numel(states);  o = cell(1, nS);
for i = 1:nS
    [o{i}, w] = get_params(T, states{i}, cfg, popts);
    W = [W, w]; %#ok<AGROW>
end
R.states = states;  R.mua_mm = cellfun(@(c) c.mua_mm, o);
R.mus_mm = o{1}.mus_mm;  R.g = o{1}.g;  R.n = o{1}.n;  R.lambda = cfg.lambda;

% ---------------- dispatch ----------------
switch [cfg.beam '+' cfg.model]
    case 'collimated+bsf', R = merge(R, run_bsf_collimated(cfg, o, states, prog));
    case 'collimated+mc',  R = merge(R, run_mc_collimated(cfg, o, states, prog));
    case 'point+bsf',      R = merge(R, run_bsf_point(cfg, o, states, prog));
    case 'point+mc'
        if cfg.aniso.enable, R = merge(R, run_aniso(cfg, o, states, prog));
        else,                R = merge(R, run_mc_point(cfg, o, states, prog)); end
    case 'tapered+mc',     R = merge(R, run_tapered(cfg, o, states, prog));
    otherwise, error('tool_run: unsupported combination %s + %s', cfg.beam, cfg.model);
end
R.warnings = unique([R.warnings, W]);
head = sprintf('%s | %s | %g nm | mu_s = %.3g mm^-1, g = %.2f, n = %.2f', cfg.beam, cfg.model, cfg.lambda, R.mus_mm, R.g, R.n);
abs_line = ['mu_a (mm^-1): ' strjoin(arrayfun(@(i) sprintf('%s = %.4f', states{i}, R.mua_mm(i)), 1:nS, 'UniformOutput', false), '; ')];
R.text = [{head, abs_line}, R.text];
R.ok = true;
prog(1, 'done');
end

% ======================================================================
function R = merge(R, S)
f = fieldnames(S);
for k = 1:numel(f)
    if strcmp(f{k}, 'text'), R.text = [R.text, S.text];
    elseif strcmp(f{k}, 'warnings'), R.warnings = [R.warnings, S.warnings];
    else, R.(f{k}) = S.(f{k}); end
end
end

function [T, states, popts, W] = build_tissue(cfg)
W = {};
P = tissue_presets();
T = P(strcmp({P.id}, cfg.presetId));
if isempty(T), error('tool_run: unknown preset %s', cfg.presetId); end
ov = cfg.tissue;
if ~isnan(ov.HbT),     T.HbT = ov.HbT;       end
if ~isnan(ov.StO2),    T.StO2 = ov.StO2;     end
if ~isnan(ov.mua_ref), T.mua_ref = ov.mua_ref; end
if ~isnan(ov.n),       T.n = ov.n;           end
if ~isnan(ov.g),       T.g = ov.g;           end
if ~isnan(ov.mus)
    T.mus = ov.mus;  T.mus_prime = [];  T.mus_tensor = [];
end
if cfg.aniso.enable
    if strcmp(cfg.beam, 'point') && strcmp(cfg.model, 'mc')
        a = cfg.aniso;
        T.mus_tensor = [a.mutp_perp a.mutp_par a.mutp_perp]/(1 - a.g);
        T.mus = [];  T.mus_prime = [];  T.g = a.g;  T.n = a.n;
    else
        W{end+1} = 'Anisotropy is only available for the point source with Monte Carlo; it was ignored.';
    end
end
if isempty(T.mus) && isempty(T.mus_tensor) && isempty(T.mus_prime)
    error('tool_run: this preset has no scattering coefficient; enter mu_s (and g) in the Tissue tab.');
end
if ~isempty(T.mus) && T.mus <= 0, error('tool_run: mu_s must be positive.'); end
states = cfg.states(:).';
if ~any(strcmp(states, 'baseline')), states = [{'baseline'}, states]; end
states = [{'baseline'}, states(~strcmp(states, 'baseline'))];
if cfg.custom.enable
    T.states{end+1} = struct('name', 'custom', 'dHbT_frac', cfg.custom.dHbT/100, ...
        'dStO2', cfg.custom.dStO2/100, 'evidence', 'user', 'note', 'user-defined change');
    if ~any(strcmp(states, 'custom')), states{end+1} = 'custom'; end
end
known = cellfun(@(s) s.name, T.states, 'UniformOutput', false);
states = states(ismember(states, known));
popts = struct('mode', cfg.absMode, 'mua_background', cfg.mua_background);
if strcmp(cfg.beam, 'collimated'), popts.NA = cfg.collim.NA;  popts.opt_radius = cfg.collim.radius; end
end

function [o, w] = get_params(T, name, cfg, popts)
w = {};
ws = warning('off', 'all');                 % warnings are collected in o.warnings and shown by the tool instead
try
    o = preset_model_params(T, name, cfg.lambda, popts);
    warning(ws);
catch err
    warning(ws);
    if strcmp(popts.mode, 'differential') && (~isempty(strfind(err.message, 'only at')) || ~isempty(strfind(err.message, 'no measured')))
        popts.mode = 'hemoglobin_only';
        w{end+1} = sprintf(['No measured mu_a at this wavelength (or none in the preset): switched to ' ...
                            '"hemoglobin only" (lower bound unless a background mu_a is given).']);
        ws = warning('off', 'all');
        o = preset_model_params(T, name, cfg.lambda, popts);
        warning(ws);
    else
        rethrow(err);
    end
end
w = [w, o.warnings];
end

% ======================================================================
function S = run_bsf_collimated(cfg, o, states, prog)
nS = numel(states);  res = cell(1, nS);
for i = 1:nS
    prog((i-1)/nS, ['Beam-spread model: ' states{i}]);
    b = o{i}.bsf;  b.coneWeights = cfg.bsf.coneWeights;  b.mu_tau = cfg.bsf.mu_tau;
    res{i} = bsf_model(b);
end
iRho = 2;  z = res{1}.z(:);  rho = res{1}.rho(:);
S.kind = 'bsf_collimated';  S.z = z;  S.rho = rho;
S.onaxis = cell2mat(cellfun(@(r) r.combined(:, iRho), res, 'UniformOutput', false));
S.rel = 100*(S.onaxis ./ repmat(S.onaxis(:,1), 1, nS) - 1);
iz = round((300 - z(1))/res{1}.P.dz) + 1;
S.radial300 = cell2mat(cellfun(@(r) (r.combined(iz,:)/r.combined(iz,1))', res, 'UniformOutput', false));
S.map0 = res{1}.combined;
if nS >= 2, S.diffmap = 100*(res{2}.combined./res{1}.combined - 1); else, S.diffmap = []; end
S.warnings = {};  S.text = {};
zq = [151 301 501];  S.text{end+1} = sprintf('on-axis transmission at z = %s um:', num2str(zq));
for i = 1:nS
    v = arrayfun(@(q) S.onaxis(round((q-z(1))/res{1}.P.dz)+1, i), zq);
    S.text{end+1} = sprintf('  %-34s %s', states{i}, sprintf('%9.4f', v));
end
for i = 2:nS
    v = arrayfun(@(q) S.rel(round((q-z(1))/res{1}.P.dz)+1, i), zq);
    S.text{end+1} = sprintf('  change vs baseline, %-18s %s %%', states{i}, sprintf('%+8.2f', v));
end
if strcmp(cfg.bsf.coneWeights, 'as_published')
    S.warnings{end+1} = ['BSF "as published": the scattered cone is weighted by (1 - cos theta_div) relative to ' ...
                         'the direct cone (Berling et al. code); this lowers deep transmission about 15-fold.'];
end
end

function S = run_mc_collimated(cfg, o, states, prog)
nS = numel(states);  OC = cell(1, nS);  N = cfg.mc.N;  Rf = cfg.collim.radius;
for i = 1:nS
    prog((i-1)/nS, sprintf('Yona Monte Carlo, %s (%g photons)', states{i}, N));
    pb = pencil_beam_mc(struct('Nphotons', N, 'mu_s', o{i}.mc.mu_s, 'mu_a', o{i}.mc.mu_a, 'g', o{i}.mc.g, ...
                               'seed', cfg.mc.seed, 'batchSize', min(N, 5e5)));
    ob = angular_convolution(pb, struct('NA', cfg.collim.NA, 'n_tissue', o{i}.n, 'rho_max', Rf + 250, 'z_max', 500));
    OC{i} = disk_convolution(ob, struct('R', Rf));
end
ref = max(OC{1}.Phi(:));
S.kind = 'mc_collimated';  S.rc = OC{1}.rc(:);  S.zc = OC{1}.zc(:);
S.Phi = cellfun(@(c) c.Phi/ref, OC, 'UniformOutput', false);
S.onaxis = cell2mat(cellfun(@(c) 100*c(:,1), S.Phi, 'UniformOutput', false));
S.warnings = {sprintf('Monte Carlo noise ~1/sqrt(N): at N = %g, differences of a few percent between states are not resolved; use the BSF for those.', N)};
S.text = {};
lev = [0.5 0.2 0.05 0.01];  [~, k0] = max(S.onaxis(:,1));
for i = 1:nS
    d = zeros(1, 4);
    for q = 1:4
        j = find(S.onaxis(k0:end, i) < 100*lev(q), 1);  if isempty(j), d(q) = NaN; else, d(q) = S.zc(k0 + j - 1); end
    end
    S.text{end+1} = sprintf('on-axis depth (um) at 50/20/5/1 %% of baseline max, %-26s %s', states{i}, sprintf('%7.0f', d));
end
end

function S = run_bsf_point(cfg, o, states, prog)
nS = numel(states);  res = cell(1, nS);
for i = 1:nS
    prog((i-1)/nS, ['Beam-spread pencil beam: ' states{i}]);
    b = o{i}.bsf;  b.NA = 0.02;  b.opt_radius = 10;  b.mu_tau = cfg.bsf.mu_tau;      % fiber is irrelevant for the pencil part
    res{i} = bsf_model(b);
end
S.kind = 'bsf_point';  S.zp = res{1}.pencil_z(:);  S.rp = res{1}.pencil_rho(:);
S.pen = cellfun(@(r) r.pencil, res, 'UniformOutput', false);                 % scattered pencil, Nz x Nrho
S.onaxis = cell2mat(cellfun(@(p) p(:,1), S.pen, 'UniformOutput', false));
S.rel = 100*(S.onaxis ./ repmat(S.onaxis(:,1), 1, nS) - 1);
S.direct = cell2mat(arrayfun(@(i) exp(-(o{i}.mc.mu_a + o{i}.mc.mu_s)*S.zp), 1:nS, 'UniformOutput', false));
S.warnings = {};  S.text = {};
zq = [100 300 500];
for i = 2:nS
    v = arrayfun(@(q) interp1(S.zp, S.rel(:, i), q), zq);
    S.text{end+1} = sprintf('scattered pencil beam on axis, change vs baseline, %-22s at z = %s um: %s %%', states{i}, num2str(zq), sprintf('%+8.2f', v));
end
S.text{end+1} = 'The unscattered (ballistic) part is a delta function on the axis: exp(-(mu_a + mu_s) z), plotted separately.';
end

function S = run_mc_point(cfg, o, states, prog)
nS = numel(states);  N = cfg.mc.N;  PB = cell(1, nS);
for i = 1:nS
    prog((i-1)/nS, sprintf('Pencil-beam Monte Carlo, %s (%g photons)', states{i}, N));
    PB{i} = pencil_beam_mc(struct('Nphotons', N, 'mu_s', o{i}.mc.mu_s, 'mu_a', o{i}.mc.mu_a, 'g', o{i}.mc.g, ...
                                  'seed', cfg.mc.seed, 'batchSize', min(N, 5e5)));
end
re = PB{1}.redges(:).';  V = pi*(re(2:end).^2 - re(1:end-1).^2);
S.kind = 'mc_point';  S.rc = PB{1}.rc(:);  S.zc = PB{1}.zc(:);
S.Phi = cellfun(@(p) p.Phi, PB, 'UniformOutput', false);
S.planar = cell2mat(cellfun(@(p) sum(p.Phi .* repmat(V, size(p.Phi,1), 1), 2), PB, 'UniformOutput', false));
k = find(re(2:end) <= 12);  S.axis = cell2mat(cellfun(@(p) sum(p.Phi(:,k) .* repmat(V(k), size(p.Phi,1), 1), 2) / sum(V(k)), PB, 'UniformOutput', false));
S.rel = 100*(S.planar ./ repmat(S.planar(:,1), 1, nS) - 1);
S.Rd = cellfun(@(p) p.Rd, PB);
S.warnings = {sprintf('Monte Carlo noise ~1/sqrt(N): at N = %g, differences of a few percent between states are not resolved.', N)};
S.text = {};
for i = 1:nS, S.text{end+1} = sprintf('%-34s diffuse reflectance Rd = %.4f', states{i}, S.Rd(i)); end
end

function S = run_aniso(cfg, o, states, prog)
nS = numel(states);  N = cfg.mc.N;  AN = cell(1, nS);  AA = cell(1, nS);
for i = 1:nS
    prog((i-1)/nS, sprintf('Tensor Monte Carlo (Pini), %s (%g photons)', states{i}, N));
    a = o{i}.aniso;
    AN{i} = anisotropic_mc(struct('Nphotons', N, 'mus', a.mus, 'mua', a.mua, 'g', a.g, 'n', a.n, ...
                                  'seed', cfg.mc.seed, 'batchSize', min(N, 5e5)));
    AA{i} = pini_analysis(AN{i});
end
S.kind = 'aniso';  S.t = AN{1}.t;
S.MSDx = cell2mat(cellfun(@(a) a.MSDx, AA, 'UniformOutput', false));
S.MSDy = cell2mat(cellfun(@(a) a.MSDy, AA, 'UniformOutput', false));
S.Rt = cell2mat(cellfun(@(r) r.Rt, AN, 'UniformOutput', false));
S.D = cell2mat(cellfun(@(a) [a.Dperp a.Dpar a.OFA]', AA, 'UniformOutput', false));   % 3 x nS
S.px = cellfun(@(a) a.px, AA, 'UniformOutput', false);  S.py = cellfun(@(a) a.py, AA, 'UniformOutput', false);
kk = min(8, size(AN{1}.maps, 3));  S.frame = AN{1}.maps(:, :, kk)';  S.xpix = AN{1}.xpix;  S.frame_t = S.t(kk);
S.warnings = {'Absorption only rescales R(t); the MSD, D and OFA do not depend on it. Tensor MC assumes a matched boundary to air (n_ext = 1) and normal incidence.'};
S.text = {};
for i = 1:nS
    S.text{end+1} = sprintf('%-34s D_perp = %.3f, D_par = %.3f (x1e-2 mm^2/ps), OFA = %.3f', states{i}, 100*S.D(1,i), 100*S.D(2,i), S.D(3,i));
end
S.text{end+1} = 'Pini et al. (human white matter, 820 nm): D_perp = 1.69 +- 0.06, D_par = 2.12 +- 0.11 (x1e-2 mm^2/ps), OFA = 0.135 +- 0.011.';
end

function S = run_tapered(cfg, o, states, prog)
persistent MC
if isempty(MC), MC = cell(1, 2); end
tp = cfg.taper;  nS = numel(states);
fb = tf_fibers(tp.fiber);  fb.nw = o{1}.n;
if isempty(MC{tp.fiber})
    prog(0.02, ['Solving LP modes of ' fb.name ' (slow for NA 0.66)']);
    MC{tp.fiber} = tf_lp_modes(fb);
end
modes = MC{tp.fiber};  band = [];  if tp.fiber == 2, band = 0.03; end
prog(0.10, sprintf('Taper emission (%s solver, theta = %g deg)', tp.solver, tp.theta));
E = tf_emission_method(fb, tp.theta, modes, struct('method', tp.solver, 'dz', tp.dz, 'band', band));
tis = struct('mus', o{1}.mc.mu_s, 'g', o{1}.g, 'n', o{1}.n, 'mua', cellfun(@(c) c.mc.mu_a, o));
prog(0.45, sprintf('Tissue Monte Carlo (%g photons)', cfg.mc.N));
Rr = tf_tissue_mc(E, fb, tis, struct('N', cfg.mc.N, 'dirModel', tp.dirModel, 'Rmax', tp.Rmax, ...
                                     'zpad', tp.zpad, 'seed', cfg.mc.seed));
dists = [100 300 500];
t = tand(fb.psi/2);  zc = E.centroid_um;  rsurf = fb.dT/2 + zc*t;
jc = floor((zc + Rr.zpad)/Rr.dzb) + 1;  jw = max(jc-1, 1):min(jc+1, numel(Rr.zt));
K = numel(Rr.Phi);  prof = zeros(numel(Rr.rho), K);
for k = 1:K, prof(:,k) = mean(Rr.Phi{k}(:, jw), 2); end
S.kind = 'tapered';  S.E = E;  S.fb = fb;  S.d = Rr.rho - rsurf;  S.prof = prof;
S.rel = 100*(prof ./ repmat(prof(:,1), 1, K) - 1);
S.tab = zeros(K, numel(dists));
for k = 1:K, S.tab(k,:) = interp1(S.d, S.rel(:,k), dists); end
i0 = floor(150/Rr.drho) + 1;  S.zt = Rr.zt(:);
S.along = cell2mat(arrayfun(@(k) Rr.Phi{k}(i0,:)', 1:K, 'UniformOutput', false));
if K >= 2
    M = 100*(Rr.Phi{2} ./ Rr.Phi{1} - 1);  M(Rr.Phi{1} < 1e-5*max(Rr.Phi{1}(:))) = NaN;
    rcZ = fb.dT/2 + max(Rr.zt, 0)*t;  M(bsxfun(@lt, Rr.rho, rcZ + Rr.drho)) = NaN;  S.map = M;
else
    S.map = [];
end
S.rho = Rr.rho(:);  S.mapz = Rr.zt(:);
S.warnings = {};  S.text = {};
S.text{end+1} = sprintf('%s, input angle %g deg, mode (l,m) = (%d,%d), %s solver, nw = %.2f', fb.name, tp.theta, E.mode(1), E.mode(2), tp.solver, fb.nw);
S.text{end+1} = sprintf('emission centroid %.3f mm from the tip, power leaving through the tip %.0f %%, median emission angle %.1f deg', E.centroid_um/1000, 100*E.tip, 180/pi*median(E.alpha));
S.text{end+1} = sprintf('change vs baseline (%%) at %s um from the taper surface:', num2str(dists));
for k = 2:K, S.text{end+1} = sprintf('  %-34s %s', states{k}, sprintf('%+8.2f', S.tab(k,:))); end
S.warnings{end+1} = sprintf(['Emission direction model "%s" is the largest uncertainty: the near-field change can differ by up to ' ...
                             'a factor of ~2.6 between direction models (see README).'], tp.dirModel);
if tp.Rmax < 3000, S.warnings{end+1} = 'Rmax < 3000 um truncates long photon paths and underestimates the absorption sensitivity.'; end
end
