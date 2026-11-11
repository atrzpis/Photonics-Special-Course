function out = preset_model_params(preset, stateName, lambda_nm, opts)
% PRESET_MODEL_PARAMS  Turn a tissue preset + state + wavelength into model inputs.
%
%   P   = tissue_presets();
%   out = preset_model_params(P(1), 'ictal focus, rat cortex', 473);
%   pb  = pencil_beam_mc(out.mc);              % isotropic MC step (a)
%   r   = bsf_model(out.bsf);                  % beam-spread function
%   a   = anisotropic_mc(out.aniso);           % only for tensor presets
%
% Absorption modes (opts.mode)
%   'differential' (default)  mua = mua_ref + [ hb(state) - hb(baseline) ]
%        Needs lambda == preset.lambda_ref (+-0.5 nm): the measured mu_a only exists
%        at that wavelength. Hemoglobin supplies only the CHANGE.
%   'hemoglobin_only'         mua = hb(state) + opts.mua_background
%        Works at any wavelength but ignores every non-hemoglobin absorber unless
%        you supply opts.mua_background [mm^-1] (default 0 = lower bound).
%
% Other options: opts.g (used when the preset has only mu_s' and g = NaN, default 0.9),
%                opts.basis ('tetramer'|'heme', passed to hb_mu_a),
%                opts.NA, opts.opt_radius (fiber, defaults 0.37 and 100 um),
%                opts.dHbT_frac / opts.dStO2 (override the state's values).
%
% Output fields: mua_mm, mus_mm, g, n (mm^-1), plus
%   out.mc, out.bsf   structs in um^-1 for pencil_beam_mc / bsf_model
%   out.aniso         struct (mm^-1) for anisotropic_mc, when the preset has a tensor
%   out.warnings      cell array of strings; out.state the chosen state record

if nargin < 4, opts = struct(); end
if ~isfield(opts, 'mode'),        opts.mode = 'differential'; end
if ~isfield(opts, 'g'),           opts.g = 0.9; end
if ~isfield(opts, 'basis'),       opts.basis = 'tetramer'; end
if ~isfield(opts, 'NA'),          opts.NA = 0.37; end
if ~isfield(opts, 'opt_radius'),  opts.opt_radius = 100; end
if ~isfield(opts, 'mua_background'), opts.mua_background = 0; end
w = {};

% ---- find the state ----
st = [];
for i = 1:numel(preset.states)
    if strcmp(preset.states{i}.name, stateName), st = preset.states{i}; end
end
if isempty(st)
    names = cellfun(@(s) s.name, preset.states, 'UniformOutput', false);
    error('preset_model_params: unknown state. Available: %s', strjoin(names, ' | '));
end
dHbT  = st.dHbT_frac;   if isfield(opts, 'dHbT_frac'), dHbT = opts.dHbT_frac; end
dStO2 = st.dStO2;       if isfield(opts, 'dStO2'),     dStO2 = opts.dStO2;     end
if strcmp(st.evidence, 'direction_only')
    w{end+1} = ['State "' st.name '" has placeholder magnitudes (direction-only evidence). ' ...
                'Replace dHbT_frac / dStO2 before drawing conclusions.'];
end

% ---- absorption ----
hasHb = ~isnan(preset.HbT) && ~isnan(preset.StO2);
HbT1  = preset.HbT * (1 + dHbT);
StO21 = min(max(preset.StO2 + dStO2, 0), 1);
hopt  = struct('basis', opts.basis);
switch opts.mode
    case 'differential'
        if isempty(preset.lambda_ref) || isnan(preset.mua_ref)
            error(['preset_model_params: this preset has no measured mu_a to build on. ' ...
                   'Use opts.mode = ''hemoglobin_only''.']);
        end
        if abs(lambda_nm - preset.lambda_ref) > 0.5
            error(['preset_model_params: the measured mu_a exists only at %g nm. ' ...
                   'Use opts.mode = ''hemoglobin_only'' for other wavelengths.'], preset.lambda_ref);
        end
        if hasHb
            d = hb_mu_a(lambda_nm, HbT1, StO21, hopt) - hb_mu_a(lambda_nm, preset.HbT, preset.StO2, hopt);
        else
            d = 0;
            if dHbT ~= 0 || dStO2 ~= 0
                w{end+1} = 'No hemoglobin baseline: the hemoglobin change was ignored.';
            end
        end
        mua = preset.mua_ref + d;
        out.dmua_hb_mm = d;
    case 'hemoglobin_only'
        if ~hasHb, error('preset_model_params: this preset has no hemoglobin baseline.'); end
        mua = hb_mu_a(lambda_nm, HbT1, StO21, hopt) + opts.mua_background;
        out.dmua_hb_mm = hb_mu_a(lambda_nm, HbT1, StO21, hopt) - hb_mu_a(lambda_nm, preset.HbT, preset.StO2, hopt);
        if opts.mua_background == 0
            w{end+1} = 'Hemoglobin-only absorption is a lower bound: no non-hemoglobin absorbers included.';
        end
    otherwise
        error('preset_model_params: opts.mode must be ''differential'' or ''hemoglobin_only''');
end
if mua < 0, error('preset_model_params: resulting mu_a is negative (%.4g mm^-1)', mua); end

% ---- scattering ----
g = preset.g;
if ~isempty(preset.mus_tensor)
    mus_t = preset.mus_tensor;
    mus = mean(mus_t);
elseif ~isempty(preset.mus)
    mus = preset.mus;   mus_t = [];
else
    if isnan(g)
        g = opts.g;
        w{end+1} = sprintf('Preset has only mu_s'' and no g; using g = %.2f (opts.g).', g);
    end
    mus = preset.mus_prime / (1 - g);   mus_t = [];
end
if isnan(g), g = opts.g; w{end+1} = sprintf('No g in preset; using %.2f', g); end
n = preset.n;

% ---- outputs ----
out.mua_mm = mua;   out.mus_mm = mus;   out.g = g;   out.n = n;
out.lambda_nm = lambda_nm;   out.state = st;   out.mode = opts.mode;
% um^-1 (1 mm^-1 = 1e-3 um^-1)
out.mc  = struct('mu_s', mus*1e-3, 'mu_a', mua*1e-3, 'g', g, 'n_tissue', n);
out.bsf = struct('mu_s', mus*1e-3, 'mu_a', mua*1e-3, 'g', g, 'n_tissue', n, ...
                 'NA', opts.NA, 'opt_radius', opts.opt_radius);
if ~isempty(mus_t)
    out.aniso = struct('mus', mus_t, 'mua', mua, 'g', g, 'n', n);
else
    out.aniso = [];
end
out.warnings = w;
for i = 1:numel(w), warning('preset_model_params: %s', w{i}); end
end