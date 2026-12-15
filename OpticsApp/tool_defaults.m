function cfg = tool_defaults()
% TOOL_DEFAULTS  Default configuration of the optics tool (all fields used by tool_run).
%   Units: mm^-1 for coefficients, micromolar for hemoglobin, StO2 as a fraction, um for lengths.
%   NaN in cfg.tissue means "use the preset value".
cfg.beam      = 'collimated';          % 'collimated' | 'point' | 'tapered'
cfg.model     = 'bsf';                 % 'bsf' | 'mc'   (tapered supports 'mc' only)
cfg.presetId  = 'mouse_cortex_473';
cfg.lambda    = 473;                   % nm
cfg.absMode   = 'differential';        % 'differential' | 'hemoglobin_only'
cfg.mua_background = 0;                % mm^-1, used in hemoglobin_only mode
cfg.states    = {'baseline', 'ictal focus, rat cortex'};
cfg.custom    = struct('enable', false, 'dHbT', 0, 'dStO2', 0);   % percent, percentage points
cfg.tissue    = struct('HbT', NaN, 'StO2', NaN, 'mua_ref', NaN, 'mus', NaN, 'g', NaN, 'n', NaN);
cfg.collim    = struct('NA', 0.37, 'radius', 100);
cfg.taper     = struct('fiber', 1, 'theta', 6, 'solver', 'vector', 'dz', 0.5, ...
                       'dirModel', 'wave', 'Rmax', 3000, 'zpad', 2000);
cfg.mc        = struct('N', 2e5, 'seed', 1);
cfg.bsf       = struct('coneWeights', 'as_published', 'mu_tau', 'eq4');
cfg.aniso     = struct('enable', false, 'mutp_perp', 4.3, 'mutp_par', 3.0, 'g', 0.97, 'n', 1.39);
end
