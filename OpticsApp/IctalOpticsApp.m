function api = IctalOpticsApp()
% ICTALOPTICSAPP  Interactive tool: light propagation in brain tissue for resting and ictal states.
%
%   IctalOpticsApp            % opens the window (MATLAB R2018b or newer)
%
% Choose a BEAM (collimated fiber / point source / tapered fiber), a MODEL (beam-spread function or
% Monte Carlo), a tissue PRESET and wavelength, the STATES to compare (baseline vs ictal), and any
% variable you want to change; press Run. Everything runs through tool_run / tool_plot, which also
% work without the window. Values shown in the Tissue tab are the values used.
%
% Combinations: collimated+BSF, collimated+MC (Yona); point+BSF, point+MC, point+MC with
% anisotropy (Pini tensor); tapered+MC with the scalar or the vector fiber solver.
% The output (optional) is a struct of function handles used for testing.

D = tool_check_deps(tool_defaults());
ui = struct();
P = tissue_presets();
presetIds = {P.id};  presetNames = {P.name};
cur = struct('HbT', 0, 'StO2', 0, 'muaref', 0, 'mus', 0, 'g', 0, 'n', 0);   % preset values shown
lastR = [];  lastCfg = [];

% ------------------------------------------------------------------ window
ui.fig = uifigure('Name', 'Light propagation in brain tissue: resting vs ictal states', 'Position', [40 40 1380 800]);
main = uigridlayout(ui.fig, [1 2]);  main.ColumnWidth = {420, '1x'};
ui.tabs = uitabgroup(main);
right = uigridlayout(main, [3 2]);  right.RowHeight = {'1x', '1x', 150};  right.ColumnWidth = {'1x', '1x'};
ui.ax1 = uiaxes(right);  ui.ax2 = uiaxes(right);  ui.ax3 = uiaxes(right);  ui.ax4 = uiaxes(right);
ui.out = uitextarea(right, 'Editable', 'off', 'Value', {'Choose a configuration and press Run.'});
ui.out.Layout.Row = 3;  ui.out.Layout.Column = [1 2];
ui.ax1.Layout.Row = 1;  ui.ax1.Layout.Column = 1;  ui.ax2.Layout.Row = 1;  ui.ax2.Layout.Column = 2;
ui.ax3.Layout.Row = 2;  ui.ax3.Layout.Column = 1;  ui.ax4.Layout.Row = 2;  ui.ax4.Layout.Column = 2;

% ------------------------------------------------------------------ Setup tab
t1 = uitab(ui.tabs, 'Title', 'Setup');
g1 = uigridlayout(t1, [9 2]);  g1.RowHeight = repmat({28}, 1, 9);  g1.ColumnWidth = {130, '1x'};
uilabel(g1, 'Text', 'Beam type');
ui.beam = uidropdown(g1, 'Items', {'Collimated fiber (Yona)', 'Point source (pencil beam)', 'Tapered fiber'}, ...
    'ItemsData', {'collimated', 'point', 'tapered'}, 'Value', 'collimated', 'ValueChangedFcn', @(s,e) onBeam());
uilabel(g1, 'Text', 'Model');
ui.model = uidropdown(g1, 'Items', {'Beam-spread function', 'Monte Carlo'}, 'ItemsData', {'bsf', 'mc'}, ...
    'Value', 'bsf', 'ValueChangedFcn', @(s,e) onModel());
uilabel(g1, 'Text', 'Tapered-fiber solver');
ui.solver = uidropdown(g1, 'Items', {'Vector (full-vector marching)', 'Scalar (marching)'}, ...
    'ItemsData', {'vector', 'scalar'}, 'Value', 'vector', 'Visible', 'off');
ui.aniso = uicheckbox(g1, 'Text', 'Fiber-tract anisotropy (Pini tensor)', 'Value', false, 'ValueChangedFcn', @(s,e) onAniso());
ui.aniso.Layout.Column = [1 2];
ui.run = uibutton(g1, 'Text', 'Run', 'FontWeight', 'bold', 'ButtonPushedFcn', @(s,e) onRun());
ui.run.Layout.Column = [1 2];
ui.save = uibutton(g1, 'Text', 'Save results...', 'ButtonPushedFcn', @(s,e) onSave());
ui.save.Layout.Column = [1 2];
ui.reset = uibutton(g1, 'Text', 'Reset all to defaults', 'ButtonPushedFcn', @(s,e) onResetAll());
ui.reset.Layout.Column = [1 2];
ui.status = uilabel(g1, 'Text', 'Ready.', 'WordWrap', 'on');
ui.status.Layout.Column = [1 2];  ui.status.Layout.Row = [8 9];

% ------------------------------------------------------------------ Tissue tab
t2 = uitab(ui.tabs, 'Title', 'Tissue');
g2 = uigridlayout(t2, [16 2]);  g2.RowHeight = [repmat({26}, 1, 4), {90}, repmat({26}, 1, 11)];  g2.ColumnWidth = {170, '1x'};
uilabel(g2, 'Text', 'Tissue preset');
ui.preset = uidropdown(g2, 'Items', presetNames, 'ItemsData', presetIds, 'Value', presetIds{1}, 'ValueChangedFcn', @(s,e) onPreset());
uilabel(g2, 'Text', 'Wavelength (nm)');
ui.lambda = uieditfield(g2, 'numeric', 'Limits', [250 1000], 'Value', 473);
uilabel(g2, 'Text', 'Absorption');
ui.absmode = uidropdown(g2, 'Items', {'Measured mu_a + hemoglobin change', 'Hemoglobin only (+ background)'}, ...
    'ItemsData', {'differential', 'hemoglobin_only'}, 'Value', 'differential');
uilabel(g2, 'Text', 'Background mu_a (mm^-1)');
ui.mubg = uieditfield(g2, 'numeric', 'Limits', [0 10], 'Value', 0);
uilabel(g2, 'Text', 'States to compare');
ui.states = uilistbox(g2, 'Items', {'baseline'}, 'Multiselect', 'on', 'Value', {'baseline'});
uilabel(g2, 'Text', 'Custom state');
ui.cust_on = uicheckbox(g2, 'Text', 'add "custom" state', 'Value', false);
uilabel(g2, 'Text', '  change in total hemoglobin (%)');
ui.cust_hbt = uieditfield(g2, 'numeric', 'Value', 0);
uilabel(g2, 'Text', '  change in StO2 (points)');
ui.cust_sto2 = uieditfield(g2, 'numeric', 'Value', 0);
uilabel(g2, 'Text', 'Total hemoglobin (uM)');
ui.HbT = uieditfield(g2, 'numeric', 'Limits', [0 1000], 'Value', 100);
uilabel(g2, 'Text', 'StO2 (%)');
ui.StO2 = uieditfield(g2, 'numeric', 'Limits', [0 100], 'Value', 60);
uilabel(g2, 'Text', 'Baseline mu_a (mm^-1)');
ui.muaref = uieditfield(g2, 'numeric', 'Limits', [0 100], 'Value', 0.06);
uilabel(g2, 'Text', 'Scattering mu_s (mm^-1)');
ui.mus = uieditfield(g2, 'numeric', 'Limits', [0 1000], 'Value', 21);
uilabel(g2, 'Text', 'Anisotropy g');
ui.g = uieditfield(g2, 'numeric', 'Limits', [0 0.999], 'Value', 0.86);
uilabel(g2, 'Text', 'Refractive index n');
ui.n = uieditfield(g2, 'numeric', 'Limits', [1 2], 'Value', 1.36);
ui.resetT = uibutton(g2, 'Text', 'Reset tissue values to preset', 'ButtonPushedFcn', @(s,e) refreshTissue());
ui.resetT.Layout.Column = [1 2];

% ------------------------------------------------------------------ Source tab
t3 = uitab(ui.tabs, 'Title', 'Source');
g3 = uigridlayout(t3, [3 1]);  g3.RowHeight = {95, 215, 150};
ui.p_coll = uipanel(g3, 'Title', 'Collimated fiber');
gc = uigridlayout(ui.p_coll, [2 2]);  gc.RowHeight = {26, 26};  gc.ColumnWidth = {170, '1x'};
uilabel(gc, 'Text', 'Numerical aperture');
ui.NA = uieditfield(gc, 'numeric', 'Limits', [0.01 1], 'Value', 0.37);
uilabel(gc, 'Text', 'Fiber radius (um)');
ui.rad = uieditfield(gc, 'numeric', 'Limits', [1 500], 'Value', 100);
ui.p_taper = uipanel(g3, 'Title', 'Tapered fiber');
gt = uigridlayout(ui.p_taper, [6 2]);  gt.RowHeight = repmat({26}, 1, 6);  gt.ColumnWidth = {170, '1x'};
uilabel(gt, 'Text', 'Fiber');
ui.tfib = uidropdown(gt, 'Items', {'NA 0.22 (50/125 um)', 'NA 0.66 (200/230 um, slow)'}, 'ItemsData', {1, 2}, 'Value', 1);
uilabel(gt, 'Text', 'Input angle (deg)');
ui.theta = uieditfield(gt, 'numeric', 'Limits', [0 40], 'Value', 6);
uilabel(gt, 'Text', 'Emission direction');
ui.dirm = uidropdown(gt, 'Items', {'wave (from the solver)', 'radial', 'forward hemisphere'}, 'ItemsData', {'wave', 'normal', 'hemisphere'}, 'Value', 'wave');
uilabel(gt, 'Text', 'Solver step dz (um)');
ui.dz = uieditfield(gt, 'numeric', 'Limits', [0.1 2], 'Value', 0.5);
uilabel(gt, 'Text', 'Tissue domain radius (um)');
ui.Rmax = uieditfield(gt, 'numeric', 'Limits', [500 10000], 'Value', 3000);
uilabel(gt, 'Text', 'Tissue domain behind tip (um)');
ui.zpad = uieditfield(gt, 'numeric', 'Limits', [200 10000], 'Value', 2000);
ui.p_an = uipanel(g3, 'Title', 'Anisotropy (point source + Monte Carlo)');
ga = uigridlayout(ui.p_an, [4 2]);  ga.RowHeight = repmat({26}, 1, 4);  ga.ColumnWidth = {170, '1x'};
uilabel(ga, 'Text', 'mu_s'' perpendicular (mm^-1)');
ui.mperp = uieditfield(ga, 'numeric', 'Limits', [0.1 100], 'Value', 4.3);
uilabel(ga, 'Text', 'mu_s'' parallel (mm^-1)');
ui.mpar = uieditfield(ga, 'numeric', 'Limits', [0.1 100], 'Value', 3.0);
uilabel(ga, 'Text', 'g (scalar)');
ui.ga = uieditfield(ga, 'numeric', 'Limits', [0 0.999], 'Value', 0.97);
uilabel(ga, 'Text', 'Refractive index');
ui.na = uieditfield(ga, 'numeric', 'Limits', [1 2], 'Value', 1.39);

% ------------------------------------------------------------------ Advanced tab
t4 = uitab(ui.tabs, 'Title', 'Advanced');
g4 = uigridlayout(t4, [5 2]);  g4.RowHeight = repmat({28}, 1, 5);  g4.ColumnWidth = {170, '1x'};
uilabel(g4, 'Text', 'Monte Carlo photons');
ui.N = uieditfield(g4, 'numeric', 'Limits', [1000 1e9], 'Value', 2e5);
uilabel(g4, 'Text', 'Random seed');
ui.seed = uieditfield(g4, 'numeric', 'Limits', [0 1e9], 'Value', 1);
uilabel(g4, 'Text', 'BSF scattered-cone weights');
ui.cone = uidropdown(g4, 'Items', {'As published (Yona/Berling)', 'Unit-normalized'}, 'ItemsData', {'as_published', 'unit_solid_angle'}, 'Value', 'as_published');
uilabel(g4, 'Text', 'BSF time-dispersion moments');
ui.mutau = uidropdown(g4, 'Items', {'eq4 (Berling default)', 'Lutomirski', 'van de Hulst'}, 'ItemsData', {'eq4', 'table1_Lutomirski', 'table1_vandeHulst'}, 'Value', 'eq4');

if ~isempty(D), setStatus(['Missing files for the default configuration: ' strjoin(D, ', ')]); end
refreshTissue();  onBeam();

api = struct('readcfg', @readcfg, 'run', @onRun, 'beam', @onBeam, 'model', @onModel, 'preset', @onPreset, ...
             'aniso', @onAniso, 'reset', @onResetAll, 'get', @getui, 'set', @setui);

% ================================================================== callbacks
    function onBeam()
        b = ui.beam.Value;
        if strcmp(b, 'tapered')
            ui.model.ItemsData = {};  ui.model.Items = {'Monte Carlo (tissue)'};  ui.model.ItemsData = {'mc'};  ui.model.Value = 'mc';
        else
            keep = ui.model.Value;
            ui.model.ItemsData = {};  ui.model.Items = {'Beam-spread function', 'Monte Carlo'};  ui.model.ItemsData = {'bsf', 'mc'};
            if any(strcmp(keep, {'bsf', 'mc'})), ui.model.Value = keep; else, ui.model.Value = 'bsf'; end
        end
        onModel();
    end

    function onModel()
        b = ui.beam.Value;  m = ui.model.Value;
        isT = strcmp(b, 'tapered');
        ui.solver.Visible = onoff(isT);
        okA = strcmp(b, 'point') && strcmp(m, 'mc');
        ui.aniso.Enable = onoff(okA);
        if ~okA, ui.aniso.Value = false; end
        ui.p_coll.Visible = onoff(strcmp(b, 'collimated'));
        ui.p_taper.Visible = onoff(isT);
        ui.p_an.Visible = onoff(ui.aniso.Value);
        ui.cone.Enable = onoff(strcmp(b, 'collimated') && strcmp(m, 'bsf'));
        ui.N.Enable = onoff(strcmp(m, 'mc'));
        setStatus(describe());
    end

    function onAniso()
        ui.p_an.Visible = onoff(ui.aniso.Value);
        setStatus(describe());
    end

    function onPreset()
        refreshTissue();
    end

    function refreshTissue()
        k = find(strcmp(presetIds, ui.preset.Value), 1);  T = P(k);
        names = cellfun(@(s) s.name, T.states, 'UniformOutput', false);
        ui.states.Items = names;
        sel = {'baseline'};  if numel(names) >= 2, sel{end+1} = names{2}; end
        ui.states.Value = sel;
        if isempty(T.lambda_ref), lam = ui.lambda.Value; else, lam = T.lambda_ref; end
        ui.lambda.Value = lam;
        gg = T.g;  if isnan(gg), gg = 0.9; end
        if ~isempty(T.mus_tensor), mus = mean(T.mus_tensor);
        elseif ~isempty(T.mus), mus = T.mus;
        else, mus = T.mus_prime/(1 - gg); end
        noScat = isempty(mus);  if noScat, mus = 0; end              % preset without any scattering values
        hbt = T.HbT;  if isnan(hbt), hbt = 0; end
        sto = T.StO2; if isnan(sto), sto = 0; end
        mua = T.mua_ref;  if isnan(mua), mua = 0; end
        ui.HbT.Value = hbt;  ui.StO2.Value = 100*sto;  ui.muaref.Value = mua;
        ui.mus.Value = mus;  ui.g.Value = gg;  ui.n.Value = T.n;
        cur = struct('HbT', hbt, 'StO2', 100*sto, 'muaref', mua, 'mus', mus, 'g', gg, 'n', T.n);
        if isnan(T.mua_ref) || isempty(T.lambda_ref)
            ui.absmode.Value = 'hemoglobin_only';
        else
            ui.absmode.Value = 'differential';
        end
        if ~isempty(T.mus_tensor)
            ui.mperp.Value = T.mus_tensor(1)*(1 - T.g);  ui.mpar.Value = T.mus_tensor(2)*(1 - T.g);
            ui.ga.Value = T.g;  ui.na.Value = T.n;
        end
        if noScat
            setStatus('This preset has no scattering values: enter mu_s (and g) in the Tissue tab before running.');
        else
            setStatus(describe());
        end
    end

    function cfg = readcfg()
        cfg = tool_defaults();
        cfg.beam = ui.beam.Value;  cfg.model = ui.model.Value;  cfg.presetId = ui.preset.Value;
        cfg.lambda = ui.lambda.Value;  cfg.absMode = ui.absmode.Value;  cfg.mua_background = ui.mubg.Value;
        sel = ui.states.Value;  if ischar(sel), sel = {sel}; end
        cfg.states = sel(:).';
        cfg.custom = struct('enable', logical(ui.cust_on.Value), 'dHbT', ui.cust_hbt.Value, 'dStO2', ui.cust_sto2.Value);
        cfg.tissue.HbT = chg(ui.HbT.Value, cur.HbT, 1);
        cfg.tissue.StO2 = chg(ui.StO2.Value, cur.StO2, 0.01);
        cfg.tissue.mua_ref = chg(ui.muaref.Value, cur.muaref, 1);
        cfg.tissue.mus = chg(ui.mus.Value, cur.mus, 1);
        cfg.tissue.g = chg(ui.g.Value, cur.g, 1);
        cfg.tissue.n = chg(ui.n.Value, cur.n, 1);
        cfg.collim = struct('NA', ui.NA.Value, 'radius', ui.rad.Value);
        cfg.taper = struct('fiber', ui.tfib.Value, 'theta', ui.theta.Value, 'solver', ui.solver.Value, 'dz', ui.dz.Value, ...
                           'dirModel', ui.dirm.Value, 'Rmax', ui.Rmax.Value, 'zpad', ui.zpad.Value);
        cfg.mc = struct('N', ui.N.Value, 'seed', ui.seed.Value);
        cfg.bsf = struct('coneWeights', ui.cone.Value, 'mu_tau', ui.mutau.Value);
        cfg.aniso = struct('enable', logical(ui.aniso.Value), 'mutp_perp', ui.mperp.Value, 'mutp_par', ui.mpar.Value, ...
                           'g', ui.ga.Value, 'n', ui.na.Value);
    end

    function onRun()
        cfg = readcfg();
        miss = tool_check_deps(cfg);
        if ~isempty(miss)
            uialert(ui.fig, ['Missing files on the MATLAB path: ' strjoin(miss, ', ')], 'Missing files');
            return;
        end
        dlg = uiprogressdlg(ui.fig, 'Title', 'Running', 'Message', 'Starting...', 'Value', 0);
        ui.run.Enable = 'off';
        try
            R = tool_run(cfg, @(f, m) progress(dlg, f, m));
            lastR = R;  lastCfg = cfg;
            tool_plot(R, {ui.ax1, ui.ax2, ui.ax3, ui.ax4});
            lines = R.text;
            for i = 1:numel(R.warnings), lines{end+1} = ['WARNING: ' R.warnings{i}]; end %#ok<AGROW>
            ui.out.Value = lines;
            setStatus('Done.');
        catch err
            uialert(ui.fig, err.message, 'Run failed');
            setStatus(['Error: ' err.message]);
        end
        ui.run.Enable = 'on';
        close(dlg);
    end

    function onSave()
        if isempty(lastR), uialert(ui.fig, 'Run something first.', 'Nothing to save'); return; end
        [f, p] = uiputfile('*.mat', 'Save results');
        if isequal(f, 0), return; end
        R = lastR;  cfg = lastCfg; %#ok<NASGU>
        save(fullfile(p, f), 'R', 'cfg');
        [~, base] = fileparts(f);
        axs = {ui.ax1, ui.ax2, ui.ax3, ui.ax4};
        for k = 1:4
            try, exportgraphics(axs{k}, fullfile(p, sprintf('%s_panel%d.png', base, k))); catch, end
        end
        setStatus(['Saved to ' fullfile(p, f)]);
    end

    function onResetAll()
        d = tool_defaults();
        ui.beam.Value = d.beam;  onBeam();  ui.model.Value = d.model;
        ui.preset.Value = d.presetId;  refreshTissue();
        ui.mubg.Value = 0;  ui.cust_on.Value = false;  ui.cust_hbt.Value = 0;  ui.cust_sto2.Value = 0;
        ui.NA.Value = d.collim.NA;  ui.rad.Value = d.collim.radius;
        ui.tfib.Value = d.taper.fiber;  ui.theta.Value = d.taper.theta;  ui.solver.Value = d.taper.solver;
        ui.dz.Value = d.taper.dz;  ui.dirm.Value = d.taper.dirModel;  ui.Rmax.Value = d.taper.Rmax;  ui.zpad.Value = d.taper.zpad;
        ui.N.Value = d.mc.N;  ui.seed.Value = d.mc.seed;
        ui.cone.Value = d.bsf.coneWeights;  ui.mutau.Value = d.bsf.mu_tau;
        ui.aniso.Value = false;  onModel();
        setStatus('Reset to defaults.');
    end

% ================================================================== helpers
    function s = describe()
        b = ui.beam.Value;  m = ui.model.Value;
        s = sprintf('%s + %s', b, m);
        if strcmp(b, 'tapered'), s = [s ' (' ui.solver.Value ' solver): the tapered fiber is a distributed source; the beam-spread model does not apply.'];
        elseif strcmp(b, 'point') && strcmp(m, 'mc'), s = [s ': tick "Fiber-tract anisotropy" for the Pini tensor model (time-resolved reflectance).'];
        elseif strcmp(b, 'point'), s = [s ': pencil-beam part of the beam-spread function.'];
        end
    end

    function setStatus(msg)
        ui.status.Text = msg;
    end

    function v = getui(name)
        v = ui.(name).Value;
    end

    function setui(name, value)
        ui.(name).Value = value;
    end
end

% ====================================================================== local functions
function v = chg(val, def, scale)
% value as override (in model units) if it differs from the preset value shown, else NaN
if abs(val - def) <= 1e-9*max(1, abs(def)), v = NaN; else, v = val*scale; end
end

function s = onoff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

function progress(dlg, f, m)
dlg.Value = max(0, min(1, f));  dlg.Message = m;
drawnow;
end
