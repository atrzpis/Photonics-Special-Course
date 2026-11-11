% RUN_PRESET_DEMO  Preset -> absorption -> beam-spread model, end to end.
%
% Mouse cortex at 473 nm (Yona et al. fiber: 200 um diameter, NA 0.37). Compares
% the baseline with the seizure states that have published hemoglobin changes,
% plus a sensitivity run with hemoglobin-only absorption (see the printed note).
%
% Needs: bsf_model.m, hb_mu_a.m, tissue_presets.m, preset_model_params.m and
% hemoglobin_extinction_prahl.csv on the path.

P = tissue_presets();
T = P(1);                                    % mouse cortex, 473 nm
lambda = 473;

cases = { 'baseline',                    struct();
    'ictal focus, rat cortex',     struct();
    'ictal surround, rat cortex',  struct();
    'baseline',                    struct('mode', 'hemoglobin_only') };
labels = { 'baseline (mu_a_ref)', 'ictal focus', 'ictal surround', ...
    'baseline, hemoglobin-only mu_a' };

zq = [151 301 501];                          % depths (um)
R = cell(1, size(cases, 1));
for i = 1:size(cases, 1)
    o = preset_model_params(T, cases{i, 1}, lambda, cases{i, 2});
    fprintf('%-34s mu_a = %.4f mm^-1\n', labels{i}, o.mua_mm);
    R{i} = bsf_model(o.bsf);                 % um-unit struct from the preset
end

iRho = 2;                                    % rho = 5 um (as in Berling et al.)
fprintf('\nOn-axis BSF transmission:\n%-34s', 'depth (um)');
fprintf('%10d', zq);  fprintf('\n');
for i = 1:numel(R)
    fprintf('%-34s', labels{i});
    for z = zq
        iz = round((z - R{i}.z(1)) / R{i}.P.dz) + 1;
        fprintf('%10.4f', R{i}.combined(iz, iRho));
    end
    fprintf('\n');
end
fprintf('\nChange relative to baseline (%%):\n');
for i = 2:numel(R)
    fprintf('%-34s', labels{i});
    for z = zq
        iz = round((z - R{1}.z(1)) / R{1}.P.dz) + 1;
        fprintf('%+10.2f', 100 * (R{i}.combined(iz, iRho) / R{1}.combined(iz, iRho) - 1));
    end
    fprintf('\n');
end
fprintf(['\nNote: at 473 nm hemoglobin absorbs strongly (about 0.57 mm^-1 for 100 uM at 60%% ' ...
    'saturation), far above the 0.06 mm^-1 Yona used. The last row shows the sensitivity.\n']);