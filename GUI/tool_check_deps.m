function missing = tool_check_deps(cfg)
% TOOL_CHECK_DEPS  List the files the selected configuration needs but cannot find on the path.
need = {'tissue_presets','preset_model_params','hb_mu_a','hemoglobin_extinction_prahl.csv'};
switch cfg.beam
    case 'collimated'
        if strcmp(cfg.model,'bsf'), need = [need, {'bsf_model'}];
        else, need = [need, {'pencil_beam_mc','angular_convolution','disk_convolution'}]; end
    case 'point'
        if strcmp(cfg.model,'bsf'), need = [need, {'bsf_model'}];
        elseif cfg.aniso.enable, need = [need, {'anisotropic_mc','pini_analysis'}];
        else, need = [need, {'pencil_beam_mc'}]; end
    case 'tapered'
        need = [need, {'tf_fibers','tf_lp_modes','tf_lp_profile','tf_overlaps','tf_propagate','tf_eps', ...
                       'tf_kratio','tf_logK','tf_metrics','tf_emission','tf_tissue_mc','tf_emission_method'}];
        if strcmp(cfg.taper.solver,'vector'), need = [need, {'tfv_emission','tfv_propagate','tfv_operator'}]; end
end
missing = {};
for i = 1:numel(need)
    if exist(need{i}, 'file') ~= 2, missing{end+1} = need{i}; end %#ok<AGROW>
end
end
