function test_engine()
% TEST_ENGINE  Smoke test: runs every beam/model combination once with small settings and reports pass/fail.
%   Takes a few minutes. Needs all files of this folder on the path.
cases = {
 'collimated BSF',      @(c) setf(c,'collimated','bsf');
 'collimated MC',       @(c) setmc(setf(c,'collimated','mc'));
 'point BSF',           @(c) setf(c,'point','bsf');
 'point MC',            @(c) setmc(setf(c,'point','mc'));
 'point MC + anisotropy', @(c) setaniso(setmc(setf(c,'point','mc')));
 'tapered MC (scalar)', @(c) settaper(setmc(setf(c,'tapered','mc')),'scalar');
 'tapered MC (vector)', @(c) settaper(setmc(setf(c,'tapered','mc')),'vector') };
for k = 1:size(cases,1)
    c = cases{k,2}(tool_defaults());
    try
        R = tool_run(c);  tool_plot_check = ~isempty(R.kind);
        fprintf('PASS  %-24s -> %s\n', cases{k,1}, R.kind);
    catch err
        fprintf('FAIL  %-24s : %s\n', cases{k,1}, err.message);
    end
end
end

function c = setf(c, b, m), c.beam = b; c.model = m; end
function c = setmc(c), c.mc.N = 5e4; end
function c = setaniso(c), c.aniso.enable = true; end
function c = settaper(c, s), c.taper.solver = s; c.taper.dz = 1.0; end
