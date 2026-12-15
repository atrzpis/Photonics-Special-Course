addpath('/tmp/app'); c = tool_defaults(); cs = getenv('CASE');
pf = @(f,m) printf('   [%3.0f%%] %s\n', 100*f, m);
switch cs
  case 'cbsf', c.beam='collimated'; c.model='bsf';
  case 'cmc',  c.beam='collimated'; c.model='mc'; c.mc.N=1e5;
  case 'pbsf', c.beam='point'; c.model='bsf';
  case 'pmc',  c.beam='point'; c.model='mc'; c.mc.N=1e5;
  case 'aniso', c.beam='point'; c.model='mc'; c.mc.N=1e5; c.aniso.enable=true; c.presetId='human_wm_820'; c.lambda=820; c.states={'baseline'};
  case 'aniso_mouse', c.beam='point'; c.model='mc'; c.mc.N=1e5; c.aniso.enable=true; c.states={'baseline','ictal focus, rat cortex'};
  case 'tscalar', c.beam='tapered'; c.model='mc'; c.mc.N=5e4; c.taper.solver='scalar'; c.taper.dz=1.0; c.taper.theta=6;
  case 'tvector', c.beam='tapered'; c.model='mc'; c.mc.N=5e4; c.taper.solver='vector'; c.taper.dz=1.0; c.taper.theta=6;
  case 'hbonly', c.beam='collimated'; c.model='bsf'; c.lambda=628; c.absMode='differential';
  case 'custom', c.beam='collimated'; c.model='bsf'; c.custom=struct('enable',true,'dHbT',20,'dStO2',-10); c.states={'baseline','custom'};
  case 'tbsf', c.beam='tapered'; c.model='bsf';
end
tic; try, R = tool_run(c, pf); catch err, printf('ERROR (%s): %s\n', cs, err.message); return; end
printf('%s: ok=%d kind=%s (%.0f s)\n', cs, R.ok, R.kind, toc);
printf('  %s\n', R.text{:}); for i=1:numel(R.warnings), printf('  WARN: %s\n', R.warnings{i}); end
save('-binary', ['/tmp/app/R_' cs '.mat'], 'R');
