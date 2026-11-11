function outc = disk_convolution(outb, opts)
% DISK_CONVOLUTION  Step (c) of Yona et al. (2016): convolve the light cone
% of a single fiber-tip point with a sampled disk of the fiber's size.
%
%   outc = disk_convolution(outb)                    % fiber radius 50 um
%   outc = disk_convolution(outb, struct('R',100))   % override
%
% For a point (r, 0, z) the fiber field is the mean of the cone field
% Phi_cone(rho', z) over all disk sample points (x', y') with
% rho' = sqrt((r - x')^2 + y'^2). The cone table is axisymmetric, so the
% result is too, and r is evaluated along y = 0.
%
% Yona says only "a sampled disk of the same diameter as the fiber". The
% sampling step is not given; here it equals the 5 um grid (opts.d).
% The cone must therefore extend to r + R, so the output radius is limited
% to (cone radius - R).

if nargin < 2, opts = struct(); end
P.R = 50;      % um, fiber radius (Fig. 3: 100 um diameter)
P.d = 5;       % um, disk sampling step (assumed)
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end

rhoC = outb.rc;                       % cone radial cell centres
zc   = outb.zc;
rOut = rhoC(rhoC <= rhoC(end) - P.R); % radii whose disk stays inside the cone table

% disk sample points (pixel centres inside radius R)
xo = (-P.R + P.d/2) : P.d : (P.R - P.d/2);
[X, Y] = meshgrid(xo, xo);
in = (X.^2 + Y.^2) <= P.R^2;
xs = X(in);  ys = Y(in);
nS = numel(xs);

% pad the cone table at rho = 0 so interpolation near the axis is defined
rg = [0, rhoC(:)'];
Pg = [outb.Phi(:,1), outb.Phi];       % Nz x (Nrho+1)

Phi = zeros(numel(zc), numel(rOut));
for k = 1:nS
    rho = sqrt((rOut - xs(k)).^2 + ys(k)^2);          % 1 x Nr
    v = interp1(rg(:), Pg', rho(:), 'linear');        % Nr x Nz
    if any(isnan(v(:)))
        error('disk_convolution: lookup outside cone table (increase rho_max in step b)');
    end
    Phi = Phi + v';
end
Phi = Phi / nS;                       % mean over the disk

outc.Phi = Phi;                       % Nz x Nr, fluence per photon [um^-2]
outc.rc  = rOut;
outc.zc  = zc;
outc.nSamples = nS;
outc.P   = P;
end