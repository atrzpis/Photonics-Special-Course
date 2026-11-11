function A = pini_analysis(out, opts)
% PINI_ANALYSIS  Diffusion constants and Optical Fractional Anisotropy from the
% output of anisotropic_mc, following the analysis of Pini et al. (2025).
%
%   A = pini_analysis(out)
%   A = pini_analysis(out, struct('useGaussFit', true))
%
% MSD(t) along x (perpendicular) and y (parallel to the fibers) is the variance
% of the exit-position profile in each time frame. Pini fit each frame with a
% bivariate Gaussian; with useGaussFit = true the variance is the fitted sigma^2,
% otherwise it is the weighted second moment (faster, no fit, same for a
% Gaussian profile). A linear regression for t > tFit gives the slope, and
%       D = slope / 2          (variance = 2 D t per axis)
% The uniaxial assumption D_z = D_x is used for the OFA (paper Eq. 4):
%       OFA = sqrt(1/2) * sqrt((Dx-Dy)^2 + (Dy-Dz)^2 + (Dz-Dx)^2) / sqrt(Dx^2+Dy^2+Dz^2)

if nargin < 2, opts = struct(); end
P.tFit = 10;                 % ps, regression window (paper: t > 10 ps)
P.useGaussFit = false;
f = fieldnames(opts);
for k = 1:numel(f), P.(f{k}) = opts.(f{k}); end

t = out.t;
if P.useGaussFit
    nT = numel(t);
    msdx = nan(nT, 1);  msdy = nan(nT, 1);
    [X, Y] = meshgrid(out.xpix, out.xpix);       % rows = y, columns = x
    for k = 1:nT
        M = out.maps(:, :, k)';                  % maps(ix, iy) -> (iy, ix)
        if sum(M(:)) <= 0, continue; end
        s0 = sqrt([out.MSDx(k) out.MSDy(k)]);    % start from the moment estimate
        cost = @(ls) gauss_cost(exp(ls), X, Y, M);
        ls = fminsearch(cost, log(s0));
        s = exp(ls);
        msdx(k) = s(1)^2;  msdy(k) = s(2)^2;
    end
else
    msdx = out.MSDx;  msdy = out.MSDy;
end

sel = t > P.tFit;
px = polyfit(t(sel), msdx(sel), 1);
py = polyfit(t(sel), msdy(sel), 1);

A.t = t;  A.MSDx = msdx;  A.MSDy = msdy;
A.px = px;  A.py = py;
A.Dperp = px(1) / 2;                 % mm^2/ps
A.Dpar  = py(1) / 2;
Dx = A.Dperp;  Dy = A.Dpar;  Dz = Dx;
A.OFA = sqrt(0.5*((Dx-Dy)^2 + (Dy-Dz)^2 + (Dz-Dx)^2)) / sqrt(Dx^2 + Dy^2 + Dz^2);
A.P = P;

fprintf('D_perp = %.3f, D_par = %.3f (x1e-2 mm^2/ps)   OFA = %.3f\n', ...
    100*A.Dperp, 100*A.Dpar, A.OFA);
fprintf('paper:   D_perp = 1.69 +- 0.06, D_par = 2.12 +- 0.11   OFA = 0.135 +- 0.011\n');
end

function c = gauss_cost(s, X, Y, M)
% least squares between the frame and A*exp(-x^2/(2 sx^2) - y^2/(2 sy^2)),
% amplitude A solved analytically, centre fixed at the source (symmetric tensor)
G = exp(-X.^2/(2*s(1)^2) - Y.^2/(2*s(2)^2));
a = sum(M(:) .* G(:)) / sum(G(:).^2);
c = sum((M(:) - a*G(:)).^2);
end