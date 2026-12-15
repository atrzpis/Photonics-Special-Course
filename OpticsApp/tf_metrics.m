function m = tf_metrics(z, I, fb, win)
% Metrics of an intensity profile I(z) (z from input facet, um).
%  centroid_mm : mean position measured from the tip (paper Fig. 6 definition)
%  median_mm   : distance from tip containing 50% of the integrated intensity
%  fed_um      : starting emission diameter = cladding diameter where the smoothed
%                intensity first reaches 90% of half its peak, from the input side
if nargin < 4, win = 20; end        % smoothing window (um) for FED
I = I(:); LT = z(end); dz = z(2) - z(1);
mu = sum(I.*z)/sum(I);
m.centroid_mm = (LT - mu)/1000;
m.std_mm = sqrt(sum(I.*(z - mu).^2)/sum(I))/1000;
c = cumsum(flipud(I))/sum(I);
m.median_mm = (find(c >= 0.5, 1) - 1)*dz/1000;
Is = movmean(I, max(1, round(win/dz)));
idx = find(Is >= 0.9*0.5*max(Is), 1, 'first');
m.fed_um = fb.b - 2*z(idx)*tand(fb.psi/2);
end
