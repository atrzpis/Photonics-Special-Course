function q = tf_kratio(l, w)
% K_{l-1}(w) / K_l(w), safe for large l and large w.
if l == 0
    q = besselk(1, w, 1) ./ besselk(0, w, 1);
elseif l < 30
    q = besselk(l-1, w, 1) ./ besselk(l, w, 1);
else
    q = exp(tf_logK(l-1, w) - tf_logK(l, w));
end
end
