function q = cc_prctile(x, p)
%CC_PRCTILE  Percentiles of vector x (Octave quantile method 5, the same as MATLAB prctile): piecewise linear with
%   the k-th sorted value at probability (k - 0.5)/n, constant beyond the first and last values. No toolbox needed.
x = sort(x(:)); n = numel(x); q = zeros(size(p));
for i = 1:numel(p), h = n * p(i) / 100 + 0.5; if h <= 1, q(i) = x(1); elseif h >= n, q(i) = x(n); else, k = floor(h); q(i) = x(k) + (h - k) * (x(k+1) - x(k)); end, end
end
