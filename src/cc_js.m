function d = cc_js(p, q)
%CC_JS  Jensen-Shannon divergence (bits) between probability vectors p and q.
m = (p + q) / 2; a = p > 0; b = q > 0; d = 0.5 * sum(p(a) .* log2(p(a) ./ m(a))) + 0.5 * sum(q(b) .* log2(q(b) ./ m(b)));
end
