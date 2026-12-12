function r = cc_corr(x, y)
%CC_CORR  Pearson correlation of two vectors (NaN when either is constant); no toolbox needed.
x = x(:) - mean(x(:)); y = y(:) - mean(y(:)); r = sum(x .* y) / sqrt(sum(x .^ 2) * sum(y .^ 2));
end
