function [M, s] = cc_atpc(C, sg, target)
%CC_ATPC  Model matrix (rows normalized) at the sigma where its percent correct equals target, by linear
%   interpolation between grid points; clipped to the grid ends. Also returns that sigma.
ns = numel(sg); p = arrayfun(@(k) trace(C(:,:,k)) / sum(sum(C(:,:,k))), 1:ns);
if target >= p(1), k = 1; w = 0; elseif target <= p(end), k = ns - 1; w = 1; else, k = find(p >= target, 1, 'last'); w = (p(k) - target) / (p(k) - p(k+1)); end
M = (1 - w) * C(:,:,k) + w * C(:,:,k+1); M = M ./ sum(M, 2); s = sg(k) + w * (sg(k+1) - sg(k));
end
