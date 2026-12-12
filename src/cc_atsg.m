function M = cc_atsg(C, sg, s)
%CC_ATSG  Model matrix (rows normalized) at sigma s, linear interpolation on the sigma grid sg.
ns = numel(sg); s = min(max(s, sg(1)), sg(end)); k = min(find(sg <= s, 1, 'last'), ns - 1); w = (s - sg(k)) / (sg(k+1) - sg(k));
M = (1 - w) * C(:,:,k) + w * C(:,:,k+1); M = M ./ sum(M, 2);
end
