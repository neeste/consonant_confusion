function C = qv_clean_rate(Q)
%QV_CLEAN_RATE  Clean-token log segment rates (20 ms, 60 channels) used for the fixed DTW paths: the .rate field
%   of clean.mat (qv_clean.m / qv_feats.m in the development archive; the other fields are not used here).
C = cell(10, 2); Ls = round(0.020 * 4000);
for c = 1:10, for t = 1:2
  s0 = ul_periph_rate(uni_fb(Q.tok{c, t}(:).' * Q.gain), Q.L, Q.pt); ns = floor(size(s0, 2) / Ls);
  r = reshape(mean(reshape(s0(:, 1:ns*Ls), 60, Ls, ns), 2), 60, ns).';
  C{c, t}.rate = log(max(r, 0) + 0.1);
end, end
end
