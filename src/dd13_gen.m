function [X5, yy, tk, NRC, TS] = dd13_gen(Q, ho, hi, snr, NR, seed, gf, gdb, aid)
%DD13_GEN  (envelopes computed once and reused as side chain; same output as the first version) Noisy trials as qv_hl_dd2 (same noise samples for the same seed: the back-end draws of qv_hl_dd2, 8 x 10
%   rand(20, 1) per trial, are consumed and discarded), with an optional WDRC aid (qv_rate_hl3; per-channel CR).
%   With an aid, as stage 8: templates TS{k, i} take the compressor gain set by token + noise at SNR us(k) (side
%   chain), and the glimpse noise reference of each trial (NRC row) is the noise alone with the gain set by that
%   trial's mixture. Without an aid, NRC and TS are empty (dd13_rescore computes them as dd11_rescore).
A = @(y) apply_gain(y, gf, gdb); Q20 = Q; Q20.P.seg_s = 0.020; Q5 = Q; Q5.P.seg_s = 0.005;
if nargin < 9, aid = []; end; cmp = ~isempty(aid);
if cmp, P = zeros(60, 1); for c = 1:10, for t = 1:2, e = uni_fb(reshape(A(Q.tok{c, t}), 1, []) * Q.gain); P = P + mean(e .^ 2, 2) / 20; end, end
  aid.Lref = 10 * log10(P) + aid.dref; end
cc_seed(seed); N = numel(Q.noise); us = unique(snr); TS = {}; NRC = []; EX = cell(10, 2);
if cmp, TS = cell(numel(us), 20);
  for k = 1:numel(us), for c = 1:10, for t = 1:2, x = Q.tok{c, t};
    if k == 1, EX{c, t} = uni_fb(reshape(A(x), 1, []) * Q.gain); end
    TS{k, 2*(c-1)+t} = qv_rate_env(EX{c, t}, Q20, ho, hi, aid, uni_fb(reshape(A(x + 10^(-us(k)/20) * Q.noise(1:numel(x))), 1, []) * Q.gain)); end, end, end
  NRC = zeros(20 * NR, 60); end
X5 = log(0.1) * ones(20 * NR, 208, 60, 'single'); yy = zeros(20 * NR, 1); tk = yy; n = 0;
for c = 1:10, for t = 1:2, i = 2*(c-1)+t; s = Q.tok{c, t};
  for r = 1:NR
    idx = mod(cc_randi(N) + (0:numel(s)-1), N) + 1; cc_rand(20, 80); nz = 10^(-snr(c)/20) * Q.noise(idx);
    em = uni_fb(reshape(A(s + nz), 1, []) * Q.gain); L5 = qv_rate_env(em, Q5, ho, hi, aid, em);
    n = n + 1; m = min(size(L5, 1), 208); X5(n, 1:m, :) = reshape(single(L5(1:m, :)), 1, m, 60); yy(n) = c; tk(n) = i;
    if cmp, xn = qv_rate_env(uni_fb(reshape(A(nz), 1, []) * Q.gain), Q20, ho, hi, aid, em); NRC(n, :) = mean(exp(xn) - 0.1, 1); end
  end
end, end
end
