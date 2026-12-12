function [CM, X5, yy, tk] = qv_hl_dd2(Q, ho, hi, snr, NR, Mi, seed, thr, sigma, pa, pb, rt, gf, gdb, csc)
%QV_HL_DD2  As qv_hl_dd (linear gain, glimpse back end, 20-ms segments), computing each noisy trial's rates once at
%   5-ms segments: the 20-ms log rates are derived exactly (mean of 4 segment rates), and the 5-ms log rates are
%   returned (X5: trials x 208 frames x 60, padded with log 0.1) for the convolutional recognizer, so both back ends
%   see the same noise samples. yy: consonant, tk: token per trial.
A = @(y) apply_gain(y, gf, gdb); Q20 = Q; Q20.P.seg_s = 0.020; Q5 = Q; Q5.P.seg_s = 0.005;
cc_seed(seed); N = numel(Q.noise); us = unique(snr);
T = cell(20, 1); for c = 1:10, for t = 1:2, T{2*(c-1)+t} = qv_rate_hl(A(Q.tok{c, t}), Q20, ho, hi, [], []); end, end
nr = zeros(numel(us), 60); for k = 1:numel(us), x = qv_rate_hl(A(10^(-us(k)/20) * Q.noise(1:48000)), Q20, ho, hi, [], []); nr(k, :) = mean(exp(x) - 0.1, 1); end
ns_ = numel(sigma); CM = zeros(10, 10, ns_); tc = ceil((1:20) / 2); X5 = log(0.1) * ones(20 * NR, 208, 60, 'single'); yy = zeros(20 * NR, 1); tk = yy; n = 0;
for c = 1:10, for t = 1:2, i = 2*(c-1)+t; s = Q.tok{c, t}; nrc = nr(us == snr(c), :);
  for r = 1:NR
    idx = mod(cc_randi(N) + (0:numel(s)-1), N) + 1; nz = 10^(-snr(c)/20) * Q.noise(idx); L5 = qv_rate_hl(A(s + nz), Q5, ho, hi, [], []);
    n = n + 1; m = min(size(L5, 1), 208); X5(n, 1:m, :) = reshape(single(L5(1:m, :)), 1, m, 60); yy(n) = c; tk(n) = i;
    n20 = floor(size(L5, 1) / 4); R5 = exp(L5(1:4*n20, :)) - 0.1; X0 = log(reshape(mean(reshape(R5, 4, n20, 60), 1), n20, 60) + 0.1);
    W = double(bsxfun(@rdivide, exp(X0) - 0.1, nrc) > thr); if ~isempty(rt), W = W .* bsxfun(@gt, exp(X0) - 0.1, rt(:).'); end
    for m = 1:Mi
      Z = bsxfun(@times, cc_randn(size(X0)), csc(:).');
      for u = 1:ns_
        X = X0 + sigma(u) * Z; d = zeros(20, 1);
        for j = 1:20, a = pa{i, j}; E = (X(a, :) - T{j}(pb{i, j}, :)) .* W(a, :); d(j) = mean(sum(E .^ 2, 2)); end
        [~, jm] = min(d + 1e-9 * cc_rand(20, 1)); CM(c, tc(jm), u) = CM(c, tc(jm), u) + 1;
      end
    end
  end
end, end
end
