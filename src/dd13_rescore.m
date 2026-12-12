function [CM, CT] = dd13_rescore(Q, ho, hi, snr, gf, gdb, X5, yy, tk, Mi, seed, thr, sigma, pa, pb, rt, csc, V, TS, NRC)
%DD13_RESCORE  As dd11_rescore, with templates per SNR (TS{k, i}, k over unique SNRs) and a glimpse noise reference per
%   trial (NRC) when the trials were generated through a compressing aid (dd13_gen); empty TS, NRC = linear, as before.
%DD11_RESCORE  As dd9_rescore, plus variant 'frm': each path row is weighted 1/(n * r_t), with r_t the number of path
%   rows on trial frame t, so every trial frame (and its decision-noise draw) counts once for every template. The noise
%   term sum_t sum_ch sigma^2 csc^2 Z^2 W / n is then the same for all templates and cancels in the comparison.
%   csc may be 60 x nV (column v for variant v).
%   The unit-variance draws Z are shared by all variants.
%   DD7_RESCORE  DTW glimpse back end with own-ear templates on stored noisy trials X5 (from qv_hl_dd2), with two
%   normalizations of the masked squared distance along the DTW path:
%     'row'  : sum over channels, mean over path rows (model of record).
%     'cell' : sum over path rows and channels, divided by the number of glimpsed cells on the path. The expected
%              decision-noise term per glimpsed cell is then sigma^2 csc^2 for every template, so the noise no longer
%              favours templates whose path repeats trial frames with few glimpsed cells.
%     'rowc' : as 'row', minus the expected decision-noise term sigma^2 * mean over path rows of sum_ch csc^2 W.
%              Identical to 'row' at sigma 0; removes the template-dependent noise penalty at sigma > 0.
%   V: cell of names. Decision noise sigma*csc on X after the mask (as before). CM: 10 x 10 x ns x nV.
A = @(y) apply_gain(y, gf, gdb); Q20 = Q; Q20.P.seg_s = 0.020;
cc_seed(seed); us = unique(snr);
if nargin < 19, TS = {}; NRC = []; end; cmp = ~isempty(TS);
if ~cmp, TO = cell(20, 1); for c = 1:10, for t = 1:2, TO{2*(c-1)+t} = qv_rate_hl(A(Q.tok{c, t}), Q20, ho, hi, [], []); end, end, end
nr = zeros(numel(us), 60); if ~cmp, for k = 1:numel(us), x = qv_rate_hl(A(10^(-us(k)/20) * Q.noise(1:48000)), Q20, ho, hi, [], []); nr(k, :) = mean(exp(x) - 0.1, 1); end, end
nV = numel(V);
ns = numel(sigma); sg = sigma(:).'; s2 = sg .^ 2; CM = zeros(10, 10, ns, nV); CT = zeros(20, 10, ns, nV); tc = ceil((1:20) / 2);
for n = 1:numel(yy)
  i = tk(n); c = yy(n); k = find(us == snr(c)); if cmp, TO = TS(k, :); nrk = NRC(n, :); else, nrk = nr(k, :); end; n20 = size(TO{i}, 1);
  R5 = exp(double(reshape(X5(n, 1:4*n20, :), 4*n20, 60))) - 0.1; R0 = reshape(mean(reshape(R5, 4, n20, 60), 1), n20, 60); X0 = log(R0 + 0.1);
  W = double(bsxfun(@rdivide, R0, nrk) > thr & bsxfun(@gt, R0, rt(:).')); Z0 = cc_randn(n20, 60, Mi);
  for v = 1:nV
    cm = strcmp(V{v}, 'cell'); bc = strcmp(V{v}, 'rowc'); fm = strcmp(V{v}, 'frm'); cv = csc(:, min(v, size(csc, 2))); Z1 = bsxfun(@times, Z0, cv(:).'); Aj = zeros(20, 1); Bj = zeros(20, Mi); Cj = zeros(20, Mi);
    for j = 1:20
      a = pa{i, j}; b = pb{i, j}; np_ = numel(a); Wa = W(a, :);
      D = (X0(a, :) - TO{j}(b, :)) .* Wa; Za = bsxfun(@times, Z1(a, :, :), Wa); if cm, np_ = max(sum(Wa(:)), 1); end
      if fm, r = accumarray(a(:), 1, [n20 1]); q = sqrt(1 ./ r(a(:))); D = bsxfun(@times, D, q); Za = bsxfun(@times, Za, q); np_ = n20; end
      if bc, Cj(j, :) = -sum(Wa * (cv(:) .^ 2)) / np_; end
      Aj(j) = sum(D(:) .^ 2) / np_; Bj(j, :) = reshape(sum(sum(bsxfun(@times, Za, D), 1), 2), 1, Mi) / np_; Cj(j, :) = Cj(j, :) + reshape(sum(sum(Za .^ 2, 1), 2), 1, Mi) / np_;
    end
    for m = 1:Mi
      d = Aj + 2 * Bj(:, m) * sg + Cj(:, m) * s2 + 1e-9 * cc_rand(20, ns); [~, jm] = min(d, [], 1);
      for u = 1:ns, CM(c, tc(jm(u)), u, v) = CM(c, tc(jm(u)), u, v) + 1; CT(i, tc(jm(u)), u, v) = CT(i, tc(jm(u)), u, v) + 1; end
    end
  end
end
end
