function s07_loss()
%S07_LOSS  Division of the loss (split_id.m) and the model's spectral loudness summation in normal hearing for a
%   one-octave five-tone complex (sum_est2.m, NH part, at 45 to 85 dB SPL). Writes work/results/loss_split.txt.
C = cc_paths(); in = @(f) fullfile(C.work, 'inputs', f); fd = fopen(fullfile(C.work, 'results', 'loss_split.txt'), 'w');
pr = @(varargin) cc_pr(fd, varargin{:});
H = load(in('fit_hl_dn.mat')); S = load(fullfile(C.data, 'qcls_data.mat')); ids = {S.id.name}; nh = strncmp(ids, 'NH', 2);
ELC = squeeze(mean(S.ellc, 2)); tnh = mean(S.thr(nh, :)); L = load(in('rx.mat')); RX = L.RX; f = H.f; hos = H.hos;
W = zeros(numel(RX.id), 10); HO = W; TH = W;
for q = 1:numel(RX.id)
  n = find(strcmp(ids, RX.id{q})); k = find(strcmp({H.R.id}, RX.id{q}));
  for i = 1:10
    obs = [H.T0(i) + S.thr(n, i) - tnh(i), squeeze(ELC(n, i, :))']; wts = [10 ones(1, 10)];
    D = squeeze(H.LT(i, :, :, :)); err = sum(bsxfun(@times, (D - reshape(obs, 1, 1, 11)) .^ 2, reshape(wts, 1, 1, 11)), 3); err(isnan(err)) = inf;
    p = min(err, [], 2); m = min(p); ok = hos(p <= m * (1 + 4/9) + 1e-9);
    W(q, i) = max(ok) - min(ok); HO(q, i) = H.R(k).ho(i); TH(q, i) = S.thr(n, i);
  end
end
pr('Division of the loss, %d lab-aid ears (OHC range: ho with error, minimized over hi, <= best x (1 + 4/9))\n', numel(RX.id));
pr('freq (Hz)          %s\n', sprintf('%6d', f)); pr('mean HL (dB HL)    %s\n', sprintf('%6.1f', mean(TH)));
pr('mean fitted ho     %s\n', sprintf('%6.1f', mean(HO))); pr('median ho range    %s\n', sprintf('%6.1f', median(W)));
pr('ears range >= 20   %s\n', sprintf('%6d', sum(W >= 20)));
% NH summation, tone vs one-octave five-tone complex at 1 and 4 kHz (phases from cc_seed(3))
Q = qv_setup(); T = load(in('tone_exc.mat'));
zc = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60)'; dz = zc(2) - zc(1); Wd = exp(-0.5 * ((zc - zc') / 3.51) .^ 2); s0 = 10 ^ 0.592; pdn = 2.117;
loud = @(s) sum(s .* ((s + s0) ./ (max(dz * (Wd * s), 1e-12) + s0)) .^ (pdn - 1), 1);
Lg = -10:0.5:130; t = (0:12799) / 32000; z60 = zeros(60, 1); fi = [4 8]; fcs = [1000 4000]; cc_seed(3);
pr('\nNH summation (DN), tone vs five-tone complex (1/4-octave spacing, equal rms), dB:\n');
for u = 1:2
  sgn = zeros(size(t)); for k = -2:2, sgn = sgn + sin(2*pi*fcs(u)*2^(k/4)*t + 2*pi*cc_rand) / sqrt(5); end
  e = uni_fb(sgn); e = e(:, 401:1600); Nt = loud(max(periph_hl(T.X(:, fi(u)) * ones(1, numel(Lg)) .* 10 .^ (Lg / 20), 0, Q.pt, z60, z60), 0)); dl = [];
  for Lc = 45:10:85, Nc = mean(loud(max(periph_hl(e * 10 ^ (Lc / 20), 0, Q.pt, z60, z60), 0))); dl(end+1) = interp1(Nt, Lg, Nc) - Lc; end %#ok<AGROW>
  pr('  %d Hz at 45 55 65 75 85 dB SPL: %s\n', fcs(u), sprintf('%+5.1f ', dl));
end
fclose(fd);
end
