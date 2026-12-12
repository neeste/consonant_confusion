function s05_protocol()
%S05_PROTOCOL  Sampling, persisting-confusion and aided-input estimates of Table III and the Results text
%   (est_protocol14.m parts a, c, e and est_unaided14.m of stage 13; part b, the ears needed to separate development
%   variants, is not reported in the manuscript and is left out). Model of record (dd14) and, for part (e), the same
%   model on the earlier Rx input (dd12). Writes work/results/est_protocol14.txt and est_unaided14.txt.
C = cc_paths(); od = fullfile(C.work, 'results'); L = load(fullfile(C.work, 'inputs', 's6_data.mat')); E = L.E; FF = featF([0.02 0 0.02]);
lg = @(p) log(p ./ (1 - p)); il_ = @(x) 1 ./ (1 + exp(-x)); cl = @(p) min(max(p, 0.005), 0.995);
GUe = E.GU - diag(diag(E.GU)); GUe = GUe ./ sum(GUe, 2); pcf = @(M) trace(M) / sum(M(:));
VV = {'dd14', 'dd12'};
ears = find(cellfun(@(id) ~isempty(cc_runfile(VV{1}, id, 'a')), E.id)); nE = numel(ears); Pr = cell(nE, numel(VV)); Yu = cell(nE, 1); Ya = Yu; MU = Yu; MA = Yu;
for r = 1:nE, q = ears(r); id = E.id{q}; Yu{r} = E.Yu(:,:,q); Ya{r} = E.Ya(:,:,q); pm = pcf(Yu{r});
  pd = diag(Yu{r}) ./ sum(Yu{r}, 2); e = Yu{r} - diag(diag(Yu{r})); z = sum(e, 2) == 0; e(z, :) = GUe(z, :); e = e ./ sum(e, 2);
  for v = 1:numel(VV)
    L = load(cc_runfile(VV{v}, id, 'u')); sg = L.sigma(:)'; CU = L.CM; for k = 1:size(CU, 3), CU(:,:,k) = CU(:,:,k) * FF; end
    L = load(cc_runfile(VV{v}, id, 'a')); CA = L.CM; for k = 1:size(CA, 3), CA(:,:,k) = CA(:,:,k) * FF; end
    [~, s] = cc_atpc(CU, sg, pm); Mu = cc_atsg(CU, sg, s); Ma = cc_atsg(CA, sg, s);
    p1 = il_(lg(cl(pd)) + lg(cl(diag(Ma))) - lg(cl(diag(Mu)))); P = e .* (1 - p1); P(logical(eye(10))) = p1; Pr{r, v} = P;
    if v == 1, MU{r} = Mu; MA{r} = Ma; end
  end
end
fd = fopen(fullfile(od, 'est_protocol14.txt'), 'w'); pr = @(varargin) cc_pr(fd, varargin{:});
cc_seed(31); NN = [10 20 40]; B = 400;
% (a) floor and share of observed HD
ho = cell2mat(arrayfun(@(r) hdr(Ya{r}, Pr{r, 1}), (1:nE)', 'UniformOutput', false)); pr('(a) Aided row HD, model of record, %d ears: observed mean %.3f, mean square %.4f\n', nE, mean(ho), mean(ho .^ 2));
fm = zeros(B, 1);
for n = NN
  f1 = zeros(B, 1); f2 = f1; for b = 1:B, h1 = []; h2 = []; for r = 1:nE, X = msamp(Pr{r, 1}, n); X2 = msamp(Pr{r, 1}, n); h1 = [h1; hdr(X, Pr{r, 1})]; h2 = [h2; hdr(X, X2)]; end, f1(b) = mean(h1 .^ 2); f2(b) = mean(h2 .^ 2); fm(b) = mean(h1); end %#ok<AGROW>
  pr('  n = %2d trials per row: floor if the model were exact, mean HD %.3f (mean square %.4f) = %.0f%% of the observed mean square; retest floor (two %d-trial samples) mean square %.4f\n', n, mean(fm), mean(f1), 100 * mean(f1) / mean(ho .^ 2), n, mean(f2));
  if n == 10, f10 = mean(f1); end
  if n > 10, pr('    expected observed mean square at %d trials (model part unchanged): %.4f, of which sampling %.0f%%\n', n, mean(ho .^ 2) - f10 + mean(f1), 100 * mean(f1) / (mean(ho .^ 2) - f10 + mean(f1))); end
end
% (c) criterion 2 with the current model
cc_seed(33);
yv = []; sv = []; su = []; eid = []; uc = []; P1 = [];
for r = 1:nE, na = sum(Ya{r}, 2); y = (na - diag(Ya{r})) >= 3 & na >= 9; pd = diag(Yu{r}) ./ sum(Yu{r}, 2);
  yv = [yv; y]; sv = [sv; 1 - diag(Pr{r, 1})]; su = [su; 1 - pd]; eid = [eid; r * ones(10, 1)]; uc = [uc; pd <= 0.7]; P1 = [P1; diag(Pr{r, 1})]; end %#ok<AGROW>
iu = find(uc); Bb = 2000; ab = zeros(Bb, 4);
for b = 1:Bb, w = cc_randi(nE, nE, 1); ix = cell2mat(arrayfun(@(r) find(eid == r), w, 'UniformOutput', false)); jx = ix(uc(ix) == 1);
  ab(b, :) = [auc(sv(jx), yv(jx)), auc(su(jx), yv(jx)), auc(sv(jx), yv(jx)) - auc(su(jx), yv(jx)), 0];
  w2 = cc_randi(nE, 2 * nE, 1); ix2 = cell2mat(arrayfun(@(r) find(eid == r), w2, 'UniformOutput', false)); jx2 = ix2(uc(ix2) == 1); ab(b, 4) = auc(sv(jx2), yv(jx2)) - auc(su(jx2), yv(jx2)); end
pr('\n(c) Persisting confusions (>= 3 errors of 10 aided trials), %d rows confused unaided (pc <= 0.7)\n', numel(iu));
pr('  model of record AUC %.3f [%.3f %.3f]; unaided row alone %.3f [%.3f %.3f]; difference %+.3f [%+.3f %+.3f] with %d ears, [%+.3f %+.3f] if 80 ears\n', auc(sv(iu), yv(iu)), cc_prctile(ab(:, 1), [2.5 97.5]), auc(su(iu), yv(iu)), cc_prctile(ab(:, 2), [2.5 97.5]), auc(sv(iu), yv(iu)) - auc(su(iu), yv(iu)), cc_prctile(ab(:, 3), [2.5 97.5]), nE, cc_prctile(ab(:, 4), [2.5 97.5]));
for n = [10 20 40], ac = zeros(200, 1); for b = 1:200, ee = sum(cc_rand(numel(iu), n) > P1(iu), 2); ac(b) = auc(sv(iu), ee >= 0.3 * n); end
  pr('  AUC a correct model would reach (its rows as truth, label >= 30%% errors) with %d trials per row: %.3f\n', n, mean(ac)); end
% (e) Rx input: Verifit measured gain vs the earlier input (NAL-R, Verifit target or REAR), same model
D = arrayfun(@(r) mean(hdr(Ya{r}, Pr{r, 1})) - mean(hdr(Ya{r}, Pr{r, 2})), (1:nE)'); ch = find(abs(D) > 0);
pr('\n(e) Aided row HD, Verifit Rx input minus earlier Rx input: mean %+.4f, SE %.4f over %d ears; %d ears changed, mean %+.4f, SE %.4f\n', mean(D), std(D) / sqrt(nE), nE, numel(ch), mean(D(ch)), std(D(ch)) / sqrt(numel(ch)));
s2 = []; for r = 1:nE, s2 = [s2; 1 - diag(Pr{r, 2})]; end, cc_seed(34); ad = zeros(Bb, 1); %#ok<AGROW>
for b = 1:Bb, w = cc_randi(nE, nE, 1); ix = cell2mat(arrayfun(@(r) find(eid == r), w, 'UniformOutput', false)); jx = ix(uc(ix) == 1); ad(b) = auc(sv(jx), yv(jx)) - auc(s2(jx), yv(jx)); end
pr('    criterion-2 AUC, Verifit minus earlier input: %+.3f [%+.3f %+.3f] (paired bootstrap by ear)\n', auc(sv(iu), yv(iu)) - auc(s2(iu), yv(iu)), cc_prctile(ad, [2.5 97.5]));
pr('    earlier input: AUC %.3f\n', auc(s2(iu), yv(iu)));
fclose(fd);
% (d) est_unaided14: share of the aided-prediction error from sampling of the measured unaided rows
fd = fopen(fullfile(od, 'est_unaided14.txt'), 'w'); pr = @(varargin) cc_pr(fd, varargin{:}); cc_seed(41);
for n = [20 40 80]
  hh = [];
  for r = 1:nE
    U = Yu{r} ./ sum(Yu{r}, 2); Mu = MU{r}; Ma = MA{r};
    for b = 1:100
      Ys = msamp(U, n); pd = diag(Ys) ./ sum(Ys, 2); e = Ys - diag(diag(Ys)); z = sum(e, 2) == 0; e(z, :) = GUe(z, :); e = e ./ sum(e, 2);
      p1 = il_(lg(cl(pd)) + lg(cl(diag(Ma))) - lg(cl(diag(Mu)))); P = e .* (1 - p1); P(logical(eye(10))) = p1;
      pd0 = diag(U); e0 = U - diag(diag(U)); z0 = sum(e0, 2) == 0; e0(z0, :) = GUe(z0, :); e0 = e0 ./ sum(e0, 2);
      q1 = il_(lg(cl(pd0)) + lg(cl(diag(Ma))) - lg(cl(diag(Mu)))); P0 = e0 .* (1 - q1); P0(logical(eye(10))) = q1;
      hh = [hh; hdr(P, P0)]; %#ok<AGROW>
    end
  end
  pr('unaided rows with %d trials: mean square row HD between transforms from resampled and measured unaided rows %.4f (%.0f%% of the observed aided mean square %.4f)\n', n, mean(hh .^ 2), 100 * mean(hh .^ 2) / mean(ho .^ 2), mean(ho .^ 2));
end
fclose(fd);
end

function r = trank(s), [ss, o] = sort(s(:)); r0 = (1:numel(ss))'; [~, ~, g] = unique(ss); m = accumarray(g, r0) ./ accumarray(g, 1); r = zeros(numel(s), 1); r(o) = m(g); end
function a = auc(s, y), y = logical(y(:)); s = s(:); r = trank(s); n1 = sum(y); n0 = sum(~y); a = (sum(r(y)) - n1 * (n1 + 1) / 2) / (n1 * n0); end
function X = msamp(P, n), X = zeros(size(P)); m = size(P, 2); for i = 1:size(P, 1), c = cumsum(P(i, :)) / sum(P(i, :)); k = min(1 + sum(bsxfun(@gt, cc_rand(n, 1), c), 2), m); X(i, :) = accumarray(k, 1, [m 1])'; end, end
function h = hdr(A, B), p = A ./ sum(A, 2); q = B ./ sum(B, 2); h = sqrt(max(1 - sum(sqrt(p .* q), 2), 0)); end
