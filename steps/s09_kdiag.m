function s09_kdiag(stag)
%S09_KDIAG  Where /k/ trials are decided (k_contrib.m, k_sum.m, k_contrib2.m, k_sum2.m of stage 13): Fig. 3 and the
%   frame-weighting paragraph of Results. Per-row distance with the expected decision-noise term removed ('rowc'),
%   each ear unaided at its fitted sigma from cmp_<stag>.mat (default dd11_rowc_b000; the stage 13 draft used
%   cmp_dd9_b000 of stage 12, the same distance), on the ear's stored noisy trials (regenerated with dd13_gen),
%   32 /k/ trials x 32 decision-noise draws (randn state 7000 + ear index), 1 + 32 draws for k_contrib2.
%   Also the group /k/, /s/, /sh/, /t/ rows of the rowc and frame-weighted models (k_rows.m).
%   Writes work/results/k_sum.txt, k_sum.mat (Fig. 3 maps, cfs) and k_rows.txt.
if nargin < 1, stag = 'dd11_rowc_b000'; end
C = cc_paths(); rd = fullfile(C.work, 'results'); I = cc_model_inputs(C); M = load(fullfile(rd, ['cmp_' stag '.mat']));
Q = I.Q; Q20 = Q; Q20.P.seg_s = 0.020; kc = 4; kt = [7 8]; tc = ceil((1:20) / 2); band = [0 500 1000 2000 4000 1e5]; nb = 5; Mi = 32;
bi = zeros(60, 1); for b = 1:nb, bi(Q.cfs >= band(b) & Q.cfs < band(b+1)) = b; end; Bs = sparse(1:60, bi, 1, 60, nb);
J = I.jobs; n = numel(M.ids); O1 = cell(n, 1); O2 = cell(n, 1);
parfor q = 1:n
  id = M.ids{q}; j = find(strcmp({J.id}, id) & strcmp({J.cn}, 'u')); sg = M.sgf(q); [ho, hi, csc] = cc_ear(I, id);
  T = cell(20, 1); for c = 1:10, for t = 1:2, T{2*(c-1)+t} = qv_rate_hl(Q.tok{c, t}, Q20, ho, hi, [], []); end, end
  nr = mean(exp(qv_rate_hl(10^(-I.snr(kc)/20) * Q.noise(1:48000), Q20, ho, hi, [], [])) - 0.1, 1);
  [X5, y, tk] = dd13_gen(Q, ho, hi, I.snr, I.NR, J(j).seed, I.RX.gf, [], []);
  O1{q} = kc1(X5, y, tk, T, nr, sg, csc, I, kc, kt, tc, Mi, 7000 + q); O1{q}.id = id; O1{q}.grp = M.grp(q); O1{q}.sg = sg;
  O2{q} = kc2(X5, y, tk, T, nr, sg, csc, I, kc, kt, tc, Mi, 7000 + q, Bs, nb); O2{q}.id = id; O2{q}.grp = M.grp(q);
end
O = [O1{:}]; P = [O2{:}]; lb = {'b','d','g','k','n','s','sh','t','v','z'}; gn = {'NH', 'HL'};
fd = fopen(fullfile(rd, 'k_sum.txt'), 'w'); pr = @(varargin) cc_pr(fd, varargin{:});
z = zeros(60, 1); TN = {qv_rate_hl(Q.tok{4, 1}, Q20, z, z, [], []), qv_rate_hl(Q.tok{4, 2}, Q20, z, z, [], [])};
pr('k_contrib: fitted sigma from cmp_%s\n', stag); MAP = cell(2, 2); MAPc = MAP;
for g = [2 1]
  ix = find([O.grp] == g); ne = sum(cat(1, O(ix).ne), 1); nc = sum(cat(1, O(ix).nc), 1); win = sum(cat(1, O(ix).win), 1);
  pr('\n%s: %d ears, /k/ errors %d of %d decisions | winners: %s\n', gn{g}, numel(ix), sum(ne), sum(ne + nc), lbl(lb, win, '%d'));
  for t = 1:2
    De = zeros(size(O(ix(1)).De{t})); Dc = De; for r = ix, De = De + O(r).De{t}; Dc = Dc + O(r).Dc{t}; end
    De = De / max(ne(t), 1); Dc = Dc / max(nc(t), 1); MAP{g, t} = De; MAPc{g, t} = Dc;
    bs = arrayfun(@(k) sum(sum(De(:, Q.cfs >= band(k) & Q.cfs < band(k+1)))), 1:5); bc = arrayfun(@(k) sum(sum(Dc(:, Q.cfs >= band(k) & Q.cfs < band(k+1)))), 1:5);
    pr('token %d: errors %d, mean d_correct - d_winner %.3f; by band <0.5 0.5-1 1-2 2-4 >4 kHz: %s\n', t, ne(t), sum(De(:)), sprintf('%+.3f ', bs));
    pr('         correct %d, mean d_correct - d_nearest wrong %.3f; by band: %s\n', nc(t), sum(Dc(:)), sprintf('%+.3f ', bc));
    pr('         error map by frame (sum over channels): %s\n', sprintf('%+.2f ', sum(De, 2)));
  end
end
cfs = Q.cfs; save(fullfile(rd, 'k_sum.mat'), 'MAP', 'MAPc', 'TN', 'cfs');
pr('\nk_contrib2 (D = d_k - d_c, negative favours /k/)\n');
for g = [2 1]
  ix = find([P.grp] == g); D0 = cat(1, P(ix).D0); D = cat(1, P(ix).D); tot0 = sum(D0, 3); totN = sum(D, 4);
  pr('\n=== %s, %d ears ===\n', gn{g}, numel(ix));
  [~, w] = max(totN, [], 3); oth = max(totN(:, :, [1:3 5:10]), [], 3); Pw = zeros(1, 10); for c = 1:10, Pw(c) = mean(w(:) == c & oth(:) > 0); end
  pr('P(trial goes to c) with noise: %s\n', lbl(lb, Pw, '%.3f'));
  pr('sigma 0: P(/k/ loses to c): %s\n', lbl(lb, mean(tot0 > 0, 1), '%.3f'));
  pr('%-3s %8s %8s | margin by band (sigma 0), <.5 .5-1 1-2 2-4 >4 | noise SD by band | mean D with noise by band\n', 'c', 'm0', 'sd');
  for c = [1:3 5:10]
    sd = squeeze(std(totN(:, :, c), 0, 2)); sdb = squeeze(mean(std(D(:, :, c, :), 0, 2), 1));
    mb = squeeze(mean(D0(:, c, :), 1)); mn = squeeze(mean(mean(D(:, :, c, :), 2), 1));
    pr('%-3s %+8.3f %8.3f | %s | %s | %s\n', lb{c}, mean(tot0(:, c)), mean(sd), sprintf('%+7.3f', mb), sprintf('%7.3f', sdb), sprintf('%+7.3f', mn));
  end
end
fclose(fd);
% k_rows: group-mean HL rows of the rowc and frame-weighted models (unaided, fitted sigma, feature stage)
FF = featF([0.02 0 0.02]); L = load(fullfile(C.work, 'inputs', 's6_data.mat')); E = L.E;
fd = fopen(fullfile(rd, 'k_rows.txt'), 'w'); pr = @(varargin) cc_pr(fd, varargin{:});
for v = {{'dd11_rowc_b000', 'dd11'}, {'dd12_frm_b000', 'dd12'}}
  S = load(fullfile(rd, ['cmp_' v{1}{1} '.mat'])); ih = find(S.grp == 2); MM = zeros(10); YY = MM;
  for i = ih
    L = load(cc_runfile(v{1}{2}, S.ids{i}, 'u')); sg = L.sigma(:)'; s = min(max(S.sgf(i), sg(1)), sg(end)); k = min(find(sg <= s, 1, 'last'), numel(sg) - 1); w = (s - sg(k)) / (sg(k+1) - sg(k));
    Mx = (1 - w) * L.CM(:,:,k) * FF + w * L.CM(:,:,k+1) * FF; MM = MM + Mx ./ sum(Mx, 2); q = find(strcmp(E.id, S.ids{i})); y = E.Yu(:,:,q); YY = YY + y ./ sum(y, 2);
  end
  MM = MM / numel(ih); YY = YY / numel(ih);
  pr('\n%s: profile MAE %.3f, row SD %.3f\n', v{1}{1}, mean(abs(mean(S.PM(ih, :)) - mean(S.PY(ih, :)))), mean(std(S.PM(ih, :), 0, 2)));
  for c = [4 6 7 8], pr('  /%s/ model %s\n        meas  %s\n', lb{c}, lbl(lb, MM(c, :), '%.2f'), lbl(lb, YY(c, :), '%.2f')); end
  pr('  column sums (response use) model %s\n                          meas  %s\n', sprintf('%.2f ', sum(MM, 1)), sprintf('%.2f ', sum(YY, 1)));
end
fclose(fd);
end

function s = lbl(lb, v, fmt), s = strjoin(arrayfun(@(k) sprintf(['%s ' fmt], lb{k}, v(k)), 1:numel(v), 'UniformOutput', false), '  '); end

function o = kc1(X5, y, tk, T, nr, sg, csc, I, kc, kt, tc, Mi, seed)
% k_contrib.m for one ear
cc_seed(seed); De = {zeros(size(T{7})), zeros(size(T{8}))}; Dc = De; ne = [0 0]; nc = [0 0]; win = zeros(1, 10);
for n = find(y(:)' == kc)
  i = tk(n); n20 = size(T{i}, 1); ii = i - 6;
  R5 = exp(double(reshape(X5(n, 1:4*n20, :), 4*n20, 60))) - 0.1; R0 = reshape(mean(reshape(R5, 4, n20, 60), 1), n20, 60); X0 = log(R0 + 0.1);
  W = double(bsxfun(@rdivide, R0, nr) > I.thr & bsxfun(@gt, R0, I.rt(:).'));
  for m = 1:Mi
    X = X0 + sg * bsxfun(@times, cc_randn(n20, 60), csc(:).'); Cj = cell(20, 1); d = zeros(20, 1);
    for j = 1:20
      a = I.pa{i, j}; b = I.pb{i, j}; E = ((X(a, :) - T{j}(b, :)) .^ 2 - sg ^ 2 * (csc(:).' .^ 2)) .* W(a, :) / numel(a);
      Cj{j} = sparse(a(:), (1:numel(a))', 1, n20, numel(a)) * E; d(j) = sum(Cj{j}(:));
    end
    [~, jw] = min(d); [~, jk] = min(d(kt)); jk = kt(jk);
    if tc(jw) ~= kc, De{ii} = De{ii} + full(Cj{jk} - Cj{jw}); ne(ii) = ne(ii) + 1; win(tc(jw)) = win(tc(jw)) + 1;
    else, oo = find(tc ~= kc); [~, jr] = min(d(oo)); jr = oo(jr); Dc{ii} = Dc{ii} + full(Cj{jk} - Cj{jr}); nc(ii) = nc(ii) + 1; end
  end
end
o = struct('ne', ne, 'nc', nc, 'win', win, 'De', {De}, 'Dc', {Dc});
end

function o = kc2(X5, y, tk, T, nr, sg, csc, I, kc, kt, tc, Mi, seed, Bs, nb)
% k_contrib2.m for one ear (error maps by winner not kept)
cc_seed(seed); ix = find(y(:)' == kc); nt = numel(ix); D = zeros(nt, Mi, 10, nb, 'single'); D0 = zeros(nt, 10, nb);
for u = 1:nt
  n = ix(u); i = tk(n); n20 = size(T{i}, 1);
  R5 = exp(double(reshape(X5(n, 1:4*n20, :), 4*n20, 60))) - 0.1; R0 = reshape(mean(reshape(R5, 4, n20, 60), 1), n20, 60); X0 = log(R0 + 0.1);
  W = double(bsxfun(@rdivide, R0, nr) > I.thr & bsxfun(@gt, R0, I.rt(:).'));
  for m = 0:Mi
    if m == 0, X = X0; s2 = 0; else, X = X0 + sg * bsxfun(@times, cc_randn(n20, 60), csc(:).'); s2 = sg ^ 2; end
    Cj = cell(20, 1); d = zeros(20, 1);
    for j = 1:20
      a = I.pa{i, j}; b = I.pb{i, j}; E = ((X(a, :) - T{j}(b, :)) .^ 2 - s2 * (csc(:).' .^ 2)) .* W(a, :) / numel(a);
      Cj{j} = sparse(a(:), (1:numel(a))', 1, n20, numel(a)) * E; d(j) = sum(Cj{j}(:));
    end
    [~, jk] = min(d(kt)); jk = kt(jk);
    for c = 1:10
      jj = 2*c - [1 0]; [~, jc] = min(d(jj)); jc = jj(jc); if c == kc, jc = setdiff(kt, jk); end
      G = Cj{jk} - Cj{jc};
      if m == 0, D0(u, c, :) = full(sum(G * Bs, 1)); else, D(u, m, c, :) = full(sum(G * Bs, 1)); end
    end
  end
end
o = struct('D', D, 'D0', D0);
end
