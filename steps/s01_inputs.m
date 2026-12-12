function s01_inputs()
%S01_INPUTS  Listener inputs of the model runs, built from the listener data in C.data (see data/README.md):
%   sess_ccm.mat  per-listener, per-session unaided CCMs (QVC_Combined.mat)             [stage 5 sess_ccm.m]
%   s6_data.mat   E.id, E.Yu (20 trials/row), E.Ya (10 trials/row), E.GU for the 40 lab-aid ears
%                 (QVC_Combined.mat, qvcv_ccm.mat)                                    [stage 6 s6_data.m, data part]
%   rx.mat        insertion gains: REAR - REUR, Verifit target, NAL-R (rx_verifit.json, qcls_data.mat) [rx_build.m]
%   vf.mat        Verifit Speechmap 65-dB insertion gain and soft-to-average CR (verifit_io.csv)       [vf_build.m]
%   tone_exc.mat  steady channel envelopes of unit tones at the audiometric frequencies                [tone_exc.m]
%   fit_hl_dn.mat OHC/IHC loss per listener and frequency from threshold and loudness scaling (qcls_data.mat)
%                                                                                                     [fit_hl_dn.m]
%   rthr.mat      rate at NH threshold per channel (T0 from fit_hl_dn)                                     [rthr.m]
%   clean.mat     clean-token log rates for the fixed DTW paths                                [qv_clean.m, .rate]
%   ages.json     copied from C.data
% Each output is compared with the copy in C.data/reference when that folder exists (the stage 13 inputs).
C = cc_paths(); od = fullfile(C.work, 'inputs'); if ~exist(od, 'dir'), mkdir(od); end
dl = @(f) fullfile(C.data, f); out = @(f) fullfile(od, f);
cons = {'b','d','g','k','n','s','sh','t','v','z'};
S = load(dl('QVC_Combined.mat')); D = load(dl('qvcv_ccm.mat'));
% --- sess_ccm
ids = cellstr(S.ID); n = numel(ids); CS = zeros(10, 10, 2, n);
for p = 1:n, for s = 1:2, r = 2 * (p - 1) + s;
  for t = 1:size(S.T_Combined, 2), x = S.T_Combined(r, t); c = find(strcmp(cons, x.consonant)); k = find(strcmp(cons, x.response));
    if ~isempty(c) && ~isempty(k), CS(c, k, s, p) = CS(c, k, s, p) + 1; end, end
end, end
save(out('sess_ccm.mat'), 'CS', 'ids');
% --- s6_data (measured matrices only)
ida = cellstr(S.IDa); lab = find(strncmp(ida, 'HA', 2)); E.id = strrep(ida(lab), 'HA', 'HL'); nE = numel(lab);
E.Ya = zeros(10, 10, nE); E.Yu = zeros(10, 10, nE);
for q = 1:nE
  for t = 1:size(S.Ta_Combined, 2), x = S.Ta_Combined(lab(q), t);
    c = find(strcmp(cons, x.consonant)); k = find(strcmp(cons, x.response)); if ~isempty(c) && ~isempty(k), E.Ya(c, k, q) = E.Ya(c, k, q) + 1; end, end
  j = find(strcmp(D.uids, E.id{q})); E.Yu(:, :, q) = squeeze(D.ccms(j, :, 1:10));
end
hl = ~strncmp(D.uids, 'NH', 2); GU = zeros(10); nh = 0;
for j = find(hl(:))', Y = squeeze(D.ccms(j, :, 1:10)); GU = GU + Y ./ sum(Y, 2); nh = nh + 1; end, E.GU = GU / nh;
save(out('s6_data.mat'), 'E');
% --- rx
RX = rx_build(E, jsondecode(fileread(dl('rx_verifit.json'))), load(dl('qcls_data.mat')), od); save(out('rx.mat'), 'RX');
% --- vf
[VF, f, med] = vf_build(verifit_load(dl('verifit_io.csv'))); save(out('vf.mat'), 'VF', 'f', 'med');
% --- tone_exc, fit_hl_dn, rthr, clean
Q = qv_setup(); f = [250 500 750 1000 1500 2000 3000 4000 6000 8000]; t = (0:6399) / 32000; X = zeros(60, 10);
for i = 1:10, e = uni_fb(sin(2*pi*f(i)*t)); X(:, i) = mean(e(:, 201:800), 2); end
save(out('tone_exc.mat'), 'X', 'f');
fit_hl_dn(Q, X, f, load(dl('qcls_data.mat')), out('fit_hl_dn.mat'));
H = load(out('fit_hl_dn.mat')); T0 = interp1(log(H.f), H.T0, log(min(max(Q.cfs, H.f(1)), H.f(end)))); rt = zeros(60, 1);
for k = 1:60, e = uni_fb(sin(2*pi*Q.cfs(k)*t)); ek = mean(e(k, 201:800)); s = ul_periph_rate(ek * ones(60, 1), T0(k), Q.pt); rt(k) = max(s(k), 0); end
save(out('rthr.mat'), 'rt', 'T0');
C = qv_clean_rate(Q); save(out('clean.mat'), 'C');
copyfile(dl('ages.json'), out('ages.json'));
% --- compare with the stage 13 inputs
rd = dl('reference'); if ~exist(rd, 'dir'), return; end
fprintf('\nInputs compared with %s (max abs difference; 0 = identical):\n', rd);
cmpf(od, rd, 'sess_ccm.mat', {'CS'}); cmpf(od, rd, 's6_data.mat', {'E.Yu', 'E.Ya', 'E.GU', 'E.id'});
cmpf(od, rd, 'rx.mat', {'RX.lab', 'RX.target', 'RX.nalr', 'RX.HL', 'RX.id'}); cmpf(od, rd, 'vf.mat', {'VF', 'f', 'med'});
cmpf(od, rd, 'tone_exc.mat', {'X'}); cmpf(od, rd, 'fit_hl_dn.mat', {'R', 'T0', 'f', 'LT'}); cmpf(od, rd, 'rthr.mat', {'rt', 'T0'});
A = load(fullfile(od, 'clean.mat')); B = load(fullfile(rd, 'clean.mat'));
fprintf('  %-14s %-10s %s\n', 'clean.mat', 'C{:}.rate', cc_diff(cellfun(@(c) c.rate, A.C, 'UniformOutput', false), cellfun(@(c) c.rate, B.C, 'UniformOutput', false)));
end

function cmpf(od, rd, fn, vars)
A = load(fullfile(od, fn)); B = load(fullfile(rd, fn));
for v = 1:numel(vars), a = eval(['A.' vars{v}]); b = eval(['B.' vars{v}]); fprintf('  %-14s %-10s %s\n', fn, vars{v}, cc_diff(a, b)); end
end

function RX = rx_build(E, V, Qc, od)
gf = [250 500 1000 2000 3000 4000 6000]; reur = [56 58 53 58 58 56 45]; fi = [1 2 4 6 7 8 9]; nE = numel(E.id);
qid = arrayfun(@(s) s.name, Qc.id, 'UniformOutput', false);
HL = zeros(nE, 7); LAB = nan(nE, 7); TGT = nan(nE, 7); PSPL = nan(nE, 7);
for q = 1:nE
  id = E.id{q}; HL(q, :) = fillv(Qc.thr(strcmp(qid, id), fi), gf);
  if isfield(V, id)
    l = V.(id).lab(:)'; t = V.(id).target(:)'; th = V.(id).thr_spl(:)';
    if sum(~isnan(l)) >= 5, LAB(q, :) = fillv(l, gf) - reur; end
    if sum(~isnan(t)) >= 5, TGT(q, :) = fillv(t, gf) - reur; end
    if sum(~isnan(th)) >= 5, PSPL(q, :) = fillv(th, gf); end
  end
end
k = [-17 -8 1 -1 -2 -2 -2]; H3 = mean(HL(:, [2 3 4]), 2); NALR = max(0.15 * H3 + 0.31 * HL + k, 0);   % NAL-R
it = find(all(~isnan(TGT), 2)); SURR = nan(nE, 7); SL = nan(nE, 7); B = zeros(3, 7);
fitp = @(rows, j) [ones(numel(rows), 1), HL(rows, j), H3(rows)] \ TGT(rows, j);
for j = 1:7
  b = fitp(it, j); SURR(:, j) = max([ones(nE, 1), HL(:, j), H3] * b, 0); B(:, j) = b;
  for q = it', o = setdiff(it, q); bb = fitp(o, j); SL(q, j) = max([1, HL(q, j), H3(q)] * bb, 0); end
end
SURRL = SURR; SURRL(it, :) = SL(it, :);
RX.id = E.id; RX.gf = gf; RX.reur = reur; RX.HL = HL; RX.lab = LAB; RX.target = TGT; RX.nalr = NALR; RX.surr = SURR; RX.surr_loo = SURRL; RX.B = B; RX.thr_spl = PSPL;
il = find(all(~isnan(LAB), 2)); fd = fopen(fullfile(od, 'rx_summary.txt'), 'w');
fprintf(fd, 'ears: %d lab-aid, %d with VeriFit lab REAR, %d with VeriFit target\n', nE, numel(il), numel(it)); fclose(fd);
end

function y = fillv(v, gf)
v = v(:)'; ok = ~isnan(v); y = interp1(log(gf(ok)), v(ok), log(gf), 'linear', 'extrap'); y(ok) = v(ok);
end

function [VF, f, med] = vf_build(V)
V = V(strcmp({V.aid}, 'lab') & [V.fit] == 1); f = V(1).f;
cr1 = arrayfun(@(v) v.cr(1, :), V, 'UniformOutput', false); CRall = cat(1, cr1{:});
fl1 = arrayfun(@(v) ~cellfun(@isempty, v.flag), V, 'UniformOutput', false); FL = cat(1, fl1{:});
med = arrayfun(@(k) median(CRall(~FL(:, k) & ~isnan(CRall(:, k)), k)), 1:7);
VF = struct('id', {V.id}, 'ig', {V.ig}, 'cr', [], 'nflag', []);
for k = 1:numel(V)
  c = V(k).cr(1, :); fl = FL(k, :) | isnan(c); c(fl) = med(fl); VF(k).cr = min(max(c, 1), 3); VF(k).nflag = sum(fl); VF(k).ig = V(k).ig(2, :);
end
end

function V = verifit_load(fn)
% verifit_io.csv -> struct array, one element per (id, aid, fit), in sorted key order (unique without 'stable').
% strsplit collapses repeated commas (the default in Octave and MATLAB), as in the stage 13 run.
fid = fopen(fn); hdr = strsplit(fgetl(fid), ','); L = {}; while true, l = fgetl(fid); if ~ischar(l), break; end, L{end+1, 1} = l; end, fclose(fid); %#ok<AGROW>
num = @(s) str2double(s); V = struct('id', {}, 'aid', {}, 'fit', {}, 'source', {}, 'f', {}, 'ig', {}, 'cr', {}, 'flag', {});
rows = cellfun(@(l) strsplit(l, ','), L, 'UniformOutput', false); col = @(n) find(strcmp(hdr, n));
key = cellfun(@(r) sprintf('%s|%s|%s', r{col('id')}, r{col('aid')}, r{col('fit')}), rows, 'UniformOutput', false); [u, ~, j] = unique(key);
for k = 1:numel(u)
  R = rows(j == k); r1 = R{1}; v.id = r1{col('id')}; v.aid = r1{col('aid')}; v.fit = num(r1{col('fit')}); v.source = r1{col('source')};
  v.f = cellfun(@(r) num(r{col('freq')}), R)'; g = @(n) cellfun(@(r) num(r{col(n)}), R)';
  v.ig = [g('ig_soft'); g('ig_avg'); g('ig_loud')]; v.cr = [g('cr_soft_avg'); g('cr_avg_loud'); g('cr_soft_loud')];
  v.flag = cellfun(@(r) strjoin(r(col('flag'):end), ','), R, 'UniformOutput', false)'; V(end+1) = v; %#ok<AGROW>
end
end

function fit_hl_dn(Q, X, f, S, fo)
% OHC (ho) and IHC (hi) loss per listener and audiometric frequency: grid search fitting threshold (weight 10) and
% the 10 loudness-scaling levels with the DN loudness read-out of the unified-loudness model of record.
ids = {S.id.name}; nh = strncmp(ids, 'NH', 2);
ELC = squeeze(mean(S.ellc, 2)); Lnh = squeeze(mean(ELC(nh, :, :), 1)); tnh = mean(S.thr(nh, :));
ret = interp1(log([250 500 1000 2000 3000 4000 6000 8000]), [17.5 9.5 5.5 11.5 13 15 16 15.5], log(f));   % ISO 389-2 RETSPL
T0 = ret + tnh; Lg = -10:0.5:150; hos = 0:2:80; his = 0:2:70;
zc = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60)'; dz = zc(2) - zc(1); Wd = exp(-0.5 * ((zc - zc') / 3.51) .^ 2); s0 = 10 ^ 0.592; pdn = 2.117;
loud = @(s) sum(s .* ((s + s0) ./ (max(dz * (Wd * s), 1e-12) + s0)) .^ (pdn - 1), 1);
LT = nan(10, numel(hos), numel(his), 11);
for i = 1:10
  Nn = loud(max(periph_hl(X(:, i) * ones(1, numel(Lg)) .* 10 .^ (Lg / 20) / 10^(0/20), 0, Q.pt, zeros(60, 1), zeros(60, 1)), 0));
  tgt = interp1(Lg, Nn, [T0(i) Lnh(i, :)]);
  for a = 1:numel(hos), for b = 1:numel(his)
    Ni = loud(max(periph_hl(X(:, i) * ones(1, numel(Lg)) .* 10 .^ (Lg / 20), 0, Q.pt, hos(a) * ones(60, 1), his(b) * ones(60, 1)), 0));
    Ni = cummax(Ni) + (1:numel(Lg)) * 1e-9; LT(i, a, b, :) = interp1(Ni, Lg, tgt, 'linear', NaN);
  end, end
end
R = struct('id', {}, 'ho', {}, 'hi', {}, 'rms', {}, 'rmsthr', {});
for q = 1:numel(ids)
  ho = zeros(1, 10); hi = ho; e = ho; et = ho;
  for i = 1:10
    obs = [T0(i) + S.thr(q, i) - tnh(i), squeeze(ELC(q, i, :))']; wts = [10 ones(1, 10)];
    Dd = squeeze(LT(i, :, :, :)); err = sum(bsxfun(@times, (Dd - reshape(obs, 1, 1, 11)) .^ 2, reshape(wts, 1, 1, 11)), 3);
    err(isnan(err)) = inf; [~, k] = min(err(:)); [a, b] = ind2sub(size(err), k);
    ho(i) = hos(a); hi(i) = his(b); r = squeeze(Dd(a, b, :))' - obs; e(i) = sqrt(mean(r(2:end) .^ 2)); et(i) = r(1);
  end
  R(q) = struct('id', ids{q}, 'ho', ho, 'hi', hi, 'rms', e, 'rmsthr', et);
end
save(fo, 'R', 'f', 'T0', 'Lnh', 'tnh', 'hos', 'his', 'LT');
end
