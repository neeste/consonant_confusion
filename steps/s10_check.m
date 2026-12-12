function s10_check()
%S10_CHECK  Compare every value the manuscript quotes with the value reproduced here. A value matches when the
%   reproduced number, rounded to the decimals printed in the manuscript, equals it. Writes work/results/check.md
%   (aggregate values only, no listener-level data).
C = cc_paths(); rd = fullfile(C.work, 'results'); f = @(n) fullfile(rd, n); R = {};
txt = @(n) fileread(f(n)); num = @(s, pat) str2double(regexp(s, pat, 'tokens', 'once'));
S = load(f('cmp_dd14_frm.mat')); ih = find(S.grp == 2); in = find(S.grp == 1); cn = {'b','d','g','k','n','s','sh','t','v','z'};
t14 = txt('cmp_dd14_frm.txt');
% --- Methods
m = txt('methods.txt');
add('Methods', 'NH listeners', '31', num(m, 'NH listeners modeled: (\d+)'));
add('Methods', 'NH ages', '19 to 69, median 36', regexp(m, 'NH listeners modeled: \d+, ages (\d+ to \d+, median [\d.]+)', 'tokens', 'once'));
add('Methods', 'HL ages', '35 to 83, median 68', regexp(m, 'HL ears: \d+, ages (\d+ to \d+, median [\d.]+)', 'tokens', 'once'));
v = sscanf(tk1(m, 'mean thresholds[^:]*: ([\d. ]+)'), '%f')';
addv('Methods', 'mean thresholds 0.25 to 6 kHz (dB HL)', [26.6 29.4 30.1 37.8 45.0 50.6 52.9], v, 1);
add('Methods', 'unaided trials per ear', '171 to 200', regexp(m, 'unaided (\d+ to \d+)', 'tokens', 'once'));
add('Methods', 'aided trials per ear', '67 to 100', regexp(m, 'aided (\d+ to \d+)\n', 'tokens', 'once'));
add('Methods', 'unaided pc range', '0.21 to 0.97', regexp(m, 'unaided pc ([\d.]+ to [\d.]+)', 'tokens', 'once'));
add('Methods', 'unaided pc mean', '0.636', num(m, 'unaided pc [\d.]+ to [\d.]+ \(mean ([\d.]+)\)'));
add('Methods', 'benefit range', '-0.16 to +0.34', strrep(regexp(m, 'benefit ([-+\d.]+ to [-+\d.]+)', 'tokens', 'once'), '-', '-'));
add('Methods', 'benefit mean', '+0.086', num(m, 'benefit [-+\d.]+ to [-+\d.]+ \(mean ([-+\d.]+)\)'));
v = sscanf(tk1(m, 'clipped 1 to 3\) at [\d ]+Hz: ([\d. ]+)'), '%f')';
addv('Methods', 'median CR at 0.25 0.5 1 2 3 4 6 kHz', [1.00 1.00 1.00 1.11 1.11 1.11 1.00], v, 2);
% --- Results A, Table II
pc0 = num(t14, 'ceiling \(lowest noise\) ([\d.]+)'); nc = regexp(t14, 'at the ceiling (\d+) of (\d+)', 'tokens', 'once');
add('Results A', 'NH model mean pc', '0.948', mean(mean(S.PM(in, :))));
add('Results A', 'NH measured mean pc', '0.970', mean(mean(S.PY(in, :))));
add('Results A', 'NH model at sigma 0', '0.961', pc0);
add('Results A', 'NH ears below measured at sigma 0', '25 of 31', sprintf('%s of %s', nc{:}));
sg = S.sgf(ih); add('Results A', 'HL fitted sigma, median', '2.24', median(sg)); add('Results A', 'HL fitted sigma, range', '0 to 6.06', sprintf('%.2f to %.2f', min(sg), max(sg)));
gm = mean(S.PM(ih, :)); gy = mean(S.PY(ih, :));
add('Results A', 'HL group-profile error', '0.058', mean(abs(gm - gy))); add('Results A', 'HL group-profile r', '0.80', cc_corr(gm', gy'));
rr = arrayfun(@(i) cc_corr(S.PM(i, :)', S.PY(i, :)'), ih); add('Results A', 'HL within-ear r', '0.39', mean(rr(~isnan(rr))));
add('Results A', 'HL row SD, model', '0.164', mean(std(S.PM(ih, :), 0, 2))); add('Results A', 'HL row SD, measured', '0.306', mean(std(S.PY(ih, :), 0, 2)));
addv('Table II', 'NH model', [.98 .92 .93 .87 1.00 .94 .98 .94 .98 .94], mean(S.PM(in, :)), 2);
addv('Table II', 'NH measured', [.97 .97 .95 .97 1.00 .94 .97 .97 .98 .98], mean(S.PY(in, :)), 2);
addv('Table II', 'HL model', [.76 .50 .58 .53 .86 .64 .58 .46 .75 .69], gm, 2);
addv('Table II', 'HL measured', [.81 .51 .58 .57 .90 .42 .67 .52 .68 .69], gy, 2);
js = regexp(t14, 'JS \(n = (\d+)[^:]*: model shared sigma ([\d.]+), per-listener sigma ([\d.]+) \| other listeners ([\d.]+) \| own other session ([\d.]+)', 'tokens', 'once');
add('Results A', 'JS listeners', '48', str2double(js{1})); add('Results A', 'JS model, shared sigma', '0.60?', str2double(js{2}));
add('Results A', 'JS model, per-listener sigma', '0.60', str2double(js{3}));
add('Results A', 'JS other listeners', '0.51', str2double(js{4})); add('Results A', 'JS own sessions', '0.29', str2double(js{5}));
pj = regexp(t14, 'pooled JS \(\d+ listeners\): shared sigma ([\d.]+), per-listener sigma ([\d.]+)', 'tokens', 'once');
add('Results A', 'pooled JS, shared sigma', '0.19?', str2double(pj{1})); add('Results A', 'pooled JS, per-listener sigma', '0.19', str2double(pj{2}));
% k_rows (frame-weighted = dd12 unaided rows, the same as dd14 unaided)
if exist(f('k_rows.txt'), 'file')
  k = txt('k_rows.txt'); b = strsplit(k, 'dd12_frm_b000'); kr = b{1}; kf = b{2};
  add('Results A', '/k/ to /t/, measured', '0.26', kv(kf, 'k', 't', 2)); add('Results A', '/k/ to /t/, model', '0.08', kv(kf, 'k', 't', 1));
  add('Results A', '/s/ to /t/, measured', '0.27', kv(kf, 's', 't', 2)); add('Results A', '/s/ to /t/, model', '0.04', kv(kf, 's', 't', 1));
  cs = regexp(kf, 'column sums \(response use\) model ([\d. ]+)\n\s+meas  ([\d. ]+)', 'tokens', 'once');
  cm = sscanf(cs{1}, '%f'); cy = sscanf(cs{2}, '%f'); add('Results A', '/t/ column sum, model', '0.78', cm(8)); add('Results A', '/t/ column sum, measured', '1.19', cy(8));
  add('Results A', '/k/ to /z/, model', '0.09', kv(kf, 'k', 'z', 1)); add('Results A', '/k/ to /z/, measured', '0.02', kv(kf, 'k', 'z', 2));
  add('Frame weighting', 'rowc: /k/ correct', '0.41', kv(kr, 'k', 'k', 1)); add('Frame weighting', 'rowc: /k/ to /z/', '0.18', kv(kr, 'k', 'z', 1));
  add('Frame weighting', 'frm: /k/ correct', '0.53', kv(kf, 'k', 'k', 1)); add('Frame weighting', 'measured /k/ correct', '0.57', kv(kf, 'k', 'k', 2));
  add('Frame weighting', 'rowc: group-profile error', '0.084', num(kr, 'profile MAE ([\d.]+)')); add('Frame weighting', 'rowc: row SD', '0.198', num(kr, 'row SD ([\d.]+)'));
end
if exist(f('k_sum.txt'), 'file')
  k = txt('k_sum.txt'); b = strsplit(k, '=== HL'); p0 = regexp(b{2}, 'sigma 0: P\(/k/ loses to c\): ([^\n]*)', 'tokens', 'once');
  p = str2double(regexp(p0{1}, '[a-z]+ ([\d.]+)', 'tokens')); p(4) = []; add('Frame weighting', 'HL /k/ loses at sigma 0, max over competitors', '<= 0.03', max(p));
end
% --- division of the loss, summation
if exist(f('loss_split.txt'), 'file')
  l = txt('loss_split.txt'); w = sscanf(tk1(l, 'median ho range\s+([\d. ]+)'), '%f')';
  addv('Results B', 'median ho range at 0.25 0.5 0.75 1 kHz (7 to 8 dB)', [7 7 7 7], w(1:4), -1, [7 8]);
  add('Results B', 'median ho range at 3 kHz', '15', w(7)); addv('Results B', 'median ho range at 4 6 8 kHz (22 to 25 dB)', [22 22 22], w(8:10), -1, [22 25]);
  e = sscanf(tk1(l, 'ears range >= 20\s+([\d ]+)'), '%f')'; add('Results B', 'ears with ho range >= 20 dB at 4 kHz', '26', e(8));
  s = str2double(regexp(l, '([-+]\d+\.\d)', 'tokens')); s = [s{:}];
  add('Discussion', 'NH summation at 45 to 85 dB SPL', '-0.4 to +1.5', sprintf('%+.1f to %+.1f', min(s), max(s)));
end
% --- Table III and its text
T = S.T; r = cc_corr(T(:, 4), T(:, 5)); ci = tanh(atanh(r) + [-1 1] * 1.959964 / sqrt(size(T, 1) - 3));
add('Table III', 'aided row HD, model', '0.306', mean(T(:, 1))); add('Table III', 'aided row HD, unaided rows', '0.318', mean(T(:, 2)));
add('Table III', 'ears better than unaided rows', '23 of 40', sprintf('%d of %d', sum(T(:, 1) < T(:, 2)), size(T, 1)));
add('Table III', 'bias of aided pc', '+0.040', mean(T(:, 3))); add('Table III', 'RMSE of aided pc', '0.114', sqrt(mean(T(:, 3) .^ 2)));
add('Table III', 'model benefit', '+0.089', mean(T(:, 4))); add('Table III', 'measured benefit', '+0.086', mean(T(:, 5)));
add('Table III', 'benefit r', '0.61', r); add('Table III', 'benefit r, 95% interval', '0.37 to 0.78', sprintf('%.2f to %.2f', ci));
p = txt('est_protocol14.txt'); u = txt('est_unaided14.txt');
a = regexp(p, 'model of record AUC ([\d.]+) \[([\d.]+) ([\d.]+)\]; unaided row alone ([\d.]+) \[([\d.]+) ([\d.]+)\]; difference ([-+\d.]+) \[([-+\d.]+) ([-+\d.]+)\] with \d+ ears, \[([-+\d.]+) ([-+\d.]+)\]', 'tokens', 'once'); a = str2double(a);
add('Table III', 'persisting confusions AUC, model', '0.647', a(1)); add('Table III', 'AUC 95% interval', '0.557 to 0.745', sprintf('%.3f to %.3f', a(2:3)));
add('Table III', 'AUC, unaided rows', '0.558', a(4)); add('Table III', 'AUC unaided 95% interval', '0.460 to 0.664', sprintf('%.3f to %.3f', a(5:6)));
add('Table III text', 'AUC gain', '+0.089', a(7)); add('Table III text', 'AUC gain interval, 40 ears', '+0.012 to +0.158', sprintf('%+.3f to %+.3f', a(8:9)));
add('Table III text', 'AUC gain interval, 80 ears', '+0.033 to +0.139', sprintf('%+.3f to %+.3f', a(10:11)));
add('Table III text', 'rows confused unaided', '194', num(p, '(\d+) rows confused unaided'));
add('Table III text', 'exact-model AUC, 10 trials', '0.965', num(p, 'with 10 trials per row: ([\d.]+)'));
ms = num(p, 'mean square ([\d.]+)\n'); f10 = num(p, 'n = 10 trials per row: floor[^(]*\(mean square ([\d.]+)\)'); fu = num(u, 'with 20 trials: mean square row HD[^)]* ([\d.]+) \(');
add('Table III text', 'observed mean square row HD', '0.150', ms); add('Table III text', 'sampling floor, 10 aided trials', '0.033', f10);
add('Table III text', 'sampling floor share', '22%', sprintf('%.0f%%', 100 * f10 / ms)); add('Table III text', 'unaided-row sampling (20 trials)', '0.014', fu);
add('Table III text', 'unaided-row sampling share', '9%', sprintf('%.0f%%', 100 * fu / ms)); add('Table III text', 'model error', '0.103', ms - f10 - fu);
add('Table III text', 'model error share', '69%', sprintf('%.0f%%', 100 * (ms - f10 - fu) / ms));
add('Table III text', 'expected mean square at 20 trials', '0.134', num(p, 'at 20 trials \(model part unchanged\): ([\d.]+)'));
add('Table III text', 'expected mean square at 40 trials', '0.125', num(p, 'at 40 trials \(model part unchanged\): ([\d.]+)'));
D = load(f('cmp_dd12_frm_b000.mat')); T2 = D.T;
add('Aided input', 'earlier input: benefit r', '0.57', cc_corr(T2(:, 4), T2(:, 5))); add('Aided input', 'earlier input: RMSE', '0.118', sqrt(mean(T2(:, 3) .^ 2)));
add('Aided input', 'earlier input: row HD', '0.304', mean(T2(:, 1)));
e = regexp(p, 'earlier Rx input: mean ([-+\d.]+), SE ([\d.]+) over \d+ ears; (\d+) ears changed', 'tokens', 'once'); e = str2double(e);
add('Aided input', 'paired HD difference', '0.0025', e(1)); add('Aided input', 'paired HD difference SE', '0.0011', e(2)); add('Aided input', 'ears whose input changed', '20', e(3));
add('Aided input', 'earlier input: AUC', '0.665', num(p, 'earlier input: AUC ([\d.]+)'));
e = str2double(regexp(p, 'Verifit minus earlier input: ([-+\d.]+) \[([-+\d.]+) ([-+\d.]+)\]', 'tokens', 'once'));
add('Aided input', 'paired AUC difference (earlier minus Verifit)', '0.018', -e(1)); add('Aided input', 'paired AUC difference interval', '0.004 to 0.034', sprintf('%.3f to %.3f', -e(3), -e(2)));
% --- Table IV
for c = {{'lin', 'Linear', '0.310', '22', '+0.039', '0.113', '+0.095', '0.61', '0.313'}, {'ws', 'WDRC 10/1000 ms', '0.310', '22', '+0.039', '0.112', '+0.096', '0.62', '0.314'}, {'wf', 'WDRC 5/50 ms', '0.312', '21', '+0.043', '0.113', '+0.089', '0.61', '0.315'}}
  z = c{1}; L = load(f(['cmp_dd13_' z{1} '.mat'])); T4 = L.T; X = load(f(['cmp_dd13_' z{1} 'x.mat']));
  add('Table IV', [z{2} ': ears'], '37', size(T4, 1)); add('Table IV', [z{2} ': row HD'], z{3}, mean(T4(:, 1))); add('Table IV', [z{2} ': better'], z{4}, sum(T4(:, 1) < T4(:, 2)));
  add('Table IV', [z{2} ': bias'], z{5}, mean(T4(:, 3))); add('Table IV', [z{2} ': RMSE'], z{6}, sqrt(mean(T4(:, 3) .^ 2)));
  add('Table IV', [z{2} ': model benefit'], z{7}, mean(T4(:, 4))); add('Table IV', [z{2} ': r'], z{8}, cc_corr(T4(:, 4), T4(:, 5)));
  add('Table IV', [z{2} ': row HD without HL061'], z{9}, mean(X.T(:, 1))); add('Table IV', [z{2} ': r without HL061'], '0.61', cc_corr(X.T(:, 4), X.T(:, 5)));
end
add('Table IV', 'unaided rows as prediction: row HD', '0.322', mean(T4(:, 2))); add('Table IV', 'measured benefit, 37 ears', '+0.090', mean(T4(:, 5)));
% --- leave-one-out
Lo = load(f('cmp_dd14_frm_loo.mat'));
add('Leave-one-out', 'rows filled by the group pattern', '114 of 400', sprintf('%d of %d', sum(Lo.nz), 10 * numel(Lo.nz)));
add('Leave-one-out', 'largest change in any Table III per-ear value', '0', max(abs(Lo.T(:) - S.T(:))));
% --- write
fd = fopen(f('check.md'), 'w'); fprintf(fd, '# Manuscript values against this reproduction\n\n| Section | Quantity | Manuscript | Reproduced | |\n|---|---|---|---|---|\n');
nm = 0; for i = 1:size(R, 1), fprintf(fd, '| %s | %s | %s | %s | %s |\n', R{i, :}); nm = nm + strcmp(R{i, 5}, 'differs'); end
fprintf(fd, '\n%d of %d values differ.\n', nm, size(R, 1)); fclose(fd); fprintf('%d of %d values differ; see %s\n', nm, size(R, 1), f('check.md'));

  function add(sec, q, ms, v)
    if iscell(v), v = v{1}; end
    if ischar(v), rs = v; ok = strcmp(strrep(rs, ' ', ''), strrep(ms, ' ', ''));
    else
      d = regexp(ms, '\.(\d+)', 'tokens', 'once'); if isempty(d), nd = 0; else, nd = numel(d{1}); end
      if any(ms == '%'), nd = 0; end
      if ms(1) == '+' || (v < 0 && ms(1) == '-'), rs = sprintf(['%+.' num2str(nd) 'f'], v); else, rs = sprintf(['%.' num2str(nd) 'f'], v); end
      if strncmp(ms, '<=', 2), ok = v <= str2double(ms(3:end)) + 1e-12; rs = sprintf('%.3f', v);
      else, ok = abs(str2double(rs) - str2double(strrep(ms, '?', ''))) < 1e-9; end
    end
    st = 'ok'; if ~ok, st = 'differs'; end, if any(ms == '?'), st = 'which?'; end
    R(end+1, :) = {sec, q, ms, rs, st};
  end
  function addv(sec, q, mv, v, nd, rng)
    if nd < 0, ok = all(v >= rng(1) & v <= rng(2)); rs = sprintf('%g ', v); ms_ = sprintf('%g to %g', rng);
    else, rs = sprintf(['%.' num2str(nd) 'f '], v); ok = isequal(round(v * 10^nd), round(mv * 10^nd)); ms_ = sprintf(['%.' num2str(nd) 'f '], mv); end
    st = 'ok'; if ~ok, st = 'differs'; end
    R(end+1, :) = {sec, q, strtrim(ms_), strtrim(rs), st};
  end
end

function v = kv(s, c, r, which)
% value of response r in the /c/ row of a k_rows block; which = 1 model, 2 measured
t = regexp(s, ['/' c '/ model ([^\n]*)\n\s+meas  ([^\n]*)'], 'tokens', 'once'); t = t{which};
v = str2double(regexp(t, ['(?:^|\s)' r ' ([\d.]+)'], 'tokens', 'once'));
end

function t = tk1(s, pat)
% first token of the first match of pat in s
t = regexp(s, pat, 'tokens', 'once'); t = t{1};
end
