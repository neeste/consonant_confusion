function S = cc_score(tag, ffun, rd, loo)
%CC_SCORE  Score one back end from its per-ear confusion counts (cmp_backend.m / loo_backend.m, stage 13).
%   tag   name of the outputs, rd/cmp_<tag>.txt and rd/cmp_<tag>.mat
%   ffun  @(id, cond) -> file name of the model counts (CM 10 x 10 x ns, sigma), '' when absent; cond 'u' or 'a'
%   loo   1: the group unaided error pattern that fills error-free unaided rows of the aided transform is
%         recomputed without the held-out listener (loo_backend.m); default 0 (cmp_backend.m)
%   Feature stage featF([0.02 0 0.02]) on all model matrices. Listener inputs from C.work/inputs.
if nargin < 4, loo = 0; end
C = cc_paths(); in = @(f) fullfile(C.work, 'inputs', f);
D0 = load(fullfile(C.data, 'qvcv_ccm.mat')); SC = load(in('sess_ccm.mat')); L = load(in('s6_data.mat')); E = L.E; FF = featF([0.02 0 0.02]);
lg = @(p) log(p ./ (1 - p)); il_ = @(x) 1 ./ (1 + exp(-x)); cl = @(p) min(max(p, 0.005), 0.995); cn = {'b','d','g','k','n','s','sh','t','v','z'};
off = ~eye(10); ep = @(M) M(off) / sum(M(off)); GUe = E.GU - diag(diag(E.GU)); GUe = GUe ./ sum(GUe, 2);
ids = {}; grp = []; Y = {}; CU = {}; CA = {}; YA = {}; YS = {}; sg = [];
for j = 1:numel(D0.uids), id = D0.uids{j}; fu = ffun(id, 'u'); if isempty(fu) || ~exist(fu, 'file'), continue; end
  if strncmp(id, 'HL', 2), q = find(strcmp(E.id, id)); if isempty(q), continue; end, y = E.Yu(:,:,q); g = 2; else, y = squeeze(D0.ccms(j, :, 1:10)); g = 1; end
  L = load(fu); Cm = L.CM; sg = L.sigma(:)'; for k = 1:size(Cm, 3), Cm(:,:,k) = Cm(:,:,k) * FF; end
  ids{end+1} = id; grp(end+1) = g; Y{end+1} = y; CU{end+1} = Cm; js_ = find(strcmp(SC.ids, id)); %#ok<AGROW>
  if isempty(js_), YS{end+1} = []; else, YS{end+1} = SC.CS(:,:,:,js_); end %#ok<AGROW>
  fa = ffun(id, 'a'); CA{end+1} = []; YA{end+1} = []; %#ok<AGROW>
  if g == 2 && ~isempty(fa) && exist(fa, 'file'), L = load(fa); Cm = L.CM; for k = 1:size(Cm, 3), Cm(:,:,k) = Cm(:,:,k) * FF; end, CA{end} = Cm; YA{end} = E.Ya(:,:,q); end
end
n = numel(ids); pc = @(M) trace(M) / sum(M(:)); pm = cellfun(pc, Y); PM = zeros(n, 10); PY = PM; sgf = zeros(1, n); ceil0 = zeros(1, n);
for i = 1:n, [M, sgf(i)] = cc_atpc(CU{i}, sg, pm(i)); PM(i, :) = diag(M)'; PY(i, :) = (diag(Y{i}) ./ sum(Y{i}, 2))'; ceil0(i) = pc(CU{i}(:,:,1)); end
fd = fopen(fullfile(rd, sprintf('cmp_%s.txt', tag)), 'w'); pr = @(varargin) cc_pr(fd, varargin{:});
ih = find(grp == 2); inh = find(grp == 1);
pr('%s: %d NH, %d HL. Columns %s\n', tag, numel(inh), numel(ih), strjoin(cn, ' '));
pr('NH model %s | ceiling (lowest noise) %.3f, at the ceiling %d of %d\nNH meas  %s\n', sprintf('%5.2f', mean(PM(inh, :))), mean(ceil0(inh)), sum(ceil0(inh) < pm(inh)), numel(inh), sprintf('%5.2f', mean(PY(inh, :))));
rr = arrayfun(@(i) cc_corr(PM(i, :)', PY(i, :)'), ih);
pr('HL model %s | within-ear r %.2f, row SD %.3f (measured %.3f)\nHL meas  %s\n', sprintf('%5.2f', mean(PM(ih, :))), mean(rr(~isnan(rr))), mean(std(PM(ih, :), 0, 2)), mean(std(PY(ih, :), 0, 2)), sprintf('%5.2f', mean(PY(ih, :))));
% JS (Cheema metric): shared sigma matched to group-mean pc, and per-listener sigma
A4 = cat(4, CU{:}); [~, s0] = cc_atpc(reshape(mean(A4 ./ sum(A4, 2), 4), 10, 10, []), sg, mean(pm));
Js = nan(n, 1); Jl = Js; Jo = Js; Jss = Js; Mp = cell(n, 1); Ml = Mp; allY = cat(3, Y{:}); allY = allY ./ sum(allY, 2);
for i = 1:n, Mp{i} = cc_atsg(CU{i}, sg, s0); Ml{i} = cc_atpc(CU{i}, sg, pm(i)); y = Y{i}; Ss = YS{i};
  if sum(y(off)) >= 5 && ~isempty(Ss) && sum(sum(Ss(:,:,1) .* off)) > 0 && sum(sum(Ss(:,:,2) .* off)) > 0
    Js(i) = cc_js(ep(y), ep(Mp{i})); Jl(i) = cc_js(ep(y), ep(Ml{i})); Jo(i) = cc_js(ep(y), ep(mean(allY(:,:,setdiff(1:n, i)), 3))); Jss(i) = cc_js(ep(Ss(:,:,1)), ep(Ss(:,:,2))); end, end
sel = ~isnan(Js); pH = mean(allY, 3); pS = mean(cat(3, Mp{:}), 3); pL = mean(cat(3, Ml{:}), 3);
pr('JS (n = %d with >= 5 errors, errors in both sessions): model shared sigma %.3f, per-listener sigma %.3f | other listeners %.3f | own other session %.3f\n', sum(sel), mean(Js(sel)), mean(Jl(sel)), mean(Jo(sel)), mean(Jss(sel)));
pr('pooled JS (%d listeners): shared sigma %.3f, per-listener sigma %.3f\n', n, cc_js(ep(pH), ep(pS)), cc_js(ep(pH), ep(pL)));
% aided, HL lab-aid ears: transform onto measured unaided rows, sigma fitted to unaided pc
T = []; hlD = ~strncmp(D0.uids, 'NH', 2); nhD = sum(hlD); dG = []; nz = []; Pr_ = {};
for t = 1:numel(ih), i = ih(t); if isempty(CA{i}), continue; end
  Yu = Y{i}; Ya = YA{i}; Mu = cc_atsg(CU{i}, sg, sgf(i)); Ma = cc_atsg(CA{i}, sg, sgf(i));
  jl = find(strcmp(D0.uids, ids{i})); Yi = squeeze(D0.ccms(jl, :, 1:10)); Gi = (nhD * E.GU - Yi ./ sum(Yi, 2)) / (nhD - 1);
  if loo, G0 = Gi; else, G0 = E.GU; end, Ge = G0 - diag(diag(G0)); Ge = Ge ./ sum(Ge, 2); dG(end+1) = max(max(abs(Ge - GUe))); %#ok<AGROW>
  pd = diag(Yu) ./ sum(Yu, 2); e = Yu - diag(diag(Yu)); z = sum(e, 2) == 0; nz(end+1) = sum(z); e(z, :) = Ge(z, :); e = e ./ sum(e, 2); %#ok<AGROW>
  p1 = il_(lg(cl(pd)) + lg(cl(diag(Ma))) - lg(cl(diag(Mu)))); Pr = e .* (1 - p1); Pr(logical(eye(10))) = p1; Pu0 = e .* (1 - pd); Pu0(logical(eye(10))) = pd;
  T(end+1, :) = [mean(hd_rows(Ya, Pr)), mean(hd_rows(Ya, Pu0)), pc(Ya) - mean(p1), mean(diag(Ma)) - mean(diag(Mu)), pc(Ya) - pc(Yu)]; Pr_{end+1} = Pr; %#ok<AGROW>
end
if ~isempty(T), pr('aided (%d ears): transform row HD %.3f (unaided %.3f), better in %d | bias %+.3f RMSE %.3f | model benefit %+.3f (measured %+.3f), r %.2f\n', size(T, 1), mean(T(:, 1)), mean(T(:, 2)), sum(T(:, 1) < T(:, 2)), mean(T(:, 3)), sqrt(mean(T(:, 3) .^ 2)), mean(T(:, 4)), mean(T(:, 5)), cc_corr(T(:, 4), T(:, 5))); end
fclose(fd);
S = struct('ids', {ids}, 'grp', grp, 'PM', PM, 'PY', PY, 'sgf', sgf, 'Js', Js, 'Jl', Jl, 'Jo', Jo, 'T', T, 's0', s0, 'nz', nz, 'dG', dG, 'loo', loo);
save(fullfile(rd, sprintf('cmp_%s.mat', tag)), '-struct', 'S');
end
