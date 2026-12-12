function s06_figdata()
%S06_FIGDATA  Data for Figs. 2 and 4 (fig2_json.m and benefit_csv.m of stage 13).
%   figures/data/fig2_profile.json  group means and SEs of proportion correct by consonant, model and measured
%   work/results/benefit_dd14_frm.csv  per-ear measured and model aided benefit (listener-level; not distributed)
C = cc_paths(); od = fullfile(C.work, 'results'); S = load(fullfile(od, 'cmp_dd14_frm.mat')); cn = {'b','d','g','k','n','s','sh','t','v','z'};
J = struct('consonants', {cn}); nm = {'nh', 'hl'};
for g = 1:2, i = S.grp == g; n = sum(i);
  J.(nm{g}) = struct('n', n, 'model_mean', mean(S.PM(i, :)), 'model_se', std(S.PM(i, :)) / sqrt(n), 'meas_mean', mean(S.PY(i, :)), 'meas_se', std(S.PY(i, :)) / sqrt(n));
  fprintf('%s n=%d\n model %s\n meas  %s\n', nm{g}, n, sprintf('%5.2f', mean(S.PM(i,:))), sprintf('%5.2f', mean(S.PY(i,:))));
end
fid = fopen(fullfile(C.root, 'figures', 'data', 'fig2_profile.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
L = load(fullfile(C.work, 'inputs', 's6_data.mat')); E = L.E; L = load(fullfile(C.work, 'inputs', 'vf.mat')); vid = {L.VF.id};
ih = find(S.grp == 2); ida = S.ids(ih(arrayfun(@(i) ~isempty(cc_runfile('dd14', S.ids{i}, 'a')), ih))); assert(numel(ida) == size(S.T, 1));
pc = @(M) trace(M) / sum(M(:)); fd = fopen(fullfile(od, 'benefit_dd14_frm.csv'), 'w');
fprintf(fd, 'id,meas_unaided_pc,meas_aided_pc,meas_benefit,model_benefit,rx_source,hl061_flag\n');
for k = 1:numel(ida), q = find(strcmp(E.id, ida{k})); u = pc(E.Yu(:,:,q)); a = pc(E.Ya(:,:,q)); assert(abs((a - u) - S.T(k, 5)) < 1e-12);
  src = 'nalr'; if any(strcmp(vid, ida{k})), src = 'verifit'; end
  fprintf(fd, '%s,%.4f,%.4f,%.4f,%.4f,%s,%d\n', ida{k}, u, a, a - u, S.T(k, 4), src, strcmp(ida{k}, 'HL061'));
end, fclose(fd);
fprintf('%d ears; mean model %+.3f, measured %+.3f, r %.2f\n', size(S.T, 1), mean(S.T(:,4)), mean(S.T(:,5)), cc_corr(S.T(:,4), S.T(:,5)));
end
