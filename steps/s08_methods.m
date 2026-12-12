function s08_methods()
%S08_METHODS  Numbers quoted in Methods (listeners, trials, scores, aid compression) and the 95% interval of the
%   benefit correlation (Fisher z). Writes work/results/methods.txt.
C = cc_paths(); in = @(f) fullfile(C.work, 'inputs', f); fd = fopen(fullfile(C.work, 'results', 'methods.txt'), 'w');
pr = @(varargin) cc_pr(fd, varargin{:});
L = load(in('s6_data.mat')); E = L.E; L = load(in('rx.mat')); RX = L.RX; L = load(in('vf.mat')); VF = L.VF; f = L.f;
AG = jsondecode(fileread(in('ages.json'))); H = load(in('fit_hl_dn.mat')); D0 = load(fullfile(C.data, 'qvcv_ccm.mat'));
nh = D0.uids(strncmp(D0.uids, 'NH', 2)); S = load(fullfile(C.work, 'results', 'cmp_dd14_frm.mat')); nhm = S.ids(S.grp == 1);
an = cellfun(@(id) AG.(id), nhm); ah = cellfun(@(id) AG.(id), E.id);
pr('NH listeners modeled: %d, ages %d to %d, median %g\n', numel(nhm), min(an), max(an), median(an));
pr('HL ears: %d, ages %d to %d, median %g\n', numel(E.id), min(ah), max(ah), median(ah));
pr('mean thresholds (dB HL) at %s Hz: %s\n', sprintf('%d ', RX.gf), sprintf('%.1f ', mean(RX.HL)));
nu = squeeze(sum(sum(E.Yu, 1), 2)); na = squeeze(sum(sum(E.Ya, 1), 2));
pr('trials per ear: unaided %d to %d, aided %d to %d\n', min(nu), max(nu), min(na), max(na));
pc = @(M) trace(M) / sum(M(:)); pu = arrayfun(@(q) pc(E.Yu(:,:,q)), 1:numel(E.id)); pa = arrayfun(@(q) pc(E.Ya(:,:,q)), 1:numel(E.id)); b = pa - pu;
pr('unaided pc %.2f to %.2f (mean %.3f); benefit %+.2f to %+.2f (mean %+.3f)\n', min(pu), max(pu), mean(pu), min(b), max(b), mean(b));
CR = cat(1, VF.cr); pr('Speechmap ears: %d; median soft-to-average CR (flagged bands at group median, clipped 1 to 3) at %s Hz: %s\n', numel(VF), sprintf('%d ', f), sprintf('%.2f ', median(CR)));
r = cc_corr(S.T(:, 4), S.T(:, 5)); n = size(S.T, 1); z = atanh(r); ci = tanh(z + [-1 1] * 1.959964 / sqrt(n - 3));
pr('benefit correlation r = %.2f, 95%% interval %.2f to %.2f (Fisher z, %d ears)\n', r, ci, n);
fclose(fd);
end
