function s04_score()
%S04_SCORE  Score the model runs (cmp_backend.m, score_dd12/13/14.m, loo_backend.m of stage 13). Writes to
%   work/results: cmp_<tag>.txt (the printed summary) and cmp_<tag>.mat for
%     dd14_frm        model of record: unaided dd12; aided = Verifit 65-dB insertion gain, linear (dd13 lin) for the
%                     37 ears with a Speechmap fit, earlier input (dd12 aided, NAL-R) for HL042, HL047, HL068
%                     [Results A, Table II, Table III]
%     dd14x_frm       the same without HL061                                                    [Table IV note]
%     dd14_frm_loo    group unaided error pattern recomputed without the held-out ear              [Section D]
%     dd12_frm_b000   model of record on the earlier Rx input (REAR - REUR, target, NAL-R)   [Table III, aided input]
%     dd13_<c>, dd13_<c>x  c = old (earlier input), lin, ws, wf; 37 Verifit ears; x = without HL061   [Table IV]
%     dd11_rowc_b000  per-row distance with the expected noise term removed (stage 11), if s03 ran it [frame weighting]
C = cc_paths(); od = fullfile(C.work, 'results'); if ~exist(od, 'dir'), mkdir(od); end
nx = @(f) @(id, c) cc_if(~strcmp(id, 'HL061'), f(id, c));
cc_score('dd12_frm_b000', @(id, c) cc_runfile('dd12', id, c), od);
d14 = @(id, c) cc_runfile('dd14', id, c);
cc_score('dd14_frm', d14, od); cc_score('dd14_frm_loo', d14, od, 1); cc_score('dd14x_frm', nx(d14), od);
for cond = {'old', 'lin', 'ws', 'wf'}
  f = @(id, c) cc_runfile('dd13', id, c, cond{1}); cc_score(['dd13_' cond{1}], f, od); cc_score(['dd13_' cond{1} 'x'], nx(f), od);
end
if ~isempty(cc_runfile('dd11', 'HL005', 'u')), cc_score('dd11_rowc_b000', @(id, c) cc_runfile('dd11', id, c), od); end
end
