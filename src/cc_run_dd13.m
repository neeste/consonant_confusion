function cc_run_dd13(I, id, d, od)
%CC_RUN_DD13  One job of dd13_run (stage 13): aided trials at the Verifit 65-dB insertion gain for an ear with a
%   Speechmap fit, d = 1 'lin' (linear), 2 'ws' (WDRC 10/1000 ms), 3 'wf' (WDRC 5/50 ms); same noise samples and
%   decision-noise draws as the unaided and aided dd12 runs. Writes dd13_<id>_a_<cond>.mat.
CD = {'lin', []; 'ws', [0.010 1.0]; 'wf', [0.005 0.050]}; cond = CD{d, 1};
fo = fullfile(od, sprintf('dd13_%s_a_%s.mat', id, cond)); if exist(fo, 'file'), return; end
q = find(strcmp(I.RX.id, id)); k = find(strcmp({I.VF.id}, id)); [ho, hi, csc] = cc_ear(I, id); Q = I.Q;
gdb = I.VF(k).ig; aid = [];
if ~isempty(CD{d, 2}), crv = interp1(log([250 500 1000 2000 3000 4000 6000]), I.VF(k).cr, log(min(max(Q.cfs(:), 250), 6000)));
  aid = struct('cr', crv(:), 'knee', 20, 'dref', 5, 'init_mean', 1, 'nband', 8, 'ta', CD{d, 2}(1), 'tr', CD{d, 2}(2)); end
[X5, y, tk, NRC, TS] = dd13_gen(Q, ho, hi, I.snr, I.NR, 15100 + q, I.RX.gf, gdb, aid);
[CM, CT] = dd13_rescore(Q, ho, hi, I.snr, I.RX.gf, gdb, X5, y, tk, I.Mi, 15100 + q + 1500, I.thr, I.sigma, I.pa, I.pb, I.rt, csc, {'frm'}, TS, NRC);
sigma = I.sigma; snr = I.snr; thr = I.thr; save(fo, 'CM', 'CT', 'id', 'cond', 'sigma', 'snr', 'thr', 'gdb', 'aid');
end
