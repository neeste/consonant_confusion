function cc_run_dd12(I, J, od)
%CC_RUN_DD12  One job of dd2_run (stage 9) and dd12_run (stage 13): the 320 noisy trials of qv_hl_dd2 (seed J.seed),
%   scored by its own back end (dd2_<id>_<cn>_pub.mat, sigma 0.5 to 2.8) and by the model of record
%   (frame-weighted distance, sigma 0 to 10, back-end seed J.seed + 1500; dd12_<id>_<cn>_frm_b000.mat).
fo = fullfile(od, sprintf('dd12_%s_%s_frm_b000.mat', J.id, J.cn)); if exist(fo, 'file'), return; end
[ho, hi, csc] = cc_ear(I, J.id); id = J.id; cn = J.cn; gdb = J.gdb; snr = I.snr; thr = I.thr;
[CM, X, y, tk] = qv_hl_dd2(I.Q, ho, hi, snr, I.NR, I.Mi, J.seed, thr, I.sigma2, I.pa, I.pb, I.rt, I.RX.gf, gdb, csc);
sigma = I.sigma2; save(fullfile(od, sprintf('dd2_%s_%s_pub.mat', id, cn)), 'CM', 'id', 'cn', 'sigma', 'snr', 'gdb', 'thr');
[CM, CT] = dd11_rescore(I.Q, ho, hi, snr, I.RX.gf, gdb, X, y, tk, I.Mi, J.seed + 1500, thr, I.sigma, I.pa, I.pb, I.rt, csc, {'frm'});
sigma = I.sigma; gain = 1; band = [0 0]; cscv = csc; save(fo, 'CM', 'CT', 'id', 'cn', 'sigma', 'snr', 'thr', 'gain', 'band', 'cscv');
end
