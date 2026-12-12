function I = cc_model_inputs(C)
%CC_MODEL_INPUTS  Frozen model configuration and per-ear inputs shared by the model runs (stage 13 model of record).
%   Reads, from C.work/inputs: clean.mat (s02), rthr.mat, fit_hl_dn.mat, ages.json, rx.mat, vf.mat (s01).
d = fullfile(C.work, 'inputs');
Q = qv_setup(); Q.lp_tau = 0.005; L = load(fullfile(d, 'clean.mat')); R = cell(20, 1);
for c = 1:10, for t = 1:2, R{2*(c-1)+t} = L.C{c, t}.rate; end, end
pa = cell(20); pb = cell(20); for i = 1:20, for j = 1:20, [pa{i,j}, pb{i,j}] = qv_dtw(R{i}, R{j}); end, end
I.Q = Q; I.pa = pa; I.pb = pb; I.snr = Q.ref_snr(:)'; I.thr = 2.0; I.NR = 16; I.Mi = 8;
I.sigma2 = [0.5 0.65 0.8 1.0 1.2 1.4 1.65 1.9 2.3 2.8];                                   % dd2 (stage 9) back end
I.sigma = [0 0.15 0.3 0.5 0.65 0.8 1.0 1.2 1.4 1.65 1.9 2.3 2.8 3.4 4.2 5.2 6.4 8.0 10.0];   % model of record
L = load(fullfile(d, 'rthr.mat')); I.rt = L.rt;
I.H = load(fullfile(d, 'fit_hl_dn.mat')); I.AG = jsondecode(fileread(fullfile(d, 'ages.json')));
L = load(fullfile(d, 'rx.mat')); I.RX = L.RX; L = load(fullfile(d, 'vf.mat')); I.VF = L.VF;
I.x = (log(Q.cfs) - log(100)) / (log(1e4) - log(100));
% aided input of the stage 9 to 12 runs (the "earlier Rx input"): REAR - REUR, else Verifit target, else NAL-R
RX = I.RX; il = all(~isnan(RX.lab), 2); it = all(~isnan(RX.target), 2); G = RX.nalr; G(it, :) = RX.target(it, :); G(il, :) = RX.lab(il, :); I.G = G;
% jobs: 31 NH (+NH003) unaided, 40 HL unaided, 40 HL aided; seeds as in dd2_run / dd12_run
nh = {I.H.R(strncmp({I.H.R.id}, 'NH', 2)).id}; J = struct('id', {}, 'cn', {}, 'gdb', {}, 'seed', {});
for k = 1:numel(nh), J(end+1) = struct('id', nh{k}, 'cn', 'u', 'gdb', [], 'seed', 15000 + k); end %#ok<AGROW>
for q = 1:numel(RX.id), J(end+1) = struct('id', RX.id{q}, 'cn', 'u', 'gdb', [], 'seed', 15100 + q); end %#ok<AGROW>
for q = 1:numel(RX.id), J(end+1) = struct('id', RX.id{q}, 'cn', 'a', 'gdb', G(q, :), 'seed', 15100 + q); end %#ok<AGROW>
I.jobs = J;
end
