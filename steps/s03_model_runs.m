% S03_MODEL_RUNS  Per-ear confusion matrices of the model of record (stage 13). About 111 + 111 jobs of 30 to 60 s;
%   runs in parallel when the Parallel Computing Toolbox is available (MATLAB) and serially otherwise (Octave).
%   Writes to work/runs:
%     dd2_<id>_<cn>_pub.mat         stage 9 back end on the same trials (check against the development archive)
%     dd12_<id>_<cn>_frm_b000.mat   model of record, 31 NH + 40 HL unaided, 40 HL aided at the earlier Rx input
%     dd13_<id>_a_<lin|ws|wf>.mat   37 ears with a Verifit fit: aided at the Verifit 65-dB insertion gain, linear
%                                   and two WDRC settings (Table IV)
C = cc_paths(); I = cc_model_inputs(C); od = fullfile(C.work, 'runs'); if ~exist(od, 'dir'), mkdir(od); end
J = I.jobs; t0 = tic;
parfor z = 1:numel(J), cc_run_dd12(I, J(z), od); end
fprintf('dd12: %d jobs, %.0f s\n', numel(J), toc(t0));
vid = {I.VF.id}; K = [repelem(1:numel(vid), 3)' repmat((1:3)', numel(vid), 1)];
parfor z = 1:size(K, 1), cc_run_dd13(I, vid{K(z, 1)}, K(z, 2), od); end
fprintf('dd13: %d jobs, %.0f s\n', size(K, 1), toc(t0));
