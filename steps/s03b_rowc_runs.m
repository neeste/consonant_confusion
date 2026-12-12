% S03B_ROWC_RUNS  Unaided runs of the stage 11 per-row distance with the expected noise term removed ('rowc'),
%   for the frame-weighting comparison in Results (71 jobs). Writes work/runs/dd11_<id>_u_<rowc|frm>_b000.mat.
C = cc_paths(); I = cc_model_inputs(C); od = fullfile(C.work, 'runs'); J = I.jobs(strcmp({I.jobs.cn}, 'u')); t0 = tic;
parfor z = 1:numel(J), cc_run_dd11(I, J(z), od); end
fprintf('dd11: %d jobs, %.0f s\n', numel(J), toc(t0));
