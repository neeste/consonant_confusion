function f = cc_runfile(set, id, c, opt)
%CC_RUNFILE  File of the model counts for one ear and condition ('u' or 'a'), '' when absent.
%   set 'dd12'  model of record on the earlier Rx input
%       'dd14'  model of record (aided: Verifit 65-dB insertion gain where the ear has a fit, else dd12)
%       'dd13'  compression test, opt = 'old' | 'lin' | 'ws' | 'wf' (aided: 37 Verifit ears only)
%       'dd11'  stage 11 per-row distance with the noise term removed ('rowc')
persistent vid rd
C = cc_paths(); if isempty(rd) || ~strcmp(rd, fullfile(C.work, 'runs')), rd = fullfile(C.work, 'runs'); L = load(fullfile(C.work, 'inputs', 'vf.mat')); vid = {L.VF.id}; end
ex = @(s) cc_ifexist(fullfile(rd, s)); f = '';
switch set
  case 'dd12', f = ex(sprintf('dd12_%s_%s_frm_b000.mat', id, c));
  case 'dd11', f = ex(sprintf('dd11_%s_%s_rowc_b000.mat', id, c));
  case 'dd14'
    if c == 'u' || ~any(strcmp(vid, id)), f = ex(sprintf('dd12_%s_%s_frm_b000.mat', id, c)); else, f = ex(sprintf('dd13_%s_a_lin.mat', id)); end
  case 'dd13'
    if c == 'u', f = ex(sprintf('dd12_%s_u_frm_b000.mat', id)); elseif ~any(strcmp(vid, id)), f = '';
    elseif strcmp(opt, 'old'), f = ex(sprintf('dd12_%s_a_frm_b000.mat', id)); else, f = ex(sprintf('dd13_%s_a_%s.mat', id, opt)); end
end
end
