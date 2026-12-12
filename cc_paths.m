function C = cc_paths()
%CC_PATHS  Where things are. Defaults below; to change them, copy local_paths_example.m to local_paths.m
%   (not tracked) and edit it.
%   C.stim  qVCV stimuli (practice/VCV_a<c>a_<t>_60SNR.wav, ltass_noise.wav), from the qVCV-web submodule
%   C.data  listener data folder (see data/README.md; not distributed)
%   C.work  folder for intermediate and final outputs
C.root = fileparts(mfilename('fullpath'));
C.stim = fullfile(C.root, 'external', 'qVCV-web', 'Stimuli');
C.data = fullfile(C.root, 'data', 'listeners');
C.work = fullfile(C.root, 'work');
if exist(fullfile(C.root, 'local_paths.m'), 'file'), C = local_paths(C); end
end
