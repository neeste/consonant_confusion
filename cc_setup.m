function C = cc_setup()
%CC_SETUP  Paths for the consonant_confusion scripts. Run from the repository root (run_all does this).
%   Adds src/, the pinned unified_loudness model (external/unified_loudness) and, under MATLAB, builds the
%   Octave-compatible random generator (compat/matlab/octrand_mex). Locations of the stimuli and the listener
%   data come from cc_paths (override them in local_paths.m, which is not tracked).
C = cc_paths();
m = fullfile(C.root, 'external', 'unified_loudness', 'model');
if ~exist(fullfile(m, 'src', 'ul_periph_rate.m'), 'file')
  error('cc_setup:ul', 'external/unified_loudness not found. Run: git submodule update --init');
end
addpath(C.root); addpath(fullfile(C.root, 'src')); addpath(fullfile(C.root, 'steps'));
addpath(fullfile(m, 'src')); addpath(fullfile(m, 'unified')); addpath(fullfile(m, 'data_lit'));
addpath(fullfile(C.root, 'external', 'unified_loudness', 'scripts', 'am'));
if ~cc_isoctave()
  cm = fullfile(C.root, 'compat', 'matlab'); addpath(cm);
  if exist('octrand_mex', 'file') ~= 3
    d = pwd; cleanup = onCleanup(@() cd(d)); cd(cm); mex('-O', 'octrand_mex.c');
  end
end
if ~exist(C.work, 'dir'), mkdir(C.work); end
end
