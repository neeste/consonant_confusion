% RUN_ALL  Reproduce every number, table and figure of "Predicting aided consonant confusions from unaided
%   measurements" from the listener data (data/README.md). Run from the repository root in MATLAB (R2021a or later;
%   Parallel Computing Toolbox optional) or GNU Octave (6 or later). Outputs go to work/ (see README.md).
%   Time: about 2 to 3 hours on 14 cores for the model runs (s03, s03b, s09), minutes for the rest.
%   Each step skips model runs whose output file already exists, so the script can be restarted.
cc_setup();
s01_inputs          % listener inputs (hearing-loss fits, Rx gains, Verifit, clean-token rates); compared with reference/
s03_model_runs      % per-ear model confusion matrices: dd12 (unaided, earlier Rx input), dd13 (Verifit gain, linear and WDRC)
s03b_rowc_runs      % unaided runs of the stage 11 'rowc' distance (frame-weighting comparison)
s04_score           % Results A, Table II, Table III, Table IV, leave-one-out error pattern
s05_protocol        % sampling, persisting confusions, aided input (Table III text)
s06_figdata         % data for Figs. 2 and 4
s07_loss            % division of the loss, normal-hearing summation (Results, Discussion)
s08_methods         % listener, trial and aid numbers quoted in Methods
s09_kdiag           % where /k/ trials are decided (Fig. 3, frame weighting)
s10_check           % every quoted value against the manuscript: work/results/check.md
