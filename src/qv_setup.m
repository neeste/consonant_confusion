function Q = qv_setup()
%QV_SETUP  Paths, frozen model configuration and qVCV stimuli at 32 kHz.
%   Calibration (qVCV README): 0.01 RMS = 60 dB SPL. Model convention: a unit-amplitude sinusoid
%   (RMS 1/sqrt(2)) is at L dB SPL, so x_model = y / 0.01 / sqrt(2) with L = 60.
%   Paths come from cc_setup / cc_paths (unified_loudness pinned in external/, stimuli in C.stim).
C = cc_paths(); m = fullfile(C.root, 'external', 'unified_loudness', 'model');
J = jsondecode(fileread(fullfile(m, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60);
Q.cfs = ul_erbrate2hz(z); uc = min(max(log10(Q.cfs / 1000), log10(0.25)), log10(4));
Q.pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', Q.cfs, uc);
P = uni_params(); P.mod_cfs = [4 8 16 32 64 128 256]; P.env_lp = 300; P.mod_hp_ratio = 0.5; P.cf_ratio = 4;
P.seg_s = 0.02; Q.P = P; Q.L = 60; Q.gain = 1 / 0.01 / sqrt(2);
Q.cons = {'b','d','g','k','n','s','sh','t','v','z'};
Q.ref_snr = [18 4 3 0 15 0 0 0 18 0];          % published per-consonant SNRs (qvcv_adaptive.js refSnrDb)
sd = C.stim;
Q.tok = cell(10, 2);
for c = 1:10, for t = 1:2
    [x, fs] = audioread(fullfile(sd, 'practice', sprintf('VCV_a%sa_%d_60SNR.wav', Q.cons{c}, t)));
    Q.tok{c, t} = rs32(x(:, 1), fs);
end, end
[n, fs] = audioread(fullfile(sd, 'ltass_noise.wav')); n = rs32(n(:, 1), fs); Q.noise = n(1:round(numel(n(:,1)) * 0 + 256000));   % 0-dB-SNR reference noise
end
function y = rs32(x, fs)
% FFT resampling to 32 kHz, then 50 ms of zeros appended and length a multiple of 8
N = numel(x); M = round(N * 32000 / fs); X = fft(x); Y = zeros(M, 1); h = floor(min(N, M) / 2);
Y(1:h) = X(1:h); Y(end-h+2:end) = X(end-h+2:end); y = real(ifft(Y)) * M / N;
y = [y; zeros(1600 + mod(-(M + 1600), 8), 1)];
end
