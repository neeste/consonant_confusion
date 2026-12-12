function y = apply_gain(y, f, gdb)
%APPLY_GAIN  Linear frequency-dependent gain (dB at frequencies f), interpolated in log frequency, constant
%   beyond the end points; applied by FFT to a 32-kHz signal.
if isempty(gdb), return; end
N = numel(y); fr = (0:N-1)' * 32000 / N; fr = min(fr, 32000 - fr); fr(1) = fr(2);
g = interp1(log(f), gdb, log(min(max(fr, f(1)), f(end)))); y = real(ifft(fft(y(:)) .* 10 .^ (g / 20)));
end
