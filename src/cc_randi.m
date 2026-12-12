function x = cc_randi(imax, varargin)
%CC_RANDI  Octave randi(imax, ...) for scalar imax >= 1. Under MATLAB this follows Octave's randi.m
%   (releases 6 to 9): rejection sampling on floor(rand * flintmax), drawing M >= N + 1 uniforms per call,
%   so the uniform stream advances exactly as it did in the Octave runs.
if cc_isoctave(), x = randi(imax, varargin{:}); return; end
sz = cc_size(varargin{:}); N = prod(sz); fm = 2 ^ 53;
rng = double(imax); K = floor(fm / rng); p = (K * rng) / fm;
while true
  M = ceil(N / p + 10 * sqrt(N / p - N));
  r = floor(cc_rand(M, 1) * fm); r = r(r < K * rng);
  if numel(r) >= N, break; end
end
x = 1 + floor(reshape(r(1:N), sz) / K);
end
