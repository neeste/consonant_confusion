function x = cc_randn(varargin)
%CC_RANDN  Octave randn (normal 'state' generator); see cc_seed.
if cc_isoctave(), x = randn(varargin{:}); return; end
sz = cc_size(varargin{:}); x = reshape(octrand_mex('randn', 1, prod(sz)), sz);
end
