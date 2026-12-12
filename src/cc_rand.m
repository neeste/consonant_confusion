function x = cc_rand(varargin)
%CC_RAND  Octave rand (uniform 'state' generator); see cc_seed.
if cc_isoctave(), x = rand(varargin{:}); return; end
sz = cc_size(varargin{:}); x = reshape(octrand_mex('rand', 1, prod(sz)), sz);
end
