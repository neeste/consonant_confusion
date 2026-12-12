function cc_seed(seed)
%CC_SEED  rand('state', seed); randn('state', seed) with Octave's generators.
%   The manuscript runs used GNU Octave, whose 'state' generators (MT19937, one state per distribution,
%   53-bit uniforms, ziggurat normals) differ from MATLAB's. Under MATLAB the same streams come from
%   compat/matlab/octrand_mex, so every run gives the same numbers in both environments.
if cc_isoctave(), rand('state', seed); randn('state', seed);
else, octrand_mex('state', 0, seed); octrand_mex('state', 1, seed); end
end
