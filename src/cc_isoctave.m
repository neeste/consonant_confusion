function t = cc_isoctave()
%CC_ISOCTAVE  True when running in GNU Octave.
persistent v; if isempty(v), v = exist('OCTAVE_VERSION', 'builtin') > 0; end, t = v;
end
