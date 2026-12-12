function sz = cc_size(varargin)
%CC_SIZE  Size from rand-style arguments: (), (n), (m, n, ...), ([m n ...]).
if nargin == 0, sz = [1 1]; elseif nargin == 1, sz = varargin{1}; if isscalar(sz), sz = [sz sz]; end
else, sz = [varargin{:}]; end
sz = double(sz(:).');
end
