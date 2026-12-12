function f = cc_ifexist(f)
%CC_IFEXIST  f if the file exists, '' otherwise.
if ~exist(f, 'file'), f = ''; end
end
