function s = cc_diff(a, b)
%CC_DIFF  Short description of the difference between two values (numeric arrays, cellstr, structs, cells).
if isstruct(a) && isstruct(b)
  if ~isequal(size(a), size(b)) || ~isequal(sort(fieldnames(a)), sort(fieldnames(b))), s = 'struct shape differs'; return; end
  m = 0; for k = 1:numel(a), fn = fieldnames(a); for j = 1:numel(fn), d = num(a(k).(fn{j}), b(k).(fn{j})); if isnan(d), s = sprintf('field %s differs', fn{j}); return; end, m = max(m, d); end, end
  s = sprintf('%.3g', m);
elseif iscell(a) && iscell(b)
  if ~isequal(size(a), size(b)), s = 'cell size differs'; return; end
  m = 0; for k = 1:numel(a), if isstruct(a{k}), t = cc_diff(a{k}, b{k}); d = str2double(t); if isnan(d), s = t; return; end, else, d = num(a{k}, b{k}); end
    if isnan(d), s = sprintf('cell %d differs', k); return; end, m = max(m, d); end, s = sprintf('%.3g', m);
else, d = num(a, b); if isnan(d), s = 'differs'; else, s = sprintf('%.3g', d); end
end
end
function d = num(a, b)
if ischar(a) || ischar(b) || iscellstr(a) || iscellstr(b), d = double(~isequal(a, b)) * NaN; if isequal(a, b), d = 0; end, return; end
if ~isequal(size(a), size(b)), d = NaN; return; end
a = double(a(:)); b = double(b(:)); x = isnan(a) | isnan(b); if any(isnan(a) ~= isnan(b)), d = NaN; return; end
d = max([0; abs(a(~x) - b(~x))]);
end
