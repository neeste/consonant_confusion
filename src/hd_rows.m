function [h, he] = hd_rows(A, B)
%HD_ROWS  Row-wise Hellinger distance between count (or probability) matrices A and B (targets x responses).
%   h: all responses; he: errors only (diagonal removed, rows renormalized; NaN when a row has no errors).
n = size(A, 1); h = zeros(n, 1); he = nan(n, 1);
for i = 1:n
  p = A(i, :) / sum(A(i, :)); q = B(i, :) / sum(B(i, :)); h(i) = sqrt(max(1 - sum(sqrt(p .* q)), 0));
  a = A(i, :); b = B(i, :); a(i) = 0; b(i) = 0;
  if sum(a) > 0 && sum(b) > 0, p = a / sum(a); q = b / sum(b); he(i) = sqrt(max(1 - sum(sqrt(p .* q)), 0)); end
end
end
