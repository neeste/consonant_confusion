function [pa, pb] = qv_dtw(A, B)
%QV_DTW  Symmetric DTW (steps (1,1), (1,0), (0,1)) between frame sequences A (na x d) and B (nb x d).
na = size(A, 1); nb = size(B, 1);
C = sum(A .^ 2, 2) + sum(B .^ 2, 2).' - 2 * A * B.';
D = inf(na + 1, nb + 1); D(1, 1) = 0;
for i = 1:na, for j = 1:nb
    D(i+1, j+1) = C(i, j) + min([D(i, j), D(i, j+1), D(i+1, j)]);
end, end
i = na; j = nb; pa = i; pb = j;
while i > 1 || j > 1
    [~, k] = min([D(i, j), D(i, j+1), D(i+1, j)]);
    if k == 1, i = i - 1; j = j - 1; elseif k == 2, i = i - 1; else, j = j - 1; end
    pa(end+1) = i; pb(end+1) = j;
end
pa = fliplr(pa); pb = fliplr(pb);
end
