function F = featF(p)
%FEATF  Phonetic-feature output stage: 10 x 10 matrix, F(a, b) = probability of responding b after an internal
%   decision a. p = [pV pM pP]: probability of a change in exactly that feature (voicing, manner, place), shared
%   equally among the consonants that differ from a in that feature only. Order b d g k n s sh t v z.
V = [1 1 1 0 1 0 0 0 1 1]; M = [0 0 0 0 2 1 1 0 1 1]; P = [0 1 2 2 1 1 2 1 0 1];
F = zeros(10);
for a = 1:10
  dv = V ~= V(a); dm = M ~= M(a); dp = P ~= P(a);
  only = {dv & ~dm & ~dp, dm & ~dv & ~dp, dp & ~dv & ~dm};
  for x = 1:3, if any(only{x}), F(a, only{x}) = F(a, only{x}) + p(x) / sum(only{x}); end, end
  F(a, a) = 1 - sum(F(a, :));
end
end
