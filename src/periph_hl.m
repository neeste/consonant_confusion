function s = periph_hl(env, L_spl, pt, ho, hi)
%PERIPH_HL  Eq. (1) with hearing loss. env: 60 x T. ho, hi: 60 x 1 (dB).
%   OHC loss: level-dependent input attenuation ho*w(L), w = 1 below 30 dB, falling linearly to 0 at 100 dB
%   (channel envelope level); this reduces gain at low levels and compression (recruitment).
%   IHC (passive) loss: level-independent input attenuation hi (dB).
G = pt.G(:); a = pt.a(:); b = pt.b(:); c = pt.c(:);
amp = max(bsxfun(@times, env, G) * 10^(L_spl/20), 1e-12);
L_env = min(20*log10(amp), 150);
w = min(max((100 - L_env) / 70, 0), 1);
L_env = L_env - bsxfun(@times, ho(:), w) - hi(:);
r = sqrt(max(b.^2 - 4*a.*c, 1e-12));
u = min(max(bsxfun(@rdivide, bsxfun(@plus, bsxfun(@times, 2*c, L_env), b), r), -0.9999), 0.9999);
C_int = (2 ./ r) .* atanh(min(max(b ./ r, -0.9999), 0.9999));
E_in = bsxfun(@minus, C_int, bsxfun(@times, 2 ./ r, atanh(u)));
E_lo = bsxfun(@rdivide, L_env, a); E = E_lo; pos = L_env > 0; E(pos) = E_in(pos);
s = (10 .^ (E / 10) / pt.I0 + 1) .^ pt.alpha - 1;
end
