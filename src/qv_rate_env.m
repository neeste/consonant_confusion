function lr = qv_rate_env(e, Q, ho, hi, aid, es)
%QV_RATE_ENV  qv_rate_hl3 from precomputed channel envelopes e (uni_fb output); es = side-chain envelopes (default e).
if nargin > 4 && ~isempty(aid), if nargin < 6 || isempty(es), es = e; end, e = wdrc_env(e, aid, es); end
s0 = periph_hl(e, Q.L, Q.pt, ho, hi); Ls = round(Q.P.seg_s * 4000);
if isfield(Q, 'lp_tau') && Q.lp_tau > 0, k = exp(-1 / (Q.lp_tau * 4000)); s0 = filter(1 - k, [1 -k], s0, [], 2); end
ns = floor(size(s0, 2) / Ls); r = reshape(mean(reshape(s0(:, 1:ns*Ls), 60, Ls, ns), 2), 60, ns).';
lr = log(max(r, 0) + 0.1);
end

function e = wdrc_env(e, aid, es)
fs = 4000; aa = 1 - exp(-1 / (aid.ta * fs)); ar = 1 - exp(-1 / (aid.tr * fs));
p = es .^ 2; T = size(p, 2); ps = zeros(size(p)); s = p(:, 1);
if isfield(aid, 'init_mean') && aid.init_mean, s = mean(p, 2); end   % detector starts at the long-term level
for t = 1:T, d = p(:, t) - s; s = s + (aa * (d > 0) + ar * (d <= 0)) .* d; ps(:, t) = s; end
if isfield(aid, 'nband') && aid.nband > 0   % level detector pooled over nband contiguous bands (aid channels)
  b = ceil((1:60)' * aid.nband / 60); Bm = double(b == b'); Bm = Bm ./ sum(Bm, 2); ps = Bm * ps; Lr0 = 10 * log10(Bm * 10 .^ (aid.Lref(:) / 10));
else, Lr0 = aid.Lref(:); end
L = 10 * log10(ps + 1e-30); Lr = Lr0; if isfield(aid, 'Lstat'), L = repmat(aid.Lstat(:), 1, T); end   % static gain (noise reference)
dG = bsxfun(@times, 1 ./ aid.cr(:) - 1, max(L, Lr - aid.knee) - Lr); e = e .* 10 .^ (dG / 20);
end
