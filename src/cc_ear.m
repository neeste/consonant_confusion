function [ho, hi, csc] = cc_ear(I, id)
%CC_EAR  Hearing loss (OHC ho, IHC hi, dB per channel) and age decision-noise scale csc = 1/sqrt(fs) for one ear.
f = I.H.f; lc = log(min(max(I.Q.cfs, f(1)), f(end))); k = find(strcmp({I.H.R.id}, id));
ho = interp1(log(f), I.H.R(k).ho, lc)'; hi = interp1(log(f), I.H.R(k).hi, lc)';
a = min(max((I.AG.(id) - 18) / 65, 0), 1); fs = 1 - a * (0.56 + 0.13 * I.x); csc = 1 ./ sqrt(fs(:));
end
