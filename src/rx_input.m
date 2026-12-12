function G = rx_input(RX, vfile)
% RX_INPUT  Insertion gain (dB at RX.gf, 65-dB speech) used as the aided input of the model of record, one row per
%   ear of RX.id: the Verifit Speechmap 65-dB insertion gain (vf.mat from vf_build.m, ig_avg) where the ear has a fit;
%   otherwise REAR - REUR (RX.lab), the Verifit target (RX.target) or NAL-R (RX.nalr), in that order.
if nargin < 2, vfile = 'vf.mat'; end
il = all(~isnan(RX.lab), 2); it = all(~isnan(RX.target), 2); G = RX.nalr; G(it, :) = RX.target(it, :); G(il, :) = RX.lab(il, :);
if exist(vfile, 'file')
  L = load(vfile); assert(isequal(L.f(:)', RX.gf(:)'));
  for k = 1:numel(L.VF), q = find(strcmp(RX.id, L.VF(k).id)); if ~isempty(q), G(q, :) = L.VF(k).ig; end, end
end
end
