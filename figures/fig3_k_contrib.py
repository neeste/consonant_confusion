"""Fig. 3 (draft, to be redrawn in PLT): where /k/ trials are decided. Data: work/results/k_sum.mat from
steps/s09_kdiag.m. Writes figures/fig3_k_contrib.png. Usage (from figures/): python3 fig3_k_contrib.py"""
import os
import numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
here = os.path.dirname(os.path.abspath(__file__))
S = sio.loadmat(os.environ.get('CC_KSUM', os.path.join(here, '..', 'work', 'results', 'k_sum.mat'))); cfs = S['cfs'].ravel()
MAP, MAPc, TN = S['MAP'], S['MAPc'], S['TN']
div = LinearSegmentedColormap.from_list('div', ['#257de0', '#efefef', '#ec4647'])
seq = LinearSegmentedColormap.from_list('seq', ['#ffffff', '#257de0'])
fig, ax = plt.subplots(2, 3, figsize=(13, 7), sharey=True, constrained_layout=True)
yt = [250, 500, 1000, 2000, 4000, 8000]; yi = np.interp(np.log(yt), np.log(cfs), np.arange(60))
vm = max(np.abs(MAP[1, t]).max() for t in range(2)); vm = max(vm, max(np.abs(MAPc[1, t]).max() for t in range(2)))
seg = []
for t in range(2):
    T = np.exp(TN[0, t]) - 0.1; n = T.shape[0]; tot = T.sum(1); hi = T[:, cfs >= 2000].sum(1)
    lo = T[:, cfs < 500].sum(1); lo = lo / lo.max(); hn = hi / hi.max()
    v1s = int(np.argmax(lo > 0.3)); v1e = v1s
    while lo[v1e + 1] > 0.3: v1e += 1
    k = v1e + 1
    while hn[k] < 0.4: k += 1
    cl = (v1e + 1, k - 1); bs = k
    while lo[k] < 0.3: k += 1
    bu = (bs, k - 1); v2s = k
    seg.append(dict(v1=(v1s, v1e), cl=cl, bu=bu, v2=(v2s, n - 1)))
    ext = [0, n * 20, -0.5, 59.5]
    panels = [(T.T, seq, None, 'NH ear, /k/ in quiet: rate'), (MAP[1, t].T, div, TwoSlopeNorm(0, -vm, vm), 'HL, /k/ errors: d(/k/) − d(winner)'), (MAPc[1, t].T, div, TwoSlopeNorm(0, -vm, vm), 'HL, /k/ correct: d(/k/) − d(nearest wrong)')]
    for c, (Z, cm, nm, ti) in enumerate(panels):
        a = ax[t, c]; im = a.imshow(Z, origin='lower', aspect='auto', cmap=cm, norm=nm, extent=ext, interpolation='nearest')
        for name, (s, e) in seg[t].items():
            if e < s: continue
            a.axvline(s * 20, color='#555555', lw=0.8, ls=':'); a.text((s + e + 1) * 10, 61, {'v1': 'V1', 'cl': 'C', 'bu': 'B', 'v2': 'V2'}[name], ha='center', va='bottom', fontsize=8, color='#333333')
        a.set_yticks(yi); a.set_yticklabels(['0.25', '0.5', '1', '2', '4', '8']); a.set_ylim(-0.5, 63.5); a.set_facecolor('#ffffff')
        if t == 0: a.set_title(ti, fontsize=9)
        if c == 0: a.set_ylabel(f'Token {t + 1}\nCF (kHz)')
        if t == 1: a.set_xlabel('Time (ms)')
        if c == 0: fig.colorbar(im, ax=a, shrink=0.8, label='spikes/s')
        if c == 2: fig.colorbar(im, ax=a, shrink=0.8, label='mean contribution per decision')
    print('token', t + 1, {k: (v[0] * 20, (v[1] + 1) * 20) for k, v in seg[t].items()})
fig.suptitle('Where /k/ trials are decided: 40 HL ears, unaided, each at its fitted σ. Red cells push toward an error, blue cells protect /k/.\nSegments from the quiet token: V1, C = closure, B = burst and aspiration, V2. Cells of each map sum to the mean distance difference.', fontsize=10)
fig.savefig(os.path.join(here, 'fig3_k_contrib.png'), dpi=130)
