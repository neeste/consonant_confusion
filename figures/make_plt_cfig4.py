"""Fig. 4: predicted against measured aided benefit in consonant identification, 40 aided ears with hearing loss
(model of record, Verifit Rx input). Same as Fig. 10 of the divisive-normalization manuscript (make_plt_fig10.py).
Data: work/results/benefit_dd14_frm.csv (steps/s06_figdata.m; per-ear values, not distributed, see data/README.md),
or the file named by CC_BENEFIT_CSV. Benefit = proportion correct aided minus unaided.
Usage (from figures/): python3 make_plt_cfig4.py, then render cfig4_benefit.plt with PLT (see README.md)."""
import csv, os
import numpy as np
from plt_common import write
here = os.path.dirname(os.path.abspath(__file__))
src = os.environ.get('CC_BENEFIT_CSV', os.path.join(here, '..', 'work', 'results', 'benefit_dd14_frm.csv'))
R = list(csv.DictReader(open(src)))
m = np.array([float(r['meas_benefit']) for r in R]); p = np.array([float(r['model_benefit']) for r in R])
vf = np.array([r['rx_source'] == 'verifit' for r in R])
r = np.corrcoef(m, p)[0, 1]
print(f'{len(R)} ears, measured {m.mean():+.3f}, model {p.mean():+.3f}, r {r:.2f}; range meas {m.min():.3f} to {m.max():.3f}, model {p.min():.3f} to {p.max():.3f}')
lo, hi = -0.2, 0.6
tk = [(-0.2, '-0.2'), (0, '0'), (0.2, '0.2'), (0.4, '0.4'), (0.6, '0.6')]
F = dict(x0=1.0, y0=1.0, w=2.6, h=2.6, xmin=lo, xmax=hi, ymin=lo, ymax=hi, xannot=[(-0.2, None)] + tk[1:], yannot=tk,
         xlabel='measured benefit', ylabel='model benefit', title=f'r = {r:.2f}, {len(R)} ears', title_pos='br',
         series=[dict(kind='line', x=[lo, hi], y=[lo, hi], lintype=2, pt=0.55),
                 dict(kind='sym', x=list(m[vf]), y=list(p[vf]), symbol=1),
                 dict(kind='sym', x=list(m[~vf]), y=list(p[~vf]), symbol=2, symrel=1.5)])
write(os.path.join(here, 'cfig4_benefit.plt'), [F])
