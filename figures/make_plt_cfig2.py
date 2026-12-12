#!/usr/bin/env python3
"""Fig. 2 of "Predicting aided consonant confusions from unaided measurements": proportion correct by consonant, mean
over listeners, model at the fitted decision-noise level (horizontal bars) and measured (open circles, +/- 1 SE across
listeners). (a) 31 normal-hearing listeners, (b) 40 ears with hearing loss, unaided. The values are those of Table II.
Data: data/fig2_profile.json, written by steps/s06_figdata.m from cmp_dd14_frm.mat (model of record).
'sh' on the axis is /S/ (IPA esh). Edit this generator, not the pltfile."""
import json, os
from plt_common import write, sym_for
H = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(H, 'data', 'fig2_profile.json')))
cn = P['consonants']; K = range(1, len(cn) + 1)
w, h, gy = 3.0, 1.6, 0.3
R = 0.03                 # circle radius on the page (in) at the default symbol size: error bars stop at the circle
HW = 0.25                # half width of a model bar, in consonant units
yt = [(v / 10, f'{v / 10:g}') for v in range(0, 11, 2)]
def frame(g, y0, title, xnum):
    G = P[g]; r = R / h * 1.04   # radius in y units (axis 0 to 1.04)
    ser = []
    for k, m in zip(K, G['model_mean']):
        ser.append(dict(kind='line', x=[k - HW, k + HW], y=[m, m]))
    for k, m, s in zip(K, G['meas_mean'], G['meas_se']):
        if s > r:
            ser += [dict(kind='line', x=[k, k], y=[m + r, m + s], pt=0.55), dict(kind='line', x=[k, k], y=[m - s, m - r], pt=0.55)]
    ser.append(dict(kind='sym', x=list(K), y=G['meas_mean'], symbol=1))
    return dict(x0=1.0, y0=y0, w=w, h=h, xmin=0.5, xmax=len(cn) + 0.5, ymin=0, ymax=1.04,
                xannot=[(k, c) for k, c in zip(K, cn)], yannot=yt, xnum=xnum,
                xlabel='consonant' if xnum else '', ylabel='proportion correct', title=title, title_pos='bl', series=ser)
fr = [frame('nh', 1.0 + h + gy, f"(a) normal hearing, {P['nh']['n']}", False),
      frame('hl', 1.0, f"(b) hearing loss, {P['hl']['n']}", True)]
write(os.path.join(H, 'cfig2_profile.plt'), fr)
