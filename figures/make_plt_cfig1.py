#!/usr/bin/env python3
"""Fig. 1 of "Predicting aided consonant confusions from unaided measurements": model stages, as cfig1_model.plt.
Same drawing rules as Fig. 1 of the divisive-normalization manuscript (make_plt_fig1.py, Draft 16): no axes, data
coordinates in inches, plain boxes and arrows, one lettering size, no fills, at most 11 characters per box line.
Rows: (0) per-ear hearing-loss fit, (1) signal path to features, (2) decision, (3) per-ear decision-noise level and
own-ear templates. Edit this generator, not the pltfile."""
import os
H = os.path.dirname(os.path.abspath(__file__))
CAP, CW = 0.12, 0.10
from plt_common import PT_PER, LINE_PT

LS = 1.7 * CAP                      # line pitch inside a box
W, G = 1.3, 0.3                     # box width, gap (arrow length)
X1, BUS = 0.35, 0.12                # first column, bus x
col = lambda k: X1 + (k - 1) * (W + G)
XMAX, YMAX = col(5) + W + 0.1, 7.0
LWT = round(LINE_PT / (PT_PER * (XMAX + YMAX) / 2), 3)   # same printed weight as the plots (mean frame side)
out = ['; cfig1_model.plt  written by make_plt_cfig1.py', 'head=0',
       'xaxis=0 : yaxis=0 : taxis=0 : raxis=0',
       f'xllc=0.1 : yllc=0.3 : xlen={XMAX:.2f} : ylen={YMAX} : xmin=0 : xmax={XMAX:.2f} : ymin=0 : ymax={YMAX}',
       f'pltcol=0 : pltlwt={LWT} : arosiz=0.7']
boxes, texts, arrows, lines = [], [], [], []
def box(x, yc, w, lab):
    assert max(len(s) for s in lab) * CW <= w - 0.18, lab      # at least 0.09 in clear on each side
    h = len(lab) * LS + 0.25
    boxes.append((x, yc - h / 2, x + w, yc + h / 2))
    y = yc + (len(lab) - 1) * LS / 2
    for s in lab:
        texts.append((x + w / 2, y, s)); y -= LS
    return (x, yc - h / 2, x + w, yc + h / 2)
cx = lambda b: (b[0] + b[2]) / 2
Y0, Y1, Y2, Y3 = 6.25, 4.45, 2.55, 0.75
F = box(col(4), Y0, W, ['audiogram', 'and qCLS,', 'fit of DN', 'loudness', 'model'])
S = [box(col(1), Y1, W, ['VCV token', 'in noise']),
     box(col(2), Y1, W, ['insertion', 'gain', '(aided)']),
     box(col(3), Y1, W, ['gammatone', 'filterbank,', '60 CFs']),
     box(col(4), Y1, W, ['OHC and IHC', 'attenuation', 'of the ear,', 'compression']),
     box(col(5), Y1, W, ['5-ms', 'lowpass,', 'log rate in', '20-ms', 'frames'])]
D = [box(col(1), Y2, W, ['glimpse', 'mask']),
     box(col(2), Y2, W, ['decision', 'noise with', 'age term']),
     box(col(3), Y2, W, ['frame-', 'weighted', 'DTW', 'distance']),
     box(col(4), Y2, W, ['nearest', 'template,', 'response', 'stage']),
     box(col(5), Y2, W, ['consonant', 'response'])]
N = box(col(2), Y3, W, ['level set', 'by unaided', 'score'])
T = box(col(3), Y3, W, ['own-ear', 'templates:', 'clean', 'tokens,', 'same stages'])
for R, y in ((S, Y1), (D, Y2)):
    for a, b in zip(R, R[1:]):
        arrows.append(((a[2], y), (b[0], y)))
arrows += [((cx(F), F[1]), (cx(F), S[3][3])),            # hearing-loss fit into the attenuation stage
           ((cx(N), N[3]), (cx(N), D[1][1])),            # per-ear decision-noise level
           ((cx(T), T[3]), (cx(T), D[2][1]))]            # templates into the distance
YJ = (S[4][1] + max(b[3] for b in D)) / 2                # junction between the feature and decision rows
xc = cx(S[4])
lines += [((xc, S[4][1]), (xc, YJ)), ((xc, YJ), (BUS, YJ)), ((BUS, YJ), (BUS, Y2))]
arrows.append(((BUS, Y2), (D[0][0], Y2)))
for b in boxes:
    out += ['pltype=rect : aronum=0', f'{b[0]:.3f}\t{b[1]:.3f}', f'{b[2]:.3f}\t{b[3]:.3f}', 'plot']
for p, q in lines:
    out += ['pltype=lines : aronum=0', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
for p, q in arrows:
    out += ['pltype=lines : aronum=1', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
out += ['aronum=0', f'msgdat=yes : mhal=cen : mval=half : msgsiz=-{CAP} : msgcol=0 : msglwt=1']
out += [f'{x:.3f}\t{y:.3f}\t"{s}"' for x, y, s in texts]
open(os.path.join(H, 'cfig1_model.plt'), 'w').write('\n'.join(out) + '\n')
ext = max(b[2] for b in boxes) - BUS
print(f'wrote cfig1_model.plt; extent {ext:.2f} x {max(b[3] for b in boxes) - min(b[1] for b in boxes):.2f} in on the plot, '
      f'about {0.84 * ext:.2f} in wide rendered at 11 pt')
for b in boxes:
    assert b[1] > 0 and b[3] < YMAX, ('box outside the frame', b)
for i, b1 in enumerate(boxes):
    for b2 in boxes[i + 1:]:
        if b1[0] < b2[2] and b1[2] > b2[0] and b1[1] < b2[3] + 0.3 and b1[3] + 0.3 > b2[1]:
            print('   boxes closer than 0.3 in:', b1, b2)
