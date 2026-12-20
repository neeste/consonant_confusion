# Stage 15: aided transform and group response bias (exploratory, 2026-12-20)

Python port of stage 14 pb_score.m (scripts/core.py, t1.py) run on the stored stage 14 model matrices
(stage14/results/pbv_runs.tgz, variant base). It reproduces the model of record exactly: aided row HD 0.306
(unaided 0.318), better in 23 of 40, bias +0.040, benefit +0.089 (+0.086), r 0.61, AUC 0.647.
All 40 ears were used for development, so these results are in sample except where marked LOO.

## Aided transform of the measured unaided row (t2.py, t3.py, t4.py)

| Transform of the % correct of each row | Row HD | Paired dHD (SE) | Bias | AUC |
|---|---|---|---|---|
| Logit change (model of record) | 0.306 | | +0.040 | 0.647 |
| Logit change x 1.5 (LOO choice of the factor: 1.5 to 2) | 0.303 | -0.003 (0.003) | +0.024 | 0.678 |
| Probit change | 0.307 | +0.001 (0.001) | +0.038 | 0.655 |
| Additive change in probability | 0.307 | +0.001 (0.004) | +0.027 | 0.693 |
| Error ratio: q_a = q_u (1 - Ma)/(1 - Mu) | 0.298 | -0.008 (0.005) | +0.003 | 0.700 |

Error ratio vs model of record, paired bootstrap over ears: dAUC +0.053 [-0.013, +0.117]. No free parameter; the
cap on the ratio (2 to none) does not matter. It was the best of 6 transforms tried, so it needs an out-of-sample
check: see the personal-aid section below.

## Out-of-sample check: personal aids (t6.py)

The 22 personal-aid ears of stage 14 section 5 (Verifit personal-aid gain), which were not used to choose the
transform. Measured personal-aid counts from QVC_Combined.mat (HP rows; 6 trials with response "other" dropped),
stored in listener_data/pa_counts.txt (listener data: keep out of public repositories). The model of record
reproduces stage 14: row HD 0.356 (unaided 0.375), better in 14 of 22, bias +0.079, AUC 0.548.

| Condition, 22 ears | Transform | Row HD (unaided rows) | Better | Bias; RMSE | AUC |
|---|---|---|---|---|---|
| Personal aid | Logit change (record) | 0.356 (0.375) | 14 | +0.079; 0.132 | 0.548 |
| Personal aid | Error ratio | 0.342 (0.375) | 17 | +0.050; 0.124 | 0.596 |
| Lab aid, same ears | Logit change (record) | 0.338 (0.361) | 16 | +0.054; 0.135 | 0.671 |
| Lab aid, same ears | Error ratio | 0.327 (0.361) | 14 | +0.005; 0.129 | 0.700 |

Personal aid, error ratio minus record: row HD -0.013 (SE 0.005), AUC +0.048 [-0.004, +0.099]. The row HD gain
holds out of sample and is larger than in the development ears; the AUC gain has the same size but its interval
still includes 0. Benefit (model mean change of % correct) and its r are unchanged, since the transform uses the same
model matrices.

Running: QV_DATA=<template/data_current> QV_RUNS=<unpacked stage14/results/pbv_runs.tgz> python3 t1.py (and t2 to
t6; t6.py takes the path of pa_counts.txt).

Moving errors between competitors with the model's off-diagonal change (e ~ e_u (Ma_ij/Mu_ij)^g) or mixing the
model's error distribution into the measured one makes the rows worse (dHD +0.001 to +0.013). The model's error
distributions carry no usable information about where an ear's errors go.

## Group response bias in the unaided model (t5.py)

One 9-vector Luce bias for all HL ears, sigma refitted with the bias in place; LOO = bias fitted on the other 39.

| | Profile MAE | Within-ear r | Shape r | Error-pattern HD | /k/>/t/ | /s/>/t/ | /t/ column |
|---|---|---|---|---|---|---|---|
| Model of record | 0.058 | 0.39 | 0.30 | 0.659 | 0.08 | 0.04 | 0.78 |
| Group bias, LOO | 0.076 | 0.35 | 0.25 | 0.643 | 0.15 | 0.09 | 1.20 |
| Measured | | | | | 0.26 | 0.27 | 1.19 |

The group bias corrects the /t/ column and the error patterns slightly, but lowers the per-ear agreement. Not adopted.
