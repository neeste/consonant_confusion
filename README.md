# consonant_confusion

Scripts that reproduce the numbers, tables and figures of

> Neely, S. T., and Shen, Y. (2026). "Predicting aided consonant confusions from unaided measurements" (manuscript).

The model's front end is the unified loudness model of Shen and Neely (2026), used from
[neeste/unified_loudness](https://github.com/neeste/unified_loudness) as a git submodule pinned at commit `18bba16`.
The qVCV stimuli come from [neeste/qVCV-web](https://github.com/neeste/qVCV-web), pinned at `662b07e`.

## Quick start

```
git clone --recurse-submodules <this repository>
cd consonant_confusion
# put the listener data in data/listeners/ (see data/README.md)
matlab -batch run_all          # or: octave --eval run_all
```

`run_all.m` runs the steps below in order and ends with `s10_check`, which writes `work/results/check.md`: every
value the manuscript quotes next to the value reproduced here. Tested with MATLAB R2025b on macOS. The code is
written to run in GNU Octave 6 or later as well (the development runs used Octave), but this version has not yet
been run in Octave.
The Parallel Computing Toolbox is optional (the model runs use `parfor`). No other toolbox is needed. Python 3 with
numpy, scipy and matplotlib, and PLT, draw the figures.

The model runs take about 2 to 3 hours on 14 cores (MATLAB on an Apple M-series Mac). Every run step skips jobs
whose output file exists, so `run_all` can be restarted.

## The listener data are not included

The scripts need the qVCV trial records, audiograms, categorical loudness scaling, ages and the Verifit records of
the 31 normal-hearing listeners and 40 listeners with hearing loss. These are participant records collected under
BTNRH IRB protocol 06-13-XP and are not in this repository. `data/README.md` lists the six files, their content
and checksums. Everything the pipeline derives from them per listener (`work/`) is also kept out of the repository
by `.gitignore`. Only group-level results (`figures/data/fig2_profile.json`, `check/check.md`) are committed.

## Steps

| Step | Script | Writes (in `work/`) | Stage 13 origin |
|---|---|---|---|
| 1 | `steps/s01_inputs.m` | `inputs/`: `s6_data.mat`, `sess_ccm.mat`, `rx.mat`, `vf.mat`, `tone_exc.mat`, `fit_hl_dn.mat`, `rthr.mat`, `clean.mat`, `ages.json` | `s6_data.m`, `sess_ccm.m`, `rx_build.m`, `vf_build.m`, `verifit_load.m`, `tone_exc.m`, `fit_hl_dn.m`, `rthr.m`, `qv_clean.m` |
| 3 | `steps/s03_model_runs.m` | `runs/dd2_*`, `runs/dd12_*`, `runs/dd13_*` | `dd2_run.m` (stage 9), `dd12_run.m`, `dd13_run.m` |
| 3b | `steps/s03b_rowc_runs.m` | `runs/dd11_*` | `dd11_run.m` |
| 4 | `steps/s04_score.m` | `results/cmp_*.txt`, `cmp_*.mat` | `cmp_backend.m`, `loo_backend.m`, `score_dd12/13/14.m`, `dd13_links.sh`, `dd14_links.sh` |
| 5 | `steps/s05_protocol.m` | `results/est_protocol14.txt`, `est_unaided14.txt` | `est_protocol14.m`, `est_unaided14.m` |
| 6 | `steps/s06_figdata.m` | `../figures/data/fig2_profile.json`, `results/benefit_dd14_frm.csv` | `fig2_json.m`, `benefit_csv.m` |
| 7 | `steps/s07_loss.m` | `results/loss_split.txt` | `split_id.m`, `sum_est2.m` |
| 8 | `steps/s08_methods.m` | `results/methods.txt` | (new) |
| 9 | `steps/s09_kdiag.m` | `results/k_sum.txt`, `k_sum.mat`, `k_rows.txt` | `k_contrib.m`, `k_sum.m`, `k_contrib2.m`, `k_sum2.m`, `k_rows.m` |
| 10 | `steps/s10_check.m` | `results/check.md` | (new) |

Model functions are in `src/` (`qv_setup`, `qv_hl_dd2`, `dd11_rescore`, `dd13_gen`, `dd13_rescore`, `qv_rate_hl`,
`qv_rate_env`, `periph_hl`, `apply_gain`, `qv_dtw`, `featF`, `hd_rows`, ...), with the same names as in the
development folders so that they can be compared line by line.

## Tables, figures and numbers

| Item | Produced by | Output |
|---|---|---|
| Methods: listeners, ages, mean thresholds, trials per ear, unaided score and benefit ranges, median compression ratios | `s08_methods` | `methods.txt` |
| Table I (model parameters) | fixed in the code: periphery from `unified_loudness` (`v14_250Hz_4kHz_benchmark.json`), DN loudness stage in `s01_inputs` (`fit_hl_dn`), age term in `cc_ear`, glimpse criterion and threshold rate in `cc_model_inputs`/`rthr`, response stage `featF([0.02 0 0.02])` | — |
| Fig. 1 (model stages, schematic) | `figures/make_plt_cfig1.py` | `figures/cfig1_model.plt` |
| Results A: NH ceiling, fitted σ, group profile error and r, within-ear r, row SD, JS divergences | `s04_score` | `cmp_dd14_frm.txt` |
| Table II (proportion correct by consonant) | `s04_score` | `cmp_dd14_frm.txt` (NH/HL model and measured rows) |
| Fig. 2 (group profile) | `s06_figdata`, `figures/make_plt_cfig2.py` | `figures/data/fig2_profile.json`, `figures/cfig2_profile.plt` |
| Results A: /k/ and /s/ to /t/, /t/ column, /k/ to /z/ | `s09_kdiag` | `k_rows.txt` |
| Results A, frame weighting: rowc against frame-weighted /k/ rows, profile error, row SD; /k/ errors at σ 0; bands | `s03b_rowc_runs`, `s04_score`, `s09_kdiag` | `cmp_dd11_rowc_b000.txt`, `k_rows.txt`, `k_sum.txt` |
| Fig. 3 (where /k/ trials are decided; draft) | `s09_kdiag`, `figures/fig3_k_contrib.py` | `work/results/k_sum.mat`, `figures/fig3_k_contrib.png` |
| Results A, division of the loss | `s07_loss` | `loss_split.txt` |
| Table III, benefit r and interval | `s04_score`, `s08_methods` | `cmp_dd14_frm.txt`, `methods.txt` |
| Table III text: sampling, persisting confusions (AUC), aided input | `s05_protocol`, `s04_score` | `est_protocol14.txt`, `est_unaided14.txt`, `cmp_dd12_frm_b000.txt` |
| Fig. 4 (predicted against measured benefit) | `s06_figdata`, `figures/make_plt_cfig4.py` | `work/results/benefit_dd14_frm.csv`, `figures/cfig4_benefit.plt` |
| Table IV (compression) | `s04_score` | `cmp_dd13_{lin,ws,wf}.txt`, `cmp_dd13_{lin,ws,wf}x.txt` (without HL061) |
| Section D, leave-one-out: rows filled by the group pattern, no score changed | `s04_score` | `cmp_dd14_frm_loo.mat` |
| Section D, choice among the 44 development variants (rules U and A) | not regenerated: see below | — |
| Discussion: NH summation, tone against five-tone complex | `s07_loss` | `loss_split.txt` |

Render the PLT figures (from `figures/`):

```
python3 make_plt_cfig1.py; python3 make_plt_cfig2.py; python3 make_plt_cfig4.py
for f in cfig1_model cfig2_profile cfig4_benefit; do
  plt -m8 $f.plt | python3 tools/crop_svg.py /dev/stdin $f.svg && python3 tools/svg_to_pdf.py $f.svg $f pt=11; done
python3 fig3_k_contrib.py
```

## Random numbers: Octave's generators under MATLAB

The development runs were made in GNU Octave with `rand('state', s)` and `randn('state', s)`. MATLAB's generator of
that name is a different one, so the scripts draw every random number through `cc_seed`, `cc_rand`, `cc_randn` and
`cc_randi` (`src/`). Under Octave these call Octave's own functions. Under MATLAB they call
`compat/matlab/octrand_mex.c`, which reproduces Octave's Mersenne Twister seeding, its 53-bit uniforms and its
ziggurat normals, one state per distribution, and `cc_randi` follows Octave's `randi.m` (which draws more than one
uniform per integer). `cc_setup` compiles the MEX file on first use (`mex -O octrand_mex.c`; needs a C compiler).
Checks: the MEX file returns the values of Octave's own built-in tests (`rand("state", 1)`, `randn("state", 1)`),
and the MATLAB runs reproduce the stored stage 9 confusion matrices of HL005 (unaided and aided) and NH001
decision for decision.

## What is not regenerated here

- The model-selection part of the leave-one-out check (rules U and A over 44 observer variants) needs the scores of
  the 42 development variants of stages 4 to 12, which are not part of this pipeline. `loo_select.m` of stage 13 and
  its output are in the development archive.
- `ages.json` and `verifit_io.csv` were made by hand from participant records (see `data/README.md`).
- The phases of the five-tone complex in the summation check were not seeded in development; here they are (`cc_seed(3)`).

## Layout

```
run_all.m  cc_setup.m  cc_paths.m  local_paths_example.m
src/        model and helper functions
steps/      s01 ... s10
compat/matlab/octrand_mex.c
external/unified_loudness   (submodule, 18bba16)
external/qVCV-web           (submodule, 662b07e; stimuli)
figures/    PLT generators, Fig. 3 draft (matplotlib), data/fig2_profile.json
check/      check.md from the reference run
data/       README.md only; listener data go in data/listeners/ (not tracked)
work/       outputs (not tracked)
```

## License

MIT (see `LICENSE`), except `compat/matlab/octrand_mex.c`, which follows GNU Octave's `randmtzig.cc` and is
GPL-3.0-or-later.
