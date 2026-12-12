# Listener data

The scripts need the files below in `data/listeners/` (or in the folder set as `C.data` in `local_paths.m`).
They are records of individual research participants and are **not in this repository**. The data were collected
under BTNRH IRB protocol 06-13-XP. Whether they can be released, and in what form, is for the BTNRH IRB and the
participants' consent terms to decide; until then they are available from the authors on request.

`.gitignore` excludes `data/listeners/` and `work/` (all per-listener intermediate files and model runs).

| File | Content | Used by | SHA-256 |
|---|---|---|---|
| `QVC_Combined.mat` | qVCV trial records: unaided (2 sessions x 100 trials, field `T_Combined`, IDs `ID`) and aided (`Ta_Combined`, `IDa`) | s01 | `ec28eab5f36aebccd3be599e9421c8e7e37bbc3ad319e8038d1500f140f8f5ea` |
| `qvcv_ccm.mat` | unaided confusion counts per listener (`uids`, `ccms`) | s01, s04, s07 | `3b70c4f53b039b8ab503b0013fd3d617a708401ebf46c5d479e2bfce2f9be2ea` |
| `qcls_data.mat` | audiometric thresholds (`thr`, dB HL at 0.25 to 8 kHz) and qCLS levels (`ellc`) per listener (`id`) | s01, s07 | `91a45688b197c5deb38a886db8c5a529166d94e1b5ccdb5c4d71a5ab6dada45e` |
| `ages.json` | age in years per listener ID | s01 | `992b3fb81099aacb934cfe2435d96f62a9fae8523d35727d51ae7583cc6a052c` |
| `verifit_io.csv` | Verifit-2 Speechmap records of the laboratory aids: insertion gain at 55/65/75 dB and compression ratios per band | s01 | `8a44cd6317bde7e215ed4a9a05947306b4541f6bfa562022159312a418df8699` |
| `rx_verifit.json` | Verifit REAR, prescriptive target and thresholds in dB SPL per ear (used for the earlier Rx input) | s01 | `f5bc7ddd024641bb9191ae2e365c984889da4d0eb8abbb62414c935d952ee604` |

`reference/` (optional): the stage 13 copies of the derived inputs (`s6_data.mat`, `sess_ccm.mat`, `rx.mat`,
`vf.mat`, `tone_exc.mat`, `fit_hl_dn.mat`, `rthr.mat`, `clean.mat`). When present, `s01_inputs` compares its outputs
with them.

## Provenance notes

- `QVC_Combined.mat`, `qvcv_ccm.mat` and `qcls_data.mat` are the analysis files of Hajicek et al. (2026)
  (`2024_Quick_Tests/qVCV_analysis`).
- `ages.json` was transcribed from the participant list (`qVCV_analysis/participants.docx`); no script made it.
- `verifit_io.csv` was digitized from the Verifit-2 Speechmap screens and tables (project folder
  `adaptation-test/aided-vcv/verifit/`).
- `rx_verifit.json` was built on 9 December 2026 from the Verifit fitting sheet (`Data/qVCV_HAfit_pre2026-12-10.xlsx`);
  the script that built it was not kept. It is used only for the earlier Rx input (REAR minus REUR, target).
- Per-ear outputs that the pipeline writes to `work/` (model confusion matrices, `benefit_dd14_frm.csv`,
  `cmp_*.mat`) are derived from these records and carry listener IDs, so they are also kept out of the repository.
