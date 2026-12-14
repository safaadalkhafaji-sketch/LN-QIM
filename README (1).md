# LN-QIM: blind colour image watermarking with locally normalized QIM

MATLAB code and per-image results for the paper

> *Blind Colour Image Watermarking Robust to Non-Uniform Intensity Changes by Locally Normalized QIM*,
> International Journal of Intelligent Engineering and Systems (IJIES), paper ID 20268291.

The code embeds a 16 × 16 colour logo (3 bit planes per channel, 2304 bits) by dithered QIM in the second-level Haar
approximation (LL2) of the luminance and compares seven normalizers in one framework: plain QIM, logarithmic QIM (LQIM),
rational dither modulation (RDM), normalized dither modulation (NDM), a global mean, LN-QIM (centred N × N local mean,
fixed-point encoder) and the one-factor controls of Section 6.7. Every number in the paper is produced by the scripts
below; repeated runs give identical results.

## Requirements

- MATLAB R2018a or later (tested with R2021a, Windows 64-bit)
- Image Processing Toolbox
- No trained models: the method has no learned parameters.

## Images

The images are not redistributed. Download them from the original sources and put all 29 files in one folder:

| Set | Files | Source |
|---|---|---|
| Kodak (24 images, 768 × 512) | `kodim01.png` … `kodim24.png` | Kodak Lossless True Color Image Suite |
| USC-SIPI (5 images, 512 × 512) | `4.2.01.tiff`, `4.2.03.tiff`, `4.2.05.tiff`, `4.2.06.tiff`, `4.2.07.tiff` | USC-SIPI Image Database, Miscellaneous volume |

Split (seed 1, fixed in the code):

- **Tuning (9):** 4.2.05, 4.2.07, kodim01, kodim02, kodim10, kodim14, kodim22, kodim23, kodim24
- **Test (20):** 4.2.01, 4.2.03, 4.2.06, kodim03–kodim09, kodim11–kodim13, kodim15–kodim21

The logo is `wm_letters_16x16.png` (in this repository). Images are cropped to a multiple of 8 pixels at the
bottom-right before embedding.

## Repository structure

```
LN-QIM/
├── README.md
├── LICENSE
├── wm_letters_16x16.png        logo embedded in all experiments
├── code/                       MATLAB scripts (and one Python plotting script)
└── results/                    all outputs used in the paper (per image, per key, per step)
    └── E8_crops/               worst-region crops for visual inspection
```

## Files

| File | Purpose | Produces |
|---|---|---|
| `code/watermark_eval.m` | Main evaluation (v6): step selection, 22 attacks, gain and gamma sweeps, operating curves | Tables 1–2, Figs. 4–5, `results_<mode>/watermark_results.mat` |
| `code/compare_results.m` | Comparison across methods, first-key frontier (its `fixed_point_study.csv` is the first-submission study, superseded by E3) | Table 4, `results_comparison/` |
| `code/extra_attacks.m` | Offsets, illumination ramp, vignetting | Table 3 |
| `code/timing_runs.m` | Embedding and extraction time (dedicated run, median of 5; reference for absolute times) | Section 6.2 |
| `code/export_zoom.m`, `code/export_logos.m` | Zoomed crops and decoded logos | Figs. 1, 3 |
| `code/revision_experiments.m` | All experiments added in the revision (blocks E1–E9, see below) | Tables 5–9, Sections 6.1–6.10 |
| `code/select_extra_set.m` | Builds the independent DIV2K set (central crops, selection by image statistics) | `extra_set/`, `extra_set_selection.csv` |
| `code/plot_fig6.py` | Draws Fig. 6 from `results/E5_frontier_per_image.csv` (Python 3, pandas, matplotlib) | `Fig6_frontier_all_keys.pdf` |
| `results/comparison_*.csv` | Tables 2–4 of the first submission (first key) | — |
| `results/E1_*.csv` … `results/E9_*.csv` | Outputs of the revision experiments | — |
| `results/selected_delta.mat` | Steps selected on the tuning set for the methods added in the revision | — |
| `results/extra_set_selection.csv` | DIV2K files of the independent set and their statistics | — |

## Reproducing the paper

1. Download the images (see above) into one folder, and for E7 and E9 the DIV2K validation images
   (`DIV2K_valid_HR.zip`, https://data.vision.ee.ethz.ch/cvl/DIV2K/).
2. In MATLAB, make the repository root the current folder (it holds the logo) and run `addpath('code')`.
   All scripts write their outputs below the current folder.
3. Run `watermark_eval.m` once per method mode (the mode is set at the top of the file), then `compare_results.m`
   and `extra_attacks.m`.
4. Run `select_extra_set.m` and choose the folder `DIV2K_valid_HR`; it writes `extra_set/` (24 hosts).
5. Run `revision_experiments.m`. It asks for the folder of the 29 images, uses `extra_set/` when it exists, and writes
   `results_revision/`. Each block E1–E9 is switched on or off at the top of the file; steps selected for new methods
   are cached in `results_revision/selected_delta.mat`.
6. Run `python code/plot_fig6.py` to draw Fig. 6 from the CSV files in `results/`.

Check before using new results: E4 with the first key reproduces Tables 2–3 of the paper exactly, and E5 with the first
key and the aggregate rule at 36 dB reproduces Table 4 exactly.

| Block | Reviewer request | Output files | Paper |
|---|---|---|---|
| E1 | predicted vs measured shift by region | `E1_shift_prediction.csv` | Section 6.8, Table 7 |
| E2 | copy-level decomposition (floor, clipping, soft sum) | `E2_copy_decomposition.csv`, `E2_bit_level.csv` | Section 6.8 |
| E3 | fixed-point iterations T = 1…8 (mismatch: median over the 60 cases of the per-case median; `tEmbed_ms` is timed inside the evaluation loop and is used only to compare values of T) | `E3_iterations.csv` | Sections 3.4, 6.6 |
| E4 | all keys, erroneous bits, bit planes, paired CIs | `E4_summary.csv`, `E4_paired_differences.csv`, `E4_per_image_per_key.csv` | Section 6.2 |
| E5 | equal-distortion frontier, all keys | `E5_*.csv` (Fig. 6 via `plot_fig6.py`) | Section 6.5, Table 5, Fig. 6 |
| E6 | one-factor controls, ramp directions and slopes | `E6_controls.csv` | Section 6.7, Table 6 |
| E7 | independent image set, payloads, densities | `E7_*.csv` | Section 6.9, Table 8 |
| E8 | worst block vs block size and offset, local SSIM | `E8_block_sensitivity.csv`, `E8_crops/` | Section 6.1 |
| E9 | step chosen per image for PSNR 38 dB (side information) | `E9_summary.csv`, `E9_per_image_per_key.csv` | Section 6.10, Table 9 |

## Protocol details

**Generator.** MATLAB's default generator (Mersenne Twister, `rng(seed)` with the 'twister' algorithm); the previous generator state is restored after each seeded call.

**Payload.** The 16 × 16 logo is resized to M × M, quantized to 3 bits per channel and split into bit planes (`bitsFromWM`): 2304 bits ordered by plane (MSB first), channel, column and row. The random payload of E7/E9 uses `rng(777)`. The bit vector of every run can be regenerated with `buildHost`.

**Keys and seeds.** Tuning key 999; test keys 2024, 3031 and 4047. The key seeds the slot permutation, the whitening
sequence and the dither (`makeSlotsUEP`). Random attacks use `rng(100*kk + a)`, where `kk` = 1, 2, 3 is the index of the
test key and `a` the index of the attack in `attackList` (main table), and `rng(500 + a + 1000*(kk-1))` in the
operating curves (E5; for the first key this equals the seeds of the first submission).

**Step selection.** For every method, Δ is the value of its grid with the lowest mean BER over JPEG quality 30 to 100
(step 10) on the tuning set, among the values with mean PSNR ≥ 38 dB (`getDelta` in `revision_experiments.m`).

**Equal-distortion comparison.** *Aggregate rule* (Table 4): for each Δ, BER and worst 64 × 64 block PSNR are averaged
over the 20 test images, and the BER is interpolated linearly at 36 dB. *Per-image rule* (Table 5 and Fig. 6): each image/key curve
is interpolated at its own 36 dB; curves that do not reach the target inside the grid are excluded (counts reported);
keys are averaged inside each image. *Frozen rule* (Table 5): largest grid Δ whose mean tuning-set worst block is
≥ 36 dB, applied to the test set without interpolation. Intervals: 95 % percentile bootstrap, 10 000 replicates,
images resampled with all their keys (`bootCI`, seed 12345).

**RDM initialization.** g₁ = c = 2; for 2 ≤ k ≤ L the RMS is taken over the k − 1 available coefficients; the scan runs
column by column through the band without restarting (variant `scanWrap = false` restarts it in every column);
denominator bounded below by 10⁻³.

**Attacks.** All attacks act on the stored 8-bit watermarked image in double precision on [0, 1]. Only JPEG (`imwrite`
with `'Quality'`) and JPEG2000 (`'CompressionRatio'`) pass through an 8-bit file. The decoder crops or zero-pads the
received image at the bottom-right to the host size H × W, which it knows together with the key.

**Rounded zeros.** A mean BER printed as 0.00 % can hide a few erroneous bits; the column `ErroneousBits` in
`E4_per_image_per_key.csv` gives the exact count for every image, key and attack.

## Licence and citation

MIT licence (see `LICENSE`). If you use this code, please cite the paper above.

The Kodak, USC-SIPI and DIV2K images are not part of this repository and remain under the terms of their
owners; DIV2K is provided for academic research only.
