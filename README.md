# MLS-VSK for MRI Super-Resolution

MATLAB implementation of the **Moving Least Squares with Variably Scaled Kernels (MLS-VSK)** method for improving spatial resolution of Magnetic Resonance Images, with a focus on Apparent Diffusion Coefficient (ADC) maps.

This code accompanies the paper:

> *A variably scaled moving least squares approach for improving resolution in magnetic resonance imaging*
> M. Karimnejad Esfahani, F. Marchetti, I. Cama, S. De Marchi, C. Campi
> Preprint submitted

---

## Method Overview

The MLS-VSK approach reconstructs high-resolution MRI slices from downsampled data by:
1. Fitting local low-degree polynomials via **Moving Least Squares (MLS)**
2. Scaling the kernel weights using **Variably Scaled Kernels (VSK)**, which encode image discontinuities (edges) into the weight function
3. Comparing against standard baselines

Metrics evaluated: **RMSE**, **Total Variation (TV)**, **Sharpness Index (SI)**, **pSNR**.

---

## Repository Structure

```
MLS_VSK_MRI/
├── src/
│   ├── ADC_denoised.m        # Experiment on real ADC NIfTI images
│   └── synthetic.m           # Experiment on synthetic ADC maps
├── results/
│   ├── ADC/                  # Output folder for real ADC results
│   └── synthetic/            # Output folder for synthetic results
├── data/                     # Place input data here (see Data section)
└── README.md
```

> **Note:** The helper functions called by the scripts (`MLS`, `MLS_VSDK`, `scalePoints`, `downsample`, `compute_synthetic_ADC`, `total_variation`, `sharpness_index`) are expected to be on the MATLAB path. Add them before running.

---

## Requirements

- MATLAB R2020b or later
- Image Processing Toolbox (for `psnr`)
- Statistics and Machine Learning Toolbox (for `knnsearch`)
- [NIfTI toolbox](https://www.mathworks.com/matlabcentral/fileexchange/8797) or built-in `niftiread` (R2017b+)

---

## Data

### Real ADC experiment (`ADC_denoised.m`)
Place the following file in the repo root or update the path in the script:
- `ADC.nii` — 4D NIfTI file with ADC maps (volume index `2` is used)

### Synthetic experiment (`synthetic.m`)
Place the following file in the repo root or update the path in the script:
- `aseg.auto.nii` — FreeSurfer brain segmentation used to generate synthetic ADC maps

---

## Usage

### Real ADC images
```matlab
% Edit parameters at the top of the script if needed, then run:
run('src/ADC_denoised.m')
% Results saved to: results/ADC/
```

### Synthetic ADC maps
```matlab
run('src/synthetic.m')
% Results saved to: results/synthetic/
```

### Key configurable parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `rbf_type` | `'matern'` | RBF kernel: `'matern'` or `'Gaus'` |
| `ep_list` | `[1, 50]` | Shape parameter values |
| `degree_list` | `[1,2,3,4]` | Polynomial degree for MLS |
| `method` | `{'nearest','linear'}` | VSK scaling interpolation |
| `meshStep` | `2` | Downsampling factor |
| `direction` | `'horizontal'` | Slice direction: `'horizontal'` or `'vertical'` |

---

## Output

Each run produces `.csv` and `.mat` files per method/configuration in the results folder:

```
res_synth_interp_linear.csv
res_synth_interp_cubic.csv
res_synth_mls_matern_ep<EP>_degree<D>.csv
res_synth_mls_vsk_matern_ep<EP>_degree<D>_<method>.csv
```

Each file contains per-slice metrics: RMSE, TV, SI, pSNR.

---

## Citation

If you use this code, please cite:

```
M. Karimnejad Esfahani, F. Marchetti, I. Cama, S. De Marchi, C. Campi,
"A variably scaled moving least squares approach for improving resolution
in magnetic resonance imaging", preprint, 2026.
```

---

## License

see LICENSE.txt
