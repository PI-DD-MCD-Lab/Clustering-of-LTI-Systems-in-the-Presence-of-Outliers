# Clustering of LTI Systems in the Presence of Outliers

MATLAB research code for [Clustering of LTI Systems in the Presence of Output Measurement Outliers: A Variational EM Method](https://doi.org/10.1109/lcsys.2026.3704418), Xiaoquan Tang and Tianshi Chen.

## Data and configuration

Data are distributed separately in `dataset_dpsmrm`, containing three outlier databanks and a system bank. They are not included in this repository.

**Known mismatch:** the supplied `main_bdpmm.m`, `main_dpsmrm.m`, `main_fsmrm.m`, and `main_kmeans.m` request `databank_outlier_N30_repi100_snr110_size100_prob1_scale10.mat`. The available databanks have `scale100` filenames (prob1, prob5, and prob10). Resolve the intended experiment configuration before running; do not rename scale100 data to scale10 or assume they are equivalent.

## Running

1. Open the repository in MATLAB.
2. Replace machine-specific `/home/tangxiaoquan/...` paths in the entry scripts with your local paths. Add the supplied helper folders, including `VEM_basic_function` and `outlier_robust_sysid_toolbox` as required, and the separate dataset folder to the MATLAB path. Check references to `basis functions` against the supplied folder layout.
3. Resolve the dataset mismatch above, then run an individual `main_*.m` script or `main.m` to invoke the four comparison methods.

Original research code is preserved. Experiments have not been rerun or dependencies exhaustively validated for this upload. Dataset files and macOS metadata are excluded.
