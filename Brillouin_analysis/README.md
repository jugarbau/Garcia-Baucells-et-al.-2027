# Brillouin analysis

MATLAB code for processing and analysing Brillouin microscopy data of
*C. elegans* embryos, combined with confocal fluorescence imaging to
identify centrosomes and chromosomes.

## Purpose

This code reconstructs Brillouin shift and R² maps from raw HDF5 or CSV
Data, builds centrosome / chromosome masks from ilastik segmented files of the confocal images, interpolates the Brillouin maps onto the
confocal image grid, and quantifies mean Brillouin shift and centrosome
intensity per region of interest across cell-cycle stages (prophase,
metaphase, anaphase, telophase) and cell stages (one-cell vs. two-cell).
It also produces the summary plots and Kruskal-Wallis + posthoc statistics
shown in the manuscript.

## Prerequisites

The code expects a folder structure where each acquisition date occupies one
folder, named with `YYMMDD`, and each sample lives in its own subfolder
named with the full acquisition timestamp:

    <root>/
      211124/
        211124_16h32m51s_…_sample02/
        211124_16h33m46s_…_sample03/
      211125/
        …

Each sample folder must contain:

- Confocal and Simple Segmentation images (`.tif` or `.png`) whose filenames
  contain `GFP` and either `before` or `after`.
- Centrosome / chromosome mask PNGs (optional, generated interactively if
  missing):

      Centrosome Segmentation_before.png
      Chromosome Segmentation_before.png
      Centrosome Segmentation_after.png
      Chromosome Segmentation_after.png

- The raw Brillouin data, as either `*BrillouinRawdata*.hdf5` (preferred) or
  `*BrillouinData.csv`.
- A `variables.mat` file (used as input by the aggregator; refreshed by the
  main script if it already exists).

## Functions

The pipeline is split across three main scripts:

**`Brillouin_Celegans_analysis.m`** — main analysis script. Loads confocal
images and masks, reconstructs Brillouin maps (`RawDataHandler_HDF5` /
`RawDataHandler`, `getXYZ`, `ReconstructImage`), performs quality filtering
and interpolation, builds overlap masks, clusters cytoplasm with k-means,
and saves per-sample `variables.mat`.

**`Collect_variables_centrosomes_chromosomes.m`** — walks the sample tree,
aggregates centrosome area, overlap area, mean/std Brillouin shift for
centrosomes, chromosomes and cytoplasm, categorises samples by cell-cycle
stage and cell stage (see *Outputs*), and saves the aggregated structure.

**`Plot_cellcycle_shift.m`** — 2024+ one-cell vs. two-cell metaphase plots
per region, with `compare_experimental_groups` for the statistics.

**`file_organization/`** — optional helper scripts that prepare the data
(rename, copy, delete, fix sample numbering) before analysis. They are not
required to run the analysis itself.

The following functions must be on the MATLAB path (typically inside
`internal functions/`):

- `CROIEditor`, `your_roi_defined_callback` — interactive ROI editor - also File Exchange Jonas Reber
    % date. Mai 6th 2011
- `RawDataHandler`, `RawDataHandler_HDF5` — Brillouin data readers
- `getXYZ`, `ReconstructImage` — coordinate grids and map reconstruction
- `compare_experimental_groups` — Kruskal–Wallis + posthoc statistics
- `adjustSaturation` — colour saturation adjustment
- `UnivarScatter` (File Exchange, Jakub Nedbal) — scatter + boxplot overlay

## Outputs

- **`segmented_images.mat`** (per sample) — confocal and mask images.
- **`variables.mat`** 
  per-sample workspace containing `pxSize`, before/after confocal and mask
  arrays, overlap masks, centroids, cytoplasm masks, and the reconstructed
  `CentrosomeShift` / `ChromosomeShift` / `CytoplShift` maps.
- **`Celegans_all_samples.mat`** (aggregate) — structure `categorizedData`
  with per-category arrays of per-sample metrics. Sample categories depend
  on the acquisition date:
  - date folders **≤ 230222** (year ≤ 2023): `pro`, `meta`, `ana`, `telo`
  - date folders **≥ 240419** (year ≥ 2024): `pro_one`, `pro_two`,
    `meta_one`, `meta_two`, `ana_one`, `ana_two`
- **Summary figures** — combined metaphase (2024+) and per-stage delta
  (pre-2024) plots, produced by the two plotting scripts.

## Parameters

Key parameters are set at the top of each script:

- `Qthr` (default 0.8) — R² quality threshold below which pixels are
  discarded.
- `StepSize` (default 0.6 µm) — Brillouin acquisition step size.
- `lambda_corr = 660/532` — wavelength correction applied to Brillouin shift
  values in the delta plots for data acquired with 660 nm laser.
- `doPlots` (prompt at start of `Brillouin_Celegans_analysis`) — when `false`,
  figures and `dbstop` breakpoints are disabled for batch processing.

## Requirements

- MATLAB R2020b or later
- Image Processing Toolbox (`imfill`, `imclearborder`, `imcomplement`,
  `imresize`, `imsegkmeans`, `bwareaopen`, `regionprops`)
- Statistics and Machine Learning Toolbox (`boxplot`, `kruskalwallis`,
  `multcompare`)
- File Exchange: `UnivarScatter`

## How to run

1. Open MATLAB and add the repository folder (and its `internal functions/`
   subfolder) to the path:

       addpath('internal functions')

2. Run `Brillouin_Celegans_analysis` after editing the `path` variable at
   the top of the script to point at your TIFF root. Answer the prompt:

       Plot figures and stop at debug points? [y]es/[n]o :

   Choose `n` for batch processing (masks must already exist as PNGs).
   Choose `y` for interactive inspection, which opens the ROI editor when
   masks are missing and stops at debugger breakpoints.

3. Run `Collect_variables_centrosomes_chromosomes` with the same `path`.
   It produces `Celegans_all_samples.mat`.

4. Run `Plot_cellcycle_shift` and/or `Plot_cellcycle_delta_shift_pre2024`
   from the folder containing `Celegans_all_samples.mat`.

## Notes and caveats

- `pxSize` must be present in each sample's `variables.mat`; it is computed
  during `Brillouin_Celegans_analysis` from the Brillouin and confocal
  image sizes.
- The 2024+ categorisation relies on the tokens `pro` / `meta` / `ana`
  combined with `one` / `two` in the sample folder name; the pre-2024
  categorisation additionally recognises `telo`. If your naming differs,
  update `categorizeSample` in `Collect_variables_centrosomes_chromosomes.m`.

## Reference

If you use this code in your work, please cite the associated manuscript:

Garcia Baucells, J. et al. *Centrosome Softening as a Mechanical Adaptation
for Mitosis*. bioRxiv (2025). doi: 10.1101/2025.09.09.675178

Raw imaging data used in this study has been deposited in the BioImage
Archive under accession S-BIAD1234.

## License

MIT (code). Data: CC BY 4.0.

## Author
Júlia Garcia Baucells, 2021-2025
