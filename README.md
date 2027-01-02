# C. elegans centrosome and Brillouin analysis

MATLAB code for analysing *C. elegans* embryos combining spinning-disk confocal imaging of centrosomes with Brillouin microscopy, used in *Centrosome Softening as a Mechanical Adaptation for Mitosis* (Garcia Baucells et al., bioRxiv 2025).

## Repository structure

This repository contains two subfolders, each with its own README and code:

- **'Centrosome_segmentation/'**: detects, segments and quantifies centrosomes from spinning-disk confocal image sequences of *C. elegans* embryos expressing GFP:SPD-5, and produces the per-embryo centrosome volume and intensity time series.
- **'Brillouin_analysis/'**: processes Brillouin microscopy data combined with confocal imaging, reconstructs Brillouin shift and R² maps, quantifies mean Brillouin shift per region of interest (centrosomes, chromosomes and spindle-region background) and produces the cell-cycle summary plots and statistics.

See the individual READMEs for prerequisites, function lists, parameters, requirements, and how-to-run instructions for each pipeline.

## Requirements

- MATLAB R2021b or later
- Image Processing Toolbox
- Statistics and Machine Learning Toolbox
- File Exchange: 'UnivarScatter' (Jakub Nedbal), 'boundedline' (Kelly Kearney), 'CROIEditor' (Jonas Reber)

## Reference

If you use this code in your work, please cite:

Garcia Baucells, J. et al. *Centrosome Softening as a Mechanical Adaptation for Mitosis*. bioRxiv (2025). doi: 10.1101/2025.09.09.675178

Raw imaging data used in this study has been deposited in the BioImage Archive under accession S-BIAD1234.

## License

MIT (code). Data: CC BY 4.0.

## Author

Júlia Garcia Baucells, 2021–2025
