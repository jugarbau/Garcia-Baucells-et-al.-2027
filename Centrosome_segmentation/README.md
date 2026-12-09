{\rtf1\ansi\ansicpg1252\cocoartf2820
\cocoatextscaling0\cocoaplatform0{\fonttbl\f0\fswiss\fcharset0 Helvetica;}
{\colortbl;\red255\green255\blue255;}
{\*\expandedcolortbl;;}
\paperw11900\paperh16840\margl1440\margr1440\vieww12440\viewh10400\viewkind0
\pard\tx720\tx1440\tx2160\tx2880\tx3600\tx4320\tx5040\tx5760\tx6480\tx7200\tx7920\tx8640\pardirnatural\partightenfactor0

\f0\fs24 \cf0 # Centrosome segmentation\
\
MATLAB code for detecting, segmenting, and quantifying centrosomes from spinning-disk confocal image sequences of *C. elegans* embryos expressing GFP:SPD-5.\
\
This folder corresponds to the "Analysis of Spinning Disk Confocal Centrosome Image Sequences" section of the manuscript (Methods).\
\
## Purpose\
\
This code identifies the centrosome midplane, segments centrosomes in 2D and 3D using Otsu's method, extracts morphological and intensity properties, resolves closely spaced centrosomes via watershed, and excludes out-of-focus or truncated centrosomes. It also performs radial intensity profiling to assess centrosome size independently of intensity thresholding, by generating concentric elliptical rings centered on the segmented centroid, fitting the mirrored radial profile with a Gaussian, and converting the full-width half-maximum (FWHM) to a physical radius.\
\
## Prerequisites\
\
The code expects a specific folder structure. All movies belonging to the same embryo must be placed inside one parent folder whose name begins with a common identifier (for example, the lab strain identifier `DAM`). Inside this parent folder, each movie of that embryo must be in its own subfolder named with the `Seq` prefix (for example, `Sequence01`, `Sequence02`).\
\
Each `Seq` folder must contain at least the following:\
\
- The movie to be analyzed, whose filename begins with `GFP`.\
- The original metadata text file exported from Visiview.\
- The timestamps text file.\
\
At least one `Seq` folder must contain a synchronization text file specifying the reference frame number as a bare integer (for example, `24` for cytokinesis onset at frame 24). The reference timepoint is passed to the code as a string and must be one of the following: `CytokinesisOnset`, `MalePermeabilization`, or `ChromosomeDecondensation`. This string must also appear in the name of the synchronization text file (for example, `CytokinesisOnset.txt`), since the code identifies the file by matching this name.\
\
## Functions called\
\
The entry point is `centrosomeConfocalAnalysis`, which calls `define_parameters` and then `processCentrosomeImages`. The functions called by each script, in order, are:\
\
**`processCentrosomeImages`**: `determine_camera_bkg`, `save_movie_GFP`, `save_metadata`, `find_MetaphaseOnset` (optional), `bleach_correction_exp_fit`, `posterior_coordinates`, `save_centrosome_coordinates`, `save_embryo_bkg_coordinates`, `centrosome_segmentation`, `find_closest_points`.\
\
**`centrosome_segmentation`**: `AP_embryo_axis`, `extract_3D_region_properties`, `estimate_radius_from_radial_profile`, `calculate_centrosome_angles_distances`, `save_centrosome_properties`, `save_2D_centrosome_props`, `save_3D_centrosome_props`, `angle_AP_centrosomes_axis`.\
\
All of these must be on the MATLAB path. Shared helper functions live in `../utils/`.\
\
## Workflow\
\
The main entry point is `processCentrosomeImages.m`, which loops over movie sequences and calls `centrosome_segmentation.m` for each sequence. Both are described below.\
\
### `processCentrosomeImages.m` \'97 driver script\
\
1. Locates sequence folders and determines the developmental-stage scaling factor `sz_factor` from the folder name. `sz_factor` sets the size of the square used to calculate embryo cytoplasm background, which depends on cell size and therefore on developmental stage.\
2. Determines camera background (`determine_camera_bkg`) if `Results_background` is missing.\
3. Saves processed GFP movies (`save_movie_GFP`) and metadata (`save_metadata`).\
4. Finds the MetaphaseOnset folder (`find_MetaphaseOnset`) when the synchronization timepoint is `CytokinesisOnset`.\
5. Computes bleach correction (`bleach_correction_exp_fit`).\
6. Reads posterior coordinates (`posterior_coordinates`).\
7. Saves centrosome and embryo background coordinates (`save_centrosome_coordinates`, `save_embryo_bkg_coordinates`).\
8. Runs `centrosome_segmentation` for each sequence.\
9. Assigns anterior/posterior centrosomes using `find_closest_points` and swaps metrics where needed.\
10. Synchronizes time relative to the reference timepoint and saves `Seq2` and `Seq3` structures.\
\
### `centrosome_segmentation.m` \'97 per-sequence segmentation\
\
1. Loads movie, bleach correction factor, centrosome coordinates, and embryo background.\
2. Applies photobleaching correction and computes the maximum intensity projection.\
3. Identifies the centrosome midplane as the z-plane with maximum summed intensity within a 30-px square.\
4. Applies 2D and 3D Gaussian filtering (3\'d73, \uc0\u963  = 1) and Otsu thresholding (`multithresh`).\
5. Extracts 2D properties (`regionprops`) and 3D properties (`extract_3D_region_properties`).\
6. Resolves closely spaced centrosomes via watershed when the 2D mask contains both.\
7. Computes radial intensity profiles (`estimate_radius_from_radial_profile`) and circularity correction.\
8. Excludes centrosomes touching the z-stack boundaries or showing >20% surface loss (26-connectivity `bwperim`).\
9. Computes centrosome-to-AP axis angles and distances (`calculate_centrosome_angles_distances`, `angle_AP_centrosomes_axis`) when applicable.\
10. Calculates inter-centrosome distance using `pdist`.\
\
## Inputs\
\
Intermediate files (such as `movie.mat`, `bleach_corr_factor.mat`, `Centrosome_coordinates.mat`, `Embryo_background.mat`, and `timestamps.mat`) are generated during the run and do not need to be prepared in advance. The user only needs to provide the raw movie, metadata, timestamps, and synchronization file described in Prerequisites.\
\
## Outputs\
\
`processCentrosomeImages.m` returns two structures, `Seq2` and `Seq3`, containing per-sequence, per-timepoint, per-centrosome measurements (radius, area, volume, intensity, circularity, aspect ratio, centroid, plane distance, and angle/distance metrics). Results are saved to a `.mat` file by the calling script.\
\
## Parameters\
\
Key parameters are set at the top of each script:\
\
- `SquareSize_S` (midplane square, default 15 px), `SquareSize_B` (centrosome square, default 30 px), `SquareSize_Rescue` (default 5 px).\
- `sz_factor` is derived from the folder name in `processCentrosomeImages.m` (0.7 for two-cell, 0.4 for four-cell and later, 1 otherwise).\
- Gaussian filter: kernel size 3, \uc0\u963  = 1 (2D and 3D).\
- Otsu threshold via `multithresh` on nonzero, normalized intensities.\
\
## Requirements\
\
- MATLAB R2021b or later\
- Image Processing Toolbox (`regionprops`, `imbinarize`, `bwdist`, `watershed`, `bwperim`, `multithresh`, `poly2mask`, `fspecial`, `imfilter`)\
- Statistics and Machine Learning Toolbox (`pdist`, `fitlm` if used downstream)\
\
## How to run\
\
1. Open MATLAB in this folder.\
2. Set the input folder name in `NameString` and the sequence index in `MovieIndex` at the top of `processCentrosomeImages.m`.\
3. Run `processCentrosomeImages`. Set `fig_str` to `'off'` for batch processing or `'on'` for interactive inspection (which enables `dbstop` points).\
\
## Notes and caveats\
\
- `posterior_coordinates` is called with the loop variable `i` left over from the previous loop (equal to `NSequences`). Confirm this is intended to use the last sequence.\
- The `Results_background` existence check uses `~isempty` on a path string, which is always true. Confirm the intended behavior if background results are missing.\
- Watershed is applied only to the 2D midplane; 3D parameters are retained only when 2D and 3D detect the same number of centrosomes.\
- Excluded centrosomes are set to `NaN` across all 2D and 3D measurements.\
\
## Reference\
\
See the manuscript Methods section "Centrosome segmentation" and Supplementary Fig. S1 for the validation of 2D segmentation against radial profiling and 3D segmentation.\
\
## License\
\
MIT (code). Data: CC BY 4.0.\
\
## Author\
\
Julia Garcia Baucells, 2021}