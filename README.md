# Osprey-MRSI
[![GitHub release (latest by date)](https://img.shields.io/github/v/release/HJZollner/osprey-mrsi)](https://github.com/HJZollner/osprey-mrsi/releases)
[![GitHub Release Date](https://img.shields.io/github/release-date/HJZollner/osprey-mrsi)](https://github.com/HJZollner/osprey-mrsi/releases)
[![GitHub commit activity](https://img.shields.io/github/commit-activity/m/HJZollner/osprey-mrsi?foo=bar)](https://github.com/HJZollner/osprey-mrsi/commits/develop)
[![GitHub last commit](https://img.shields.io/github/last-commit/HJZollner/osprey-mrsi)](https://github.com/HJZollner/osprey-mrsi/commits/develop)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/HJZollner/osprey-mrsi/blob/main/LICENSE.md)


<img src="graphics/osprey.png" alt="Osprey" width="200"/>
Osprey MRSI is an extension of the Osprey MRS toolbox  for state-of-the art processing and quantitative analysis of in-vivo magnetic resonance spectroscopy imaging (MRSI) data.

### Features
- 1-file job definition system for reproducible data analysis
- Automated recognition of input file format and sequence origin
- Fully-automated loading and pre-processing pipeline for optimal SNR, linewidth, phasing, and alignment
- Integrated linear-combination modeling module
- Functions to create custom basis sets and import basis sets from LCModel or Tarquin
- Integrated voxel co-registration and segmentation module (requires SPM12)
- Quantification based on tissue fractions and (customizable) metabolite/tissue water relaxation times
- Atlas-based analysis of the MRSI data
- Interactive GUI to display MRSI data, quality assessment, and quantitative results at each step of the analysis
- Seamless integration with FSLeyes viewer for even more interactive review

### Supported methods
- Conventional MRSI (Spin Echo, FID)
- GABA-edited MEGA Spin Echo MRSI

### Supported file formats
- NIfTI-MRS (see [spec2nii toolbox](https://github.com/wtclarke/spec2nii) for more details about how to convert your data)
- Philips: SDAT/SPAR, DATA/LIST
- Siemens & GE are supported via conversion to NIfTI-MRS

## Getting started

### Prerequisites

Osprey-MRSI requires [MATLAB](https://www.mathworks.com/products/matlab.html) and
has been tested on version 2017a and newer. The following toolboxes are
required for full functionality:

- Optimization
- Statistics and Machine Learning

#### Plotly
Osprey-MRSI uses [plotly](https://plotly.com/matlab/getting-started/) to generate interactive HTML reports (osprey-mrsi/mrsi/OspreyMRSIHTMLReport.m). The dependencies for this are automatically installed during the first function call. Please consult the above reference website for more information.

#### FSLeyes
If you want to use FSLeyes for interactive inspection of the MRSI analysis results, in addition to the Osprey-native visualization, you will have to install FSLeyes (v0.1.17.0) as described [here](https://fsl.fmrib.ox.ac.uk/fsl/docs/utilities/fsleyes.html).

Make sure the fsleyes-plugin-mrs (v0.1.7) is correctly installed with your FSLeyes. Otherwise, follow the instructions described [here](https://git.fmrib.ox.ac.uk/wclarke/fsleyes-plugin-mrs).

For full feature support you will also have to add the viridis colourmap to FSLeyes. Find the location of FSLeyes, e.g., _…/FSLeyes/lib/python3.13/site-packages/fsleyes/assets/colourmaps_, copy the viridis color map file from _osprey-mrsi/mrsi/viridis.cmap_ into the colourmaps folder, and add ‘virdis Viridis’ to the order.txt file located in the same folder.

### Installation

Download the latest **Osprey-MRSI** code from its [GitHub
repository](https://github.com/HJZollner/osprey-mrsi), then extract and add the
entire folder (with subfolders) to your MATLAB path. Make sure to regularly
check for updates, as we frequently commit new features, bug fixes, and improved
functions.

To perform voxel co-registration and tissue segmentation, download **SPM12**
[from the UCL website](http://www.fil.ion.ucl.ac.uk/spm/software/spm12/), then
extract and add to your MATLAB path. If you run an Apple Silicon processor 
(M1 and later), please download the [SPM development version from GitHub](https://github.com/spm/spm).

Make sure to remove Osprey, FID-A, and Gannet from your MATLAB path.

### Workflow Demonstration 

Visit the [Open Science Framework](https://osf.io/vkdpr/overview) to download all example datasets and run the workflow demonstration described in the Osprey-MRSI manuscript.

## Contact, Feedback, Suggestions

To report bugs and problems or to request features, please open a [GitHub Issue](https://github.com/HJZollner/osprey-mrsi/issues).

For all other questions, feedback, suggestions, or critique, please visit either:

- the [Osprey support forum](https://forum.mrshub.org/c/mrs-software/osprey/10) on the [MRSHub](https://www.mrshub.org), if you think your question is of significance to the wider community.

We also welcome your direct contributions to Osprey here in the GitHub repository.

## Developers

- [Helge J. Zöllner](mailto:hzoelln2@jhu.edu)


Should you publish material that made use of Osprey-MRSI, please cite the following publications:

[HJ Zöllner, AR Craven, V Karlaftis, WT Clarke, DK Senapati, DDM Lin, G Oeltzschner, PB Barker. Fully automated open-source analysis and interactive visualization of magnetic resonance spectroscopic imaging (MRSI) data in Osprey-MRSI. bioRxiv 2026.09.02.748934 (2026)](https://doi.org/10.64898/2026.09.02.748934)

[HJ Zöllner, C Davies-Jenkins, D Simicic, A Tal, J Sulam, G Oeltzschner. Simultaneous multi-transient linear-combination modeling of MRS data improves uncertainty estimation. Magnetic Resonance in Medicine 92(3):916–25 (2024).](https://doi.org/10.1002/mrm.30110)


## Acknowledgements

This work has been supported by NIH grants R01 EB016089, P41 EB15909, P41 EB031771, R01 EB023963, K99/R00 AG062230, R21 EB033516, R01 EB035529, and K99/R00 AG 080084.

We also wish to thank the following individuals for their contributions to the
development of Osprey-MRSI and shared processing code:

- Georg Oeltzschner (Johns Hopkins University, Baltimore, MD)
- Alexander R. Craven (Haukeland University, Bergen)
- Dillip K. Senapati (Johns Hopkins University, Baltimore, MD) 
- Jamie Near (McGill University, Montreal)
- Ralph Noeske (GE Healthcare, Berlin)
- Peter Barker (Johns Hopkins University, Baltimore, MD)
- Robin de Graaf (Yale School of Medicine, New Haven, CT)
- Philipp Ehses (German Center for Neurodegenerative Diseases, Bonn)
- Wouter Potters (UMC Amsterdam)
- Xiangrui Li (Ohio State University, Columbus, OH)
- Peter Van Schuerbeek (UZ Brussel)

We would also like to thank Julia Stabinska [Kennedy Krieger Institute, Baltimore, MD](https://scholar.google.com/citations?&user=N0BH6xYAAAAJ) for continued feedback.
