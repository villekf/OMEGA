# OMEGA
Open-source multi-dimensional tomographic reconstruction software for MATLAB, GNU Octave and Python.

## Table of contents
- [Introduction](#introduction)
    - [Projector models](#projector-models)
    - [Reconstruction algorithms](#reconstruction-algorithms)
    - [Prior models](#prior-models)
- [Getting started](#getting-started)
- [System requirements](#system-requirements)
- [Installation](#installation)
- [Additional and upcoming features](#additional-and-upcoming-features)
    - [Independent functions](#independent-functions)
    - [Upcoming features](#upcoming-features)
- [Known issues and limitations](#known-issues-and-limitations)
    - [Python & MATLAB & Octave](#python--matlab--octave)
    - [MATLAB & Octave](#matlab--octave)
    - [MATLAB](#matlab)
    - [Python](#python)
    - [Intel](#intel)
    - [Apple / Metal / MacOS](#apple--metal--macos)
- [Reporting bugs and feature requests](#reporting-bugs-and-feature-requests)
- [How to cite OMEGA](#citations)
- [Acknowledgments](#acknowledgments)
- [References](#references)

## Introduction

OMEGA is a piece of software for [MATLAB](https://www.mathworks.com/), [GNU Octave](https://www.gnu.org/software/octave/) and [Python](https://www.python.org/) to reconstruct tomographic data. The purpose of OMEGA is twofold. First, it is designed to allow easy, fast, and efficient reconstruction for any ray-tracing based tomographic imaging modality. Second, it is intended for easy algorithmic development by allowing easy matrix-free implementation of the forward (`A * x`) and backward (`A^T * y`) projection operations. While OMEGA allows the use of any ray-tracing based tomographic data, it is optimized for positron emission tomography (PET), computed tomography (CT) and single photon emission computed tomography (SPECT).

See [Features](https://omega-doc.readthedocs.io/latest/features.html) for more information on available features. See Known Issues and Limitations below for software limitations. If you wish to add your own code (e.g. reconstruction algorithm) see [Contributing code to OMEGA](https://github.com/villekf/OMEGA/wiki/Contributing-code-to-OMEGA).

Documentation for the current version is available at https://omega-doc.readthedocs.io/latest/index.html

The algorithms implemented so far include:
### Projector models
- Improved Siddon's ray tracer algorithm for the system matrix creation (code for regular Siddon available, but not used) [1,2]
- Orthogonal distance-based ray tracer [3]
- Volume of intersection ray tracer (THOR) [28].
- Interpolation-based ray tracer [31]
- Branchless distance-driven ray tracer [32,33]
- Rotation-based projector [34]
### Reconstruction algorithms
- Maximum Likelihood Expectation Maximization (MLEM) [4,5]
- Ordered Subsets Expectation Maximization (OSEM) [6]
- Complete-data Ordered Subsets Expectation Maximization (COSEM) [7]
- Enhanced COSEM (ECOSEM) [8]
- Accelerated COSEM (ACOSEM) [9]
- Row-Action Maximum Likelihood Algorithm (RAMLA) [10]
- Relaxed OSEM (ROSEM)
- Rescaled Block-Iterative EM (RBI) [11]
- Dynamic RAMLA (DRAMA) [12]
- Modified RAMLA (MRAMLA), aka modified BSREM-2 [13] 
- Block Sequential Regularized Expectation Maximization (BSREM) [14]
- One-step-late algorithm (OSL) [15]
- Preconditioned Krasnoselskii-Mann algorithm (PKMA) [29]
- Primal-dual hybrid gradient (PDHG, aka Chambolle-Pock algorithm) [35]
- Condat-Vu (CV) [36,37]
- Primal-dual Davis-Yin (PDDY) [38]
- Fast iterative shrinkage thresholding algorithm (FISTA) [39]
- Feldkamp-Davis-Kress (FDK) [40]
- LSQR [46]
- Conjugate Gradient Least-squares (CGLS) [47]
- (Ordered subsets-)Simultaneous Algebraic Reconstruction Technique ((OS-)SART) [48,49]
- ASD-POCS [50]
- Barzilai-Borwein (BB) method [51]
### Prior models
- Quadratic prior (Gibbs prior with quadratic potential function)
- Huber prior [45]
- Median Root Prior (MRP) [16]
- L-filter (MRP-L) prior [17]
- Finite Impulse Response Median Hybrid (MRP-FMH) prior [17,18]
- Weighted mean prior [19,20]
- Total variation (TV) [21, 22, 23]
- Weighted TV [42]
- Total generalized variation (TGV) [24]
- Anisotropic diffusion (AD) Median Root Prior
- Asymmetric parallel levels sets prior (APLS) [22]
- Non-local means prior (NLM), including non-local TV [25,26,27]
- Relative difference prior (RDP) [30]
- Generalized Gaussian Markov random field prior (GGMRF) [41]
- Modified hyperbolic prior [23,43]
- Modified Lange prior [29,44]

## Getting Started

For detailed installation instructions, see https://omega-doc.readthedocs.io/latest/installation.html. For basic usage, see https://omega-doc.readthedocs.io/latest/usage.html

Precompiled libraries are included in [releases](https://github.com/villekf/OMEGA/releases) and in the pip version in Python and in the MATLAB toolbox for MATLAB. For Python, the pip version is recommended (`pip install omegatomo`) and for MATLAB the toolbox file located in [releases](https://github.com/villekf/OMEGA/releases).

However, in case those do not work you can also manually compile all the necessary files. When using MATLAB or GNU Octave, run `install_mex` to compile the necessary files. For Python, you need run `compile.py` located in `/path/to/OMEGA/source/Python`.

Examples for MATLAB/GNU Octave are located in `/path/to/OMEGA/main-files` and for Python in `/path/to/OMEGA/source/Python`. If you use the pip version, you'll need to manually obtain the example files.

## System Requirements
OMEGA can be run from either MATLAB, GNU Octave or Python.

The software has been tested with MATLAB versions 2022a, 2023b, 2024a, 2024b and 2025a. For Octave, any version above 5.0 should be fine though io, statistics and image packages are required for some features. For Python 3.8 and above should work, though most likely earlier versions will work too. NumPy version 1.20 is required for the Python version, but newer versions of NumPy work fine too.

A C++11 compiler is required when manually compiling. On Windows, [Visual Studio](https://visualstudio.microsoft.com/) 2019 or 2022 is recommended with "Desktop development with C++", no other options are required. On Linux, use the g++ compiler that comes with your distribution whenever possible. Note that MATLAB only supports certain compiler versions, so please check the [supported compilers table](https://www.mathworks.com/support/requirements/supported-compilers-linux.html). On MacOS, [Xcode](https://apps.apple.com/us/app/xcode/id497799835?mt=12) should be used.

OpenCL functionality requires an OpenCL 1.2 (or higher) compatible device and driver, the OpenCL headers are bundled with OMEGA, but building requires the OpenCL library. CUDA functionality requires the CUDA toolkit and a CUDA-capable device. HIP (AMD GPUs) requires ROCm 7.0 or newer. On MacOS only Metal is supported (Apple Silicon). [ArrayFire](https://arrayfire.com/binaries/) libraries are required for the built-in algorithms (implementation 2) in MATLAB, Octave and Python. Python custom algorithms with the projection operators do not need ArrayFire.

The following third-party MATLAB codes are NOT required, but can be useful in certain specialized cases as they can be optionally used:
- [Shuffle](https://www.mathworks.com/matlabcentral/fileexchange/27076-shuffle), used for random subset sampling
- [vol3d v2](https://www.mathworks.com/matlabcentral/fileexchange/22940-vol3d-v2), used for 3D visualization
- [Tools for NIfTI and ANALYZE image](https://www.mathworks.com/matlabcentral/fileexchange/8797-tools-for-nifti-and-analyze-image) to load/save Analyze files and also NIfTI files in absence of image processing toolbox.

## Installation

For detailed installation instructions and troubleshooting, see the [installation page](https://omega-doc.readthedocs.io/latest/installation.html).

**Precompiled binaries.** Precompiled libraries are included in the pip package (`pip install omegatomo`, no MacOS binaries), in the MATLAB toolbox file and in the [releases](https://github.com/villekf/OMEGA/releases). If they work, no compiler is needed, only the GPU driver (OpenCL/CUDA/HIP runtime) and, for the built-in algorithms (implementation 2), ArrayFire.

**Manual build.** In MATLAB/Octave, add the OMEGA folder and subfolders to the path (done automatically with the toolbox) and run `install_mex`; possible errors can be seen with `install_mex(1)`. For Python, run `compile.py` in `/path/to/OMEGA/source/Python` (with pip, `from omegatomo.util.compile import compileOMEGA; compileOMEGA()`, paths e.g. `compileOMEGA(['-A', '/path/to/arrayfire'])`). The ArrayFire, OpenCL, CUDA and ROOT locations can be set manually with `install_mex(0, OpenCL_include_path, OpenCL_lib_path, AF_PATH, ROOT_PATH)` and `python compile.py -A /path/to/arrayfire -O /path/to/OpenCL -R /path/to/ROOT`. A C++ compiler is required (Visual Studio on Windows, g++ on Linux, Xcode on MacOS).

**GPU backends.**
- OpenCL: the headers are bundled, you only need the OpenCL library (e.g. `sudo apt install ocl-icd-opencl-dev` on Ubuntu, any OpenCL SDK such as the CUDA toolkit on Windows) and a driver/OpenCL runtime for your device.
- CUDA: requires the [CUDA toolkit](https://developer.nvidia.com/cuda-downloads).
- HIP (AMD GPUs): requires ROCm 7.0 or newer and ArrayFire built from the [experimental/hip branch](https://github.com/arrayfire/arrayfire/tree/experimental/hip). HIP is tried before CUDA (if a ROCm root is found; a warning is shown if the HIP build fails and CUDA is built instead) and the HIP builds are named HIP_* (e.g. HIP_matrixfree) and are selected automatically with the same options (`options.use_CUDA = true` in MATLAB, `options.useCUDA = True` in Python); the HIP build is used if it exists, otherwise the CUDA build.
- Metal (MacOS only): requires Xcode, the single-header [metal-cpp](https://developer.apple.com/metal/cpp/) `Metal.hpp` (set `METALCPP_INCLUDE_PATH` to its folder) and ArrayFire built from the [experimental/metal branch](https://github.com/arrayfire/arrayfire/tree/experimental/metal). These instructions are initial and may change.

**ArrayFire.** Binaries can be downloaded from https://arrayfire.com/binaries. Installing to the default location (`C:\Program Files\ArrayFire` on Windows, `/opt/arrayfire/` on Linux/MacOS) lets `install_mex` and `compile.py` find it automatically. The library path must be on the system path: on Windows the installer prompts for this, on Linux add `/opt/arrayfire/lib64` (or `lib`) to `LD_LIBRARY_PATH` or run `sudo ldconfig /opt/arrayfire/lib64/`.

Portions of version 2 were tested with the following GPUs: Nvidia Tesla A100, AMD Instinct MI100, Nvidia Tesla P100, Nvidia Tesla M40, Nvidia GeForce RTX 4060, Nvidia GeForce RTX 4090, AMD Radeon 7900 XT, Nvidia Titan RTX, Nvidia Quadro A6000 Ada, and Intel Arc A380.
All the GPUs were tested on Linux except AMD Radeon 7900 XT which was tested on Windows.

## Additional and upcoming features

See [Features](https://omega-doc.readthedocs.io/latest/features.html) for more information on available features.

### Independent functions
The following features can be used as independent functions without any input needed from any other OMEGA files

- Save images (matrices) in MATLAB/Octave in NIfTI, MetaImage, Interfile, Analyze 7.5, DICOM and raw binary formats ([saveImage.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/saveImage.m))
- Import NIfTI, MetaImage, Interfile, Analyze 7.5, DICOM and raw binary formats into MATLAB/Octave ([importData.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/importData.m))
- Save images (matrices) in MATLAB/Octave in Interfile ([saveInterfile.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/saveInterfile.m)) or MetaImage formats ([saveMetaimage.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/saveMetaimage.m))
- Convert CT-attenuation coefficients into 511 keV attenuation coefficients ([attenuationCT_to_511.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/attenuationCT_to_511.m))
- (Experimental) Convert CT-attenuation coefficients directly from CT DICOM images into 511 keV attenuation coefficients ([create_atten_matrix_CT.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/m-files/create_atten_matrix_CT.m))
- Convert COO (Coordinate list) sparse matrix row indices into CSR (Compressed sparse row) indices ([coo_to_csr.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/coo_to_csr.m))
- Convert voxelized phantoms/sources into GATE compatible files ([Voxelized_phantom_handle.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/Voxelized_phantom_handle.m), [Voxelized_source_handle.m](https://github.com/villekf/OMEGA/blob/master/source/m-files/Voxelized_source_handle.m))
- Python allows the use of various regularizers independently of any OMEGA code or files. See the code at: https://github.com/villekf/OMEGA/blob/master/source/Python/omegatomo/util/priors.py

### Upcoming Features

Here is a list of features that should appear in future releases:

- Test suite
- Extended dynamic reconstruction support
- PET scatter correction based on SSS
- Improved support for curved helical CT
- Better support for analytical methods
- Improved dual-layer PET support
- Potential fp16 support
- Deep learning based features
  - MATLAB gpuArray input datatype for custom operators

## Known Issues and Limitations

### Python & MATLAB & Octave

Moving bed is not supported at the moment (needs to be step-and-shoot and the different bed positions need to be handled as separate cases). Though it should be possible to manually achieve a moving bed examination.

Only cylindrical symmetric scanners are supported inherently for PET, for other types of scanners the user has to input the detector coordinates or use [index-based reconstruction](https://omega-doc.readthedocs.io/latest/customcoordinates.html#index-based-reconstruction).

For CT, only cone/fan beam flat/curved panel scanners are supported. For curved, only cylindrical scanners are supported, but support for spherical scanners is easy to add if needed. For other types of scanners, the user has to input the detector coordinates or modify the data such that it is approximately flat panel. There is some support for parallel beam cases, but the current implementation is slow.

### MATLAB & Octave

LMF support has been deprecated in version 2.0. LMF output currently has to contain the time stamp (cannot be removed in GATE) and detector indices. The source location needs to be included if it was selected in the main-file, same goes for the scatter data. If you have any other options selected in the LMF output in GATE, then you will not get any sensible detector data. Source locations and/or scatter data can be deselected. LMF data, with different format than in GATE, are not supported. LMF source information is a lot more unreliable than the ASCII or ROOT version. 

ROOT or ASCII data is not yet supported with GATE CT data.

ECAT GATE PET geometry is supported only with ASCII data. ROOT data might also work (untested).

If you are experiencing crashes when using implementation 2, it might be caused by the graphics features of ArrayFire (AF). In this case I recommend renaming/removing the libforge.so files from the ArrayFire library folder (e.g. `/opt/arrayfire/lib64/`). Alternatively you can install the no-gl AF:  
http://arrayfire.s3.amazonaws.com/index.html (3.6.2 is the latest). Finally, you can also simply build AF from source, preferably without building Forge. This seems to apply only to Linux and affects both MATLAB and Octave. Python is unaffected!

Implementation 3 doesn't support TOF data. In general, implementation 3 is not recommended anymore and will probably be deprecated in a future release.

### MATLAB

If you get GLIBCXX_3.4.XX/CXXABI_1.3.XX not found error (or similar with a different version number) or an error about "undefined reference to dlopen/dlclose/dlsomethingelse" when building or running files, this should be fixed with one of the methods presented here:  
https://se.mathworks.com/matlabcentral/answers/329796-issue-with-libstdc-so-6

Or see the solutions in [installation help](https://omega-doc.readthedocs.io/latest/installation.html#troubleshooting).

If you are using ROOT data with ROOT 6.16.00 or newer you might receive the following (or similar) error message: "undefined symbol: _ZN3tbb10interface78internal20isolate_within_arenaERNS1_13delegate_baseEl". This is caused by the `libtbb.so.2` used by MATLAB (located in `/matlabroot/bin/glnxa64`). Same solutions apply as with the above case (e.g. renaming the file). See [installation help](https://omega-doc.readthedocs.io/latest/installation.html#troubleshooting) for details.

ROOT data import is unstable in MATLAB R2018b and earlier versions due to a library incompatibility between the Java virtual machine in MATLAB and ROOT. In Linux you will experience MATLAB crashes when importing ROOT data. There is a workaround for this by using MATLAB in the no Java mode (e.g `matlab -nojvm`), though you won't have any GUI or graphic features. MATLAB R2019a and up are unaffected. It is recommended to use `nojvm` for data load only (set `options.only_sinos = true` to load only the data). The new desktop might not have this issue, but this is currently untested. This affects only Linux and only MATLAB.

### Octave

When using Windows, implementation 2 (ArrayFire matrix free OpenCL) can only be enabled by manually building ArrayFire with Mingw. Instructions are provided [here](https://github.com/villekf/OMEGA/wiki/Building-ArrayFire-with-Mingw-on-Windows). Note that CUDA won't work even with manual building.

Implementations 3 and 5 fail to build with Octave 9.2 in Windows. Octave 8.3 should work fine.

Almost all MATLAB-based code runs significantly slower compared to MATLAB (this is due to the slowness of loops in Octave). Reconstructions are unaffected.

MAT-files that are over 2 GB are not supported by Octave and such large data sets cannot be saved in Octave at the moment.

### Python

Only implementation 2 is supported.

Status messages, such as the current iteration number, might be displayed only after the computation is already done.

### Intel

Intel GPUs might not support forward and/or backward projection masks. 

### Apple / Metal / MacOS
- Implementation 2 and 5 only
- Tested with selected SPECT and CBCT examples
- Supports projector types 1, 2, 4, and 6
- Requires Xcode, ArrayFire with the Metal backend, and the single-header metal-cpp `Metal.hpp`
- Set `METALCPP_INCLUDE_PATH` to the folder containing `Metal.hpp`, e.g. `~/Documents/metal-cpp/include`

## Reporting Bugs and Feature Requests

For any bug reports I recommend posting an issue on GitHub. For proper analysis I need the main-file that you have used and if you have used GATE data then also the macros. Preferably also all possible .mat files created, especially if the problem occurs in the reconstruction phase.

For feature requests, post an issue on GitHub. I do not guarantee that a specific feature will be added in the future.

## How to cite OMEGA

If you wish to use this software in your work, cite this paper: V-V Wettenhovi et al 2021 Phys. Med. Biol. 66 065010. The peer reviewed (open access) paper on OMEGA can be found from https://doi.org/10.1088/1361-6560/abe65f.

If you use some specific algorithm or prior, please cite one of references here or some other original paper!


## Acknowledgments

Original versions of COSEM, ACOSEM, ECOSEM, RAMLA, MRAMLA, MRP, L-filter, FMH, weighted mean, quadratic prior, sinogram coordinate and sinogram creation MATLAB codes were written by Samuli Summala. Normalization coefficient and variance reduction codes were written by Anssi Manninen. Initial work on TOF was done by Jonna Kangasniemi. Initial work on SPECT was done by Matti Kortelainen and Akuroma George. First version of Volume3Dviewer was done by Nargiza Djurabekova. The ray tracer projectors for SPECT were implemented by [Niilo Saarlemo](https://github.com/saarlemo). Barzilai-Borwein algorithm implemented by [Razieh Azizi](https://github.com/RaziAzizi). All other codes were written by [Ville-Veikko Wettenhovi](https://github.com/villekf). Some pieces of code were copied from various websites (Stack Overflow, MATLAB Answers), the original sources of these codes can be found in the source files.

This work was supported by a grant from [Jane and Aatos Erkko foundation](https://jaes.fi/en/), [Instrumentarium Science Foundation](http://instrufoundation.fi/en.php), 
[Jenny and Antti Wihuri Foundation](https://wihurinrahasto.fi/?lang=en) and [The Finnish Research Impact Foundation](https://www.vaikuttavuussaatio.fi/en/). 
This work has been supported by [University of Eastern Finland](https://www.uef.fi/en) and Academy of Finland. 
This work was supported by the Research Council of Finland ([Flagship of Advanced Mathematics for Sensing, Imaging, and Modelling](https://fameflagship.fi/) grant 358944).


## References

1. Siddon, R. L. (1985), Fast calculation of the exact radiological path for a three dimensional CT array. Med. Phys., 12: 252-255. https://doi.org/10.1118/1.595715

2. Jacobs, F., Sundermann, E., De Sutter, B., Christiaens, M. Lemahieu, I. (1998). A Fast Algorithm to Calculate the Exact Radiological Path through a Pixel or Voxel Space. Journal of computing and information technology, 6 (1), 89-94.

3. Aguiar, P. , Rafecas, M. , Ortuño, J. E., Kontaxakis, G. , Santos, A. , Pavía, J. and Ros, D. (2010), Geometrical and Monte Carlo projectors in 3D PET reconstruction. Med. Phys., 37: 5691-5702. https://doi.org/10.1118/1.3501884

4. Dempster, A., Laird, N., & Rubin, D. (1977). Maximum Likelihood from Incomplete Data via the EM Algorithm. Journal of the Royal Statistical Society. Series B (Methodological), 39(1), 1-38. http://www.jstor.org/stable/2984875

5. L. A. Shepp and Y. Vardi, "Maximum Likelihood Reconstruction for Emission Tomography," IEEE Transactions on Medical Imaging, vol. 1, no. 2, pp. 113-122, Oct. 1982. https://doi.org/0.1109/TMI.1982.4307558

6. H. M. Hudson and R. S. Larkin, "Accelerated image reconstruction using ordered subsets of projection data," IEEE Transactions on Medical Imaging, vol. 13, no. 4, pp. 601-609, Dec. 1994. https://doi.org/10.1109/42.363108

7. Ing-Tsung Hsiao, Ing-Tsung Hsiao, Anand Rangarajan, Anand Rangarajan, Gene R. Gindi, Gene R. Gindi. "Provably convergent OSEM-like reconstruction algorithm for emission tomography", Proc. SPIE 4684, Medical Imaging 2002: Image Processing, (9 May 2002); https://doi.org/10.1117/12.467144

8. Ing-Tsung Hsiao and Anand Rangarajan and Parmeshwar Khurd and Gene Gindi. "An accelerated convergent ordered subsets algorithm for emission tomography", Physics in Medicine & Biology, vol. 49, no. 11, pp. 2145-2156, 2004, https://doi.org/10.1088/0031-9155/49/11/002

9. Ing-Tsung Hsiao and Hsuan-Ming Huang, "An accelerated ordered subsets reconstruction algorithm using an accelerating power factor for emission tomography", Physics in Medicine & Biology, vol. 55, no. 3, pp. 599-614, 2010, https://doi.org/10.1088/0031-9155/55/3/003

10. J. Browne and A. B. de Pierro, "A row-action alternative to the EM algorithm for maximizing likelihood in emission tomography," IEEE Transactions on Medical Imaging, vol. 15, no. 5, pp. 687-699, Oct. 1996. https://doi.org/10.1109/42.538946

11. C. L. Byrne, "Block-iterative methods for image reconstruction from projections," in IEEE Transactions on Image Processing, vol. 5, no. 5, pp. 792-794, May 1996. https://doi.org/10.1109/83.499919

12. Eiichi Tanaka and Hiroyuki Kudo, "Subset-dependent relaxation in block-iterative algorithms for image reconstruction in emission tomography," 2003 Phys. Med. Biol. 48 1405, https://doi.org/10.1088/0031-9155/48/10/312

13. Sangtae Ahn and J. A. Fessler, "Globally convergent image reconstruction for emission tomography using relaxed ordered subsets algorithms," in IEEE Transactions on Medical Imaging, vol. 22, no. 5, pp. 613-626, May 2003. https://doi.org/10.1109/TMI.2003.812251

14. A. R. De Pierro and M. E. B. Yamagishi, "Fast EM-like methods for maximum 'a posteriori' estimates in emission tomography," IEEE Trans. Med. Imag., vol. 20, pp. 280–288, Apr. 2001, https://doi.org/10.1109/42.921477

15. P. J. Green, "Bayesian reconstructions from emission tomography data using a modified EM algorithm," IEEE Transactions on Medical Imaging, vol. 9, no. 1, pp. 84-93, March 1990. https://doi.org/10.1109/42.52985

16. Alenius, Sakari and Ruotsalainen, Ulla, "Bayesian image reconstruction for emission tomography based on median root prior", European Journal of Nuclear Medicine, 1997, vo. 24, no. 3, pp. 258-265, https://doi.org/10.1007/BF01728761

17. S. Alenius and U. Ruotsalainen, "Improving the visual quality of median root prior images in PET and SPECT   reconstruction," 2000 IEEE Nuclear Science Symposium. Conference Record (Cat. No.00CH37149), Lyon, France, 2000, pp. 15/216-15/223 vol.2. https://doi.org/10.1109/NSSMIC.2000.950105
     
18. J. Astola and P. Kuosmanen, "Fundamentals of nonlinear digital filtering," CRC Press, Boca Raton, 1997.

19. K. Lange, "Convergence of EM image reconstruction algorithms with Gibbs smoothing," in IEEE Transactions on Medical Imaging, vol. 9, no. 4, pp. 439-446, Dec. 1990. https://doi.org/10.1109/42.61759

20. S. Alenius and U. Ruotsalainen, "Generalization of median root prior reconstruction," in IEEE Transactions on Medical Imaging, vol. 21, no. 11, pp. 1413-1420, Nov. 2002. https://doi.org/10.1109/TMI.2002.806415

21. Wettenhovi, VV., Kolehmainen, V., Huttunen, J. et al., "State Estimation with Structural Priors in fMRI," J Math Imaging Vis (2018) 60: 174. https://doi.org/10.1007/s10851-017-0749-x

22. M. J. Ehrhardt et al., "PET Reconstruction With an Anatomical MRI Prior Using Parallel Level Sets," in IEEE Transactions on Medical Imaging, vol. 35, no. 9, pp. 2189-2199, Sept. 2016. https://doi.org/10.1109/TMI.2016

23. Lijun Lu et al, "Anatomy-guided brain PET imaging incorporating a joint prior model," 2015 Phys. Med. Biol. 60 2145, https://doi.org/10.1088/0031-9155/60/6/2145

24. Kristian Bredies, Karl Kunisch, and Thomas Pock, "Total Generalized Variation," SIAM Journal on Imaging Sciences 2010 3:3, 492-526, https://doi.org/10.1137/090769521

25. Antoni Buades, Bartomeu Coll, Jean-Michel Morel, "A review of image denoising algorithms, with a new one," SIAM Journal on Multiscale Modeling and Simulation: A SIAM Interdisciplinary Journal, 2005, 4 (2), pp.490-530, https://doi.org/10.1137/040616024

26. Xiaoqing Cao et al, "A regularized relaxed ordered subset list-mode reconstruction algorithm and its preliminary application to undersampling PET imaging," 2015 Phys. Med. Biol. 60 49, https://doi.org/10.1088/0031-9155/60/1/49

27. Zhang, Hao et al. “Applications of nonlocal means algorithm in low-dose X-ray CT image processing and reconstruction: A review.” Medical physics vol. 44,3 (2017): 1168-1185. https://doi.org/10.1002/mp.12097

28. A Lougovski et al. "A volume of intersection approach for on-the-fly system matrix calculation in 3D PET image reconstruction," 2014 Phys. Med. Biol. 59 561, https://doi.org/10.1088/0031-9155/59/3/561

29. Y. Lin, C. R. Schmidtlein, Q. Li, S. Li and Y. Xu, "A Krasnoselskii-Mann Algorithm With an Improved EM Preconditioner for PET Image Reconstruction," in IEEE Transactions on Medical Imaging, vol. 38, no. 9, pp. 2114-2126, Sept. 2019, https://doi.org/10.1109/TMI.2019.2898271

30. J. Nuyts, D. Beque, P. Dupont and L. Mortelmans, "A Concave Prior Penalizing Relative Differences for Maximum-a-Posteriori Reconstruction in Emission Tomography,", in IEEE Transactions on Nuclear Science, vol. 49, no. 1, pp. 56 - 60, Aug. 2002, https://doi.org/10.1109/TNS.2002.998681

31. Xun Jia, Bin Dong, Yifei Lou, and Steve B Jiang, "GPU-based iterative cone-beam CT reconstruction using tight frame regularization", 2011 Physics in Medicine and Biology, Vol. 56, No. 13, https://doi.org/10.1088/0031-9155/56/13/004

32. Basu, Samit and De Man, Bruno, "Branchless distance driven projection and backprojection", SPIE Proceedings 2006, https://doi.org/10.1117/12.659893

33. Liu, Rui and Fu, Lin and De Man, Bruno and Yu, Hengyong, "GPU-Based Branchless Distance-Driven Projection and Backprojection", 2017 IEEE Transactions on Computational Imaging, Vol. 3, No. 4, https://doi.org/10.1109/TCI.2017.2675705

34. Di Bella, E.V.R. and Barclay, A.B. and Eisner, R.L. and Schafer, R.W., "A comparison of rotation-based methods for iterative reconstruction algorithms", 1996 IEEE Transactions on Nuclear Science, Vol. 43, No. 6, https://doi.org/10.1109/23.552756

35. Chambolle, Antonin and Pock, Thomas, "A First-Order Primal-Dual Algorithm for Convex Problems with Applications to Imaging", 2011 Journal of Mathematical Imaging and Vision, Vol. 40, No. 1, https://doi.org/10.1007/s10851-010-0251-1

36. Condat, Laurent, "A primal-dual splitting method for convex optimization involving Lipschitzian, proximable and linear composite terms", 2013 Journal of Optimization Theory and Applications, Vol. 158, No. 2, https://doi.org/10.1007/s10957-012-0245-9

37. Bằng Công Vũ, "A splitting algorithm for dual monotone inclusions involving cocoercive operators", 2011 Advances in Computational Mathematics, Vol. 38, No. 3, https://doi.org/10.1007/s10444-011-9254-8

38. Adil Salim and Laurent Condat and Konstantin Mishchenko and Peter Richtárik, "Dualize, Split, Randomize: Toward Fast Nonsmooth Optimization Algorithms", 2022 Journal of Optimization Theory and Applications, Vol. 195, No. 1, https://doi.org/10.1007/s10957-022-02061-8

39. Amir Beck and Marc Teboulle, "A Fast Iterative Shrinkage-Thresholding Algorithm for Linear Inverse Problems", 2009 SIAM Journal on Imaging Sciences, Vol. 2, No. 1, https://doi.org/10.1137/080716542

40. L. A. Feldkamp and L. C. Davis and J. W. Kress, "Practical cone-beam algorithm", 1984 J. Opt. Soc. Am. A, Vol. 1, No. 6, https://doi.org/10.1364/JOSAA.1.000612

41. Jean-Baptiste Thibault and Ken D. Sauer and Charles A. Bouman and Jiang Hsieh, "A three-dimensional statistical approach to improved image quality for multislice helical CT", 2007 Medical Physics, Vol. 34, No. 11, https://doi.org/10.1118/1.2789499

42. Liu Y, Ma J, Fan Y, Liang Z. "Adaptive-weighted total variation minimization for sparse data toward low-dose x-ray computed tomography image reconstruction," Phys Med Biol. 2012 Dec 7;57(23):7923-56. https://doi.org/10.1088/0031-9155/57/23/7923

43. Charbonnier P, Blanc-Feraud L, Aubert G, Barlaud M. "Deterministic edge-preserving regularization in computed imaging," IEEE Trans Image Process. 1997;6(2):298-311. https://doi.org/10.1109/83.551699

44. K. Lange, "Convergence of EM image reconstruction algorithms with Gibbs smoothing," in IEEE Transactions on Medical Imaging, vol. 9, no. 4, pp. 439-446, Dec. 1990, https://doi.org/10.1109/42.61759

45. Huber, Peter J. and Ronchetti, Elvezio M. "Robust Statistics," 2009, John Wiley & Sons, https://doi.org/10.1002/9780470434697

46. Christopher C. Paige and Michael A. Saunders. 1982. "LSQR: An Algorithm for Sparse Linear Equations and Sparse Least Squares," ACM Trans. Math. Softw. 8, 1 (March 1982), 43–71. https://doi.org/10.1145/355984.355989

47. Hestenes, Magnus R. and Eduard Stiefel. "Methods of conjugate gradients for solving linear systems," Journal of research of the National Bureau of Standards 49 (1952): 409-435. https://doi.org/10.6028/jres.049.044

48. A.H. Andersen, A.C. Kak, "Simultaneous Algebraic Reconstruction Technique (SART): A superior implementation of the ART algorithm," Ultrasonic Imaging, Volume 6, Issue 1, 1984, Pages 81-94, https://doi.org/10.1016/0161-7346(84)90008-7

49. G. Wang, and M. Jiang, "Ordered-Subset simultaneous algebraic reconstruction techniques (OS-SART)," Journal of X-Ray Science and Technology, 2004, 12, pp. 169-177.

50. Emil Y. Sidky and Xiaochuan Pan, "Image reconstruction in circular cone-beam computed tomography by constrained, total-variation minimization," Phys. Med. Biol., 2008, 53, 4777, http://dx.doi.org/10.1088/0031-9155/53/17/021

51. J. Barzilai and J. M. Borwein, “Two-Point Step Size Gradient Methods,” IMA Journal of Numerical Analysis, vol. 8, no. 1, pp. 141–148, 1988, https://doi.org/10.1093/imanum/8.1.141.