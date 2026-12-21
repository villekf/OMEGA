# -*- coding: utf-8 -*-
""" Python codes for CT reconstruction using Nikon µCT projection images
This example uses Nikon µCT projection images. Furthermore, this example
showcases the use of the "scalable" reconstruction for high-dimensional
cases. This means that data of dozens of gigabytes can be successfully
reconstructed on GPUs that cannot store the projection data and the final
reconstructed image volume. The caveat is that functionality is limited.
Only some of the algorithms are supported, such as PDHG, FDK and PKMA.
Certain regularization methods are supported, such as RDP, hyperbolic,
GGMRF, gradient-based TV, and all non-local methods
Furthermore, only filtering-based preconditioner, diagonal and EM 
preconditioners are supported.
Multi-resolution reconstruction is not supported. The image is divided
into options.nChunks number of subvolumes (default 32) where only one
subvolume is present at the GPU at a time. This means that the more
subvolumes you use, the less memory will be used on the GPU side.
Likewise, the measurement data is divided into options.subsets number of
subsets and only one subset is present at the GPU at a time. The
intermediate data will be stored in host (CPU) so high physical memory
amount is recommended. Only subset types 0 and 8 are supported, though 8
should be used with CT data. Furthermore, only projector_type = 4 is
supported. 
"""

import numpy as np
from omegatomo.projector import proj
from omegatomo.fileio import loadNikonData
from omegatomo.reconstruction import reconstructions_mainCT
import matplotlib as plt

options = proj.projectorClass()


###########################################################################
###########################################################################
###########################################################################
########################### SCANNER PROPERTIES ############################
###########################################################################
###########################################################################
###########################################################################

# This setting determines whether the high-dimensional scalable
# reconstruction is used (if set as True). Otherwise, the regular
# reconstruction is performed.
# NOTE: The high-dimensional reconstruction does not use the initial value
# options.x0. The iterative algorithms always start from a constant image
# of 1e-4, the same value as the regular reconstruction in this example.
options.largeDim = True
# Number of z-subvolumes. With largeDim it must be above 1 (32 if not set).
# Values above 1 can also speed up non-largeDim reconstructions with projector types 1, 4 and 5
# (CT, CUDA, HIP and OpenCL), where the forward projection is divided into this many z-slabs
options.nChunks = 32

### Binning
# The level of binning used for the raw data. For example binning of 2
# reduces the size of the projections by two from both dimensions (e.g.
# 2048x3072 becomes 1024x1536).
options.binning = 1

### Name of current datafile/examination
# This is used for naming purposes only
options.name = 'Nikon_jyva_data'

### Show status messages
# These are e.g. time elapsed on various functions and what steps have been
# completed. It is recommended to keep this at 1 or 2. With value of 2, 
# you get more detailed timing information. Maximum is 3. Minimum is 0.
options.verbose = 1

### Transaxial FOV size (mm), this is the length of the x (vertical/row) side
# of the FOV
options.FOVa_x = 19.9434

### Transaxial FOV size (mm), this is the length of the y (horizontal/column) side
# of the FOV
options.FOVa_y = options.FOVa_x

### Axial FOV (mm)
options.axial_fov = 19.9434

### Source horizontal (row) offset (mm)
# The center of rotation is not exactly in the origin. With this parameter
# the source location can be offset by the specified amount (row direction).
# This has a similar effect as circularly shifting the projection images.
# Use vector values if these vary with each projection (this is untested at
# the moment).
# NOTE: The default value has been obtained experimentally and is not based
# on any known value!
options.sourceOffsetRow = 0.075


###########################################################################
###########################################################################
###########################################################################
###########################################################################

# if left blank, you will be prompted for the xtekct-file. Alternatively,
# input the full path to the desired xtekct file here
options.fpath = '/path/to/TS-jyvat.xtekct'


loadNikonData(options)
# NOTE: If you want to reduce the number of projections, you need to do
# this manually as outlined below:
# options.SinM = options.SinM[:,:,::lasku]
# options.angles = options.angles[::lasku]
# options.nProjections = options.angles.size




###########################################################################
###########################################################################
###########################################################################
########################### IMAGE PROPERTIES ##############################
###########################################################################
###########################################################################
###########################################################################

### Reconstructed image pixel count (X/row-direction)
options.Nx = int(950 * 3)

### Y/column-direction
options.Ny = int(950 * 3)

### Z-direction (number of slices) (axial)
options.Nz = int(950 * 3)

### Flip the image (in column direction)?
options.flip_image = False

### How much is the image rotated (radians)?
# The angle (in radians) on how much the image is rotated BEFORE
# reconstruction, i.e. the rotation is performed in the detector space.
options.offangle = (0*np.pi)/2

###########################################################################
###########################################################################
###########################################################################
###########################################################################




###########################################################################
###########################################################################
###########################################################################
######################## RECONSTRUCTION PROPERTIES ########################
###########################################################################
###########################################################################
###########################################################################

############################# IMPLEMENTATIONS #############################
### Device (GPU) used
# NOTE: Use 
# from omegatomo.util.devinfo import deviceInfo
# deviceInfo(True)
options.use_device = 0

### Use CUDA
# Selecting this to True will use CUDA kernels/code instead of OpenCL. This
# only works if the CUDA code was successfully built. This is recommended
# if you have CUDA-capable device.
options.useCUDA = True


############################### PROJECTOR #################################
### Type of projector to use for the geometric matrix
# 4 = Interpolation-based projector (ray- and voxel-based)
options.projector_type = 4

### Use mask
# The mask needs to be a binary mask (uint8 or logical) where 1 means that
# the pixel is included while 0 means it is skipped. Separate masks can be
# used for both forward and backward projection and either one or both can
# be utilized at the same time. E.g. if only backprojection mask is input,
# then only the voxels which have 1 in the mask are reconstructed.
# The mask can be either a 2D image that is applied identically to each slice
# or a 3D mask that is applied as-is
# Forward projection mask
# If nonempty, the mask will be applied. If empty, or completely omitted, no
# mask will be considered.
# options.maskFP = np.ones((options.nRowsD,options.nColsD),dtype=np.uint8)
# Backprojection mask
# If nonempty, the mask will be applied. If empty, or completely omitted, no
# mask will be considered.
# The default mask uses the mask radius parameter from the Nikon xtekct-file
# Note: with useAutoMask = True the automatic mask replaces this mask
columns_in_image, rows_in_image = np.meshgrid(np.arange(1, options.Nx + 1), np.arange(1, options.Ny + 1))
centerX = options.Nx / 2
centerY = options.Ny / 2
radius = round((options.MaskRadius / (options.FOVa_x / options.Nx)))
options.maskBP = ((rows_in_image - centerY)**2 + (columns_in_image - centerX)**2 <= radius**2).astype(np.uint8)

### Automatic mask
# The backprojection mask (and the forward projection mask) can also be
# computed automatically from the projections: air is detected in the
# projections and the object is carved as a visual hull from the detected air.
# maskBP is a voxel mask: only the voxels inside it are reconstructed.
# maskFP is a measurement mask: only the measurements (rays) that pass
# through the mask are used.
# maskFP is not used with FDK, since FDK has no forward projection.
# The mask is computed just before the reconstruction and it replaces any
# manual maskBP/maskFP set above. If autoMaskCacheFile is set, the mask is
# saved to that file and loaded from it on later runs, as long as the data
# and the geometry are unchanged. With largeDim only a transaxial (2D) voxel
# mask is supported and it is returned automatically.
# The initial value x0 is set to zero outside the mask (not with largeDim).
# NOTE: It's not guaranteed that this method can always correctly detect air,
# so it's recommended to test this with FDK reconstruction first.
useAutoMask = True
# Optional file for saving and loading the mask
autoMaskCacheFile = None
# The reconstruction can also be restricted to the box around the object: the
# bounding box of the automatic mask plus autoCropPad voxels on every side. The
# voxel size is unchanged. This is the main speed-up with largeDim, since only
# the voxels (and subvolumes) of the box are processed. After the
# reconstruction the image is padded back to the original grid with zeros (air),
# so the output has the same size as without the crop. Only used if useAutoMask
# is on. A reconstruction that uses x0 or a manual maskBP of the full grid has
# to be adapted to the cropped grid (x0 is cropped below, largeDim ignores it).
useAutoCrop = True
autoCropPad = 4

######################### RECONSTRUCTION SETTINGS #########################
### Number of iterations (all reconstruction methods except FDK)
# Note that using FDK automatically sets this to 1
options.Niter = 4

### Number of subsets
# Note that with high-dimensional data this is required for FDK as well.
# As mentioned above, for high-dimensional data this controls the amount of
# memory required by the measurement data on the GPU. More subsets, less
# memory, but using too many subsets can lead to reduced performance. The
# image is divided into options.nChunks subvolumes instead.
options.subsets = 50

### Subset type (n = subsets)
# 8 = Use every nth projection image
# For high-dimensional data, do not change this!
options.subsetType = 8

### Initial value for the reconstruction
# Should not be used with high-dimensional reconstruction
if not options.largeDim:
    options.x0 = np.ones((options.Nx, options.Ny, options.Nz),dtype=np.float32) * 1e-4

###########################################################################




###########################################################################
###########################################################################
###########################################################################
######################## RECONSTRUCTION ALGORITHMS ########################
###########################################################################
###########################################################################
###########################################################################
# Reconstruction algorithms to use (you can choose one)

### Feldkamp-Davis-Kress (FDK)
options.FDK = True

### Preconditioned Krasnoselskii-Mann algorithm (PKMA)
options.PKMA = False

### Primal-dual hybrid gradient (PDHG)
options.PDHG = False

### Primal-dual hybrid gradient (PDHG) with L1 minimization
options.PDHGL1 = False


################################# PRIORS ##################################
# These priors do not work with FDK!
# With high-dimensional data, the neighborhood of the prior (e.g. Ndz, and
# Nlz with NLM) has to fit inside one subvolume (options.nChunks), otherwise
# an error is given.
### Proximal TV
options.ProxTV = False

### Non-local Means (NLM) prior
options.NLM = False

### Relative difference prior
options.RDP = False

### Generalized Gaussian Markov random field (GGMRF) prior
options.GGMRF = False


######################### REGULARIZATION PARAMETER ########################
### The regularization parameter for ALL regularization methods (priors)
# ~.1 is good starting region for RDP and NLRD
options.beta = .1


############################ ENFORCE POSITIVITY ###########################
### Applies to PDHG, PDHGL1, PKMA
# Enforces positivity in the estimate after each iteration
options.enforcePositivity = True


#################### MEASUREMENT-DOMAIN PRECONDITIONERS ###################
# 1 = Filtering-based preconditioner
# Note: At the moment it is not recommended to use filtering with PKMA, use
# at your own risk!
options.precondTypeMeas[1] = True

### Filtering-steps
# The number of filtering steps for image- and measurement-domain
# filtering. Includes subsets/sub-iterations as well
# E.g. if you have 10 filtering steps, 3 iterations, and 5 subsets, the
# first 2 iterations will use filtering
# There are no restrictions on when to stop the filtering
options.filteringIterations = 200


############################# PDHG PROPERTIES #############################
# Primal value
# If left zero, or empty, it will be automatically computed
# Note that if you change any of the model parameters, i.e. image volume
# size, number of projections or use binning, this needs to be recomputed
# or scaled accordingly!
# The computed largest eigenvalue is printed if verbose > 0. This can be 
# used as the below value as long as one is divided by it. For example, 
# if "Largest eigenvalue for volume 0 is 100" then options.tauCP should be 
# 1/100 (if you use filtering-based preconditioner this is the "without 
# filtering" value)
options.tauCP = 0
# Primal value for filtered iterations, applicable only if
# options.precondTypeMeas[1] = True. As with above, automatically computed
# if left zero or empty. Same restrictions apply here as above.
# Use the "Largest eigenvalue for volume 0 with filtering" value here!
options.tauCPFilt = 0
# Dual value. Recommended to set at 1.
options.sigmaCP = 1
# Next estimate update variable, recommended to keep at 1.
options.thetaCP = 1

############################# PKMA PROPERTIES #############################
### Relaxation parameter for PKMA
# If a scalar (or an empty) value is used, then the relaxation parameter is
# computed automatically as lambda(i) = (1 / ((i - 1)/20 + 1)) / 10000,
# where i is the iteration number. The input number thus has no effect.
# If, on the other hand, a vector is input then the input lambda values are
# used as is without any modifications (the length has to be at least the
# number of iterations).
options.lambdaN = 0

# If the reconstruction doesn't work or there are holes or bright spots, 
# then this relaxation value is too high. Reduce the last value (default 
# is 8.1e-7) in such cases and try again.
options.lambdaN = np.zeros(options.Niter, dtype=np.float32)
for i in range(options.Niter):
    if np.sum(options.precondTypeMeas) == 0:
        options.lambdaN[i] = 1 / ((1/3500) * i + 1) / 1 * 8.1e-7
    else:
        options.lambdaN[i] = 1 / ((1/3500) * i + 1) / 1 * 5.1e-3

### Step size (alpha) parameter for PKMA
# If a scalar (or an empty) value is used, then the alpha parameter is
# computed automatically as alpha_PKMA(oo) = 1 + (options.rho_PKMA *((i -
# 1) * options.subsets + ll)) / ((i - 1) * options.subsets + ll +
# options.delta_PKMA), where i is the iteration number and l the subset
# number. The input number thus has no effect. options.rho_PKMA and
# options.delta_PKMA are defined below.
# If, on the other hand, a vector is input then the input alpha values are
# used as is without any modifications (the length has to be at least the
# number of iterations * number of subsets).
options.alpha_PKMA = 0.

### rho_PKMA
# This value is ignored if a vector input is used with alpha_PKMA
options.rho_PKMA = 0.95

### delta_PKMA
# This value is ignored if a vector input is used with alpha_PKMA
options.delta_PKMA = 100.

############################## NLM PROPERTIES #############################
### Filter parameter
# Higher values smooth the image, smaller values make it sharper
options.NLMsigma = 6.00e-3

### Patch radius
options.Nlx = 1
options.Nly = 1
options.Nlz = 1

### Standard deviation of the Gaussian-weighted Euclidean norm
options.NLM_gauss = 2.

# By default, the original NLM is used. You can, however, use another
# potential function by selecting ONE of the options below.
### Use Non-local total variation (NLTV)
# If selected, will overwrite regular NLM regularization as well as the
# below MRP version.
options.NLTV = False

### Use Non-local relative difference (NLRD)
options.NLRD = False

### Use Non-local Lange prior (NLLange)
options.NLLange = False

# Tuning parameter for Lange
options.SATVPhi = 5

### Use Non-local GGMRF (NLGGMRF)
options.NLGGMRF = False

### Use non-local Geman-McClure (NLGM)
options.NLGM = False

### Scaling value for NLGM
# Differences much larger than this are ignored by the prior. Note that this
# also scales the overall strength of the prior, as the slope at small
# differences is 2 / options.GM_delta**2
options.GM_delta = 1.

### Use MRP algorithm (without normalization)
# I.e. gradient = im - NLM_filtered(im)
options.NLM_MRP = False


############################## RDP PROPERTIES #############################
### Edge weighting factor
# Higher values sharpen the image, smaller values make it smoother
# Note that this affects NLRD as well
options.RDP_gamma = 10


############################# GGMRF PROPERTIES ############################
### GGMRF parameters
# See the original article for details
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#ggmrf
# These affect the NLGGMRF as well
options.GGMRF_p = 1.5
options.GGMRF_q = 1
options.GGMRF_c = 5

###########################################################################
###########################################################################
###########################################################################
###########################################################################


###########################################################################
###########################################################################
###########################################################################
########################### OPENCL DEVICE INFO ############################
###########################################################################
###########################################################################
###########################################################################

# Uncomment the below lines and run them to determine the available device
# numbers
# from omegatomo.util.devinfo import deviceInfo
# deviceInfo(True)
###########################################################################
###########################################################################
###########################################################################
###########################################################################



# Automatic mask
if useAutoMask:
    from omegatomo.util.automask import autoMaskCT, cropToMask, uncropImage
    # The measurement (ray) mask maskFP is only needed by the iterative algorithms: it is not computed with FDK
    res = autoMaskCT(options, computeMaskFP=not options.FDK, cacheFile=autoMaskCacheFile)
    options.maskBP = res['maskBP']
    if not options.FDK:
        options.maskFP = res['maskFP']
    if not options.largeDim:
        # x0 to zero outside the mask (a 2D mask is applied to every slice)
        mask = np.asarray(res['maskBP'])
        if mask.ndim == 2:
            mask = mask[:, :, None]
        x0 = np.reshape(options.x0, (options.Nx, options.Ny, options.Nz, -1), order='F')
        x0 = x0 * mask[:, :, :, None].astype(x0.dtype)
        options.x0 = np.ascontiguousarray(np.reshape(x0, np.shape(options.x0), order='F'))
    if useAutoCrop:
        # Reconstruct only the box around the object (the output is padded back to the original grid below)
        crop = cropToMask(options, res, autoCropPad)
        if not options.largeDim:
            x0 = np.reshape(options.x0, crop['fullN'] + (-1,), order='F')[crop['slices'] + (slice(None),)]
            options.x0 = np.ascontiguousarray(np.reshape(x0, (crop['Nx'], crop['Ny'], crop['Nz']), order='F'))
        for name in ('Nx', 'Ny', 'Nz', 'FOVa_x', 'FOVa_y', 'axial_fov', 'oOffsetX', 'oOffsetY', 'oOffsetZ'):
            setattr(options, name, crop[name])
        options.maskBP = crop['maskBP']

import time
tic = time.perf_counter()
pz, fp = reconstructions_mainCT(options)
toc = time.perf_counter()
print(f"{toc - tic:0.4f} seconds")
if useAutoMask and useAutoCrop:
    # Pad the image back to the original grid (zeros outside the box)
    pz = uncropImage(pz, crop)
plt.pyplot.imshow(pz[:,:,700], vmin=0)

from omegatomo.util.volume3Dviewer import volume3Dviewer
volume3Dviewer(pz)