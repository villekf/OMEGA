# -*- coding: utf-8 -*-
"""
## Python codes for PET reconstruction
# This example file lists ALL adjustable parameters
# New parameters are in scanner properties, sinogram properties,
# reconstruction parameters, new section below image properties, and new 
# section below reconstruction parameters (and above OpenCL device info) 
# For the input measurement data, you can use the open preclinical PET data
# available from: https://doi.org/10.5281/zenodo.3528056
"""
import numpy as np
from omegatomo.projector import proj
from omegatomo.reconstruction import reconstructions_main
from omegatomo.fileio.loadInveon import loadInveonData
from omegatomo.util import CTEFOVCorrection

options = proj.projectorClass()


###########################################################################
###########################################################################
###########################################################################
########################### SCANNER PROPERTIES ############################
###########################################################################
###########################################################################
###########################################################################

### R-sectors/modules/blocks/buckets in transaxial direction
options.blocks_per_ring = (16)

### R-sectors/modules/blocks/buckets in axial direction (i.e. number of physical
### scanner/crystal rings) 
# Multiplying this with the below cryst_per_block_axial should equal the total
# number of crystal rings. 
options.linear_multip = (4)

### R-sectors/modules/blocks/buckets in transaxial direction
# Required only if larger than 1
options.transaxial_multip = 1

### Number of detectors on the side of R-sector/block/module (transaxial
### direction)
# (e.g. 13 if 13x13, 20 if 20x10)
options.cryst_per_block = (20)

### Number of detectors on the side of R-sector/block/module (axial
### direction)
# (e.g. 13 if 13x13, 10 if 20x10)
options.cryst_per_block_axial = 20

### Crystal pitch/size in x- and y-directions (transaxial) (mm)
options.cr_p = 1.59

### Detector pixel pitch/size (mm), row direction
# The size of the detector/distance between adjacent detectors
# Same as above, but different name for CT and SPECT
# Either name can be used
options.dPitchX = 1.59

### Crystal pitch/size in z-direction (axial) (mm)
options.cr_pz = 1.59

### Detector pixel pitch/size (mm), column direction
# The size of the detector/distance between adjacent detectors
# Either name can be used
options.dPitchY = 1.59

### Ring diameter (distance between perpendicular detectors) (mm)
options.diameter = 161

# Note that non-square transaxial FOV sizes should work, but might not work
# always. Square transaxial FOV is thus recommended.
### Transaxial FOV size (mm), this is the length of the x (vertical/row) side
# of the FOV
options.FOVa_x = 100

### Transaxial FOV size (mm), this is the length of the y (horizontal/column) side
# of the FOV
options.FOVa_y = options.FOVa_x

# The above recommendation doesn't apply to axial FOV, i.e. this can be
# different from the transaxial FOV size(s). 
### Axial FOV (mm)
options.axial_fov = 127

### Number of pseudo rings between physical rings (use 0 or np.empty(0, dtype=np.float32) if none)
# NOTE: Inveon has no pseudo detectors/rings
options.pseudot = np.empty(0, dtype=np.float32)

### Ring gaps (mm)
# Each ring is assumed to contain options.cryst_per_block_axial crystals
# Input the gap between each of these rings here, for every gap
# If there are no gaps, leave this empty or zero
# If the gap values are the same, you need to repeat the value for each gap
options.ringGaps = np.empty(0, dtype=np.float32)

### Transaxial gaps inside a block (mm)
# The detector ring is a regular polygon with blocks_per_ring*transaxial_multip
# flat blocks, their faces at options.diameter/2 from the center.
# Optional extra spacing after each crystal of a block (except the last), i.e.
# cryst_per_block - 1 values, e.g. between the stacks/dies of a module.
# The block stays centered. If there are no gaps, leave this empty or zero
options.transaxialGaps = np.empty(0, dtype=np.float32)

### Angle of the first block (degrees)
# Angle (counter-clockwise from the +x axis) of the normal of the first
# detector block, i.e. where the first block is in the image coordinate
# system. +x = direction of the image's first dimension (Nx, row direction);
# angles are counter-clockwise towards +y (second dimension, Ny). Default 0 =
# the first block is centered on the +x axis. This is applied before offangle
# (which only shifts the detector numbering). See computeCoordinates in
# detcoord.py for the full definition.
options.firstBlockAngle = 0.

### Number of detectors per crystal ring (without pseudo detectors)
options.det_per_ring = options.blocks_per_ring*options.cryst_per_block

### Number of detectors per crystal ring (with pseudo detectors)
# NOTE: Inveon has no pseudo detectors/rings
# If you have a single pseudo detector per block, use the commented line
options.det_w_pseudo = options.blocks_per_ring*(options.cryst_per_block)
# options.det_w_pseudo = options.blocks_per_ring*(options.cryst_per_block + 1)

### Number of crystal rings
options.rings = options.linear_multip * options.cryst_per_block

### Total number of detectors
options.detectors = options.det_per_ring*options.rings

### Scanner name
# Used for naming purposes (measurement data)
options.machine_name = 'Inveon'

# Note: Origin is assumed to be at the center. If this is not the case, you
# can shift it with options.oOffsetX, options.oOffsetY and options.oOffsetZ
# That is row, column and slice directions
# options.oOffsetX = 0;
# options.oOffsetY = 0;
# options.oOffsetZ = 0;

###########################################################################
 
 
 
 
###########################################################################
###########################################################################
###########################################################################
######################## GATE SPECIFIC SETTINGS ###########################
###########################################################################
###########################################################################
###########################################################################
 
### Obtain trues (true coincidences)
# If this is set to True then, in addition to the normal coincidences
# (prompts), trues are also obtained and saved.
options.obtain_trues = False

### Reconstruct the true coincidences
# If this is set to True, then the True coincidences will be used for
# reconstruction.
# NOTE: If both this and reconstruct_scatter are set, then the trues are
# reconstructed, but not the scatter.
options.reconstruct_trues = False

### Obtain scattered coincidences
# If this is set to True, then scattered coincidences are saved separately.
# These events are not used for scatter correction though, but a separate
# scatter sinogram/raw data matrix will be created. The scatter elements
# included can be selected below.
options.store_scatter = False

### What scatter components are included in the scatter part
# (1 means that component is included, 0 means it is not included in the
# scatter data) 
# First: Compton scattering in the phantom, second: Compton scattering in
# the detector, third: Rayleigh scattering in the phantom, fourth: Rayleigh
# scattering in the detector.
# If store_scatter is set to True, at least one value has to be 1. E.g. [1
# 0 1 0] will save Compton and Rayleigh scattering in the phantom. 
# NOTE: LMF will always include only Compton scattering in the phantom,
# regardless of the choice below (as long as scatter is selected).
options.scatter_components = np.array([True, True, False, False])

### Reconstruct the scattered coincidences
# If this is set to True, then the scattered coincidences will be used for
# reconstruction.
# NOTE: If both this and reconstruct_Trues are set, then the Trues are
# reconstructed, but not the scatter.
options.reconstruct_scatter = False

### Obtain (true) random coincidences
# If this is set to True then coincidence events that are genuine random
# events are stored separately.
# These events are not used for randoms correction (see the
# Corrections-section for delayed coincidence window randoms correction),
# but a separate randoms sinogram/raw data matrix will be created.
options.store_randoms = False

### Obtain source coordinates (used in forming the "true" image)
# If this is set to True, then the "true" decay image is also saved during
# data load, i.e. the locations where the decay has occurred and the number
# of counts. If any of the above settings are set to True, then the true
# images are also obtained for them. E.g. if store_scatter = True, then an
# image showing the locations and number of counts of where the scattered
# events originated will be saved in a mat-file. Scatter and trues contain
# coincidence events while randoms contain singles.
# NOTE: If you use LMF data, the source images are not considered reliable.
options.source = False
 
###########################################################################
 
 
 

###########################################################################
###########################################################################
###########################################################################
######################## ROOT DATA FORMAT SETTINGS ########################
###########################################################################
###########################################################################
###########################################################################
 
### Is ROOT data loaded
# If True, loads the ROOT data
# If False, will use saved preloaded data (such as mat or npz) or user-
# input data (set in options.SinM)
options.use_root = False
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################
 
 
 
 
###########################################################################
###########################################################################
###########################################################################
########################### IMAGE PROPERTIES ##############################
###########################################################################
###########################################################################
###########################################################################
 
# Note that non-square transaxial image sizes can be unreliable just as the
# non-square transaxial FOV, but they should, generally, work
### Reconstructed image pixel count (X/row-direction)
options.Nx = 128

### Y/column-direction
options.Ny = 128

### Z-direction (number of slices) (axial)
options.Nz = options.rings*2 - 1

### Flip the image (in column direction)?
options.flip_image = False

### How much is the image rotated?
# NOTE: The rotation is done in the detector space (before reconstruction).
# This current setting is for systems whose detector blocks start from the
# right hand side when viewing the scanner from front.
# Positive values perform the rotation in clockwise direction
# The units are crystals, i.e. if the value is 1, the rotation is done by
# rotating the coordinates equaling to one crystal pitch
options.offangle = options.det_w_pseudo * (2/4) - options.cryst_per_block//2
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################


### Use projection extrapolation
# If True, extrapolates the projection data. You can select below whether
# this extrapolation is done only in the axial or transaxial directions, or
# both. Default extrapolation length is 20% of the original length, for
# both sides. For example if axial extrapolation is enabled, then the left
# and right regions of the projection get 20% increase in size. This value
# can be adjusted in CTEFOVCorrection. The values are scaled to air with
# the use of logarithmic scaling.
# Should work for sinogram data as well, but the sinogram data HAS to be
# input before CTEFOVCorrection is called!
options.useExtrapolation = False

# The extrapolation length per side, i.e. the total size is this multiplied
# by two!
options.extrapLength = 0.2

### Use extended FOV
# Similar to above, but expands the FOV. The benefit of expanding the FOV
# this way is to enable to the use of multi-resolution reconstruction or
# computation of the priors/regularization only in the original FOV. The
# default extension is 40% per side.
# Should work for PET, but is untested.
options.useEFOV = False

# The extended FOV length per side, i.e. the total size is this multiplied
# by two!
options.eFOVLength = 0.4

# Use transaxial extended FOV (this is off by default)
options.transaxialEFOV = False

# Use axial extended FOV (this is on by default. If both this and
# transaxialEFOV are False but useEFOV is True, the axial EFOV will be
# turned on)
options.axialEFOV = False

# Same as above, but for extrapolation. Same default behavior exists.
options.transaxialExtrapolation = False

# Same as above, but for extrapolation. Same default behavior exists.
options.axialExtrapolation = False

# Setting this to True uses multi-resolution reconstruction when using
# extended FOV. Only applies to extended FOV!
# Might work for PET, but is untested
options.useMultiResolutionVolumes = True

# This is the scale value for the multi-resolution volumes. The original
# voxel size is divided by this value and then used as the voxel size for
# the multi-resolution volumes. Default is 4 times the original voxel size.
# This means that the multi-resolution regions have larger voxel sizes if
# this is < 1, i.e. 1/4 = 4 times the original voxel size.
options.multiResolutionScale = 1/4

# Performs the extrapolation and adjusts the image size accordingly
CTEFOVCorrection(options)
 
 
 

###########################################################################
###########################################################################
###########################################################################
########################### SINOGRAM PROPERTIES ###########################
###########################################################################
###########################################################################
###########################################################################
 
### Span factor/axial compression
options.span = 3

### Maximum ring difference
options.ring_difference = options.rings - 1

### Number of radial positions (views) in sinogram
# You should primarily use the same number as the scanner uses.
# However, if that information is not available you can use ndist_max
# function to determine potential values (see help ndist_max for usage).
# This is the ROW dimension, i.e. the number of rows in the sinogram
options.Ndist = 128

### Number of detector pixels (vertical/row direction)
# The number of detector pixels in the detector panel (vertical
# direction/number of rows)
# Equivalent to above
options.nRowsD = 128

### Number of angles (tangential positions) in sinogram 
# This is the final amount after possible mashing, maximum allowed is the
# number of detectors per ring/2.
# This is the COLUMN dimension, i.e. the number of columns in the sinogram
options.Nang = options.det_per_ring//2

### Number of detector pixels (horizontal/column direction)
# The number of detector pixels in the detector panel (horizontal
# direction/number of columns)
# Equivalent to above
options.nColsD = options.det_per_ring//2

### Specify the amount of sinograms contained on each segment
# (this should total the total number of sinograms).
# Currently this is computed automatically, but you can also manually
# specify the segment sizes.
options.segment_table = np.concatenate((np.array(options.rings*2-1,ndmin=1), np.arange(options.rings*2-1 - (options.span + 1), max(options.rings*2-1 - options.ring_difference*2, options.rings - options.ring_difference) - 1, -options.span*2)))
options.segment_table = np.insert(np.repeat(options.segment_table[1:], 2), 0, options.segment_table[0])

### Total number of sinograms
options.TotSinos = np.sum(options.segment_table)

### Number of projections
# Total number of projections used
# Equivalent to above
options.nProjections = options.TotSinos

### Number of sinograms used in reconstruction
# The first NSinos sinograms will be used for the image reconstruction.
options.NSinos = options.TotSinos

### If Ndist value is even, take one extra out of the negative side (+1) or
# from the positive side (-1). E.g. if Ndist = 200, then with +1 the
# interval is [-99,100] and with -1 [-100,99]. This varies from scanner to
# scanner. If you see a slight shift in the sinograms when comparing with
# the scanner sinograms then use the other option here.
options.ndist_side = -1

### Increase the sampling rate of the sinogram
# Increasing this interpolates additional rows to the sinogram.
# Can be used to prevent aliasing artifacts.
# NOTE: Has to be either 1 or divisible by two.
# Note: This is different from the extrapolation above as this increases
# the sampling rate, while above merely extends the sinograms to account
# for the extended FOV. This can be used for PET, though not particularly
# recommended.
options.sampling = 1;

### Interpolation method used for sampling rate increase
# All the methods are available that are supported by 
# scipy.interpolate.interpn 
options.sampling_interpolation_method = 'linear';
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################
 
 
 
 
###########################################################################
###########################################################################
###########################################################################
############################# CORRECTIONS #################################
###########################################################################
###########################################################################
###########################################################################

########################### Randoms correction ############################
# If set to true, performs randoms correction during reconstruction or 
# performs precorrection, depending on the selections below
# If you are loading GATE data or Inveon/Biograph data, the delayed 
# coincidences will also be stored during the data load (if this is false,
# they will NOT be stored). If you are using your own data, the randoms
# data can be input either manually into options.SinDelayed or input when
# prompted (has to be stored in a mat-file beforehand!)
options.randoms_correction = True

### Variance reduction
# If set to true, variance reduction will be performed to delayed
# coincidence (randoms corrections) data if randoms correction is selected.
options.variance_reduction = False

### Randoms smoothing
# If set to true, applies a 7x7 moving mean smoothing to the delayed
# coincidence data. This is applied on all cases (i.e. randoms correction
# data is smoothed before subtraction or before reconstruction).
# NOTE: Mean window size can be adjusted by modifying the randoms_smoothing
# function.
options.randoms_smoothing = False
 
############################ Scatter correction ###########################
# If set to True, will prompt the user to load the scatter sinogram/raw
# data. Corrects for scatter during data formation/load or during
# reconstruction. Alternatively, input the scatter data into
# options.ScatterC beforehand.
# NOTE: Scatter data is not created by this software and as such must be
# provided by the user. Previously created scatter sinogram/raw data matrix
# obtained from GATE data can be used though.
# With TOF data the scatter data is either a TOF sinogram (Ndist x Nang x
# NSinos x TOF_bins), which is used as it is in each TOF bin, or a non-TOF
# sinogram, which is divided evenly among the TOF bins (a message is
# printed). A TOF sinogram can be used with precorrection and with
# corrections during reconstruction, in the latter case only with
# static data, no increased sampling, and no scatter smoothing or variance
# reduction. The additive term of the reconstruction is then TOF-sized and
# needs as much memory as the TOF data itself.
options.scatter_correction = False

### Variance reduction
# If set to true, variance reduction will be performed to scatter data if
# scatter correction is selected.
options.scatter_variance_reduction = False

### Scatter normalization
# If set to true, normalizes the scatter coincidences data during data
# precorrection or before reconstruction. If set to false, the scatter data is
# subtracted from the sinogram before normalization (and when
# options.corrections_during_reconstruction = false, i.e. precorrection).
options.normalize_scatter = False

### Scatter smoothing
# If set to true, applies a 7x7 moving mean smoothing to the scattered
# coincidences data. This is applied on all cases (i.e. scatter correction
# data is smoothed before subtraction or before reconstruction).
# NOTE: Mean window size can be adjusted by modifying the randoms_smoothing
# function.
options.scatter_smoothing = False
 
######################### Attenuation correction ##########################
# Include attenuation correction from images (e.g. CT-images) (for this you
# need attenuation images of each slice correctly rotated and scaled for
# 511 keV) or from attenuation sinograms. Note that all the attenuation
# data has to be correctly scaled before reconstruction.
# You can either use the path below to input the data or manually input
# the attenuation data into options.vaimennus
options.attenuation_correction = True

### Image-based attenuation correction
# Use images (such as CT) for the attenuation. If set to false, then 
# attenuation correction is performed in the measurement space instead
# (i.e. using attenuation sinograms)
options.CT_attenuation = False

### Attenuation coefficients in cm
# If the attenuation coefficients are in cm, put the below to True
options.attIncm = True

### Rotate the attenuation image before correction
# Rotates the attenuation image N * 90 degrees where N is the number
# specified below. Positive values are clockwise, negative
# counter-clockwise.
options.rotateAttImage = 1

### Flip the attenuation image in the transaxial (column) direction before reconstruction
options.flipAttImageXY = False

### Flip the attenuation image in the axial direction before reconstruction
options.flipAttImageZ = False

### Attenuation image/sinogram data file
# Specify the path (if not in MATLAB path) and filename.
# NOTE: the attenuation data must be the only variable in the file and
# have the dimensions of the final reconstructed image.
# If no file is specified here, the user will be prompted to select one
# if options.vaimennus is empty (or does not exist)
# Alternatively, input the attenuation data into options.vaimennus
# NOTE: For GATE data, the MuMap actor output can be used here
options.attenuation_datafile = ''
 
######################## Normalization correction #########################
### Compute the normalization coefficients
# If set to True, then the normalization coefficients are computed after
# the measurement data has been loaded.
# You can use this to compute normalization coefficients for the selected
# scanner, assuming that the input data is measurement data fit for
# normalization correction.
# NOTE: Applicable only to sinogram data (not index-based or raw detector
# pair data). The reconstructions are not computed when this is True.
# The coefficients are saved to a mat-file that is automatically used
# when normalization_correction is True.
options.compute_normalization = False

# This applies only if the above compute_normalization is set to True.
# Normalization correction components to include (1 means that the
# component is included, 0 that it is not included)
# First: Axial geometric correction
# Second: Detector efficiency correction (1 = fan-sum algorithm)
# Third: Block profile correction
# Fourth: Transaxial geometric correction (NOT recommended when using
# normalization data that does not encompass the entire FOV). The
# transaxial geometric factors are valid only inside the cylinder, so give
# the radius below when the cylinder is smaller than the FOV.
# E.g. [1, 1, 0, 0] computes normalization correction for axial geometric
# effects and detector efficiency, the latter by using fan-sum.
options.normalization_options = np.array([1, 1, 1, 1])

# This applies only if the above compute_normalization is set to True.
# If a cylinder, that is smaller than the FOV, was used for the normalization
# measurement, specify the radius of this cylinder (cm). Otherwise use
# float('inf') (unknown radius/no cylinder).
options.normalization_phantom_radius = float('inf')

# This applies only if the above compute_normalization is True and the above
# radius is finite. If True, the cylinder geometry (the radius, the offset of
# the cylinder from the ring centre and the radial edge blur) is fitted from
# the data, using the given radius as the starting value. The fitted values
# are used for the attenuation, scatter and transaxial geometric corrections.
# Set to False to use exactly the given radius, the ring centre and the
# default blur.
options.normalization_fit_cylinder = True

# This applies only if the above compute_normalization is set to True.
# If the above radius is smaller than the FOV and attenuation has been
# included in the data, then the normalization data can be corrected for
# attenuation. Specify the attenuation coefficient (1/cm) here if you wish
# to include attenuation. Use None or 0 if no attenuation should be
# included. If the above radius is inf, this value is ignored.
options.normalization_attenuation = None

# This applies only if the above compute_normalization is set to True.
# Apply scatter correction to normalization cylinder
# If cylinder is used for normalization correction, applies also scatter
# correction. Requires a finite cylinder radius (above). A Gaussian plus a
# constant is fitted to the radial tail more than 1 cm outside the cylinder
# and subtracted from the data.
# NOTE: Applicable only to sinogram data.
options.normalization_scatter_correction = False

### Apply normalization correction
# If set to True, normalization correction is applied to either data
# formation or in the image reconstruction by using precomputed 
# normalization coefficients.  See below how to input your own normalization
# data
options.normalization_correction = False

### Use user-made normalization
# Use either a .mat or .nrm file containing the normalization coefficients
# for normalization correction, or input the normalization data into 
# options.normalization if normalization_correction is also set to True
# User will be prompted for the location of the file either during sinogram
# formation or before image reconstruction (see below).
# NOTE: If you have previously computed normalization coefficients with
# OMEGA, you do not need to set this to True. The normalization
# coefficients for the specified scanner will be automatically loaded. Use
# this only if you want to use normalization coefficients computed outside
# of OMEGA.
options.use_user_normalization = False

############################ Global corrections ###########################
### Global correction factor
# This correction factor will be applied (if nonzero) to all LORs equally.
# This can be e.g. dead time correction factor.
options.global_correction_factor = 1.
 
#################### Corrections during reconstruction ####################
# If set to True, all the corrections are performed during the
# reconstruction step, otherwise the corrections are performed to the
# sinogram/raw data before reconstruction. I.e. this can be considered as
# e.g. normalization weighted reconstruction if normalization correction is
# applied.
# NOTE: Attenuation correction is always performed during reconstruction
# regardless of the choice here.
# If you have manually precorrected the data, do not put those corrections
# to true that have already been applied! Otherwise, the data will be 
# precorrected twice. This obviously only applies when this is set to false
options.corrections_during_reconstruction = False
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################
 
 
 
 
###########################################################################
###########################################################################
###########################################################################
####################### DYNAMIC IMAGING PROPERTIES ########################
###########################################################################
###########################################################################
###########################################################################
 
### Total time of the measurement (s)
# Use inf if you want the whole examination (static measurement only)
# Note that this value is only used when LOADING data from GATE or Inveon
# files using OMEGA's built-in functions
options.tot_time = np.inf

### Number of time points/dynamic frames (if a static measurement, use 1)
### or alternatively the size of the time window for each dynamic step (in
### seconds). If you use a scalar value that is bigger than 1, then the
### dynamic time windows will use a constant width. If you want to use
### custom time windows you can use them e.g. with options.partitions =
### [30;30;60;120]; where each element is the width of the time window (in
### seconds). Note that the sum should in this case equal the end time
### minus the start time.
# NOTE: The above applies ONLY when using OMEGA to load the data. If you
# use your own data, this should be number of time steps!
options.partitions = 1

### Start time (s) (all measurements BEFORE this will be ignored)
# Note that this value is only used when LOADING data from GATE or Inveon
# files using OMEGA's built-in functions
options.start = 0

### End time (s) (all measurements AFTER this will be ignored)
# Use inf if you want to the end of the examination (static measurement
# only)
# Note that this value is only used when LOADING data from GATE or Inveon
# files using OMEGA's built-in functions
options.end = options.tot_time
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################




###########################################################################
###########################################################################
###########################################################################
############################# TOF PROPERTIES ##############################
###########################################################################
###########################################################################
###########################################################################

### Total number of TOF bins
options.TOF_bins = 1

### Length of each TOF bin (s)
# The time length of each TOF bin in seconds
# This multiplied with the number of bins total the entire time frame that
# the TOF data contains. For example with 10 bins of size 400 ps all time
# differences of at most 4 ns is/will be included in the TOF data. The
# multiplied value should be, at most, the size of the coincidence window.
# The "will be included" refers to when loading GATE data
# if you are using your own data, make sure that these correspond to that
# data
options.TOF_width = 50e-12

### TOF offset (s)
# If your TOF bins are not centered on zero (center of FOV) you can specify
# the offset value here.
options.TOF_offset = 0

### FWHM of the temporal noise/FWHM of the TOF data
# This parameter has two properties. The first one applies to any TOF data
# that is saved by OMEGA (GATE, Inveon/Biograph list-mode), the second only
# to GATE data.
# Firstly this specifies the FWHM of TOF data used for file naming and
# loading purposes. This value is included in the filename when data is
# imported/saved and also used when that same data is later loaded. 
# Secondly, this is the FWHM of the ADDED temporal noise to the time
# differences. If you are using GATE data and have set a custom temporal
# blurring in GATE then you should set to this zero if you wish to use the
# same temporal resolution. If no custom temporal blurring was applied then
# use this value to control the accuracy of the TOF data. For example if
# you want to have TOF data with 500 ps FWHM then set this value to
# 500e-12. 
options.TOF_noise_FWHM = 100e-12

### FWHM of the TOF data
# Applies to ALL data.
# This value specifies the TOF accuracy during the reconstruction process
# and thus can be different from above. If you are using GATE data with
# temporal blurring, you need to multiply that FWHM with sqrt(2) here.
options.TOF_FWHM = 100e-12

### Number of TOF bins used in reconstruction
# Number of TOF bins used during reconstruction phase.
# NOTE: Currently supports only either all bins specified by
# options.TOF_bins or 1 (or 0) which converts the TOF data into non-TOF
# data during reconstruction phase.
options.TOF_bins_used = options.TOF_bins
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################
 
 
 
 
###########################################################################
###########################################################################
###########################################################################
############################# MISC PROPERTIES #############################
###########################################################################
###########################################################################
###########################################################################
 
### Name of current datafile/examination
# This is used to name the saved measurement data and also load it in
# future sessions.
options.name = 'open_PET_data'

### Location of the datafile
# If no files are located in the path provided below, then the current
# folder is also checked. If no files are detected there either, an error
# is thrown.
# NOTE: for .lst or .scn files the user will be prompted for their
# locations and as such this path is ignored.
# Applies only when using OMEGA to create the sinograms!
# Note that you can also skip this step and input your own custom data 
# straight to options.SinM variable.
options.fpath = 'C:\\path\\to\\GATE\\output\\'

### Compute only the reconstructions
# If this file is run with this set to True, then the data load and
# sinogram formation steps are always skipped. 
options.only_reconstructions = False

### Show status messages
# These are e.g. time elapsed on various functions and what steps have been
# completed. It is recommended to keep this at 1 or 2. With value of 2, 
# you get more detailed timing information. Maximum is 3, minimum 0.
options.verbose = 1
 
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

### OpenCL/CUDA device used 
# Uncomment the below lines and run them to determine the available device
# numbers:
# from omegatomo.util.devinfo import deviceInfo
# deviceInfo(True)
options.deviceNum = 0

### Use 64-bit integer atomic functions
# If True, then 64-bit integer atomic functions (atomic add) will be used
# if they are supported by the selected device.
# No longer recommended!
options.use_64bit_atomics = False

### Use 32-bit integer atomic functions
# If True, then 32-bit integer atomic functions (atomic add) will be used.
# This is even faster than the above 64-bit atomics version, but will also
# have significantly higher reduction in numerical/floating point accuracy.
# This should be about 20-30# faster than the above 64-bit version, but
# might lead to integer overflow if you have a high count measurement
# (thousands of coincidences per sinogram bin). 
# 32-bit atomics take precedence over 64-bit ones,
# i.e. if options.use_32bit_atomics = true then the 64-bit version will be 
# always set as false.
# No longer recommended!
options.use_32bit_atomics = False

### Use CUDA
# Selecting this to True will use CUDA kernels/code instead of OpenCL. This
# only works if the CUDA code was successfully built. This is recommended
# if you have CUDA-capable device.
options.useCUDA = False

### Use CPU
# Selecting this to True will use CPU-based code instead of OpenCL or CUDA.
# Not recommended, even OpenCL with CPU should be used before this.
options.useCPU = False
 
############################### PROJECTOR #################################
### Type of projector to use for the geometric matrix
# 1 = Improved/accelerated Siddon's algorithm
# 2 = Orthogonal distance based ray tracer
# 3 = Volume of intersection based ray tracer
# 4 = Interpolation-based projector
# NOTE: You can mix and match most of the projectors. I.e. 41 will use
# interpolation-based projector for forward projection while improved
# Siddon is used for backprojection.
# NOTE 2: The below additional options apply also in hybrid cases as long
# as the other projector is the corresponding projector.
# See the documentation for more information:
# https://omega-doc.readthedocs.io/en/latest/selectingprojector.html
options.projector_type = 1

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
# Create a circle that fills the FOV:
# columns_in_image, rows_in_image = np.meshgrid(np.arange(1, options.Nx + 1), np.arange(1, options.Ny + 1))
# centerX = options.Nx / 2
# centerY = options.Ny / 2
# radius = options.Nx / 2
# options.maskBP = ((rows_in_image - centerY)**2 + (columns_in_image - centerX)**2 <= radius**2).astype(np.uint8)
# Use the backprojection mask only as a prior mask, i.e. the mask is not
# applied in the backprojection but the prior is computed only inside the
# mask (requires options.maskBP)
# options.usePriorMask = True

### Automatic mask
# The backprojection mask (and the measurement mask) can also be computed
# automatically from the attenuation image. The attenuation must be an image
# (options.vaimennus or an attenuation file), a margin is added around the body.
# maskBP is a voxel mask: only the voxels inside it are reconstructed.
# maskFP is a measurement mask: only the measurements (rays) that pass
# through the mask are used.
# The mask is computed just before the reconstruction and it replaces any
# manual maskBP/maskFP set above. If autoMaskCacheFile is set, the mask is
# saved to that file and loaded from it on later runs, as long as the data
# and the geometry are unchanged. With largeDim only a transaxial (2D) voxel
# mask is supported and it is returned automatically.
# The initial value x0 is set to zero outside the mask (not with largeDim).
# Note that the automatic PDHG step sizes become larger with a mask (smaller
# largest eigenvalue), so to compare masked and unmasked runs use the same
# explicit tauCP/tauCPFilt in both.
# NOTE: It's not guaranteed that this method can always correctly detect only
# air surrounding the target and the benefits are also much less with PET data,
# so this should be tested only for large dimensional PET cases.
useAutoMask = False
# Optional file for saving and loading the mask
autoMaskCacheFile = None

### Interpolation length (projector type = 4 only)
# This specifies the length after which the interpolation takes place. This
# value will be multiplied by the voxel size which means that 1 means that
# the interpolation length corresponds to a single voxel (transaxial)
# length. Larger values lead to faster computation but at the cost of
# accuracy. Recommended values are between [0.5 1].
options.dL = 0.5

### Use point spread function (PSF) blurring
# Applies PSF blurring through convolution to the image space. This is the
# same as multiplying the geometric matrix with an image blurring matrix.
options.use_psf = False

# FWHM (mm) of the Gaussian used in PSF blurring in all three dimensions
options.FWHM = np.array([options.cr_p, options.cr_p, options.cr_pz])

# Use deblurring phase
# If enabled, a deblurring phase is performed once the reconstruction has
# completed. This step is performed for all iterations (deblurred estimates
# are NOT used in the reconstruction phase). This is used ONLY when PSF
# blurring is used.
options.deblurring = False
# Number of deblurring iterations
# How many iterations of the deblurring step is performed
options.deblur_iterations = 10

# Orthogonal ray tracer (projector_type = 2) only
### The 2D (XY) width (mm) of the "strip/tube" where the orthogonal distances are
# included. If tube_width_z below is non-zero, then this value is ignored.
options.tube_width_xy = options.cr_p

# Orthogonal ray tracer (projector_type = 2) only
### The 3D (Z) width (mm) of the "tube" where the orthogonal distances are
# included. If set to 0, then the 2D orthogonal ray tracer is used. If this
# value is non-zero then the above value is IGNORED.
# If you want the projector to be a tube, use this, if you want it to be 
# strip, use the above
# This slows down the reconstruction, but makes it more accurate
options.tube_width_z = options.cr_pz

# Volume ray tracer (projector_type = 3) only
### Radius (mm) of the tube-of-response (cylinder)
# The radius of the cylinder that approximates the tube-of-response.
options.tube_radius = np.sqrt(2) * (options.cr_pz / 2)

# Volume ray tracer (projector_type = 3 only)
### Relative size of the voxel (sphere)
# In volume ray tracer, the voxels are modeled as spheres. This value
# specifies the relative radius of the sphere such that with 1 the sphere
# is just large enough to encompass an entire cubic voxel, i.e. the
# corners of the cubic voxel intersect with the sphere shell. Larger values
# create larger spheres, while smaller values create smaller spheres.
options.voxel_radius = 1

# projector_type = 1 and 4 only
### Number of rays
# Number of rays used per detector if projector_type = 1 (i.e. Improved
# Siddon is used) or projector_type = 4 (interpolation).
# The total number of rays per detector is the multiplication of the two
# below values!
# Number of rays in transaxial (row) direction
options.n_rays_transaxial = 1;
# Number of rays in axial (column) direction
options.n_rays_axial = 1;
 
######################### RECONSTRUCTION SETTINGS #########################
### Number of iterations (all reconstruction methods)
options.Niter = 1

### Save specific intermediate iterations
# You can specify the intermediate iterations you wish to save here. Note
# that this uses zero-based indexing, i.e. 0 is the first iteration (not
# the initial value). By default only the last iteration is saved. Only
# full iterations (epochs) can be saved.
options.saveNIter = np.empty(0)
# Alternatively you can save ALL intermediate iterations by setting the
# below to True and uncommenting it. As above, only full iterations
# (epochs) are saved.
# options.save_iter = False

### Number of subsets
options.subsets = 8

### Subset type (n = subsets)
# 1 = Every nth (column) measurement is taken
# 2 = Every nth (row) measurement is taken (e.g. if subsets = 3, then
# first subset has measurements 1, 4, 7, etc., second 2, 5, 8, etc.) 
# 3 = Measurements are selected randomly
# 4 = (Sinogram only) Take every nth column in the sinogram
# 5 = (Sinogram only) Take every nth row in the sinogram
# 8 = Use every nth sinogram
# 9 = Randomly select the full sinograms
# 11 = Use prime factor sampling to select the full sinograms
# Most of the time subsetType 1 or 4 is sufficient.
options.subsetType = 1

### Stochastic subset selection
# If true, the subsets are selected stochastically
# This means that the subset numbers are selected randomly
# For example, if using subsetType = 8, the subsets are still grouped into
# groups with every nth projection but the group is selected randomly
# For example, if we have three subsets with 9 sinograms, the first group
# will have sinogram slices 1, 4, and 7, second 2, 5, and 8, and the third
# 3, 6, and 9. During the reconstruction, the group is selected randomly, but
# the sinograms within the groups remain the same so first group always has
# sinograms 1, 4, and 7, but the first subiteration might use group three.
# The behavior is similar for any other subset type.
options.stochasticSubsetSelection = False

### Initial value for the reconstruction
options.x0 = np.ones((options.Nx, options.Ny, options.Nz), dtype=np.float32)

### Epsilon value 
# A small value to prevent division by zero and square root of zero. Should
# not be smaller than machine epsilon (eps).
options.epps = 1e-5
 
############################## MISC SETTINGS ##############################
### Skip the normalization phase in MRP, FMH, L-filter, ADMRP and
### weighted mean
# E.g. if set to True the MRP prior is (x - median(x))
# E.g. if set to False the MRP prior is (x - median(x)) / median(x)
# The published MRP uses the one that is obtained when this is set to
# False, however, you might get better results with True. I.e. this should
# be set to False if you wish to use the original prior implementation.
options.med_no_norm = False

###########################################################################
 

###########################################################################
###########################################################################
###########################################################################
######################## RECONSTRUCTION ALGORITHMS ########################
###########################################################################
###########################################################################
###########################################################################
# Reconstruction algorithms to use (choose only one algorithm and
# optionally one prior)

### Filtered backprojection
# Not recommended!
options.FDK = False
 
############################### ML-METHODS ################################
### Ordered Subsets Expectation Maximization (OSEM) OR Maximum-Likelihood
### Expectation Maximization (MLEM) (if subsets = 1)
options.OSEM = True

### Modified Row-Action Maximum Likelihood Algorithm (MRAMLA)
options.MRAMLA = False

### Row-Action Maximum Likelihood Algorithm (RAMLA)
options.RAMLA = False

### Relaxed Ordered Subsets Expectation Maximization (ROSEM)
options.ROSEM = False

### Rescaled Block Iterative Expectation Maximization (RBI-EM)
options.RBI = False

### Dynamic RAMLA (DRAMA)
options.DRAMA = False

### Complete data OSEM (COSEM)
options.COSEM = False

### Enhanced COSEM (ECOSEM)
options.ECOSEM = False

### Accelerated COSEM (ACOSEM)
options.ACOSEM = False

### FISTA
options.FISTA = False

### FISTA with L1 regularization (FISTAL1)
options.FISTAL1 = False

### LSQR
options.LSQR = False

### CGLS
options.CGLS = False
 
 
############################### MAP-METHODS ###############################
# Any algorithm selected here will utilize any of the priors selected below
# this. Note that only one algorithm and prior combination is allowed! You
# can also use most of these algorithms without priors (such as PKMA or
# PDHG).
### One-Step Late OSEM (OSL-OSEM)
options.OSL_OSEM = False

### Modified BSREM (MBSREM)
options.MBSREM = False

### Block Sequential Regularized Expectation Maximization (BSREM)
options.BSREM = False

### ROSEM-MAP
options.ROSEM_MAP = False

### RBI-OSL
options.OSL_RBI = False

### (A)COSEM-OSL
# 0/False = No COSEM-OSL, 1/True = ACOSEM-OSL, 2 = COSEM-OSL
options.OSL_COSEM = False

### Preconditioned Krasnoselskii-Mann algorithm (PKMA)
options.PKMA = False

### Primal-dual hybrid gradient (PDHG)
options.PDHG = False

### Primal-dual hybrid gradient (PDHG) with L1 minimization
options.PDHGL1 = False

### Primal-dual hybrid gradient (PDHG) with Kullback-Leibler minimization
options.PDHGKL = False

### Primal-dual Davis-Yin (PDDY)
options.PDDY = False

### SAGA
options.SAGA = False

### Simultaneous ART
options.SART = False


 
 
################################# PRIORS ##################################
### Median Root Prior (MRP)
options.MRP = False

### Quadratic Prior (QP)
options.quad = False

### Huber Prior (QP)
options.Huber = False

### L-filter prior
options.L = False

### Finite impulse response (FIR) Median Hybrid (FMH) prior
options.FMH = False

### Weighted mean prior
options.weighted_mean = False

### Total Variation (TV) prior
options.TV = False

### Anisotropic Diffusion Median Root Prior (ADMRP)
options.AD = False

### Asymmetric Parallel Level Set (APLS) prior
options.APLS = False

### Hyperbolic prior
options.hyperbolic = False

### Proximal TV
options.ProxTV = False

### Total Generalized Variation (TGV) prior
options.TGV = False

### Non-local Means (NLM) prior
options.NLM = False

### Relative difference prior
options.RDP = False

### Generalized Gaussian Markov random field (GGMRF) prior
options.GGMRF = False


############################ ENFORCE POSITIVITY ###########################
### Applies to PDHG, PDHGL1, PDDY, FISTA, FISTAL1, MBSREM, MRAMLA, PKMA
# Enforces positivity in the estimate after each iteration
options.enforcePositivity = True
 
 
############################ ACOSEM PROPERTIES ############################
### Acceleration parameter for ACOSEM (1 equals COSEM)
options.h = 2


########################## RELAXATION PARAMETER ###########################
### Relaxation parameter for MRAMLA, RAMLA, ROSEM, BSREM, MBSREM and PKMA
# Use scalar if you want it to decrease as
# lambda / ((current_iteration - 1)/20 + 1). Use vector (length = Niter) if
# you want your own relaxation parameters. Use empty array or zero if you
# want to OMEGA to compute the relaxation parameter using the above formula
# with lambda = 1. Note that current_iteration is one-based, i.e. it starts
# at 1.
options.lambdaN = np.zeros(1, dtype=np.float32)
 

######################## MRAMLA & MBSREM PROPERTIES #######################
### Upper bound for MRAMLA/MBSREM (use 0 for default (computed) value)
options.U = 0
 

############################# PKMA PROPERTIES #############################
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
options.alpha_PKMA = 0

### rho_PKMA
# This value is ignored if a vector input is used with alpha_PKMA
options.rho_PKMA = 0.95

### delta_PKMA
# This value is ignored if a vector input is used with alpha_PKMA
options.delta_PKMA = 1

 
############################ DRAMA PROPERTIES #############################
### Beta_0 value
options.beta0_drama = 0.1
### Beta value
options.beta_drama = 1
### Alpha value
options.alpha_drama = 0.1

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
# if you have a multi-resolution situation, you should input the values
# for each volume or use zero/empty
options.tauCP = 0
# Primal value for filtered iterations, applicable only if
# options.precondTypeMeas[1] = True. As with above, automatically computed
# if left zero or empty. Same restrictions apply here as above.
# Use the "Largest eigenvalue for volume 0 with filtering" value here!
# if you have a multi-resolution situation, you should input the values
# for each volume or use zero/empty
options.tauCPFilt = 0
# Dual value. Recommended to set at 1.
options.sigmaCP = 1
# Next estimate update variable, recommended to keep at 1.
options.thetaCP = 1
# Dual value for TV and/or TGV. For faster convergence, set this to higher
# than 1.
options.sigma2CP = 1

# Use adaptive update of the primal and dual variables
# Currently two methods available
# Setting this to 1 or 2 uses an adaptive update for both the primal and 
# dual variables.
# Can lead to unstable behavior when using with multi-resolution
# Minimal to none use with filtering-based preconditioner
options.PDAdaptiveType = 0

############################# PRECONDITIONERS #############################
### Applies to PDHG, PDHGL1, PDHGKL, PKMA, MBSREM, MRAMLA, PDDY, FISTA and
### FISTAL1
# Measurement-based preconditioners
# precondTypeMeas(0) = Diagonal normalization preconditioner (1 / (A1))
# precondTypeMeas(1) = Filtering-based preconditioner
# With PDHG, PDHGL1, PDHGKL and PDDY these are true preconditioners, i.e.
# they only affect the convergence speed. With PKMA, MBSREM, MRAMLA, SPS,
# FISTA, FISTAL1 and SAGA the measurement-based preconditioners are
# experimental and not recommended: the diagonal normalization
# preconditioner changes the objective function (the algorithm converges
# to a different, 1/(A1)-weighted solution) and the filtering-based
# preconditioner does so during the filtering iterations
options.precondTypeMeas[1] = False

# Image-based preconditioners
# Setting options.precondTypeImage(1) = true when using PKMA, MRAMLA or
# MBSREM is recommended
# precondTypeImage(0) = Diagonal normalization preconditioner (division with
# the sensitivity image 1 / (A^T1), A is the system matrix) 
# precondTypeImage(1) = EM preconditioner (f / (A^T1), where f is the current
# estimate) 
# precondTypeImage(2) = IEM preconditioner (max(n, fhat, f)/ (A^T1), where
# fhat is an estimate of the final image and n is a small positive number) 
# precondTypeImage(3) = Momentum-like preconditioner (basically a step size
# inclusion) 
# precondTypeImage(4) = Gradient-based preconditioner (Uses the normalized
# divergence (sum of the gradient) of the current estimate) 
# precondTypeImage(5) = Filtering-based preconditioner
# precondTypeImage(6) = Curvature-based preconditioner
options.precondTypeImage[0] = False
options.precondTypeImage[1] = False
options.precondTypeImage[2] = False
options.precondTypeImage[3] = False
options.precondTypeImage[4] = False
options.precondTypeImage[5] = False
options.precondTypeImage[6] = False

# Reference image for precondTypeImage(3). Can be either a mat-file or a
# variable
options.referenceImage = ''

# Momentum parameter for precondTypeImage(4)
# Set the desired momentum parameters to the following variable (note that
# the length should be options.Niter * options.subsets): 
# options.alphaPrecond = np.empty(0, dtype=np.float32)
# Otherwise set the following parameters:
options.rhoPrecond = options.rho_PKMA
options.delta1Precond = options.delta_PKMA

# Parameters for precondTypeImage(5)
# See the article for details:
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#gradient-based-preconditioner
options.gradV1 = 1.5
options.gradV2 = 2
# Note that these include subiterations (options.Niter * options.subsets)
# The first iteration where to start the gradient computation
options.gradInitIter = 1
# Last iteration of the gradient computation
options.gradLastIter = 100

# Number of filtering iterations
# Applies to both precondTypeMeas(1) and precondTypeImage(5)
# The filtering is applies to this many (sub)iterations
# Note that this include subiterations (options.Niter * options.subsets)
options.filteringIterations = 100


######################### REGULARIZATION PARAMETER ########################
### The regularization parameter for ALL regularization methods (priors)
options.beta = 1
 
 
######################### NEIGHBORHOOD PROPERTIES #########################
### How many neighboring pixels are considered 
# With MRP, QP, L, FMH, NLM, (RDP), GGMRF and weighted mean
# E.g. if Ndx = 1, Ndy = 1, Ndz = 0, then you have 3x3 square area where
# the pixels are taken into account (I.e. (Ndx*2+1)x(Ndy*2+1)x(Ndz*2+1)
# area).
# NOTE: Currently Ndx and Ndy must be identical.
# For NLM this is often called the "search window".
options.Ndx = 2
options.Ndy = 2
options.Ndz = 1
 
 
############################## QP PROPERTIES ##############################
### Pixel weights for quadratic prior
# The number of pixels need to be the amount of neighboring pixels,
# e.g. if the above Nd values are all 1, then 27 weights need to be
# included where the center pixel (if Nd values are 1, element 14) should
# be Inf. Size is (Ndx*2+1) * (Ndy*2+1) * (Ndz*2+1). If left empty then
# they will be calculated by the algorithm and are based on the distance of
# the voxels from the center.
options.weights = np.empty(0, dtype=np.float32)
 
 
############################## HP PROPERTIES ##############################
### Delta parameter for Huber prior
# Upper and lower bounds for the prior
options.huber_delta = 5

### Pixel weights for Huber prior
# Same rules apply as with quadratic prior weights.
# If left empty then they will be calculated by the algorithm and are based
# on the distance of the voxels from the center.
options.weights_huber = np.empty(0, dtype=np.float32)
 
 
########################### L-FILTER PROPERTIES ###########################
### Weighting factors for the L-filter pixels
# Otherwise the same as in quadratic prior, but center pixel is not Inf.
# If left empty then they will be calculated by the algorithm such that the
# weights resemble a Laplace distribution.
options.a_L = np.empty(0, dtype=np.float32)

### If the weighting factors are set empty, then this option will determine
# whether the computed weights follow a 1D weighting scheme (True) or 2D 
# (False).
# See the docs for more information:
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#l-filter
options.oneD_weights = False
 
 
############################## FMH PROPERTIES #############################
### Pixel weights for FMH
# The matrix size needs to be [Ndx*2+1, 4] if Nz = 1 or Ndz = 0, or
# [Ndx*2+1, 13] otherwise.
# The center pixel weight should be in the middle of the weight matrix.
# If the sum of each column is > 1, then the weights will be normalized
# such that the sum = 1.
# If left empty then they will be calculated by the algorithm such that the
# weights follow the same pattern as in the original article.
options.fmh_weights = np.empty(0, dtype=np.float32)

### Weighting value for the center pixel
# Default value is 4, which was used in the original article.
# NOTE: This option is ignored if you provide your own weights.
options.fmh_center_weight = 4
 
 
######################### WEIGHTED MEAN PROPERTIES ########################
### Mean type
# Types 1-3 compute the weighted mean just as MRP is computed, but the
# median is replaced with the weighted mean.
# 1 = Arithmetic mean (MRP), 2 = Harmonic mean (MRP), 3 = Geometric mean
# (MRP)
# Types 4-6 compute the weighted mean around the neighborhood of the voxel
# and use joint estimation to compute the gradient where the other variable
# corresponds to the chosen mean value and the other is based on the chosen
# mean value. See the docs for more information.
# 4 = Arithmetic mean, 5 = Harmonic mean, 6 = Geometric mean
options.mean_type = 1

### Pixel weights for weighted mean
# The number of pixels needs to be the amount of neighboring pixels,
# e.g. if the above Ndx/y/z values are all 1, then 27 weights need to be
# included. Size is (Ndx*2+1) * (Ndy*2+1) * (Ndz*2+1). If left empty then
# they will be calculated by the algorithm such that the weights are
# dependent on the distance from the center pixel to the neighboring
# pixels.
options.weighted_weights = np.empty(0, dtype=np.float32)

### Center pixel weight for weighted mean.
# NOTE: This option is ignored if you provide your own weights.
options.weighted_center_weight = 4
 
 
############################## TV PROPERTIES ##############################
### "Smoothing" parameter
# Also used to prevent zero values in square root.
options.TVsmoothing = 1e-5

### Whether to use an anatomical reference/weighting image with the TV
options.TV_use_anatomical = False

### If the TV_use_anatomical value is set to True, specify filename for the
# reference image here (same rules apply as with attenuation correction
# above). Alternatively you can specify the variable that holds the
# reference image, e.g. options.TV_reference_image = refVar
options.TV_reference_image = 'reference_image.mat'

### Five different TV methods are available.
# Value can be 1, 2, 3, 4 or 6.
# Type 3 is not recommended!
# Types 1 and 2 are the same if anatomical prior is not included
# Type 3 uses the same weights as quadratic prior
# Type 4 is the Lange prior, does not support anatomic weighting.
# Type 6 is a weighted TV, does not support anatomic weighting.
# See the docs for more information:
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#tv
options.TVtype = 1

### Weighting parameters for the TV prior. 
# Applicable only if use_anatomical = True. T-value is specific to the used
# TVtype, e.g. for type 1 it is the edge threshold parameter. See the wiki
# for more details:
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#tv
options.T = 0.5

### C is the weight for the original image in type 3 and is ignored with
# other types
options.C = 1

### Tuning parameter for TV and APLS
options.tau = 1e-8

### Tuning parameter for Lange function in SATV (type 4) or weight factor
### for weighted TV (type 6)
# Setting this to 0 gives regular anisotropic TV with type 4
# This affects also non-local Lange
options.SATVPhi = 0.2
 
 
############################# ADMRP PROPERTIES ############################
### Time step variable for AD (implementation 2 only)
options.TimeStepAD = 0.0625

### Conductivity/connectivity for AD (edge threshold)
options.KAD = 2

### Number of iterations for AD filter
# NOTE: This refers to the AD smoothing part, not the actual reconstruction
# phase.
options.NiterAD = 10

### Flux/conduction type for AD filter
# 1 = Exponential
# 2 = Quadratic
options.FluxType = 1

### Diffusion type for AD (implementation 2 only)
# 1 = Gradient
# 2 = Modified curvature
options.DiffusionType = 1
 
 
############################# APLS PROPERTIES #############################
### Scaling parameter (eta)
# See the wiki for details:
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#tv
options.eta = 1e-5

### "Smoothing" parameter (beta)
# Also used to prevent zero values in square root.
options.APLSsmoothing = 1e-5

### Specify filename for the reference image here (same rules apply as with
# attenuation correction above). As before, this can also be a variable
# instead.
# NOTE: For APSL, the reference image is required.
options.APLS_ref_image = 'reference_image.mat'


########################## HYPERBOLIC PROPERTIES ##########################
### Edge weighting factor
options.hyperbolicDelta = 800.
 
 
############################## TGV PROPERTIES #############################
### TGV weights
# First part
options.alpha0TGV = 1
# Second part (symmetrized derivative)
options.alpha1TGV = 2
 
 
############################## NLM PROPERTIES #############################
### Filter parameter
# Higher values smooth the image, smaller values make it sharper
options.NLMsigma = 10

### Patch radius
options.Nlx = 1
options.Nly = 1
options.Nlz = 1

### Standard deviation of the Gaussian-weighted Euclidean norm
options.NLM_gauss = 2.

# Search window radius is controlled by Ndx, Ndy and Ndz parameters
# Use anatomical reference image for the patches
options.NLM_use_anatomical = False

### Adaptive NL method
options.NLAdaptive = False

### Summed constant for adaptive NL
options.NLAdaptiveConstant = 2.0e-7

### Specify filename for the reference image here (same rules apply as with
# attenuation correction above). Alternatively you can specify the variable 
# that holds the reference image, e.g. options.NLM_reference_image = refVar
options.NLM_reference_image = 'reference_image.mat'

# Note that only one of the below options for NLM can be selected!
# If all the below ones are false, regular NLM is used!
### Use Non-local total variation (NLTV)
options.NLTV = False

### Use Non-local Lange prior (NLLange)
options.NLLange = False

### Use MRP algorithm (without normalization)
# I.e. gradient = im - NLM_filtered(im)
options.NLM_MRP = False

### Use non-local relative difference prior (NLRD)
options.NLRD = False

### Use non-local GGMRF (NLGGMRF)
options.NLGGMRF = False

### Use non-local Geman-McClure (NLGM)
options.NLGM = False

### Scaling value for NLGM
# Differences much larger than this are ignored by the prior. Note that this
# also scales the overall strength of the prior, as the slope at small
# differences is 2 / options.GM_delta**2
options.GM_delta = 1.


############################## RDP PROPERTIES #############################
### Edge weighting factor
# Higher values sharpen the image, smaller values make it smoother
# Note that this affects NLRD as well
options.RDP_gamma = 10


############################# GGMRF PROPERTIES ############################
### GGMRF parameters
# These affect the NLGGMRF as well
# See the original article for details
# https://omega-doc.readthedocs.io/en/latest/algorithms.html#ggmrf
options.GGMRF_p = 1.5
options.GGMRF_q = 1
options.GGMRF_c = 5
 
###########################################################################
###########################################################################
###########################################################################
###########################################################################
 
# Store the intermediate forward projections. Unlike image estimates, this
# also stores subiteration results.
options.storeFP = False


############################# OTHER PARAMETERS ############################

# If False, loads only the current subset of measurements to the selected
# device when using implementation 2
# Can be useful when dealing with large datasets, such as TOF data
# Unlike the below one (largeDim), this one has no restrictions on algorithms 
# or other features
# If you use listmode data or custom detector coordinates, this also
# affects the amount of coordinates transfered
# If False, will slow down computations but consume less memory, depending
# on the number of subsets
# Note: False will only have an effect when subsets are used!
# Default is True
options.loadTOF = True

# This setting determines whether the high-dimensional scalable
# reconstruction is used (if set as True). Otherwise, the regular
# reconstruction is performed.
# While above affects only measurements this one also affects the final
# reconstructed image. This means that both the measurements and the image
# are divided into NumberOfSubsets parts.
# The more subsets you have, the less data is transfered to the device
# (GPU).
# NOTE: Currently the high-dimensional reconstructions are scaled
# differently than the regular ones
# Supports only some algorithms, such as FDK/FBP, PDHG and PKMA
# Default is False
options.largeDim = False

# The number of power method iterations
# Applies only to PDHG and FISTA, and their variants as it is used to
# compute the Lipschitz values
# Default is 20, though 10 should be enough in most cases already
options.powerIterations = 20

# If True, includes also the "diagonal" corners in the neighborhood in RDP
# By default, only the sides which the current voxel shares a side are
# included
# See https://omega-doc.readthedocs.io/en/latest/algorithms.html#rdp for
# details
# Default is False
options.RDPIncludeCorners = False

# Applies only if the above RDPIncludeCorners is true
# Use anatomical reference image weighting for RDP
options.RDP_use_anatomical = False

# Set the file containing the reference image or the variable of the reference
# image here
options.RDP_reference_image = ''

# Whether to use L2 or L1 balls with proximal TV and TGV regularization
# Default is True
options.useL2Ball = True

# If True, scales the relaxation parameters such that they are not too
# large
# Will slow down convergence
# Not recommended!
# Default is False
options.relaxationScaling = False

# If True, will try to compute the relaxation parameters on-the-fly
# Not particularly reliable
# Not recommended!
# Default is False
options.computeRelaxationParameters = False

# The window type for the filtering, both FDK and both of the
# filtering-based preconditioners
# Default is Hamming window
# Available windows are: none, hamming, hann, blackman, nuttal, parzen, cosine, gaussian, and shepp-logan
# None gives the noisiest image
# Hamming and Hann should both give somewhat smoothed image
# Blackmann and Nuttal may, or may not, work
# Parzen gives more smoothed image than Hamming or Hann
# Cosine is slightly less smooth than Hamming or Hann
# Gaussian depends on the sigma value (see below), default 0.5 produces
# very smooth image
# Shepp-Logan smooths only very little, less than cosine, but slightly more
# than none
# The above are for FDK reconstructions, filtering behaves differently
# For filtering, there is much less differences
options.filterWindow = 'hamming'

# Related to above, when using Gaussian window this is the sigma value used
# in that filter
options.normalFilterSigma = 0.5

# If True, uses images/textures in OpenCL/CUDA computations whenever
# possible
# If False, uses regular vectors/buffers
# On GPUs, it is recommended to keep this True (which is default value)
# On CPUs, you might get performance boost the other way around
# Some OpenCL devices might not support images, in which case setting this
# to false should help
# Default is True
options.useImages = True

# Use "fast math"
# If True, uses more inaccurate but faster math functions
# Default is True
options.useMAD = True

# If True, TGV is only performed on each 2D slice even when using 3D inputs
# Default, the TGV computes everything in 3D
options.use2DTGV = False

# Use index-based reconstruction
# If true, requires options.trIndex and options.axIndex variables
# These should include the transaxial and axial, respectively, detector
# coordinate indices. Two indices are required per measurement, i.e.
# source-detector or detector-detector pairs. The indexing has to be
# zero-based! The transaxial coordinates should be stored in options.x and
# axial coordinates in options.z. The indices should correspond to the
# coordinates in each. Note that options.x should have both the x- and
# y-coordinates while options.z should have only the z-coordinates. You can
# also include randoms by inputting them as negative measurements. The
# indices are used in the same order as measurements.
options.useIndexBasedReconstruction = True

# Use FISTA acceleration with the selected algorithm
# If true, FISTA acceleration is used for the selected algorithm, even if
# the algorithm doesn't inherently use same acceleration scheme
options.FISTA_acceleration = False

# Use either the full ray length or the length of the ray in the image 
# volume
# If set to true (default), the full length of the ray is used when
# computing the probability. If false, only the length of the ray inside
# the FOV is used.
options.useTotLength = True



###########################################################################
###########################################################################
###########################################################################
########################### OPENCL DEVICE INFO ############################
###########################################################################
###########################################################################
###########################################################################

# Uncomment the below lines and run them to determine the available device
# numbers:
# from omegatomo.util.devinfo import deviceInfo
# deviceInfo(True)


###########################################################################
########################## DEPTH OF INTERACTION ###########################
###########################################################################
# Uncomment the below value to set a depth of interaction (mm)
# NOTE: By default this is set to 0, i.e. it is assumed that all the
# interactions occur at the surface of the detector crystals. What this
# value changes is the depth of where the interactions are assumed to
# occur, i.e. it only changes the detector coordinates such that the
# transaxial coordinates are "deeper" in the crystal.
options.DOI = 4.584
###########################################################################

# Load ROOT data
# if options.use_root:
#     from omegatomo.fileio import loadROOT
#     # Sino = uncorrected sinogram
#     # SinoT = Trues sinogram
#     # SinoC = Scattered events sinogram
#     # SinoR = Random event sinogram (these are the true randoms)
#     # SinoD = Delayed coincidences
#     # Fcoord = Coordinates for each event
#     # FDcoord = Coordinates for each delayed event
#     Sino, SinoT, SinoC, SinoR, SinoD, Fcoord, FDcoord, temp1, temp2 = loadROOT(options)
#     if options.reconstruct_trues:
#         options.SinM = SinoT
#     else:
#         options.SinM = Sino

# The measurement data should always be input to options.SinM
# Loads the sinograms/indices
if options.useIndexBasedReconstruction:
    options.SinM, options.SinDelayed, options.trIndex, options.axIndex, DtrIndices, DaxIndices = loadInveonData(options)
    from omegatomo.projector.detcoord import detectorCoordinates
    x, y = detectorCoordinates(options)
    options.x = np.asfortranarray(np.concatenate((np.reshape(x.T, (1, -1)), np.reshape(y.T, (1,-1))),axis=0))
    z_length = options.linear_multip * options.cryst_per_block_axial * options.cr_pz
    z1 = np.linspace(-(z_length / 2 - options.cr_pz/2), z_length / 2 - options.cr_pz/2, options.rings,dtype=np.float32)
    options.z = z1
    if options.randoms_correction == True:
        options.SinM = np.concatenate((np.ones((options.trIndex.shape[1]),dtype=np.float32),-np.ones((DtrIndices.shape[1]),dtype=np.float32)))
        options.trIndex = np.concatenate((options.trIndex, DtrIndices),axis=1)
        options.axIndex = np.concatenate((options.axIndex, DaxIndices),axis=1)
    else:
        options.SinM = np.ones((options.trIndex.shape[1]),dtype=np.float32)
    options.compute_sensitivity_image = True
else:
    options.SinM, options.SinDelayed, x, rand, temp1, temp2 = loadInveonData(options)

## Compute the normalization coefficients
# The projector parameters (segment table etc.) have to be set before the
# computation
if options.compute_normalization:
    from omegatomo.normalization import normalizationCoefficients
    if not options.projectorAdded:
        options.addProjector()
    # normalization = the final normalization matrix, options.SinM = the
    # corrected sinogram, the rest are the individual coefficients (axial
    # geometric, axial block profile, block profile, crystal efficiency and
    # transaxial geometric)
    normalization, options.SinM, axialGeomCoeffs, axialBlockProfile, blockProfileMatrix, crystalEfficiencyMatrix, trGeomMatrix = normalizationCoefficients(options)

if not options.compute_normalization:
    # Automatic mask
    if useAutoMask:
        from omegatomo.util.automask import autoMaskAttenuation
        res = autoMaskAttenuation(options, cacheFile=autoMaskCacheFile)
        options.maskBP = res['maskBP']
        if res['maskFP'] is not None:
            options.maskFP = res['maskFP']
        if not options.largeDim:
            # x0 to zero outside the mask (a 2D mask is applied to every slice)
            mask = np.asarray(res['maskBP'])
            if mask.ndim == 2:
                mask = mask[:, :, None]
            x0 = np.reshape(options.x0, (options.Nx, options.Ny, options.Nz, -1), order='F')
            x0 = x0 * mask[:, :, :, None].astype(x0.dtype)
            options.x0 = np.ascontiguousarray(np.reshape(x0, np.shape(options.x0), order='F'))

    ## Reconstructions
    # pz is the reconstructed image volume
    # fp are the forward projections, if stored
    pz, fp = reconstructions_main(options)

    import matplotlib as plt

    plt.pyplot.imshow(pz[:,:,100])

    from omegatomo.util.volume3Dviewer import volume3Dviewer
    volume3Dviewer(pz)