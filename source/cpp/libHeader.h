#pragma once
#if defined(_MSC_VER)
#ifndef DLL_FUNCTION 
#define DLL_FUNCTION __declspec(dllimport)
#endif
#else
#define DLL_FUNCTION  __attribute__((visibility("default")))
#endif
#include "reconstructionAF.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

struct inputStruct {
    // Is raw data format used (optional)
    uint8_t use_raw_data = 0;
    // Is list-mode data used (optional)
    uint8_t listmode = 0;
    // Verbosity level (optional)
    int8_t verbose = 0;
    // Number of transaxial rays (optional)
    uint16_t n_rays_transaxial = 1;
    // Number of axial rays (optional)
    uint16_t n_rays_axial = 1;
    // Projector type (optional)
    uint32_t projector_type = 1;
    // If 1, use attenuation correction (PET and SPECT) (optional)
    uint32_t attenuation_correction = 0;
    // If 1, use additional correction (PET and SPECT) (optional)
    uint32_t additionalCorrection = 0;
    // If 1, use normalization correction (PET) (optional)
    uint32_t normalization_correction = 0;
    // If 1, use scatter and/or randoms correction (PET, SPECT and CT) (optional)
    uint32_t randoms_correction = 0;
    // Number of columns in the projection image/sinogram
    uint32_t nColsD;
    // Number of rows in the projection image/sinogram
    uint32_t nRowsD;
    // Number of SPECT detector heads
    uint32_t nHeads = 1;
    // Number of angular samples in the sinogram
    uint32_t Nang;
    // Number of radial distances in the sinogram
    uint32_t Ndist;
    // Number of subsets (optional)
    uint32_t subsets = 1;
    // Number of detectors per ring (PET) (optional)
    uint32_t det_per_ring = 1;
    // Number of PET rings (PET) (optional)
    uint32_t rings = 1;
    // Original size of the image (matrix) if multi-resolution reconstruction is used (x-axis)
    uint32_t NxOrig;
    // Original size of the image (matrix) if multi-resolution reconstruction is used (y-axis)
    uint32_t NyOrig;
    // Original size of the image (matrix) if multi-resolution reconstruction is used (z-axis)
    uint32_t NzOrig;
    // For multi-resolution reconstruction, the size of the prior computation (equals the original image size) (x-axis)
    uint32_t NxPrior;
    // For multi-resolution reconstruction, the size of the prior computation (equals the original image size) (y-axis)
    uint32_t NyPrior;
    // For multi-resolution reconstruction, the size of the prior computation (equals the original image size) (z-axis)
    uint32_t NzPrior;
    // Number of iterations (optional)
    uint32_t Niter = 1;
    // Number of time steps (optional), for dynamic imaging
    uint32_t Nt = 1;
    // Subset selection type (optional)
    uint32_t subsetType = 1;
    // Number of multi-volumes (optional)
    uint32_t nMultiVolumes = 0;
    // Number of crystal layers (optional)
    uint32_t nLayers = 1;
    // If 1, the PDHG primal and dual step sizes are determined adaptively (optional)
    uint32_t PDAdaptiveType = 0;
    // Number of power method iterations for PDHG primal and dual steps sizes (optional)
    uint32_t powerIterations = 20;
    // Number of deblurring iterations if deblurring is selected (optional)
    uint32_t deblur_iterations = 10;
    // The first iteration to take into account the gradient-based preconditioner (optional)
    uint32_t gradInitIter = 0;
    // Same as above, but the last iteration (the gradient is assumed constant after this) (optional)
    uint32_t gradLastIter = Niter - 1;
    // The number of filtering steps (optional)
    uint32_t filteringIterations = 20;
    // Mean type for weighted mean prior (optional)
    uint32_t mean_type = 1;
    // Neighborhood size for MRP, NLM, GGMRF, Huber, quadratic, weighted mean and hyperbolic prior (optional)
    // x-axis
    uint32_t Ndx = 1;
    // y-axis
    uint32_t Ndy = 1;
    // z-axis
    uint32_t Ndz = 1;
    // Patch size for NLM (optional)
    // x-axis
    uint32_t Nlx = 1;
    // y-axis
    uint32_t Nly = 1;
    // z-axis
    uint32_t Nlz = 1;
    // Size of the Gaussian PSF (optional)
    // x-axis
    uint32_t g_dim_x = 0;
    // y-axis
    uint32_t g_dim_y = 0;
    // z-axis
    uint32_t g_dim_z = 0;
    // User-defined local/work-group (block) size (optional). Any negative value uses the built-in default.
    // x-axis
    int32_t localSizeX = -1;
    // y-axis
    int32_t localSizeY = -1;
    // z-axis
    int32_t localSizeZ = -1;
    // Compute the spatial prior/regularization only every regEveryIter-th (sub)iteration (optional).
    // 1 (or less) computes it every time (original behavior); the first and last are always computed.
    int32_t regEveryIter = 1;
    // Number of iterations with anisotropic diffusion smoothing (optional)
    uint32_t NiterAD = 1;
    // The index for the center voxel for some priors, such as quadratic (optional)
    uint32_t inffi = 0;
    uint32_t Nf;
    // Selected device (optional)
    uint32_t deviceNum = 0;
    // selected platform (unused!)
    uint32_t platform = 0;
    // Numerical derivative type, i.e. 0 is forward difference (unused!)
    uint32_t derivativeType = 0;
    // Type of TV prior (optional)
    uint32_t TVtype = 1;
    // Used by AD-MRP
    uint32_t FluxType;
    uint32_t DiffusionType;
    // POCS TV iteration number
    uint32_t POCS_NgradIter;
    // Number of detector-indexed normalization images
    uint32_t normZ = 1;
    // Number of slices in mask images
    uint32_t maskFPZ = 1;
    uint32_t maskBPZ = 1;
    // FISTA weighting type
    uint32_t FISTAType = 0;
    // Number of projections
    int64_t nProjections = 1;
    // Number of TOF bins
    int64_t TOF_bins = 1;
    // Small value for TV type 1 (optional)
    float tau = 0.f;
    // The radius of the circle formed by the curved detector
    float helicalRadius = 1.f;
    // Tube radius when using volume of intersection projector
    float tube_radius;
    // Small constant
    float epps = 1e-5f;
    // TOF Gaussian standard deviation (optional)
    float sigma_x;
    // Tube width for the orthogonal distance-based ray tracer
    float tube_width_z;
    // Unused
    float tube_width_xy;
    // volume of intersection projector
    float bmin;
    float bmax;
    float Vmax;
    // Global correction factor (scalar)
    float global_factor = 1.f;
    // Interpolation length with interpolation-based ray-tracer
    float dL;
    // Flat value (CT only)
    float flat;
    // Upper bound for MBSREM and MRAMLA
    float U = 1000.f;
    // Acceleration factor for ACOSEM
    float h_ACOSEM;
    // Detector pitch (x/y-axis)
    float dPitchX;
    // Detector pitch (z-axis)
    float dPitchY;
    // Detector pitch (x/y-axis)
    float cr_p;
    // Detector pitch (z-axis)
    float cr_pz;
    // Gaussian standard devation for NLM
    float NLMsigma;
    // Constant for adaptive NLM
    float NLAdaptiveConstant;
    // Sum of the weights for quadratic, Huber and hyperbolic priors
    float w_sum;
    // Anisotropic diffusion smoothing parameters
    float KAD;
    float TimeStepAD;
    // RDP scaling value
    float RDP_gamma;
    // Geman-McClure scaling value, i.e. the delta of NLGM
    float GM_delta;
    // Huber bound
    float huber_delta;
    // Bounds for the gradient-based preconditioner
    float gradV1;
    float gradV2;
    // Regularization parameters for TGV
    float alpha0TGV;
    float alpha1TGV;
    // Adjustable parameter for GGMRF
    float GGMRF_p;
    float GGMRF_q;
    float GGMRF_c;
    // Regularization parameter
    float beta = 0.f;
    float beta_temporal = 0.f;
    // Unused
    float T;
    // Dimension sizes for BDD
    float dSizeXBP;
    float dSizeZBP;
    // TV smoothing value
    float TVsmoothing;
	float temporalTVsmoothing;
    // Anatomical weight
    float C;
    // Lange function weight
    float SATVPhi;
    // Smoothing value for APLS
    float eta;
    // Smoothing value for APLS
    float APLSsmoothing;
    // Hyperbolic prior weight
    float hyperbolicDelta;
    // Source to detector distance for FDK weights
    float sourceToCRot = 0.f;
    // POCS parameters
    float POCS_alpha = 0.2f;
    float POCS_rMax = 0.95f;
    float POCS_alphaRed = 0.95f;
    float POCSepps = 1e-4f;
    // Is PSF smoothing used
    bool use_psf = false;
    // Is TOF used
    bool TOF = false;
    // Is the detector panel tilted
    bool pitch = false;
    // Is SPECT data used
    bool SPECT = false;
    // Is full sinogram-based PET data used
    bool PET = false;
    // Is CT-data used
    bool CT = false;
    // Use high-dimensional reconstruction
    bool largeDim = false;
    // Number of z-subvolumes. With largeDim the image is streamed in this many subvolumes (default 32 when left at 0). Without largeDim a value
    // above one divides the forward projection of the projector types 1 (with images), 4 and 5 into this many z-slabs (CT, no PSF, CUDA, HIP and
    // OpenCL, type 5 not with OpenCL). 0 or 1 = off
    uint32_t nChunks = 0;
    // CT data is already linearized (log-transformed) by the user
    bool usingLinearizedData = false;
    // Load TOF data
    bool loadTOF = true;
    // If true, the additive term (randoms/scatter) is TOF-resolved, i.e. it has the same size and layout as the TOF measurements
    bool randomsTOF = false;
    // If true, stores the primal-dual gap values
    bool storeResidual = false;
    // If true, uses FISTA acceleration for the selected algorithm
    bool FISTA_acceleration = false;
    // Remove the DC-component from the BDD forward projection
    bool meanFP = false;
    // Remove the DC-component from the BDD backward projection
    bool meanBP = false;
    // Use forward projection mask
    bool useMaskFP = false;
    // Use backward projection mask
    bool useMaskBP = false;
    // Use maskBP only as the prior mask (not as a backprojection mask)
    bool usePriorMask = false;
    // Use transaxial orthogonal distance-based ray tracer
    bool orthTransaxial = false;
    // Use axial orthogonal distance-based ray tracer
    bool orthAxial = false;
    // Enforce positivity with non-Poisson algorithms
    bool enforcePositivity = false;
    // Use multi-resolution reconstruction
    bool useMultiResolutionVolumes = false;
    // Save multi-resolution volumes
    bool storeMultiResolution = false;
    // Save all iterations to host
    bool save_iter = false;
    // Use deblurring
    bool deblurring = false;
    // Use FMAD
    bool useMAD = false;
    // Use OpenCL images/CUDA textures
    bool useImages = false;
    // Use FP16 (half-precision) computations
    bool useHalf = false;
    // Use extended FOV
    bool useEFOV = false;
    // Use CT-based attenuation images
    bool CTAttenuation = true;
    // Use offset correction
    bool offsetCorrection = false;
    // Apply the square root of the offset redundancy weights on both the forward and backward projection (linearised least-squares algorithms)
    bool offsetSqrt = false;
    // Scale the relaxation parameters
    bool relaxationScaling = false;
    // Compute the relaxation parameters
    bool computeRelaxationParameters = false;
    // Store all forward projections
    bool storeFP = false;
    // Use 2D TGV
    bool use2DTGV = false;
    // Use MRP without normalization
    bool med_no_norm = false;
    // Use NLM with MRP type smoothing
    bool NLM_MRP = false;
    // Use NLTV
    bool NLTV = false;
    // Use NLRDP
    bool NLRD = false;
    // Use NL-Lange
    bool NLLange = false;
    // Use NLGGMRF
    bool NLGGMRF = false;
    // Use non-local Geman-McClure
    bool NLGM = false;
    // Use reference image for NLM
    bool NLM_use_anatomical = false;
    // Use adaptive NLM
    bool NLAdaptive = false;
    // Include the reference voxel itself in the NLM neighborhood with the largest of the weights
    bool NLMaxWeight = false;
    // Use anatomical weighting for TV
    bool TV_use_anatomical = false;
    // Include neighboring corners with RDP
    bool RDPIncludeCorners = false;
    // If true, uses a reference image as a weight in RDP
    bool RDP_use_anatomical = false;
    // Use L2 ball with PDHG
    bool useL2Ball = true;
    // Optimize PDHG/PKMA/MBSREM/BSREM in specific cases by fusing the image-domain update into the
    // backprojection kernel. Only specific configurations are supported, see checkFastPDHG in
    // functions.hpp. Set this to false to explicitly disable fastPDHG (mirrors mfunctions.h/precomp.h).
    bool fastPDHG = true;
    // Save the sensitivity image
    bool saveSens = false;
    // Use 64-bit atomic functions
    bool use_64bit_atomics = false;
    // Use 32-bit atomic functions
    bool use_32bit_atomics = false;
    // Compute the full sensitity image when using listmode data
    bool compute_sensitivity_image = false;
    // Whether FDK weights are used or not
    bool useFDKWeights = true;
    // If true, the CT projector type 4 backprojection reads the measurements from a 2D layered texture (when possible). With projector
    // type 5 the integral image of the projections is read from a 2D layered texture (one layer per projection) in the same way
    bool useLayeredBP = true;
    // If true, the integral images of the CT projector type 5 forward projection are read from 2D layered textures (when possible)
    bool useLayeredFP = true;
    // Number of detector columns computed by each thread in the type 5 forward projection
    uint32_t NVOXELSFP = 8;
    // Number of voxels in the axial direction computed by each thread in the type 5 backprojection
    uint32_t NVOXELS5 = 8;
    // If true, index-based listmode reconstruction is used
    bool useIndexBasedReconstruction = false;
    // Use stochastic subset selection
    bool stochasticSubsetSelection = false;
    // Use the total ray length when computing probability in PET and SPECT
    bool useTotLength = true;
    bool useParallelBeam = false;
    bool useHelical = false;
    // Compute the selected algorithm/prior
    bool OSEM = false;
    bool LSQR = false;
    bool CGLS = false;
    bool SART = false;
    bool FISTA = false;
    bool FISTAL1 = false;
    bool MRAMLA = false;
    bool RAMLA = false;
    bool ROSEM = false;
    bool RBI = false;
    bool DRAMA = false;
    bool COSEM = false;
    bool ECOSEM = false;
    bool ACOSEM = false;
    bool OSL_OSEM = false;
    bool MBSREM = false;
    bool BSREM = false;
    bool ROSEM_MAP = false;
    bool OSL_RBI = false;
    uint32_t OSL_COSEM = 0;
    bool PKMA = false;
    bool SPS = false;
    bool PDHG = false;
    bool PDHGKL = false;
    bool PDHGL1 = false;
    bool PDDY = false;
    bool POCS = false;
    bool FDK = false;
    bool SAGA = false;
    bool BB = false;
    bool MRP = false;
    bool quad = false;
    bool Huber = false;
    bool L = false;
    bool FMH = false;
    bool weighted_mean = false;
    bool TV = false;
    bool hyperbolic = false;
    bool AD = false;
    bool APLS = false;
    bool TGV = false;
    bool NLM = false;
    bool RDP = false;
    bool GGMRF = false;
    bool ProxTV = false;
	bool temporalTV = false;
	bool temporal_smoothness = false;
    bool MAP = false;
    bool custom = false;
    uint64_t mDim;
    uint64_t nIterSaved;
    uint64_t sizeScat;
    // Number of elements in the randoms/scatter (additive term) array
    uint64_t sizeRandoms;
    uint64_t eFOV;
    uint64_t sizeX;
    uint64_t sizeZ;
    uint64_t sizeAtten;
    uint64_t sizeNorm;
    uint64_t sizePSF;
    uint64_t sizeXYind;
    uint64_t sizeZind;
    uint64_t xCenterSize;
    uint64_t yCenterSize;
    uint64_t zCenterSize;
    uint64_t sizeV;
    uint64_t measElem;
    int64_t seed;
    // Detector coordinates (CT) or transaxial detector coordinates (PET) or all detector coordinates (custom scanner/listmode data)
    float* x;
    // 
    float* z;
    // Unused
    float* uV;
    // Voxel sizes, multiple if multi-resolution is used
    float* dx;
    float* dy;
    float* dz;
    // Distance of the corner of the FOV from the origin, again multiple if multi-resolution is used
    float* bx;
    float* by;
    float* bz;
    // Attenuation coefficients for PET/SPECT
    float* atten;
    // normalization coefficients
    float* norm;
    // Number of projections/measurements per subset
    int64_t* pituus;
    // Indices for subset type 3
    uint32_t* xy_index;
    uint16_t* z_index;
    // Orthogonal only, voxel centers
    float* x_center;
    float* y_center;
    float* z_center;
    // volume of intersection ray-tracer, precomputed volumes
    float* V;
    // PSF values for PSF blurring
    float* gaussPSF;
    // NLM weights
    float* gaussianNLM;
    // Iterations to be saved
    uint32_t* saveNiter;
    // Number of voxels in each volume
    uint32_t* Nx;
    uint32_t* Ny;
    uint32_t* Nz;
//#ifdef MTYPE
//    uint16_t* randoms;
//#else
    // Randoms
    float* randoms;
//#endif
    // Optional correction vector
    float* corrVector;
    // Initial value
    float* x0;
    // Offset correction values
    float* offsetVal;
    // Scaling parameters for projector type 4
    float* dScaleX4;
    float* dScaleY4;
    float* dScaleZ4;
    // More scaling parameters
    float* dSizeX;
    float* dSizeY;
    float* dScaleX;
    float* dScaleY;
    float* dScaleZ;
    float* kerroin4;
    // Relaxation for DRAMA
    float* lam_drama;
    // Forward projection mask
    uint8_t* maskFP;
    // backprojection mask
    uint8_t* maskBP;
    // Extended FOV indices, only used in cases where no multi-resolution is used to compute priors only on main FOV
    uint8_t* eFOVIndices;
    // Mask for priors
    uint8_t* maskPrior;
    // TOF indices for listmode data
    uint8_t* TOFIndices;
    // Angles for SPECT or CT
    float* angles;
    float* swivelAngles; // Only for SPECT rotation-based projector
    // PSF shifts and lateral FOV shifts for SPECT projector
    int32_t* blurPlanes;
    int32_t* blurPlanes2;
    // Blurring kernel for the rotation-based projector
    float* gFilter;
    uint64_t* gFSize;
    // Separate ray-local SPECT ODRT lookup; the type-6 filter above remains independent.
    float* gFilterODRT;
    uint32_t gFilterODRTNu;
    uint32_t gFilterODRTNv;
    uint32_t gFilterODRTNd;
    float gFilterODRTDu;
    float gFilterODRTDv;
    float gFilterODRTDd;
    uint32_t gFilterODRTCustom;
    // Which image-based preconditioners are used
    bool* precondTypeImage;
    // Which measurement-based preconditioners are used
    bool* precondTypeMeas;
    // Reference image for IEM
    float* referenceImage;
    // Various filtering vectors
    float* filterIm;
    float* filter;
    float* filter2;
    float* Ffilter;
    // TV anatomical weighting
    float* s;
    // Various weights
    float* weights_quad;
    float* weights_huber;
    float* weighted_weights;
    // Reference image for APLS
    float* APLS_ref_image;
    // Relaxation parameters
    float* lambdaN;
    float* lambdaFiltered;
    // Momentum parameters
    float* alpha_PKMA;
    float* alphaPrecond;
    // Primal and dual variables
    float* tauCP;
    float* tauCPFilt;
    float* sigmaCP;
    float* sigma2CP;
    float* thetaCP;
    // TOF time windows
    float* TOFCenter;
    // TV reference image
    float* TV_ref;
    // Index-based reconstruction indices
    uint16_t* trIndices;
    uint16_t* axIndices;
    // SPECT values
    float* rayShiftsDetector;
    float* rayShiftsSource;
    uint32_t* detectorVector;
    float coneOfResponseStdCoeffA;
    float coneOfResponseStdCoeffB;
    float coneOfResponseStdCoeffC;
    float ellipseCenterX;
    float ellipseCenterY;
    float ellipseCenterZ;
    float ellipseRadiusX;
    float ellipseRadiusY;
    float ellipseRadiusZ;
    float ellipsePower;
    // SPECT end
    // More reference images
    float* NLM_ref;
    float* RDP_ref;
    // Optional full-view sensitivity geometry for listmode SPECT.
    float* zSens = nullptr;
    uint64_t sizeZSens = 0;
    uint64_t sizeDetectorVector = 0;
    float* sensitivityViewWeights = nullptr;
    uint64_t sizeSensitivityViewWeights = 0;
    // Image attenuation grids, packed as fine/coarse XYZ triples.
    uint32_t imageAttenuationGridDims[6] = {};
    float imageAttenuationGridSpacing[6] = {};
    float imageAttenuationGridOrigin[6] = {};
    // Neighborhood index/weight data for the L-filter and FMH priors

    uint32_t* tr_offsets = nullptr;
    float* a_L = nullptr;
    float* fmh_weights = nullptr;
    // Sub-voxel accurate PSF depth and lateral FOV shifts for the rotation-based SPECT projector
    float* blurPlanesF = nullptr;
    float* blurPlanes2F = nullptr;
    // Depth-dependent collimator-detector response coefficients for projector type 6: {Az, Bz, Axy, Bxy, C}
    float* CDRFCoeffs6 = nullptr;
    // Compute the collimator-detector response separately for every projection
    bool CDRFOnTheFly = false;
    // Type-6 cache limit in MiB. Negative selects automatic sizing.
    float type6Cache = -1.f;
    // Projector type 6 attenuation conversion: 0 through the whole voxel, 1 to the centre, 2 averaged over the voxel
    int type6AttenuationMode = 2;
    // Projector type 6: narrow the on-the-fly CDRF by the variance that the rotation of the view adds
    bool type6RotationCompensation = true;
    // The model of the collimator response of the on-the-fly CDRF of projector type 6: 0 = Gaussian, 1 = square holes
    uint32_t cdrfModel6 = 0U;
    // How the backprojection of projector type 6 rotates a view back into the image: 0 = exact adjoint of the forward rotation, 1 = fast gather
    uint32_t bpRot6 = 0U;
    float* radiusPerProj = nullptr;
    float CORtoDetectorSurface = 0.f;

    // Sinogram normalization of the list-mode sensitivity image (index-based data) and the lookup tables from the detector pair
    // (det_per_ring^2 elements) and the ring pair (rings^2 elements) to its sinogram bin/plane, sensBins = bins per plane.
    // If sensXY is null, normSens is a full pair table (det_per_ring^2 * rings^2 * nLayers^2 elements, one value for each ordered pair)
    float* normSens;
    uint32_t* sensXY;
    uint32_t* sensZ;
    uint64_t sizeNormSens;
    uint32_t sensBins;
    bool PWLS;
    float PWLSElectronicNoise;
    uint32_t curvatureRefresh;
    uint64_t sizeMaskBP = 0;
    // Projector type 6: number of entries of the per-view geometry arrays (blurPlanesF etc.), 0 = unknown
    int64_t geomViews6 = 0;
};

void copyStruct(inputStruct& options, structForScalars& inputScalars, Weighting& w_vec, RecMethods& MethodList) {
    MethodList.OSEM = options.OSEM;
    MethodList.RAMLA = options.RAMLA;
    MethodList.MRAMLA = options.MRAMLA;
    MethodList.ROSEM = options.ROSEM;
    MethodList.RBI = options.RBI;
    MethodList.DRAMA = options.DRAMA;
    MethodList.COSEM = options.COSEM;
    MethodList.ECOSEM = options.ECOSEM;
    MethodList.ACOSEM = options.ACOSEM;
    MethodList.LSQR = options.LSQR;
    MethodList.CGLS = options.CGLS;
    MethodList.SART = options.SART;
    MethodList.FISTA = options.FISTA;
    MethodList.FISTAL1 = options.FISTAL1;
    if (MethodList.LSQR || MethodList.CGLS)
        MethodList.initAlg = true;

    // Priors
    MethodList.MRP = options.MRP;
    MethodList.Quad = options.quad;
    MethodList.Huber = options.Huber;
    MethodList.L = options.L;
    MethodList.FMH = options.FMH;
    MethodList.WeightedMean = options.weighted_mean;
    MethodList.TV = options.TV;
    MethodList.hyperbolic = options.hyperbolic;
    MethodList.AD = options.AD;
    MethodList.APLS = options.APLS;
    MethodList.TGV = options.TGV;
    MethodList.NLM = options.NLM;
    MethodList.RDP = options.RDP;
    MethodList.GGMRF = options.GGMRF;
    MethodList.ProxTV = options.ProxTV;
    MethodList.ProxTGV = options.TGV;

    // Temporal priors
    MethodList.TemporalSmoothness = options.temporal_smoothness;
    MethodList.TemporalTV = options.temporalTV;

    // MAP/prior-based algorithms
    MethodList.OSLOSEM = options.OSL_OSEM;
    MethodList.BSREM = options.BSREM;
    MethodList.MBSREM = options.MBSREM;
    MethodList.ROSEMMAP = options.ROSEM_MAP;
    MethodList.RBIOSL = options.OSL_RBI;
    MethodList.OSLCOSEM = options.OSL_COSEM;
    MethodList.PKMA = options.PKMA;
    MethodList.SPS = options.SPS;
    MethodList.PDHG = options.PDHG;
    MethodList.PDHGKL = options.PDHGKL;
    MethodList.PDHGL1 = options.PDHGL1;
    MethodList.PDDY = options.PDDY;
    MethodList.POCS = options.POCS;
    MethodList.SAGA = options.SAGA;
    MethodList.BB = options.BB;

    // Whether MAP/prior-based algorithms are used
    MethodList.MAP = options.MAP;

    // Custom prior
    MethodList.CUSTOM = options.custom;

    MethodList.FDK = options.FDK;

    if (DEBUG) {
        mexPrint("Algorithms input");
    }

    // Primal-dual algorithms
    if (MethodList.PDHG || MethodList.PDHGKL || MethodList.PDHGL1 || MethodList.PDDY)
        MethodList.CPType = true;

    inputScalars.PET = options.PET;
    inputScalars.CT = options.CT;
    inputScalars.SPECT = options.SPECT;
    inputScalars.pitch = options.pitch;
    inputScalars.enforcePositivity = options.enforcePositivity;
    inputScalars.multiResolution = options.useMultiResolutionVolumes;
    inputScalars.storeMultiResolution = options.storeMultiResolution;
    inputScalars.nMultiVolumes = options.nMultiVolumes;
    inputScalars.indexBased = options.useIndexBasedReconstruction;

    // The number of x-voxels in the estimated image
    uint32_t* Nx = options.Nx;
    inputScalars.Nx = std::vector<uint32_t>(Nx, Nx + inputScalars.nMultiVolumes + 1);

    // The number of y-voxels in the estimated image
    uint32_t* Ny = options.Ny;
    inputScalars.Ny = std::vector<uint32_t>(Ny, Ny + inputScalars.nMultiVolumes + 1);

    // The number of z-voxels in the estimated image
    uint32_t* Nz = options.Nz;
    inputScalars.Nz = std::vector<uint32_t>(Nz, Nz + inputScalars.nMultiVolumes + 1);

    // The size of x-voxels in the estimated image
    float* dx = options.dx;
    inputScalars.dx = std::vector<float>(dx, dx + inputScalars.nMultiVolumes + 1);

    // The size of y-voxels in the estimated image
    float* dy = options.dy;
    inputScalars.dy = std::vector<float>(dy, dy + inputScalars.nMultiVolumes + 1);

    // The size of z-voxels in the estimated image
    float* dz = options.dz;
    inputScalars.dz = std::vector<float>(dz, dz + inputScalars.nMultiVolumes + 1);

    // The distance from the origin to the corner of the image (x-direction)
    float* bx = options.bx;
    inputScalars.bx = std::vector<float>(bx, bx + inputScalars.nMultiVolumes + 1);

    // The distance from the origin to the corner of the image (y-direction)
    float* by = options.by;
    inputScalars.by = std::vector<float>(by, by + inputScalars.nMultiVolumes + 1);

    // The distance from the origin to the corner of the image (z-direction)
    float* bz = options.bz;
    inputScalars.bz = std::vector<float>(bz, bz + inputScalars.nMultiVolumes + 1);

    // The size of the first dimension in the input sinogram/projection
    inputScalars.nRowsD = options.nRowsD;
    inputScalars.nHeads = options.nHeads;

    inputScalars.verbose = options.verbose;

    if (DEBUG) {
        mexPrint("Step 2");
    }

    // Is TOF data used?
    inputScalars.TOF = options.TOF;

    // Variance of the Gaussian TOF
    inputScalars.sigma_x = options.sigma_x;

    // Centers of the TOF-bins
    inputScalars.TOFCenter = options.TOFCenter;

    // Number of TOF bins
    inputScalars.nBins = options.TOF_bins;

    inputScalars.raw = options.use_raw_data;

    inputScalars.use_psf = options.use_psf;

    // Is the attenuation correction included
    inputScalars.attenuation_correction = options.attenuation_correction;

    // Is the normalization correction included
    inputScalars.normalization_correction = options.normalization_correction;

    inputScalars.Niter = options.Niter;

    inputScalars.subsets = options.subsets;

    inputScalars.epps = options.epps;

    if (DEBUG) {
        mexPrint("Step 3");
    }


    // Same selection as the MATLAB route (computeImplementation23.m): the axial width for axial tubes, otherwise the transaxial one
    inputScalars.tube_width = options.orthAxial ? options.tube_width_z : options.tube_width_xy;

    // Center coordinates of voxels in the X-dimension
    inputScalars.x_center = options.x_center;
    inputScalars.size_center_x = options.xCenterSize;

    // Center coordinates of voxels in the Y-dimension
    inputScalars.y_center = options.y_center;
    inputScalars.size_center_y = options.yCenterSize;

    // Center coordinates of voxels in the Z-dimension
    inputScalars.z_center = options.z_center;
    inputScalars.size_center_z = options.zCenterSize;

    // Randoms corrections
    inputScalars.randoms_correction = options.randoms_correction;

    // The type of projector used (Siddon or orthogonal)
    inputScalars.projector_type = options.projector_type;

    // Keep the ray-local ODRT lookup separate from the type-6 rotation CDRF.
    // Empty lookup tables use a valid one-float device allocation downstream.
    inputScalars.gFilterData = nullptr;
    inputScalars.size_gFilter = 1;
    inputScalars.gFilterNu = inputScalars.gFilterNv = inputScalars.gFilterNd = 0U;
    inputScalars.gFilterDu = inputScalars.gFilterDv = inputScalars.gFilterDd = 1.f;
    inputScalars.gFilterCustom = 0U;
    const bool pureSPECTODRT = inputScalars.SPECT &&
        (inputScalars.projector_type == 2U || inputScalars.projector_type == 12U ||
            inputScalars.projector_type == 21U || inputScalars.projector_type == 22U);
    if (pureSPECTODRT && options.gFilterODRTCustom != 0U) {
        inputScalars.gFilterData = options.gFilterODRT;
        inputScalars.gFilterNu = options.gFilterODRTNu;
        inputScalars.gFilterNv = options.gFilterODRTNv;
        inputScalars.gFilterNd = options.gFilterODRTNd;
        inputScalars.gFilterDu = options.gFilterODRTDu;
        inputScalars.gFilterDv = options.gFilterODRTDv;
        inputScalars.gFilterDd = options.gFilterODRTDd;
        inputScalars.gFilterCustom = 1U;
        inputScalars.size_gFilter = static_cast<size_t>(inputScalars.gFilterNu) *
            static_cast<size_t>(inputScalars.gFilterNv) * static_cast<size_t>(inputScalars.gFilterNd);
    }

    // Number of rays in Siddon
    inputScalars.n_rays = options.n_rays_transaxial;

    // Number of rays in Siddon (axial)
    inputScalars.n_rays3D = options.n_rays_axial;

    // Number of time steps
    inputScalars.Nt = options.Nt;

    // Use 64-bit integer atomic functions if possible
    inputScalars.atomic_64bit = options.use_64bit_atomics;
#ifdef CPU
    // The CPU backend accumulates in float, integer atomics are GPU-only
    inputScalars.atomic_64bit = false;
#endif

    inputScalars.bmin = options.bmin;

    inputScalars.bmax = options.bmax;

    inputScalars.Vmax = options.Vmax;

    inputScalars.V = options.V;
    inputScalars.size_V = options.sizeV;

    inputScalars.gaussian = options.gaussPSF;

    if (inputScalars.verbose >= 3) {
        mexPrint("Copied inputs");
    }

    inputScalars.saveIter = options.save_iter;
    inputScalars.saveNIter = options.saveNiter;
    inputScalars.saveIterationsMiddle = options.nIterSaved;
    size_t Ni = 0ULL;
    if (inputScalars.saveIter)
        Ni = static_cast<size_t>(inputScalars.Niter);
    else if (inputScalars.saveIterationsMiddle > 0)
        Ni = inputScalars.saveIterationsMiddle;
    const size_t outSize = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]) * static_cast<size_t>(inputScalars.Nz[0]);
    const size_t outSize2 = Ni + 1ULL;

    // Output dimensions
    const size_t dim[5] = { static_cast<size_t>(inputScalars.Nx[0]), static_cast<size_t>(inputScalars.Ny[0]), static_cast<size_t>(inputScalars.Nz[0]), static_cast<size_t>(outSize2), static_cast<size_t>(inputScalars.Nt) };

    if (inputScalars.projector_type == 1 || inputScalars.projector_type == 11 || inputScalars.projector_type == 14 || inputScalars.projector_type == 15 || inputScalars.projector_type == 12 || inputScalars.projector_type == 13 || inputScalars.projector_type == 17)
        inputScalars.FPType = 1;
    else if (inputScalars.projector_type == 2 || inputScalars.projector_type == 21 || inputScalars.projector_type == 24 || inputScalars.projector_type == 22 || inputScalars.projector_type == 23)
        inputScalars.FPType = 2;
    else if (inputScalars.projector_type == 3 || inputScalars.projector_type == 31 || inputScalars.projector_type == 34 || inputScalars.projector_type == 32 || inputScalars.projector_type == 33)
        inputScalars.FPType = 3;
    else if (inputScalars.projector_type == 41 || inputScalars.projector_type == 4 || inputScalars.projector_type == 42 || inputScalars.projector_type == 43 || inputScalars.projector_type == 45 || inputScalars.projector_type == 44 || inputScalars.projector_type == 47)
        inputScalars.FPType = 4;
    else if (inputScalars.projector_type == 51 || inputScalars.projector_type == 5 || inputScalars.projector_type == 54 || inputScalars.projector_type == 55 || inputScalars.projector_type == 57)
        inputScalars.FPType = 5;
    else if (inputScalars.projector_type == 6)
        inputScalars.FPType = 6;
    else if (inputScalars.projector_type == 71 || inputScalars.projector_type == 7 || inputScalars.projector_type == 74 || inputScalars.projector_type == 75)
        inputScalars.FPType = 7;

    if (inputScalars.projector_type == 11 || inputScalars.projector_type == 41 || inputScalars.projector_type == 51 || inputScalars.projector_type == 21 || inputScalars.projector_type == 31 || inputScalars.projector_type == 1 || inputScalars.projector_type == 71)
        inputScalars.BPType = 1;
    else if (inputScalars.projector_type == 12 || inputScalars.projector_type == 42 || inputScalars.projector_type == 22 || inputScalars.projector_type == 32 || inputScalars.projector_type == 2)
        inputScalars.BPType = 2;
    else if (inputScalars.projector_type == 13 || inputScalars.projector_type == 43 || inputScalars.projector_type == 23 || inputScalars.projector_type == 33 || inputScalars.projector_type == 3)
        inputScalars.BPType = 3;
    else if (inputScalars.projector_type == 14 || inputScalars.projector_type == 4 || inputScalars.projector_type == 24 || inputScalars.projector_type == 34 || inputScalars.projector_type == 54 || inputScalars.projector_type == 44 || inputScalars.projector_type == 74)
        inputScalars.BPType = 4;
    else if (inputScalars.projector_type == 15 || inputScalars.projector_type == 5 || inputScalars.projector_type == 45 || inputScalars.projector_type == 55 || inputScalars.projector_type == 75)
        inputScalars.BPType = 5;
    else if (inputScalars.projector_type == 6)
        inputScalars.BPType = 6;
    else if (inputScalars.projector_type == 17 || inputScalars.projector_type == 7 || inputScalars.projector_type == 47 || inputScalars.projector_type == 57)
        inputScalars.BPType = 7;

	inputScalars.seed = options.seed;
    inputScalars.det_per_ring = options.det_per_ring;
    inputScalars.rings = options.rings;
    inputScalars.global_factor = options.global_factor;
    inputScalars.flat = options.flat;
    inputScalars.useMAD = options.useMAD;
    inputScalars.useImages = options.useImages;
    inputScalars.useHalf = options.useHalf;
    inputScalars.listmode = options.listmode;
    inputScalars.relaxScaling = options.relaxationScaling;
    inputScalars.computeRelaxation = options.computeRelaxationParameters;
    inputScalars.computeSensImag = options.compute_sensitivity_image;
    inputScalars.CT = options.CT;
    inputScalars.atomic_32bit = options.use_32bit_atomics;
#ifdef CPU
    // The CPU backend accumulates in float, integer atomics are GPU-only
    inputScalars.atomic_32bit = false;
#endif
    inputScalars.scatter = options.additionalCorrection;
    inputScalars.CTAttenuation = options.CTAttenuation;
    inputScalars.largeDim = options.largeDim;
    inputScalars.nChunks = options.nChunks;
    inputScalars.usingLinearizedData = options.usingLinearizedData;
    inputScalars.loadTOF = options.loadTOF;
    inputScalars.randomsTOF = options.randomsTOF;
    inputScalars.storeResidual = options.storeResidual;
    inputScalars.PWLS = options.PWLS;
    inputScalars.PWLSElectronicNoise = options.PWLSElectronicNoise;
    inputScalars.curvatureRefresh = options.curvatureRefresh;
    inputScalars.FISTAAcceleration = options.FISTA_acceleration;
    inputScalars.stochastic = options.stochasticSubsetSelection;
    if (inputScalars.scatter == 1U) {
        inputScalars.size_scat = options.sizeScat;
    }
    if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
        inputScalars.meanFP = options.meanFP;
        inputScalars.meanBP = options.meanBP;
    }
    inputScalars.maskBP = options.useMaskBP;
    inputScalars.maskPriorOnly = options.usePriorMask && !inputScalars.maskBP;
    inputScalars.maskFP = options.useMaskFP;
    inputScalars.offset = options.offsetCorrection;
    inputScalars.offsetSqrt = options.offsetCorrection && options.offsetSqrt;
    if (inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
        inputScalars.orthXY = options.orthTransaxial;
        inputScalars.orthZ = options.orthAxial;
        if (inputScalars.BPType == 3 || inputScalars.FPType == 3)
            inputScalars.cylRadiusProj3 = options.tube_radius;
    }
    if (inputScalars.offset)
        inputScalars.T = options.offsetVal;
    inputScalars.nProjections = options.nProjections;
    inputScalars.subsetType = options.subsetType;
    inputScalars.d_Scale4.resize(inputScalars.nMultiVolumes + 1);
    inputScalars.dSize.resize(inputScalars.nMultiVolumes + 1);
    inputScalars.d_Scale.resize(inputScalars.nMultiVolumes + 1);
    if (inputScalars.FPType == 4 || inputScalars.FPType == 5 || inputScalars.BPType == 4 || inputScalars.BPType == 5) {
        inputScalars.dL = options.dL;
        
        float* dScaleX4 = options.dScaleX4;
        float* dScaleY4 = options.dScaleY4;
        float* dScaleZ4 = options.dScaleZ4;
        float* dSizeX = nullptr, * dSizeY = nullptr, * dScaleX = nullptr, * dScaleY = nullptr, * dScaleZ = nullptr;
        if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
            dSizeX = options.dSizeX;
            dSizeY = options.dSizeY;
            dScaleX = options.dScaleX;
            dScaleY = options.dScaleY;
            dScaleZ = options.dScaleZ;
        }
        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
            inputScalars.d_Scale4[ii].x = dScaleX4[ii];
            inputScalars.d_Scale4[ii].y = dScaleY4[ii];
            inputScalars.d_Scale4[ii].z = dScaleZ4[ii];
            if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
                inputScalars.dSize[ii].x = dSizeX[ii];
                inputScalars.dSize[ii].y = dSizeY[ii];
                inputScalars.d_Scale[ii].x = dScaleX[ii];
                inputScalars.d_Scale[ii].y = dScaleY[ii];
                inputScalars.d_Scale[ii].z = dScaleZ[ii];
                if (ii == 0) {
                    inputScalars.dSizeBP.x = options.dSizeXBP;
                    inputScalars.dSizeBP.y = options.dSizeZBP;
                }
            }
        }
    }
    if (!inputScalars.CT && !inputScalars.SPECT)
        inputScalars.nLayers = options.nLayers;
    inputScalars.Nf = options.Nf;
    inputScalars.useExtendedFOV = options.useEFOV;
    if (inputScalars.useExtendedFOV)
        inputScalars.eFOV = options.eFOV > 1;
    inputScalars.useParallelBeam = options.useParallelBeam;
    inputScalars.useHelical = options.useHelical;
    inputScalars.NxOrig = options.NxOrig;
    inputScalars.NyOrig = options.NyOrig;
    inputScalars.NzOrig = options.NzOrig;
    for (int attenuationAxis = 0; attenuationAxis < 6; ++attenuationAxis) {
        inputScalars.imageAttenuationGridDims[attenuationAxis] = options.imageAttenuationGridDims[attenuationAxis];
        inputScalars.imageAttenuationGridSpacing[attenuationAxis] = options.imageAttenuationGridSpacing[attenuationAxis];
        inputScalars.imageAttenuationGridOrigin[attenuationAxis] = options.imageAttenuationGridOrigin[attenuationAxis];
    }
    inputScalars.NxPrior = options.NxPrior;
    inputScalars.NyPrior = options.NyPrior;
    inputScalars.NzPrior = options.NzPrior;
    inputScalars.TGV2D = options.use2DTGV;
    inputScalars.adaptiveType = options.PDAdaptiveType;
    inputScalars.storeFP = options.storeFP;
    inputScalars.useTotLength = options.useTotLength;
    // largeDim isn't particularly recommended for PET, but this makes sure that the ray is correctly normalized
    if (inputScalars.largeDim)
        inputScalars.useTotLength = true;
    if (inputScalars.CT) {
        inputScalars.nColsD = options.nColsD;
        inputScalars.nRowsD = options.nRowsD;
        if (inputScalars.useHelical)
            inputScalars.helicalRadius = options.helicalRadius;
    }
    else if (inputScalars.SPECT) {
        inputScalars.nColsD = options.nColsD;
        inputScalars.nRowsD = options.nRowsD;

        inputScalars.coneOfResponseStdCoeffA = options.coneOfResponseStdCoeffA;
        inputScalars.coneOfResponseStdCoeffB = options.coneOfResponseStdCoeffB;
        inputScalars.coneOfResponseStdCoeffC = options.coneOfResponseStdCoeffC;
        inputScalars.ellipseCenterX = options.ellipseCenterX;
        inputScalars.ellipseCenterY = options.ellipseCenterY;
        inputScalars.ellipseCenterZ = options.ellipseCenterZ;
        inputScalars.ellipseRadiusX = options.ellipseRadiusX;
        inputScalars.ellipseRadiusY = options.ellipseRadiusY;
        inputScalars.ellipseRadiusZ = options.ellipseRadiusZ;
        inputScalars.ellipsePower = options.ellipsePower;
        // Kernels test for box support with a finite threshold, as isinf() is unreliable under fast-math
        if (!std::isfinite(inputScalars.ellipsePower))
            inputScalars.ellipsePower = std::numeric_limits<float>::max();
    } else if (inputScalars.SPECT && inputScalars.projector_type == 6) {
        inputScalars.nColsD = options.nColsD;
        inputScalars.nRowsD = options.nRowsD;
        inputScalars.ellipseCenterX = options.ellipseCenterX;
        inputScalars.ellipseCenterY = options.ellipseCenterY;
        inputScalars.ellipseCenterZ = options.ellipseCenterZ;
        inputScalars.ellipseRadiusX = options.ellipseRadiusX;
        inputScalars.ellipseRadiusY = options.ellipseRadiusY;
        inputScalars.ellipseRadiusZ = options.ellipseRadiusZ;
        inputScalars.ellipsePower = std::isfinite(options.ellipsePower) ? options.ellipsePower : std::numeric_limits<float>::max();


        inputScalars.nHeads = options.nHeads;
        if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
            inputScalars.coneOfResponseStdCoeffA = options.coneOfResponseStdCoeffA;
            inputScalars.coneOfResponseStdCoeffB = options.coneOfResponseStdCoeffB;
            inputScalars.coneOfResponseStdCoeffC = options.coneOfResponseStdCoeffC;
            inputScalars.ellipseCenterX = options.ellipseCenterX;
            inputScalars.ellipseCenterY = options.ellipseCenterY;
            inputScalars.ellipseCenterZ = options.ellipseCenterZ;
            inputScalars.ellipseRadiusX = options.ellipseRadiusX;
            inputScalars.ellipseRadiusY = options.ellipseRadiusY;
            inputScalars.ellipseRadiusZ = options.ellipseRadiusZ;
            inputScalars.ellipsePower = options.ellipsePower;
            // Kernels test for box support with a finite threshold, as isinf() is unreliable under fast-math
            if (!std::isfinite(inputScalars.ellipsePower))
                inputScalars.ellipsePower = std::numeric_limits<float>::max();
        }

    } else {
        inputScalars.nColsD = options.Nang;
        inputScalars.nRowsD = options.Ndist;
    }
    if (inputScalars.use_psf) {
        inputScalars.g_dim_x = options.g_dim_x;
        inputScalars.g_dim_y = options.g_dim_y;
        inputScalars.g_dim_z = options.g_dim_z;
        inputScalars.deconvolution = options.deblurring;
    }
    if (inputScalars.use_psf && inputScalars.deconvolution) {
        inputScalars.deblur_iterations = options.deblur_iterations;
    }
    // Optional user-defined local/work-group (block) size. Negative values keep the built-in defaults.
    inputScalars.localSize[0] = options.localSizeX;
    inputScalars.localSize[1] = options.localSizeY;
    inputScalars.localSize[2] = options.localSizeZ;
    // Optional: compute the spatial prior only every regEveryIter-th (sub)iteration (1 = every time).
    inputScalars.regEveryIter = options.regEveryIter;
    // Optimize PDHG/PKMA/MBSREM/BSREM in specific cases; set to false to explicitly disable fastPDHG
    // (mirrors mfunctions.h:178-179). Only specific configurations are supported, see checkFastPDHG
    // in functions.hpp.
    inputScalars.fastPDHG = options.fastPDHG;

    inputScalars.Nxy = inputScalars.Nx[0] * inputScalars.Ny[0];
    inputScalars.im_dim[0] = static_cast<int64_t>(inputScalars.Nxy) * static_cast<int64_t>(inputScalars.Nz[0]);
    if (inputScalars.multiResolution) {
        for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++)
            inputScalars.im_dim.emplace_back(static_cast<int64_t>(inputScalars.Nx[ii]) * static_cast<int64_t>(inputScalars.Ny[ii]) * static_cast<int64_t>(inputScalars.Nz[ii]));
    }
	
    Ni = 1;
    // Number of voxels
    if (inputScalars.saveIter)
        Ni = inputScalars.Niter + 1U;
    // Load the necessary variables if the corresponding reconstruction method is used
    int yy = 0;

    // Load regularization parameter
    w_vec.beta = options.beta;
    w_vec.betaReg = w_vec.beta;
	
    // Load temporal regularization parameter
    w_vec.beta_temporal = options.beta_temporal;

    // Masks
    if (inputScalars.maskFP) {
        w_vec.maskFP = options.maskFP;
        inputScalars.maskFPZ = options.maskFPZ;
    }
    if (inputScalars.normalization_correction) {
        // Derive normZ from the actual element count so a per-projection normalization supplied
        // as a plain vector (normZ left at its nHeads-colliding default) is not misread as
        // detector-head indexed. inputScalars.size_norm isn't set yet at this point in the Python
        // path (omega_maincpp.cpp sets it from options.sizeNorm after copyStruct returns), so the
        // raw options.sizeNorm field is used instead; nRowsD/nColsD/SPECT are already copied above.
        if (inputScalars.SPECT && options.sizeNorm > 1 && inputScalars.nRowsD * inputScalars.nColsD > 0)
            inputScalars.normZ = static_cast<uint32_t>(options.sizeNorm / (static_cast<uint64_t>(inputScalars.nRowsD) * inputScalars.nColsD));
        else
            inputScalars.normZ = options.normZ;
    }
    if (inputScalars.maskBP) {
        w_vec.maskBP = options.maskBP;
        inputScalars.maskBPZ = options.maskBPZ;
    }
    else if (inputScalars.maskPriorOnly)
        inputScalars.maskBPZ = options.maskBPZ;
    inputScalars.size_maskBP = options.sizeMaskBP;
    if (inputScalars.eFOV && inputScalars.useExtendedFOV && !inputScalars.multiResolution)
        w_vec.eFOVIndices = options.eFOVIndices;
    if (inputScalars.useExtendedFOV && !inputScalars.multiResolution)
        w_vec.maskPrior = options.maskPrior;
    else if (inputScalars.maskBP || inputScalars.maskPriorOnly)
        w_vec.maskPrior = options.maskBP;
    inputScalars.priorMask = inputScalars.maskBP || inputScalars.maskPriorOnly || (inputScalars.useExtendedFOV && !inputScalars.multiResolution);
    // CT-related variables such as number of projection images
    w_vec.nProjections = options.nProjections;
    if (inputScalars.CT) {
        w_vec.dPitchX = options.dPitchX;
        w_vec.dPitchY = options.dPitchY;
    } else if (inputScalars.SPECT) {
		w_vec.dPitchX = options.dPitchX;
		w_vec.dPitchY = options.dPitchY;
		if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
			w_vec.rayShiftsDetector = options.rayShiftsDetector;
			w_vec.rayShiftsSource = options.rayShiftsSource;
			w_vec.detectorVector = options.detectorVector;
			w_vec.detectorVectorSize = static_cast<size_t>(options.sizeDetectorVector);
		} else if (inputScalars.FPType == 6 || inputScalars.BPType == 6) {
			// The projector type 6 applies the detector-head normalization on the host (see type6Weights)
			w_vec.detectorVector = options.detectorVector;
		}
    } else {
        w_vec.dPitchX = options.cr_p; // Detector pitch
        w_vec.dPitchY = options.cr_pz;
    }
    if (inputScalars.SPECT && inputScalars.listmode > 0 && options.sizeSensitivityViewWeights > 0) {
        inputScalars.sensitivityViewWeights.assign(
            options.sensitivityViewWeights,
            options.sensitivityViewWeights + options.sizeSensitivityViewWeights);
    }
    if (inputScalars.FPType == 4 || inputScalars.BPType == 4)
        w_vec.kerroin4 = options.kerroin4;

#ifdef AF
    if (inputScalars.projector_type == 6U) {
        inputScalars.CDRFOnTheFly = options.CDRFOnTheFly;
        inputScalars.cdrfModel6 = options.cdrfModel6;
        inputScalars.bpRot6 = options.bpRot6;
        inputScalars.type6Cache = options.type6Cache;
        inputScalars.type6AttenuationMode = options.type6AttenuationMode;
        inputScalars.type6RotationCompensation = options.type6RotationCompensation;
        w_vec.angles = options.angles;
        w_vec.swivelAngles = options.swivelAngles;
        w_vec.distInt = options.blurPlanes;
        w_vec.distInt2 = options.blurPlanes2;
        w_vec.distFloat = options.blurPlanesF;
        w_vec.distFloat2 = options.blurPlanes2F;
        w_vec.radiusPerProj = options.radiusPerProj;
        w_vec.CORtoDetectorSurface = options.CORtoDetectorSurface;
        if (options.geomViews6 > 0)
            w_vec.geomViews6 = options.geomViews6;
        inputScalars.maxPanelShift6 = 0.f;
        if (w_vec.distFloat2 != nullptr) {
            for (int64_t pp = 0; pp < (w_vec.geomViews6 > 0 ? w_vec.geomViews6 : inputScalars.nProjections); pp++)
                inputScalars.maxPanelShift6 = (std::max)(inputScalars.maxPanelShift6, std::abs(w_vec.distFloat2[pp]) * inputScalars.dx[0]);
        }
        if (options.CDRFCoeffs6 != nullptr) {
            for (int cc = 0; cc < 5; cc++)
                inputScalars.CDRFCoeffs6[cc] = options.CDRFCoeffs6[cc];
        }
        // The axial padding of the rotated grids depends on the geometry above and on the CDRF coefficients
        computePadZType6(inputScalars, w_vec.distFloat, w_vec.geomViews6);
        // The precomputed filter bank is not used, or even computed, when the CDRF is computed on-the-fly
        if (!inputScalars.CDRFOnTheFly) {
            const uint64_t* ind = options.gFSize;
            if (DEBUG) {
                mexPrintBase("indX = %d\n", ind[0]);
                mexPrintBase("indY = %d\n", ind[1]);
                mexEval();
            }
            w_vec.gFilter = af::array(ind[0], ind[1], ind[2], options.gFilter);
        }
        if (DEBUG) {
            mexPrintBase("w_vec.gFilter.dims(0) = %d\n", w_vec.gFilter.dims(0));
            mexPrintBase("w_vec.gFilter.dims(1) = %d\n", w_vec.gFilter.dims(1));
            mexPrintBase("w_vec.gFilter.dims(2) = %d\n", w_vec.gFilter.dims(2));
            mexPrintBase("w_vec.distInt[0] = %d\n", w_vec.distInt[0]);
            mexEval();
        }
        if (DEBUG) {
            mexPrint("SPECT vars loaded");
        }
    }
#endif

    // True value means the preconditioner is included
    // precondTypeIm[0] = Diagonal normalization preconditioner (division with the sensitivity image 1 / (A^T1), A is the system matrix)
    // precondTypeIm[1] = EM preconditioner (f / (A^T1), where f is the current estimate)
    // precondTypeIm[2] = IEM preconditioner (max(n, fhat, f)/ (A^T1), where fhat is an estimate of the final image and n is a small positive number)
    // precondTypeIm[3] = Momentum-like preconditioner (basically a step size inclusion)
    // precondTypeIm[4] = Gradient-based preconditioner (Uses the normalized divergence (sum of the gradient) of the current estimate)
    // precondTypeIm[5] = Filtering-based preconditioner
    // precondTYpeIm[6] = Curvature-based preconditioner
    // The first three are mutually exclusive, but otherwise they can be mixed and matched
    const bool* precondIm = options.precondTypeImage;
    w_vec.precondTypeIm.assign(precondIm, precondIm + w_vec.precondTypeIm.size());
    const bool* precondMe = options.precondTypeMeas;
    w_vec.precondTypeMeas.assign(precondMe, precondMe + w_vec.precondTypeMeas.size());
    w_vec.filteringOrig = w_vec.precondTypeMeas[1];
    // precondTypeMeas[0] = Diagonal normalization preconditioner (1 / (A1))
    // precondTypeMeas[1] = Filtering-based preconditioner
#ifdef AF
    if (w_vec.precondTypeIm[2]) {
        if (DEBUG) {
            mexPrintBase("w_vec.precondTypeIm[2] = %u\n", w_vec.precondTypeIm[2]);
            mexEval();
        }
        w_vec.preRef.resize(inputScalars.nMultiVolumes + 1);
        const float* ref = options.referenceImage;
        w_vec.preRef[0] = af::array(inputScalars.im_dim[0], ref);
        if (inputScalars.multiResolution) {
            for (int kk = 1; kk <= inputScalars.nMultiVolumes; kk++) {
                size_t dimApu = inputScalars.im_dim[kk - 1];
                w_vec.preRef[kk] = af::array(inputScalars.im_dim[kk], &ref[dimApu]);
            }
        }
        if (DEBUG) {
            mexPrint("Precond im [2] loaded");
        }
    }

    if (w_vec.precondTypeIm[4]) {
        if (DEBUG) {
            mexPrintBase("w_vec.precondTypeIm[4] = %u\n", w_vec.precondTypeIm[4]);
            mexEval();
        }
        w_vec.gradV1 = options.gradV1;
        w_vec.gradV2 = options.gradV2;
        w_vec.gradInitIter = options.gradInitIter;
        w_vec.gradFinalIter = options.gradLastIter;
        w_vec.gradF.resize(inputScalars.nMultiVolumes + 1);
        if (DEBUG) {
            mexPrint("Precond im [4] loaded");
        }
    }

    if (w_vec.precondTypeIm[5]) {
        if (DEBUG) {
            mexPrintBase("w_vec.precondTypeIm[5] = %u\n", w_vec.precondTypeIm[5]);
            mexEval();
        }
        w_vec.filterIm = af::array(inputScalars.Nf, inputScalars.Nf, options.filterIm);
        w_vec.filterIter = options.filteringIterations;
        if (DEBUG) {
            mexPrint("Precond im [5] loaded");
        }
    }

    if (w_vec.precondTypeMeas[1]) {
        if (DEBUG) {
            mexPrintBase("w_vec.precondTypeMeas[1] = %u\n", w_vec.precondTypeMeas[1]);
            mexEval();
        }
        if (FINVERSE)
            w_vec.filter = af::array(inputScalars.Nf, options.filter);
        else
            if (inputScalars.subsetType == 5)
                w_vec.filter = af::array(inputScalars.nColsD, options.filter2);
            else
                w_vec.filter = af::array(inputScalars.nRowsD, options.filter2);
        w_vec.Ffilter = af::array(inputScalars.Nf, options.Ffilter);
        w_vec.filterIter = options.filteringIterations;
        if (DEBUG) {
            mexPrint("Precond meas [1] loaded");
        }
    }

    // The complete sensitivity image is computed
    // For list-mode data the Poisson gradient is BP(1/ybar) - D, so these algorithms always need the sensitivity image D
    if (MethodList.RBI || MethodList.RBIOSL || MethodList.COSEM || MethodList.ACOSEM || MethodList.ECOSEM || MethodList.OSLCOSEM > 0 || (w_vec.precondTypeIm[0]
        || w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2])
        || (inputScalars.listmode > 0 && (MethodList.RAMLA || MethodList.MRAMLA || MethodList.BSREM || MethodList.MBSREM || MethodList.PKMA || MethodList.SPS || MethodList.SAGA || MethodList.DRAMA)))
        w_vec.computeD = true;

    if (w_vec.precondTypeMeas[0] || MethodList.SART || MethodList.POCS)
        w_vec.computeM = true;
#endif

    if (MethodList.TemporalTV)
		w_vec.TemporalTVsmoothing = options.temporalTVsmoothing;

    // Load TV related input data
    if (MethodList.TV && MethodList.MAP) {
        // Is anatomical reference image used
        w_vec.data.TV_use_anatomical = options.TV_use_anatomical;
        // Tau-value
        w_vec.data.tau = options.tau;
        // "Smoothing" parameter, prevents zero values in the square root
        w_vec.data.TVsmoothing = options.TVsmoothing;
        // The type of TV prior used
        w_vec.data.TVtype = options.TVtype;
        // If anatomical prior is used, load the necessary coefficients
#ifdef AF
        if (w_vec.data.TV_use_anatomical) {
            if (w_vec.data.TVtype == 1) {
                w_vec.data.refIm = af::array(inputScalars.im_dim[0] * 9, options.s, afHost);
            }
            else {
                w_vec.data.refIm = af::array(inputScalars.im_dim[0], options.TV_ref, afHost);
            }
            w_vec.data.T = options.T;
            w_vec.data.C = options.C;
        }
#endif
        if (w_vec.data.TVtype == 4 || w_vec.data.TVtype == 6)
            w_vec.data.SATVPhi = options.SATVPhi;
        if (DEBUG) {
            mexPrintBase("w_vec.data.TVtype = %u\n", w_vec.data.TVtype);
            mexPrintBase("w_vec.data.SATVPhi = %f\n", w_vec.data.SATVPhi);
            mexEval();
        }
    }
    // General variables for neighborhood-based methods
    if ((MethodList.L || MethodList.FMH || MethodList.WeightedMean || MethodList.Quad || MethodList.Huber || MethodList.MRP || MethodList.NLM || MethodList.hyperbolic || MethodList.RDP
        || MethodList.GGMRF) && MethodList.MAP) {
        // Neighborhood size
        w_vec.Ndx = options.Ndx;
        w_vec.Ndy = options.Ndy;
        w_vec.Ndz = options.Ndz;
        // Is normalization used in MRP, FMH, L, weighted mean or AD
        w_vec.med_no_norm = options.med_no_norm;
        w_vec.dimmu = (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1);
        if (DEBUG) {
            mexPrint("Neighborhood loaded");
        }
    }
#ifdef AF
    if ((MethodList.L || MethodList.FMH) && MethodList.MAP) {
        // Index values for the neighborhood
        w_vec.tr_offsets = af::array(inputScalars.im_dim[0], w_vec.dimmu, options.tr_offsets, afHost);
    }
#endif
    if (MethodList.FMH || MethodList.Quad || MethodList.Huber)
        w_vec.inffi = options.inffi;
    // Weights for the quadratic prior
#ifdef AF
    if (MethodList.Quad && MethodList.MAP) {
        w_vec.weights_quad = af::array(w_vec.dimmu - 1, options.weights_quad, afHost);
        int pituus = (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1);
        af::array weight = w_vec.weights_quad * -1.f;
        af::array w_quad = af::constant(0.f, pituus);
        w_quad(af::seq(0, pituus / 2 - 1)) = weight(af::seq(0, pituus / 2 - 1));
        w_quad(af::seq(pituus / 2 + 1, af::end)) = weight(af::seq(pituus / 2, af::end));
        w_quad(pituus / 2) = af::abs(af::sum(weight));
        w_vec.weights_quad = af::moddims(w_quad, w_vec.Ndx * 2U + 1, w_vec.Ndy * 2U + 1, w_vec.Ndz * 2U + 1);
        if (DEBUG) {
            mexPrint("Quad loaded");
        }
    }
    if (MethodList.hyperbolic && MethodList.MAP) {
        w_vec.weights = options.weights_quad;;
        w_vec.data.SATVPhi = options.hyperbolicDelta;
    }
#endif
    if (MethodList.RDP && MethodList.MAP) {
        w_vec.RDP_gamma = options.RDP_gamma;
        w_vec.RDPLargeNeighbor = options.RDPIncludeCorners;
        w_vec.RDP_anatomical = options.RDP_use_anatomical;
        if (w_vec.RDP_anatomical)
            w_vec.RDP_ref = options.RDP_ref;
        if (w_vec.RDPLargeNeighbor)
            w_vec.weights = options.weights_quad;
        if (DEBUG) {
            mexPrint("RDP loaded");
        }
    }
    if (MethodList.GGMRF) {
        w_vec.GGMRF_p = options.GGMRF_p;
        w_vec.GGMRF_q = options.GGMRF_q;
        w_vec.GGMRF_c = options.GGMRF_c;
        w_vec.GGMRF_pqc = (w_vec.GGMRF_p - w_vec.GGMRF_q) / std::pow(w_vec.GGMRF_c, w_vec.GGMRF_p - w_vec.GGMRF_q);
        w_vec.weights = options.weights_quad;
        if (DEBUG) {
            mexPrint("GGMRF loaded");
        }
    }
#ifdef AF
    if (MethodList.Huber && MethodList.MAP) {
        w_vec.weights_huber = af::array(w_vec.dimmu - 1, options.weights_huber, afHost);
        int pituus = (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1);
        af::array weight = w_vec.weights_huber * -1.f;
        af::array w_quad = af::constant(0.f, pituus);
        w_quad(af::seq(0, pituus / 2 - 1)) = weight(af::seq(0, pituus / 2 - 1));
        w_quad(af::seq(pituus / 2 + 1, af::end)) = weight(af::seq(pituus / 2, af::end));
        w_quad(pituus / 2) = af::abs(af::sum(weight));
        w_vec.weights_huber = af::moddims(w_quad, w_vec.Ndx * 2U + 1, w_vec.Ndy * 2U + 1, w_vec.Ndz * 2U + 1);
        w_vec.huber_delta = options.huber_delta;
        if (DEBUG) {
            mexPrint("Huber loaded");
        }
    }
    if (MethodList.L && MethodList.MAP)
        w_vec.a_L = af::array(w_vec.dimmu, options.a_L, afHost);
    if (MethodList.FMH && MethodList.MAP) {
        if (inputScalars.Nz[0] == 1 || w_vec.Ndz == 0)
            w_vec.fmh_weights = af::array(w_vec.Ndx * 2 + 1, 4, options.fmh_weights, afHost);
        else
            w_vec.fmh_weights = af::array((std::max)(w_vec.Ndz * 2 + 1, w_vec.Ndx * 2 + 1), 13, options.fmh_weights, afHost);
        w_vec.alku_fmh = options.inffi;
    }
    if (MethodList.WeightedMean && MethodList.MAP) {
        w_vec.weighted_weights = af::moddims(af::array(w_vec.dimmu, options.weighted_weights, afHost), w_vec.Ndx * 2U + 1U, w_vec.Ndy * 2U + 1U, w_vec.Ndz * 2U + 1U);
        // Type of mean used (arithmetic, harmonic or geometric)
        w_vec.mean_type = options.mean_type;
        // Sum of the weights
        w_vec.w_sum = options.w_sum;
        if (DEBUG) {
            mexPrint("WMean loaded");
        }
    }
    if (MethodList.AD && MethodList.MAP) {
        // Time-step value
        w_vec.TimeStepAD = options.TimeStepAD;
        // Conductance (edge value)
        w_vec.KAD = options.KAD;
        // Number of AD iterations
        w_vec.NiterAD = options.NiterAD;
        // Flux type
        uint32_t Flux = options.FluxType;
        // Diffusion type
        uint32_t Diffusion = options.DiffusionType;
        if (Flux == 2U)
            w_vec.FluxType = AF_FLUX_QUADRATIC;
        else
            w_vec.FluxType = AF_FLUX_EXPONENTIAL;
        if (Diffusion == 2U)
            w_vec.DiffusionType = AF_DIFFUSION_MCDE;
        else
            w_vec.DiffusionType = AF_DIFFUSION_GRAD;
        if (!MethodList.L && !MethodList.FMH && !MethodList.WeightedMean && !MethodList.Quad && !MethodList.MRP)
            w_vec.med_no_norm = options.med_no_norm;
    }
    // Asymmetric parallel level sets
    if (MethodList.APLS && MethodList.MAP) {
        // Eta value
        w_vec.data.eta = options.eta;
        // Tau-value
        if (!MethodList.TV)
            w_vec.data.tau = options.tau;
        // Smoothing value
        w_vec.data.TVsmoothing = options.APLSsmoothing;
        // Anatomical reference image
        w_vec.data.refIm = af::array(inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0], options.APLS_ref_image, afHost);
        w_vec.data.TV_use_anatomical = true;
        w_vec.data.TVtype = 5;
    }
#endif
    if (MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS) {
        // Upper bound
        w_vec.U = options.U;
    }
    if (DEBUG && (MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.RAMLA || MethodList.BSREM || MethodList.ROSEM || MethodList.ROSEMMAP || MethodList.PKMA)) {
        mexPrintBase("w_vec.lambda[0][0] = %f\n", w_vec.lambda[0][0]);
        mexEval();
    }
    if (w_vec.precondTypeIm[3])
        w_vec.alphaPrecond = options.alphaPrecond;
    // Power factor for ACOSEM
    if (MethodList.ACOSEM || MethodList.OSLCOSEM == 1) {
        w_vec.h_ACOSEM = options.h_ACOSEM;
        w_vec.h_ACOSEM_2 = 1.f / w_vec.h_ACOSEM;
    }
    if (MethodList.NLM && MethodList.MAP) {
        w_vec.NLM_anatomical = options.NLM_use_anatomical;
        w_vec.NLTV = options.NLTV;
        w_vec.NLRD = options.NLRD;
        w_vec.NLM_MRP = options.NLM_MRP;
        w_vec.NLLange = options.NLLange;
        w_vec.NLGGMRF = options.NLGGMRF;
        w_vec.NLGM = options.NLGM;
        w_vec.NLAdaptive = options.NLAdaptive;
        w_vec.NLMaxWeight = options.NLMaxWeight;
        if (w_vec.NLRD)
            w_vec.RDP_gamma = options.RDP_gamma;
        else if (w_vec.NLLange)
            w_vec.RDP_gamma = options.SATVPhi;
        else if (w_vec.NLGM)
            w_vec.RDP_gamma = options.GM_delta;
        else if (w_vec.NLGGMRF) {
            w_vec.GGMRF_p = options.GGMRF_p;
            w_vec.GGMRF_q = options.GGMRF_q;
            w_vec.GGMRF_c = options.GGMRF_c;
            w_vec.RDP_gamma = (w_vec.GGMRF_p - w_vec.GGMRF_q) / std::pow(w_vec.GGMRF_c, w_vec.GGMRF_p - w_vec.GGMRF_q);
        }
        if (w_vec.NLM_anatomical)
            w_vec.NLM_ref = options.NLM_ref;
        if (w_vec.NLAdaptive)
            w_vec.NLAdaptiveConstant = options.NLAdaptiveConstant;
        w_vec.h2 = options.NLMsigma;
        w_vec.h2 = w_vec.h2 * w_vec.h2;
        w_vec.Nlx = options.Nlx;
        w_vec.Nly = options.Nly;
        w_vec.Nlz = options.Nlz;
#ifdef AF
        w_vec.gaussianNLM = af::array((2 * w_vec.Nlx + 1) * (2 * w_vec.Nly + 1) * (2 * w_vec.Nlz + 1), options.gaussianNLM, afHost);
#endif
        if (DEBUG) {
            mexPrint("NLM loaded");
        }
    }
    if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1) {
        w_vec.powerIterations = options.powerIterations;
        if (DEBUG) {
            mexPrint("PIter loaded");
        }
    }

    w_vec.tauCP.resize(inputScalars.Nt);
    w_vec.tauCP2.resize(inputScalars.Nt);
    w_vec.LCP.resize(inputScalars.Nt);
    w_vec.LCP2.resize(inputScalars.Nt);
    w_vec.alphaCP.resize(inputScalars.Nt);
    w_vec.sigmaCP.resize(inputScalars.Nt);
    w_vec.sigma2CP.resize(inputScalars.Nt);
    w_vec.thetaCP.resize(inputScalars.Nt);
    w_vec.lambda.resize(inputScalars.Nt);
    w_vec.lambdaFiltered.resize(inputScalars.Nt);
    w_vec.alphaM.resize(inputScalars.Nt);
    
    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) { // Currently same values are used for each timestep
        w_vec.tauCP[timestep].resize(inputScalars.nMultiVolumes + 1);
        w_vec.tauCP2[timestep].resize(inputScalars.nMultiVolumes + 1);
        w_vec.sigmaCP[timestep].resize(inputScalars.nMultiVolumes + 1);
        w_vec.sigma2CP[timestep].resize(inputScalars.nMultiVolumes + 1);
        w_vec.thetaCP[timestep].resize(inputScalars.subsets * inputScalars.Niter);
        w_vec.lambda[timestep].resize(inputScalars.Niter);
        w_vec.lambdaFiltered[timestep].resize(inputScalars.Niter);
        w_vec.alphaM[timestep].resize(inputScalars.subsets * inputScalars.Niter);

        if (MethodList.DRAMA) {
            w_vec.lambda[timestep].resize(inputScalars.Niter * inputScalars.subsets);
            w_vec.lambda[timestep].assign(options.lam_drama, options.lam_drama + w_vec.lambda[timestep].size());
        }

        if (MethodList.PKMA || MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.RAMLA || MethodList.BSREM || MethodList.ROSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS || MethodList.SAGA) {
            w_vec.lambda[timestep].assign(options.lambdaN, options.lambdaN + w_vec.lambda[timestep].size());
        }

        if ((w_vec.precondTypeIm[5] || w_vec.precondTypeMeas[1]) && (MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.RAMLA || MethodList.BSREM || MethodList.ROSEM || MethodList.ROSEMMAP || MethodList.PKMA || MethodList.SAGA)) {
            w_vec.lambdaFiltered[timestep] = w_vec.lambda[timestep];
            w_vec.lambda[timestep].assign(options.lambdaFiltered, options.lambdaFiltered + w_vec.lambda[timestep].size());
        }

        if (MethodList.PKMA) {
            w_vec.alphaM[timestep].assign(options.alpha_PKMA, options.alpha_PKMA + w_vec.alphaM[timestep].size());
        }

        if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1 || MethodList.ProxTGV || MethodList.ProxTV) {
            if (inputScalars.adaptiveType >= 1) {
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                    if (inputScalars.adaptiveType == 1)
                        w_vec.alphaCP[timestep].emplace_back(1.f);
                    else if (inputScalars.adaptiveType == 2)
                        w_vec.alphaCP[timestep].emplace_back(.95f);
                }
            }

            w_vec.sigmaCP[timestep].assign(options.sigmaCP, options.sigmaCP + w_vec.sigmaCP[timestep].size());
            w_vec.sigma2CP[timestep].assign(options.sigma2CP, options.sigma2CP + w_vec.sigma2CP[timestep].size());
            if (w_vec.precondTypeMeas[1]) {
                w_vec.tauCP[timestep].assign(options.tauCPFilt, options.tauCPFilt + w_vec.tauCP[timestep].size());
                w_vec.tauCP2[timestep].assign(options.tauCP, options.tauCP + w_vec.tauCP[timestep].size());
            } else {
                w_vec.tauCP[timestep].assign(options.tauCP, options.tauCP + w_vec.tauCP[timestep].size());
                // Step size after the image-based filtering (precondTypeIm[5]); replaced by the power method when tauCP is computed
                w_vec.tauCP2[timestep].assign(options.tauCP, options.tauCP + w_vec.tauCP[timestep].size());
            }
            w_vec.thetaCP[timestep].assign(options.thetaCP, options.thetaCP + w_vec.thetaCP[timestep].size());
        }
    }

    if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1 || MethodList.ProxTGV || MethodList.ProxTV) {
        w_vec.betaReg = options.beta;
        w_vec.alpha0CPTGV = options.alpha0TGV;
        w_vec.alpha1CPTGV = options.alpha1TGV;
        w_vec.UseL2Ball = options.useL2Ball;
        inputScalars.FISTAType = options.FISTAType;
        if (DEBUG) {
            mexPrint("CPType loaded");
            mexPrintBase("w_vec.sigma2CP = %d\n", w_vec.sigma2CP[0][0]);
            mexPrintBase("w_vec.sigmaCP = %d\n", w_vec.sigmaCP[0][0]);
            mexPrintBase("w_vec.alpha1CPTGV = %d\n", w_vec.alpha1CPTGV);
            mexPrintBase("w_vec.alpha0CPTGV = %d\n", w_vec.alpha0CPTGV);
            mexPrintBase("options.sigma2CP = %d\n", options.sigma2CP[0]);
            mexPrintBase("options.sigmaCP = %d\n", options.sigmaCP[0]);
            mexPrintBase("options.thetaCP = %d\n", options.thetaCP[0]);
            mexPrintBase("options.tauCP = %d\n", options.tauCP[0]);
        }
    }
    inputScalars.useFDKWeights = options.useFDKWeights;
    inputScalars.useLayeredBP = options.useLayeredBP;
    inputScalars.useLayeredFP = options.useLayeredFP;
    inputScalars.NVOXELSFP = options.NVOXELSFP;
    inputScalars.NVOXELS5 = options.NVOXELS5;
    if (MethodList.FDK && inputScalars.CT && inputScalars.useFDKWeights) {
        w_vec.angles = options.angles;
        inputScalars.DSC = options.sourceToCRot;
    }
    w_vec.derivType = options.derivativeType;
    if (DEBUG) {
        mexPrintBase("options.useFDKWeights = %d\n", options.useFDKWeights);
        mexPrintBase("options.compute_sensitivity_image = %d\n", options.compute_sensitivity_image);
        mexPrintBase("options.OSEM = %d\n", options.OSEM);
        mexEval();
    }
    if (MethodList.POCS) {
        w_vec.ng = options.POCS_NgradIter;
        w_vec.alphaPOCS = options.POCS_alpha;
        w_vec.rMaxPOCS = options.POCS_rMax;
        w_vec.POCSalphaRed = options.POCS_alphaRed;
        w_vec.POCSepps = options.POCSepps;
    }
}

// Transfers the device data to host
// Transfer the ArrayFire arrays from the device to the host pointers
void device_to_host(const RecMethods& MethodList, AF_im_vectors& vec, float* output, float* FPoutput, const scalarStruct& inputScalars,
    std::vector<std::vector<std::vector<float>>>& FPEstimates) {
    // The forward projections are copied once, frame-major: timestep, iteration, subset
    if (inputScalars.storeFP) {
        size_t dim = 0ULL;
        for (uint32_t tt = 0; tt < inputScalars.Nt; tt++) {
            for (uint32_t kk = 0; kk < inputScalars.Niter; kk++) {
                for (uint32_t jj = 0; jj < inputScalars.subsets; jj++) {
                    const std::vector<float>& fpEst = FPEstimates[kk][jj + tt * inputScalars.subsets];
                    std::copy(fpEst.begin(), fpEst.end(), FPoutput + dim);
                    dim += fpEst.size();
                }
            }
        }
        if (DEBUG) {
            mexPrintBase("dim = %d\n", dim);
            mexEval();
        }
    }
    for (int timestep = 0; timestep < inputScalars.Nt; timestep++) {
        // Transfer data back to host
        if (inputScalars.storeMultiResolution && inputScalars.nMultiVolumes > 0) {
            size_t volumeOffset = 0ULL;
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                if (DEBUG) {
                    mexPrintBase("inputScalars.Nx[ii] = %d\n", inputScalars.Nx[ii]);
                    mexPrintBase("inputScalars.Ny[ii] = %d\n", inputScalars.Ny[ii]);
                    mexPrintBase("inputScalars.Nz[ii] = %d\n", inputScalars.Nz[ii]);
                    mexEval();
                }
                if (inputScalars.saveIter || inputScalars.saveIterationsMiddle > 0) {
                }
                else {
                    const size_t outputOffset = volumeOffset + static_cast<size_t>(timestep) * inputScalars.im_dim[ii];
                    if (MethodList.FDK)
                        vec.rhs_os[timestep][ii].host(&output[outputOffset]);
                    else
                        vec.im_os[timestep][ii].host(&output[outputOffset]);
                    if (inputScalars.verbose >= 3)
                        mexPrint("Data transfered to host");
                }
                volumeOffset += static_cast<size_t>(inputScalars.Nt) * inputScalars.im_dim[ii];
            }
        }
        else {
            if (inputScalars.saveIter || inputScalars.saveIterationsMiddle > 0) {
            }
            else {
                const size_t outputOffset = static_cast<size_t>(timestep) * inputScalars.im_dim[0];
                if (MethodList.FDK && inputScalars.largeDim) {
                }
                else if (MethodList.FDK && !inputScalars.largeDim) {
                    vec.rhs_os[timestep][0].host(&output[outputOffset]);
                }
                else
                    vec.im_os[timestep][0].host(&output[outputOffset]);
                if (inputScalars.verbose >= 3)
                    mexPrint("Data transfered to host");
            }
        }
        af::sync();
    }
}

#ifndef OMEGA_VERSION_MAJOR
#define OMEGA_VERSION_MAJOR 0
#endif
#ifndef OMEGA_VERSION_MINOR
#define OMEGA_VERSION_MINOR 0
#endif
#ifndef OMEGA_VERSION_PATCH
#define OMEGA_VERSION_PATCH 0
#endif
// OMEGA version the library was built for, major * 1000000 + minor * 1000 + patch (0 if the build did not set it).
// The Python loader compares it with omegatomo.__version__ to detect libraries left over from another version.
extern "C" DLL_FUNCTION int omegaVersion();

// Single scatter simulation (SSS) PET scatter estimation. The library counterpart of the SSS_matrixfree MEX, with the same
// inputs except that the geometry/scalars come from the inputStruct (copyStruct fills them) rather than from a MATLAB options
// struct. The argument order differs from the MEX inputs in two places: header_directory is the second argument here, and the
// caller-allocated output buffers scatterScaled, scatterRaw and tailMask come right after verbose. scatterRaw and tailMask may be
// nullptr. Unlike the MEX, nothing here checks the sizes of the arrays, so the caller has to.
// eff (nullptr = none) is the per-LOR detector efficiency, Ndist*Nang*NSinos entries (not TOF dimensioned), i.e. the factor that
// multiplies the forward projection in the reconstruction; when given, the tail fit is done on eff .* s and scatterScaled is in
// measured units (efficiency included).
// maskAtten (nullptr = none) is an attenuation image of the same size as mu that is used only for the scatter-tail mask, e.g. mu
// without the patient bed; without it the tail mask is built from mu.
// detEffExp is the exponent p of the energy-dependent detection efficiency (511/E)^p; 0 = off (the old behavior).
// dssAngleStep and dssPlaneStep (the last two arguments, >= 1) are the angle and plane step of the thinned LOR grid on which the
// double scatter is evaluated (the double scatter is interpolated in between; 1 = every angle / plane; the radial dimension is
// never thinned).
extern "C" DLL_FUNCTION
int omegaSSS(inputStruct options, const char* header_directory,
    const float* image, const float* mu, const float* prompts, const float* randoms,
    const float* spWorld, const float* spMu, const float* T, const float* Zc,
    const uint32_t* idxTA, const uint32_t* idxTB, const uint32_t* idxZA, const uint32_t* idxZB,
    const uint32_t* zPairStart, const uint32_t* zPairCount, const uint32_t nPairs,
    const uint32_t nScatter, const uint32_t nT, const uint32_t nZ,
    const uint32_t Ndist, const uint32_t Nang, const uint32_t NSinos, const uint32_t coarse,
    const float E_LLD, const float E_UHD, const float Delta_E, const float detDim, const float spVolume, const float sigmaKN511,
    const int32_t tailMargin, const uint32_t scatterScale,
    const uint32_t useDSS, const uint32_t nDSSpairs, const float DSSRs,
    const uint32_t nTOF, const uint32_t nUbins, const float uBinW, const float sigmaTOF, const float* TOFCenter,
    const uint32_t device, const uint32_t verbose,
    float* scatterScaled, float* scatterRaw, uint8_t* tailMask, const float* eff, const float* maskAtten, const float detEffExp,
    const uint32_t dssAngleStep, const uint32_t dssPlaneStep);

extern "C" DLL_FUNCTION
#if defined(MTYPE) && !defined(MTYPE2)
int omegaMain(inputStruct options, const char* header_directory, const uint16_t * Sino, float* outputPtr, float* FPptr = nullptr, float* residual = nullptr);
#elif !defined(MTYPE) && defined(MTYPE2)
int omegaMain(inputStruct options, const char* header_directory, const uint8_t* Sino, float* outputPtr, float* FPptr = nullptr, float* residual = nullptr);
#else
int omegaMain(inputStruct options, const char* header_directory, const float* Sino, float* outputPtr, float* FPptr = nullptr, float* residual = nullptr);
#endif
