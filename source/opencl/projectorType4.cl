
/*******************************************************************************************************************************************
* Matrix free projectors for forward and backward projections. This is the interpolation-based projector and contains a ray-based forward
* projector and a voxel-based backprojector. The ray-based forward projector can be used with any data while the backprojector should be
* used for CT-like data only (i.e. projection-type data). The ray-based forward projector does support backprojection as well but as with
* projector types 1-3, it is not efficient backprojector. The ray-based backprojection deposits each sample to the nearest voxel, whereas the
* forward projection interpolates trilinearly, so it is not exactly the adjoint of the forward projection (the row sums match). The
* voxel-based (CT) backprojector is adjoint with the forward projection up to the discretization of the voxel-driven interpolation (measured
* relative adjoint gap ~1e-5). Note that Joseph (10.1109/TMI.1982.4307572) method can now
* also be selected by setting the interpolation length (dL) as negative.
*
* Used by implementations 2, 3 and 5.
*
* The forward and backward projections are separate kernels. 
*
* Compiler preprocessing is utilized heavily, for example all the corrections are implemented as compiler preprocesses. The code for 
* specific correction is thus only applied if it has been selected. The kernels are always compiled on-the-fly, though when using same input 
* parameters the kernel should be loaded from cache leading to a slightly faster startup time.
* 
* The ray-based forward projection projects a ray from the source to each detector pixel. Once the ray enters the FOV, the values are
* linearly interpolated at each d_L step, weighted by the fixed length of d_L. The ray-based forward projector works for all data. The
* Joseph style is different as it computes the values only in the centers of the voxel of each slice, using the dimension that has the most
* amount of intersected voxels. The center is still along the ray so the ray values are only computed in the center regions.
*
* INPUTS:
* d_size_x = the number of detector elements (rows),
* d_sizey = the number of detector elements (columns),
* d_dPitch = Either a vector of float2 or two floats if PYTHON is defined, the detector size/pitch in both "row" and "column" directions
* d_L = Interpolation length, i.e. the length that is moved everytime the interpolation is done, forward projection only
* global_factor = a global correction factor, e.g. dead time, can be simply 1.f
* d_TOFCenter = Offset of the TOF center from the first center of the FOV,
* sigma_x = TOF STD, 
* d_atten = attenuation data (images, if USEIMAGES is defined, or buffer),
* d_N = image size in x/y/z- dimension, uint3 or three uints (if PYTHON is defined),
* d_b = distance from the pixel space to origin (z/x/y-dimension), float3 or three floats (if PYTHON is defined),
* d_bmax = part in parenthesis of equation (9) in [1] precalculated when k = Nz, float3 or three floats (if PYTHON is defined),
* d_scale = precomputed scaling value, float3 or three floats (if PYTHON is defined), see computeProjectorScalingValues.m
* d_OSEM = image for current estimates or the input buffer for backward projection,
* d_output = forward or backward projection,
* d_xyz = detector x/y/z-coordinates,
* d_uv = detector direction vectors,
* rings = Number of detector rings, PET only and only when computing listmode sensitivity image,
* d_det_per_ring = number of detectors per ring, (only for listmode data sensitivity image computation, can be any value otherwise)
* maskFP = 2D/3D Forward projection mask, i.e. LORs/measurements with 0 will be skipped
* maskBP = 2D/3D backward projection mask, i.e. voxels with 0 will be skipped
* d_nProjections = The number of projections,
* d_xy/zindex = Subset index values for subset type 3,
* tr/axIndex = Transaxial and axial indices for index-based reconstruction,
* TOFindex = TOF indices for list-mode TOF,
* d_norm = normalization coefficients (a sinogram with NORMSENS, see d_sensXY/Z),
* d_sensXY/Z = lookup tables from the detector pair/ring pair to the bin/plane of the d_norm sinogram (NORMSENS only, listmode sensitivity image),
* d_scat = scatter coefficients when using the system matrix method (multiplication), 
* d_Summ = buffer for d_Summ (sensitivity image),
* no_norm = If 1, sensitivity image is not computed,
* m_size = Total number of LORs/measurements for this subset,
* currentSubset = current subset
* aa = The current volume, for multi-resolution reconstruction, 0 can be used when not using multi-resolution
*
* OUTPUTS:
* d_output = forward projection,
*
* Copyright (C) 2022-2026 Ville-Veikko Wettenhovi
*
* This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
*
* This program is distributed in the hope that it wiL be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
*******************************************************************************************************************************************/

#ifndef NVOXELS
#define NVOXELS 1
#endif
//#define NVOXELS 8
//#define PITCH

#if defined(FP) || (defined(BP) && !defined(CT))// START FP
#define NSTEPS 10000
// #undef PITCH
// #undef NA
// #define NA 6

// Forward projection
KERNEL TOF_BOUNDS
void projectorType4Forward(
#if defined(METAL)
    SCALAR_PARAMS(scalarParams) BUF0
#ifdef TOF
	, CONSTANT float* TOFCenter BUF1
#endif
#if !defined(CT) && defined(ATN) && !defined(ATNM)
	, IMAGE3D d_atten BUF2
#elif !defined(CT) && !defined(ATN) && defined(ATNM)
	, const CLGLOBAL float* CLRESTRICT d_atten BUF2
#endif
#ifdef FP
    , IMAGE3D d_OSEM TEX3
    , CLGLOBAL float* CLRESTRICT d_output BUF4
#else
    , const CLGLOBAL float* CLRESTRICT d_OSEM BUF3
    , CLGLOBAL CAST* CLRESTRICT d_output BUF4
#endif
#if !defined(USEGLOBAL)
	, CONSTANT float* d_xyz BUF5
#else
	, const CLGLOBAL float* CLRESTRICT d_xyz BUF5
#endif
#if (defined(LISTMODE) && !defined(SENS) && !defined(INDEXBASED)) || defined(USEGLOBAL)
    , const CLGLOBAL float* CLRESTRICT d_uv BUF6
#else
    , CONSTANT float* d_uv BUF6
#endif
#ifdef MASKFP
#ifdef USEIMAGES
    , MASKFPTYPE maskFP TEX7
#else
    , MASKFPTYPE maskFP BUF7
#endif
#endif
#if defined(MASKBP) && (defined(BP) || defined(SENS)) && !defined(CT)
#ifdef USEIMAGES
    , MASKBPTYPE maskBP TEX8
#else
    , MASKBPTYPE maskBP BUF8
#endif
#endif
#if defined(SUBSETS) && !defined(LISTMODE)
    , const CLGLOBAL uint* CLRESTRICT d_xyindex BUF9
    , const CLGLOBAL ushort* CLRESTRICT d_zindex BUF10
#endif
#if defined(INDEXBASED) && defined(LISTMODE) && !defined(SENS)
	, const CLGLOBAL ushort* CLRESTRICT trIndex BUF9
    , const CLGLOBAL ushort* CLRESTRICT axIndex BUF10
#endif
#if defined(LISTMODE) && defined(TOF)
	, const CLGLOBAL uchar* CLRESTRICT TOFIndex BUF11
#endif
#ifdef RAW
    , const CLGLOBAL ushort* CLRESTRICT d_L BUF12
#endif
#ifdef NORM ///////////////////////// NORMALIZATION DATA /////////////////////////
    , const CLGLOBAL float* CLRESTRICT d_norm BUF13
#if defined(SENS) && defined(NORMSENS)
    , const CLGLOBAL uint* CLRESTRICT d_sensXY BUF16
    , const CLGLOBAL uint* CLRESTRICT d_sensZ BUF17
#endif
#endif ///////////////////////// END NORMALIZATION DATA /////////////////////////
#ifdef SCATTER ///////////////////////// EXTRA CORRECTION DATA /////////////////////////
    , const CLGLOBAL float* CLRESTRICT d_scat BUF14
#endif ///////////////////////// END EXTRA CORRECTION DATA /////////////////////////
#if defined(BP) && !defined(CT)
    , CLGLOBAL CAST* CLRESTRICT d_Summ BUF15
#endif
    , uint3 temp_i [[thread_position_in_grid]] // global id
    , uint3 grid_size [[threads_per_grid]]
#else
    const uint d_size_x, const uint d_sizey, 
#ifdef PYTHON
	const float d_dPitchX, const float d_dPitchY, 
#else
	const float2 d_dPitch, 
#endif
#ifdef HELICAL
    const float r,
#endif
    const float dL, const float global_factor, 
	///////////////////////// TOF BINS /////////////////////////
#ifdef TOF
	CONSTANT float* TOFCenter, const float sigma_x, const float d_epps,
#endif
	///////////////////////// END TOF BINS /////////////////////////
    ////////////////////////////////////////////////////////////////////////
#if !defined(CT) && defined(ATN) && !defined(ATNM)
	IMAGE3D d_atten,
#elif !defined(CT) && !defined(ATN) && defined(ATNM)
	const CLGLOBAL float* CLRESTRICT d_atten,
#endif
    ////////////////////////////////////////////////////////////////////////
#ifdef PYTHON
	const uint d_Nx, const uint d_Ny, const uint d_Nz, const float bx, const float by, const float bz, 
    const float d_bmaxx, const float d_bmaxy, const float d_bmaxz, const float d_scalex, const float d_scaley, const float d_scalez,
#else
	const uint3 d_N, const float3 b, const float3 bmax, const float3 d_scale,
#endif
#ifdef LARGEDIM
	// Axial extent of the FULL volume, i.e. of every subvolume combined
	// b/bmax above cover the current subvolume only
	const float bzGlobalMin, const float bzGlobalMax,
	// Axial extent of the current subvolume itself. With the forward projection b/bmax above also include the neighboring slices
	// of the subvolume that are in the image but are integrated by the neighboring subvolumes
	const float bzClipMin, const float bzClipMax,
#endif
#ifdef FP
    IMAGE3D d_OSEM, CLGLOBAL float* CLRESTRICT d_output,
#else
    const CLGLOBAL float* CLRESTRICT d_OSEM, CLGLOBAL CAST* CLRESTRICT d_output,
#endif
#if !defined(USEGLOBAL)
	CONSTANT float* d_xyz,
#else
	const CLGLOBAL float* CLRESTRICT d_xyz,
#endif
#if (defined(LISTMODE) && !defined(SENS) && !defined(INDEXBASED)) || defined(USEGLOBAL)
    const CLGLOBAL float* CLRESTRICT d_uv,
#else
    CONSTANT float* d_uv,
#endif
#ifdef SENS
	const int rings, const uint d_det_per_ring,
#endif
#ifdef MASKFP
    MASKFPTYPE maskFP,
#endif
#if defined(MASKBP) && (defined(BP) || defined(SENS)) && !defined(CT)
    MASKBPTYPE maskBP,
#endif
    const LONG d_nProjections,
#if defined(SUBSETS) && !defined(LISTMODE)
    const CLGLOBAL uint* CLRESTRICT d_xyindex, const CLGLOBAL ushort* CLRESTRICT d_zindex,
#endif
#if defined(INDEXBASED) && defined(LISTMODE) && !defined(SENS)
	const CLGLOBAL ushort* CLRESTRICT trIndex, const CLGLOBAL ushort* CLRESTRICT axIndex,
#endif
#if defined(LISTMODE) && defined(TOF)
	const CLGLOBAL uchar* CLRESTRICT TOFIndex, 
#endif
#ifdef RAW
    const CLGLOBAL ushort* CLRESTRICT d_L, const uint d_det_per_ring,
#endif
	///////////////////////// NORMALIZATION DATA /////////////////////////
#ifdef NORM
    const CLGLOBAL float* CLRESTRICT d_norm,
#if defined(SENS) && defined(NORMSENS)
    const CLGLOBAL uint* CLRESTRICT d_sensXY, const CLGLOBAL uint* CLRESTRICT d_sensZ,
#endif
#endif
	///////////////////////// END NORMALIZATION DATA /////////////////////////
	///////////////////////// EXTRA CORRECTION DATA /////////////////////////
#ifdef SCATTER
    const CLGLOBAL float* CLRESTRICT d_scat,
#endif
	///////////////////////// END EXTRA CORRECTION DATA /////////////////////////
#if defined(BP) && !defined(CT)
    CLGLOBAL CAST* CLRESTRICT d_Summ,
#endif
	const uchar no_norm, const ULONG m_size, const uint currentSubset, const int aa
#endif
) {
#if defined(METAL)
    UNPACK_SCALAR_PARAMS_4_FP(scalarParams);
    int GID0 = temp_i.x;
    int GID1 = temp_i.y;
    int GID2 = temp_i.z;
#endif
    int3 i = MINT3(GID0, GID1, GID2);
#if STYPE == 1 || STYPE == 2 || STYPE == 4 || STYPE == 5
    getIndex(&i, d_size_x, d_sizey, currentSubset);
#endif

#if (defined(CT) || defined(SPECT) || defined(PET)) && !defined(LISTMODE)
    size_t idx = GID0 + GID1 * d_size_x + GID2 * d_sizey * d_size_x;
    if (i.x >= d_size_x || i.y >= d_sizey || i.z >= d_nProjections)
#elif defined(SENS)
	int2 indz;
	indz.x = i.z / rings;
	indz.y = i.z % rings;
	size_t idx = i.x + i.y * d_det_per_ring + i.z * d_det_per_ring * d_det_per_ring;
#if defined(NLAYERS)
	// The depth enumerates the NLAYERS^2 layer combinations (layer of the first detector, layer of the second detector)
	// and, within each combination, all ring pairs. The detectors of layer l are located at an offset of
	// l * d_det_per_ring and the rings at an offset of l * rings in the coordinate arrays
	const int ringPairs = rings * rings;
	const int layerPair = i.z / ringPairs;
	const int layerA = layerPair / NLAYERS;
	const int layerB = layerPair % NLAYERS;
	i.z -= layerPair * ringPairs;
	indz.x = i.z / rings + layerA * rings;
	indz.y = i.z % rings + layerB * rings;
	i.x += layerA * d_det_per_ring;
	i.y += layerB * d_det_per_ring;
	// Only one orientation of every LOR {(detector A, ring A), (detector B, ring B)} is kept (the grid contains both (A,B) and (B,A))
	// (i.x, i.y and indz hold layer-global detector and ring indices; i.x == i.y can only occur within the same layer)
	const bool duplicateLOR = (i.x > i.y) || (i.x == i.y && indz.x >= indz.y);
	if (i.x >= d_det_per_ring * (layerA + 1) || i.y >= d_det_per_ring * (layerB + 1) || layerPair >= NLAYERS * NLAYERS || duplicateLOR)
#else
	// Only one orientation of every LOR {(detector A, ring A), (detector B, ring B)} is kept (the grid contains both (A,B) and (B,A))
	const bool duplicateLOR = (i.x > i.y) || (i.x == i.y && indz.x >= indz.y);
	if (i.x >= d_det_per_ring || i.y >= d_det_per_ring || i.z >= rings * rings || duplicateLOR)
#endif
#elif defined(LISTMODE)
	size_t idx = GID0;
	if (idx >= m_size)
#else
#if defined(METAL)
    size_t idx = GID0 + GID1 * grid_size.x + GID2 * grid_size.y * grid_size.x;
#else
    size_t idx = GID0 + GID1 * GSIZE0 + GID2 * GSIZE1 * GSIZE0;
#endif
#if STYPE == 3 || STYPE == 6 || STYPE == 7
    if (idx >= m_size)
#else
    if (i.x >= d_size_x || idx >= m_size)
#endif
#endif
        return; 
#ifdef MASKFP
    const MASKFPT maskInd = i
#ifndef USEIMAGES
    .x + i.y * d_size_x
#ifdef MASKFP3D
     + i.z * d_size_x * d_sizey
#endif
#endif
    ;
	if (readMaskFP(maskFP, maskInd) == 0)
		return;
#endif
#ifdef PYTHON
	const float2 d_dPitch = make_float2(d_dPitchX, d_dPitchY);
	const uint3 d_N = make_uint3(d_Nx, d_Ny, d_Nz);
	const float3 d_scale = make_float3(d_scalex, d_scaley, d_scalez);
	const float3 b = make_float3(bx, by, bz);
	const float3 bmax = make_float3(d_bmaxx, d_bmaxy, d_bmaxz);
#endif
#if defined(LISTMODE) && defined(TOF)
#if defined(SENS)
	const int TOFid = 0;
#else
	const int TOFid = TOFIndex[idx];
#endif
#endif
#if defined(N_RAYS) && defined(FP)
	// Slightly optimize multi-ray case for TOF
	// Only store the NBINS per ray rather than all NBINS * NRAYS combinations
	float ax[TOF_NARR];
	float axRay[TOF_NARR];
	PTR_THR float* const axP = axRay;
#else
	float ax[TOF_NARR];
	PTR_THR float* const axP = ax;
#endif
#if defined(BP) && !defined(CT)
#if defined(LISTMODE) && defined(TOF) && !defined(SENS)
	ax[0] = d_OSEM[idx];
#else
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
	for (int to = 0; to < NBINS; to++)
#ifdef SENS
		ax[to] = FLOAT_ONE;
#else
		ax[to] = d_OSEM[idx + to * m_size];
#endif
#endif
#else
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
	for (int to = 0; to < TOF_NARR; to++)
		ax[to] = FLOAT_ZERO;
#endif
#ifdef NORM // Normalization included
	float local_norm = FLOAT_ZERO;
#if defined(SENS) && defined(NORMSENS)
	// List-mode sensitivity image with a sinogram normalization: the normalization is looked up from the sinogram
	// with the detector and ring pair. Pairs outside the sinogram, or with zero normalization, do not contribute
	local_norm = getNormSens(d_norm, d_sensXY, d_sensZ, i.x, i.y, indz, d_det_per_ring, rings);
	if (local_norm == FLOAT_ZERO)
		return;
#else
	local_norm = d_norm[idx];
#endif
#endif
#ifndef CT

#ifdef SCATTER // Scatter data included
	float local_scat = FLOAT_ZERO;
	local_scat = d_scat[idx];
#endif
#endif
#ifdef TOF // TOF constants
	const float sigmaInv = 1.f / sigma_x;
#endif

#ifdef N_RAYS //////////////// MULTIRAY ////////////////
	int lor = -1;
	// Load the next detector index
	// raw list-mode data
	for (int lorZ = 0u; lorZ < N_RAYS3D; lorZ++) {
		for (int lorXY = 0u; lorXY < N_RAYS2D; lorXY++) {
			lor++;
#if defined(FP)
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
			for (int to = 0; to < TOF_NARR; to++)
				axRay[to] = FLOAT_ZERO;
#endif
#endif  //////////////// END MULTIRAY ////////////////
	float3 s, d;
#if (defined(CT) || defined(SPECT)) && !defined(LISTMODE) && !defined(PET) // CT data
#ifdef HELICAL
	getDetectorCoordinatesCT(d_xyz, r, d_uv, &s, &d, i, d_size_x, d_sizey, d_dPitch
#if defined(N_RAYS)
		, lorXY, lorZ
#endif
	);
#else
	getDetectorCoordinatesCT(d_xyz, d_uv, &s, &d, i, d_size_x, d_sizey, d_dPitch
#if defined(N_RAYS)
		, lorXY, lorZ
#endif
	);
#endif
#elif defined(LISTMODE) && !defined(SENS) // Listmode data
#if defined(INDEXBASED)
	getDetectorCoordinatesListmode(d_xyz, d_uv, trIndex, axIndex, &s, &d, idx
#else
	getDetectorCoordinatesListmode(d_xyz, &s, &d, idx
#endif
#if defined(N_RAYS)
		, lorXY, lorZ, d_dPitch
#endif
	);
#elif defined(RAW) || defined(SENS) // raw data
	getDetectorCoordinatesRaw(d_xyz, d_uv, i, &s, &d, indz
#if defined(N_RAYS)
		, lorXY, lorZ, d_dPitch
#endif
	);
#elif !defined(SUBSETS) // Precomputation phase, subset types 1, 2, 4, 5, 8, 9, 10, 11
	getDetectorCoordinatesFullSinogram(d_size_x, i, &s, &d, d_xyz, d_uv
#if defined(N_RAYS)
		, lorXY, lorZ, d_dPitch
#endif
#if defined(NLAYERS)
		, d_sizey
#endif
	);
#else // Subset types 3, 6, 7
	getDetectorCoordinates(d_xyindex, d_zindex, idx, &s, &d, d_xyz, d_uv
#if defined(N_RAYS)
		, lorXY, lorZ, d_dPitch
#endif
#if defined(NLAYERS)
		, d_sizey, d_size_x
#endif
	);
#endif
    float3 v = d - s;
#if defined(CUDA) || defined(HIP)
	if ((v.x == FLOAT_ZERO && v.y == FLOAT_ZERO) || ISINF(v.x) || ISINF(v.y) || ISINF(v.z) || ISNAN(v.x) || ISNAN(v.y) || ISNAN(v.z))
#else
	if ((v.x == FLOAT_ZERO && v.y == FLOAT_ZERO) || ANY(ISINF(v)) || ANY(ISNAN(v)))
#endif
#ifdef N_RAYS //////////////// MULTIRAY ////////////////
		continue;
#else
		return;
#endif  //////////////// END MULTIRAY ////////////////
    const float3 bmin = b;
#ifdef LARGEDIM
    // The ray is integrated only inside the current subvolume, while b/bmax span the image of the subvolume with its neighboring slices
    float3 bminC = b;
    bminC.z = bzClipMin;
    float3 bmaxC = bmax;
    bmaxC.z = bzClipMax;
    // A ray parallel to the axial planes (v.z == 0) exactly on the lower boundary of an inner subvolume would give 0/0 at that boundary in
    // both subvolumes and be skipped by both. Such a ray belongs to the subvolume above the boundary: moving the lower clip plane below
    // the ray makes it an inside ray here
    if (v.z == FLOAT_ZERO && s.z == bzClipMin && bzClipMin > bzGlobalMin)
        bminC.z -= FLOAT_ONE;
    // ... and it is skipped in the subvolume below the boundary
    if (v.z == FLOAT_ZERO && s.z == bzClipMax && bzClipMax < bzGlobalMax)
#ifdef N_RAYS //////////////// MULTIRAY ////////////////
        continue;
#else
        return;
#endif  //////////////// END MULTIRAY ////////////////
    const float3 tBack = (bminC - s) / v;
    const float3 tFront = (bmaxC - s) / v;
#else
    const float3 tBack = (bmin - s) / v;
    const float3 tFront = (bmax - s) / v;
#endif

    const float3 tMin = FMIN(tFront, tBack);
    const float3 tMax = FMAX(tFront, tBack);

    // Entry and exit of the infinite line through the image box
    const float tStartBox = FMAX(FMAX(tMin.x, tMin.y), tMin.z);
    const float tEndBox = FMIN(FMIN(tMax.x, tMax.y), tMax.z);
    // Only the source/detector-to-detector segment (0 <= t <= 1) is integrated. For LORs whose endpoints lie
    // outside the image box this is a no-op, but LORs whose segment never reaches the box (e.g. near-radial
    // cross-layer pairs) are skipped instead of picking up the line integral beyond their detectors
    const float tStart = FMAX(tStartBox, FLOAT_ZERO);
    const float tEnd = FMIN(tEndBox, FLOAT_ONE);
#ifdef LARGEDIM
	// Originally, the interpolation always began at the edge of the current subvolume which was also
	// the ending point of the previous subvolume which lead to uneven and duplicate sampling
	// These values compute the global values to correctly "move" the sampling point to the location
	// it is supposed to be after the previous volume
	const float tBackZG = (bzGlobalMin - s.z) / v.z;
	const float tFrontZG = (bzGlobalMax - s.z) / v.z;
	const float tStartG = FMAX(FMAX(tMin.x, tMin.y), FMIN(tFrontZG, tBackZG));
#else
	// The sampling grid is anchored at the box entry so that clamping does not move the sample positions
	const float tStartG = tStartBox;
#endif
    if (tStart >= tEnd)
#ifdef N_RAYS //////////////// MULTIRAY ////////////////
		continue;
#else
		return;
#endif  //////////////// END MULTIRAY ////////////////
	float L = LENGTH(v);
#ifndef CT
#if !defined(TOTLENGTH)
	float LL = FLOAT_ZERO;
#endif
#ifdef ATN // Attenuation included
	float jelppi = FLOAT_ZERO;
#endif
#ifdef TOF //////////////// TOF ////////////////
	float D = FLOAT_ZERO;
	float DD = FLOAT_ZERO;
	TOFDis(tStart, L, &D, &DD);
	// D increases with t (from the source towards the detector), i.e. DDsign is always negative
	const float DDsign = -FLOAT_ONE;
	float TOFWeights[TOF_NARR];
	float TOFF[NBINS + 1];
#endif //////////////// END TOF ////////////////
#endif
#ifdef JOSEPH
    // Joseph method
	// First compute the number of slices the ray traverses in each dimension
    const float crx = FABS(v.x) * d_scale.x * CFLOAT(d_N.x);
    const float cry = FABS(v.y) * d_scale.y * CFLOAT(d_N.y);
    const float crz = FABS(v.z) * d_scale.z * CFLOAT(d_N.z);
    // Parametric spacing between adjacent voxel plane centers
    const float tStep = FLOAT_ONE / FMAX(FMAX(crx, cry), crz);
    // Compute the "coordinate" of the entry point for the dimension that has the most voxels that the ray intersects
    float sInd;
    float vDim;
    if (crx >= cry && crx >= crz) {
        sInd = (s.x + v.x * tStartG - b.x) * d_scale.x * CFLOAT(d_N.x) - FLOAT_HALF;
        vDim = v.x;
    }
    else if (cry >= crz) {
        sInd = (s.y + v.y * tStartG - b.y) * d_scale.y * CFLOAT(d_N.y) - FLOAT_HALF;
        vDim = v.y;
    }
    else {
#ifdef LARGEDIM
        sInd = (s.z + v.z * tStartG - bzGlobalMin) * d_scale.z * CFLOAT(d_N.z) - FLOAT_HALF;
#else
        sInd = (s.z + v.z * tStartG - b.z) * d_scale.z * CFLOAT(d_N.z) - FLOAT_HALF;
#endif
        vDim = v.z;
    }
    // Determine the first t value, depending on whether the ray is descending or ascending
    float t0;
    if (vDim > FLOAT_ZERO)
        t0 = tStartG + (CEIL(sInd) - sInd) * tStep;
    else
        t0 = tStartG + (sInd - FLOOR(sInd)) * tStep;
	// The above computes the sampling grid from the box entry (global entry with LARGEDIM)
	// Here the starting point is moved to the first grid point at or after tStart if necessary
	if (tStart > tStartG)
		t0 += FLOOR((tStart - t0) / tStep + FLOAT_ONE) * tStep;
    // Number of steps and the physical length of one step (the interpolation weight)
    uint nSteps = 0U;
    if (t0 <= tEnd)
        nSteps = CUINT((tEnd - t0) / tStep) + 1U;
	// The length is also constant here
    const float stepLen = tStep * L;
#else
    // Parametric step length
    const float tStep = DIVIDE(dL, L);
    // The interpolation weight is the fixed input dL
    const float stepLen = dL;
	// Same as above
    float t0 = tStartG + tStep * FLOAT_HALF;
	if (tStart > tStartG)
		t0 += FLOOR((tStart - t0) / tStep + FLOAT_ONE) * tStep;
	// Compute the total number of steps
    uint nSteps = 0;
    if (t0 <= tEnd)
        nSteps = CUINT((tEnd - t0) / tStep) + 1u;
#endif // END JOSEPH
#ifdef TOF
    D -= ((t0 - tStart) * L * DDsign);
	// Each sample k represents the ray segment [x_k - stepLen / 2, x_k + stepLen / 2], i.e. its TOF element is centred on the sample
	D -= FLOAT_HALF * stepLen;
#ifdef TOF_CLIP
	// Only the samples whose TOF segment [D + k * stepLen, D + (k + 1) * stepLen] reaches the TOF window of the bin of the event are
	// processed (see TOF_CLIP), iiStart <= k < iiEnd. The sampling grid is not changed (the samples are those of the whole ray),
	// the TOF terms start from the first processed sample
	uint iiStart, iiEnd;
	{
		float xLo, xHi;
		TOFClipWindow(TOFCenter, sigmaInv, TOFid, &xLo, &xHi);
		const float qLo = FMIN(FMAX((xLo - D) / stepLen, FLOAT_ZERO), CFLOAT(nSteps));
		const float qHi = FMIN(FMAX((xHi - D) / stepLen, FLOAT_ZERO), CFLOAT(nSteps));
		iiStart = CUINT(qLo);
		iiEnd = CUINT(qHi) + 1u;
		if (iiEnd > nSteps)
			iiEnd = nSteps;
		D = FMAD(CFLOAT(iiStart), stepLen, D);
	}
#endif
	TOFInit(D, TOFCenter, sigmaInv, TOFF
#if defined(LISTMODE) && !defined(SENS)
		, TOFid
#endif
	);
#endif
    // The position update can be precomputed with the constant parametric step length
    const float3 dp = v * d_scale * tStep;

    float temp = FLOAT_ZERO;

	// Attenuation correction for non-CT cases
#if (defined(ATN) && (defined(BP) || defined(TOF_CLIP))) || (defined(BP) && !defined(TOTLENGTH) && !defined(CT))
#if (defined(ATN) && (defined(BP) || defined(TOF_CLIP)))
    // The attenuation of the whole ray. In the clipped forward projection the samples outside of the TOF window are not processed
    {
        float3 pAtn;
        for (uint ii = 0; ii < nSteps; ii++) {
			// Rather than always increment with the constant size, occasionally compute fresh values
			// to avoid numerical errors with summation
            if ((ii & 63u) == 0u) {
                const float t = t0 + CFLOAT(ii) * tStep;
#ifndef USEMAD
                pAtn = t * v + s;
#else
                pAtn = FMAD3(t, v, s);
#endif
                pAtn = (pAtn - bmin) * d_scale;
            }
            else
                pAtn += dp;
            compute_attenuation(stepLen, pAtn, d_atten, &jelppi, aa);
        }
    }
#if defined(BP) && !defined(TOTLENGTH)
    // The length of the ray within the FOV, used to normalize the backprojection (same as without attenuation below)
    LL = CFLOAT(nSteps) * stepLen;
#endif
#else
    // With a counted loop the total traversed length is known without marching the ray
    LL = CFLOAT(nSteps) * stepLen;
#endif
#endif
#if !defined(CT) //////////////// PET ////////////////
#if defined(TOTLENGTH) //////////////// TOTLENGTH ////////////////
#ifdef N_RAYS //////////////// MULTIRAY ////////////////
		temp = FLOAT_ONE / (L * CFLOAT(N_RAYS));
#else
		temp = FLOAT_ONE / L;
#endif //////////////// END MULTIRAY ////////////////
#elif !defined(TOTLENGTH) && defined(BP) //////////////// NOTTOTLENGTH+BP ////////////////
		if (LL == FLOAT_ZERO)
			LL = L;
#ifdef N_RAYS  //////////////// MULTIRAY ////////////////
		temp = FLOAT_ONE / (LL * CFLOAT(N_RAYS));
#else //////////////// SINGLERAY ////////////////
		temp = FLOAT_ONE / LL;
#endif //////////////// END MULTIRAY ////////////////
#endif //////////////// END TOTLENGTH ////////////////
#if defined(ATN) && defined(BP)
		temp *= EXP(jelppi);
#endif
#if defined(TOTLENGTH) || defined(BP)
#ifdef NORM
		temp *= local_norm;
#endif
#ifdef SCATTER
		temp *= local_scat;
#endif
#ifdef ATNM
        temp *= d_atten[idx];
#endif
		temp *= global_factor;
#endif
#endif //////////////// END PET ////////////////
#if defined(CT) && defined(N_RAYS) //////////////// MULTIRAY CT ////////////////
	// Average over the rays
	temp = FLOAT_ONE / CFLOAT(N_RAYS);
#endif //////////////// END MULTIRAY CT ////////////////
    // Increment the interpolation coordinate except at every 64th step where it's recomputed
	// The recomputation is done to avoid numerical errors of (floating-point) summation (round-off errors)
#if defined(BP) && !defined(CT)
	// Loop invariant, previously recomputed for every sample
	const uint imNxy = d_N.x * d_N.y;
	const uint imNvox = imNxy * d_N.z;
#endif
#if defined(CT) && defined(FP)
    // End-point correction. The sample k stands for the ray segment [t_k - tStep / 2, t_k + tStep / 2], but the segments of the first and the last
    // sample of the ray do not end at the entry and exit points of the volume. Without the correction the sum over- or undershoots the line integral
    // by up to half a step at both ends, which matters when the image is not zero at the boundary (truncated objects, multi-resolution volumes).
    // The weights of these two samples are thus corrected such that the segments cover the ray inside the volume exactly. With LARGEDIM the entry and
    // exit points are those of the whole volume, i.e. nothing is done at the boundaries between the subvolumes and the correction is applied in the
    // subvolume that has the first or the last sample of the whole ray
    if (nSteps > 0U) {
#ifdef LARGEDIM
        const float tStartV = FMAX(tStartG, FLOAT_ZERO);
        const float tEndV = FMIN(FMIN(FMIN(tMax.x, tMax.y), FMAX(tFrontZG, tBackZG)), FLOAT_ONE);
#else
        const float tStartV = tStart;
        const float tEndV = tEnd;
#endif
        const float tLast = t0 + CFLOAT(nSteps - 1U) * tStep;
        if (t0 - tStep < tStartV) {
            const float wFirst = FMAX(FMIN((t0 - tStartV) / tStep - FLOAT_HALF, FLOAT_HALF), -FLOAT_HALF);
            const float3 pFirst = (v * t0 + s - bmin) * d_scale;
            denominator(axP, pFirst, stepLen * wFirst, d_OSEM);
        }
        if (tLast + tStep > tEndV) {
            const float wLast = FMAX(FMIN((tEndV - tLast) / tStep - FLOAT_HALF, FLOAT_HALF), -FLOAT_HALF);
            const float3 pLast = (v * tLast + s - bmin) * d_scale;
            denominator(axP, pLast, stepLen * wLast, d_OSEM);
        }
    }
#endif
    float3 p = MFLOAT3(FLOAT_ZERO, FLOAT_ZERO, FLOAT_ZERO);
#ifdef TOF_CLIP
    if ((iiStart & 63u) != 0u) {
        // The position p of the sample iiStart - 1 as the unclipped loop has it (recomputed at every 64th sample), so that the
        // samples are at exactly the same positions as without the clipping
        const float t = t0 + CFLOAT(iiStart & ~63u) * tStep;
#ifndef USEMAD
        p = v * t + s;
#else
        p = FMAD3(t, v, s);
#endif
        p = (p - bmin) * d_scale;
        for (uint jj = (iiStart & ~63u) + 1u; jj < iiStart; jj++)
            p += dp;
    }
    for (uint ii = iiStart; ii < iiEnd; ii++) {
#else
    for (uint ii = 0; ii < nSteps; ii++) {
#endif
        if ((ii & 63u) == 0u) {
            const float t = t0 + CFLOAT(ii) * tStep;
#ifndef USEMAD
            p = v * t + s;
#else
            p = FMAD3(t, v, s);
#endif
            p = (p - bmin) * d_scale;
        }
        else
            p += dp;
#if defined(ATN) && defined(FP) && !defined(TOF_CLIP)
		compute_attenuation(stepLen, p, d_atten, &jelppi, aa);
#endif
#ifdef TOF //////////////// TOF ////////////////
			TOFLoop(DDsign, stepLen, TOFCenter, sigmaInv, &D, TOFWeights, TOFF
#if defined(LISTMODE) && !defined(SENS)
				, TOFid
#endif
			);
#endif //////////////// END TOF ////////////////
#if defined(FP) //////////////// FORWARD PROJECTION ////////////////
			denominator(axP, p, stepLen, d_OSEM
#ifdef TOF //////////////// TOF ////////////////
			, TOFWeights
#endif //////////////// END TOF ////////////////
			);
#endif  //////////////// END FORWARD PROJECTION ////////////////
#if defined(BP) && !defined(CT) //////////////// BACKWARD PROJECTION ////////////////
            const uint local_ind = CUINT_rtz(p.x * CFLOAT(d_N.x)) + CUINT_rtz(p.y * CFLOAT(d_N.y)) * d_N.x + CUINT_rtz(p.z * CFLOAT(d_N.z)) * imNxy;
            if (local_ind < imNvox) {
#if defined(MASKBP)
                int maskVal = 1;
                if (aa == 0) {
					maskVal = readMaskBP(maskBP, p, d_N);
                }
                if (maskVal > 0)
#endif
				rhs(stepLen * temp, ax, local_ind, d_output, no_norm, d_Summ
#ifdef TOF
				, TOFWeights
#endif
				);
            }
#endif //////////////// END BACKWARD PROJECTION ////////////////
    }
#if !defined(TOTLENGTH) && defined(FP) && !defined(CT)
		LL = CFLOAT(nSteps) * stepLen;
#endif
#if !defined(TOTLENGTH) && !defined(CT) && defined(FP)
        if (LL == FLOAT_ZERO)
            LL = L;
#if defined(N_RAYS) && !defined(ORTH) //////////////// MULTIRAY ////////////////
        temp = FLOAT_ONE / (LL * CFLOAT(N_RAYS));
#else //////////////// SINGLERAY ////////////////
		temp = FLOAT_ONE / LL;
#endif //////////////// END MULTIRAY ////////////////
#ifdef NORM
        temp *= local_norm;
#endif
#ifdef SCATTER
        temp *= local_scat;
#endif
        temp *= global_factor;
#ifdef ATNM
        temp *= d_atten[idx];
#endif
#endif
#if defined(ATN) && defined(FP)
		temp *= EXP(jelppi);
#endif
#if defined(LINEINT) && defined(FP) && !defined(CT) && !defined(N_RAYS)
	// The forward projection is then sum(f * stepLen), i.e. the line integral inside the (sub)volume. This overrides the 1 / L (or 1 / LL)
	// scaling and all the corrections above. Used for the attenuation factors of largeDim, see reconstructionAF
	temp = FLOAT_ONE;
#endif
#if defined(FP) && !defined(N_RAYS) //////////////// FORWARD PROJECTION ////////////////
#if defined(CT) && defined(NORM)
        ax[0] *= local_norm;
#endif
#if defined(TOF) && defined(LISTMODE)
		size_t to = 0;
#else
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
		for (size_t to = 0; to < NBINS; to++) {
#endif
			forwardProjectAF(d_output, ax, idx, temp, to);
#ifdef TOF
			idx += m_size;
#endif
#if defined(TOF) && defined(LISTMODE)
#else
		}
#endif
#elif defined(FP) && defined(N_RAYS)
#if defined(TOF) && defined(LISTMODE)
	ax[0] += axRay[0] * temp;
#else
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
	for (int to = 0; to < NBINS; to++)
		ax[to] += axRay[to] * temp;
#endif
#endif //////////////// END FORWARD PROJECTION ////////////////
#ifdef N_RAYS //////////////// MULTIRAY ////////////////
		}
	}
#if defined(FP) //////////////// FORWARD PROJECTION ////////////////
#if defined(CT) && defined(NORM)
	ax[0] *= local_norm;
#endif
#if defined(TOF) && defined(LISTMODE)
		size_t to = 0;
#else
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NBINS
#endif
    for (size_t to = 0; to < NBINS; to++) {
#endif
        forwardProjectAF(d_output, ax, idx, 1.f, to);
#ifdef TOF
        idx += m_size;
#endif
#if defined(TOF) && defined(LISTMODE)
#else
	}
#endif
#endif //////////////// END FORWARD PROJECTION ////////////////
#endif //////////////// END MULTIRAY ////////////////
}
#endif // END FP

/*******************************************************************************************************************************************
* Voxel-based backprojection. A ray is projected from the source through the center of each voxel and onto the detector panel. This is
* repeated for each projection. Linear or nearest neighbor interpolation is used at the detector panel (linear is default). CT-type data
* only!
*
* INPUTS:
* d_size_x = the number of detector elements (rows),
* d_sizey = the number of detector elements (columns),
* d_dPitch = Either a vector of float2 or two floats if PYTHON is defined, the detector size/pitch in both "row" and "column" directions
* r = Curved helical CT ONLY! The radius of the circle formed by the curved detector
* maskBP = 2D/3D backward projection mask, i.e. voxels with 0 will be skipped
* T = redundancy weights for offset imaging,
* d_N = image size in x/y/z- dimension, float3 or three floats (if PYTHON is defined),
* d_b = distance from the pixel space to origin (z/x/y-dimension), float3 or three floats (if PYTHON is defined),
* d_d = distance between adjecent voxels in z/x/y-dimension, float3 or three floats (if PYTHON is defined),
* kerroin = precomputed scaling value, see computeProjectorScalingValues.m
* d_forw = forward projection
* angle = Projection angles for FDK reconstruction
* DSC = Detector to center of rotation distance
* d_OSEM = backward projection,
* d_xy/z = detector x/y/z-coordinates,
* d_uv = Direction coordinates for the detector panel,
* d_Summ = buffer for d_Summ (sensitivity image),
* no_norm = If 1, sensitivity image is not computed,
* d_nProjections = Number of projections/sinograms,
* ii = The current volume, for multi-resolution reconstruction, 0 can be used when not using multi-resolution
*
* When FASTPDHG is defined, the whole image-domain part of the (subset-based) PDHG update -- or, when FASTALG == 1,
* one of the Poisson algorithms (PKMA/MBSREM/BSREM, see PoissonUpdateVoxel) -- is computed in this same kernel,
* right after the backprojection value of the voxel is known. In that case the following are also input:
* d_U = the PDHG dual/auxiliary image (uCP), read and written (FASTALG == 0 only -- the Poisson algorithms have
*       no uCP),
* d_precond = the sensitivity image used by the image-based preconditioners 0 and 1 (FASTPRECOND > 0 only),
* d_gaussian = the Gaussian patch weights of the NLM prior (FASTNLM only),
* d_uref = the anatomical reference image of the NLM prior (FASTNLM + NLMREF only),
* d_swWeight = the RDP/GGMRF/hyperbolic distance weights (FASTRDP + FASTRDPCORNERS, FASTGGMRF or FASTHYPER only),
* fastRDPgamma = the RDP edge-preservation parameter (FASTRDP only),
* fastGGMRFp/q/c/pqc = the GGMRF shape parameters (FASTGGMRF only),
* fastHYPERsigma = the hyperbolic prior's edge parameter (FASTHYPER only),
* fastTVsigma = the TV prior's sigma parameter, i.e. w_vec.data.SATVPhi (FASTTV only -- standard/SATV/JPTV
*               only, no local weights or search window; TVGradient reads the estimate texture directly),
* fastTVsmooth = the TV prior smoothing parameter, i.e. w_vec.data.TVsmoothing (FASTTV only; used by TVGradient in place of epps, as in the regular TV kernel),
* fastTheta = subsetsUsed * thetaCP of the current sub-iteration (FASTALG == 0 only),
* fastTau = the primal step size (FASTALG == 0 only),
* fastLambda = the relaxation parameter of the fused Poisson algorithm (FASTALG == 1 only),
* fastAlpha = alphaM (PKMA), U (MBSREM) or 1 (BSREM) (FASTALG == 1 only),
* fastBeta = the regularization parameter of the fused prior (NLM or RDP). Zero skips the prior entirely
*            (always zero, and no prior compiled in, for BSREM),
* fastEpps = the small value used as the lower bound when positivity is enforced,
* fastPositivity = if 1, positivity is enforced,
* fastStep = if 0, this kernel behaves exactly as without FASTPDHG. Needed because the same kernel also computes
*            e.g. the sensitivity image and the power method, where no image update may be done,
* d_priorGradStore = the stored prior gradient (fastBeta * gradient) of the main volume, written when the gradient is computed and
*                    read when it is reused (FASTREGREUSE only, i.e. regEveryIter > 1),
* fastRegReuse = if 1, the stored prior gradient is reused instead of recomputing it (FASTREGREUSE only).
*
* OUTPUTS:
* d_OSEM = backprojection, or, when the fused PDHG step is used (fastStep = 1), the new image estimate
*******************************************************************************************************************************************/

#if defined(BP) && defined(CT)// START BP

#ifdef LAYEREDBP
#if defined(HELICAL)
#error LAYEREDBP does not support HELICAL
#endif
#if defined(METAL)
#define BPFORWTYPE metal::texture2d_array<float, metal::access::sample>
#define LAYFETCH(img, u, v, k) (img).sample(samplerForw, float2(u, v), uint(k)).r
#endif
#if defined(CUDA) || defined(HIP)
#define BPFORWTYPE IMAGE3D
#define LAYFETCH(img, u, v, k) tex2DLayered<float>(img, u, v, k)
#elif defined(OPENCL)
#define BPFORWTYPE __read_only image2d_array_t
#define LAYFETCH(img, u, v, k) read_imagef(img, samplerIm, (float4)(u, v, CFLOAT(k), 0.f)).w
#endif
#else
#define BPFORWTYPE IMTYPE
#endif

#if defined(BP) && defined(CT) && defined(NORM) && defined(USEIMAGES)
// Bilinear interpolation of the normalization-weighted detector data n * y at the normalized detector coordinates (px, py) of the projection
// plane pz. This makes the voxel-driven backprojection the counterpart of the forward projection that multiplies its output by n, i.e. A^T(n y)
// instead of n_nearest * interp(y). Clamp-to-edge semantics, same as the hardware texture sampler. y is fetched at the exact texel centres,
// where the linear filter returns the texel value.
DEVICE float interpNormWeighted(BPFORWTYPE d_forw, const int kLay, const CLGLOBAL float* CLRESTRICT d_norm, const float px, const float py, const float pz,
    const uint d_size_x, const uint d_sizey, const LONG d_nProjections) {
    const int sx = CINT(d_size_x);
    const int sy = CINT(d_sizey);
    const float cx = px * CFLOAT(d_size_x) - 0.5f;
    const float cy = py * CFLOAT(d_sizey) - 0.5f;
    const int xf = CINT(FLOOR(cx));
    const int yf = CINT(FLOOR(cy));
    const float wx1 = cx - CFLOAT(xf);
    const float wy1 = cy - CFLOAT(yf);
    const float wx[2] = { 1.f - wx1, wx1 };
    const float wy[2] = { 1.f - wy1, wy1 };
    const LONG indZ = CLONG_rtz(pz * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
    float result = 0.f;
    for (int jy = 0; jy < 2; jy++) {
        int yi = yf + jy;
        yi = yi < 0 ? 0 : (yi > sy - 1 ? sy - 1 : yi);
        for (int jx = 0; jx < 2; jx++) {
            int xi = xf + jx;
            xi = xi < 0 ? 0 : (xi > sx - 1 ? sx - 1 : xi);
            const float w = wx[jx] * wy[jy];
            const float u = (CFLOAT(xi) + 0.5f) / CFLOAT(d_size_x);
            const float v = (CFLOAT(yi) + 0.5f) / CFLOAT(d_sizey);
            float yk;
#ifdef LAYEREDBP
            yk = LAYFETCH(d_forw, u, v, kLay);
#elif defined(CUDA) || defined(HIP)
            yk = tex3D<float>(d_forw, u, v, pz);
#elif defined(METAL)
            yk = d_forw.sample(samplerForw, float3(u, v, pz)).r;
#else
            yk = read_imagef(d_forw, samplerIm, CFLOAT4(u, v, pz, 0.f)).w;
#endif
            result += w * d_norm[CLONG_rtz(xi) + CLONG_rtz(yi) * CLONG_rtz(d_size_x) + indZ] * yk;
        }
    }
    return result;
}
#endif

KERNEL2
void projectorType4Backward(
#if defined(METAL)
    SCALAR_PARAMS(scalarParams) BUF0
#else // Scalars
    const uint d_size_x
    , const uint d_sizey
#ifdef PYTHON
	, const float d_dPitchX, const float d_dPitchY
#else
	, const float2 d_dPitch
#endif
#ifdef HELICAL
    , const float r
#endif
#endif
#ifdef OFFSET
    , CONSTANT float* T BUF1
#endif
#if !defined(METAL) // Scalars
#ifdef PYTHON
	, const uint d_Nx, const uint d_Ny, const uint d_Nz
    , const float bx, const float by, const float bz
    , const float d_dx, const float d_dy, const float d_dz
#else
	, const uint3 d_N
    , const float3 b
    , const float3 d_d
#endif
    , const float kerroin
#endif
    , BPFORWTYPE d_forw TEX2
#ifdef FDK 
    , CONSTANT float* angle BUF3
#if !defined(METAL) // Scalar
    , const float DSC
    // Index of the first projection of the current measurement chunk in angle (largeDim, 0 otherwise)
    , const LONG d_angleOffset
    // Total number of projections, used by the FDK angular scaling (d_nProjections only covers the current chunk with largeDim)
    , const LONG d_nProjectionsFDK
#endif
#endif
    , CLGLOBAL float* CLRESTRICT d_OSEM BUF4
#if defined(USEGLOBAL)
	, const CLGLOBAL float* CLRESTRICT d_xyz BUF5
    , const CLGLOBAL float* CLRESTRICT d_uv BUF6
#else
    , CONSTANT float* d_xyz BUF5
    , CONSTANT float* d_uv BUF6
#endif
#ifdef PROJWINDOW
#if defined(METAL)
    , const CLGLOBAL int* d_projWindow BUF10
#else
    , const CLGLOBAL int* CLRESTRICT d_projWindow
#endif
#endif
    , CLGLOBAL float* CLRESTRICT d_Summ BUF7
#ifdef NORM
    , const CLGLOBAL float* CLRESTRICT d_norm BUF8
#endif
#if !defined(METAL) // Scalar 
    , const uchar no_norm
#endif
#ifdef USEIMAGES
#ifdef MASKBP // TODO replace with MASKBPTYPE
#ifdef MASKBP3D
    , IMAGE3D maskBP TEX9
#else
    , IMAGE2D maskBP TEX9
#endif
#endif
#else
#ifdef MASKBP
    , const CLGLOBAL uchar* CLRESTRICT maskBP TEX9
#endif
#endif
#if !defined(METAL) // Scalars
    , const LONG d_nProjections
    , const int ii
#endif
#ifdef FASTPDHG // START FASTPDHG
#if FASTALG == 0
    , CLGLOBAL float* CLRESTRICT d_U BUF11
#endif
#if FASTPRECOND > 0
    , const CLGLOBAL float* CLRESTRICT d_precond BUF13
#endif
#ifdef FASTNLM
    , IMAGE3D d_imNLM TEX11
    , CONSTANT float* d_gaussian BUF17
#ifdef NLMREF
    , IMAGE3D d_urefNLM TEX12
#endif
#if !defined(METAL)
    // The NLM parameters (h, gamma, p, q, c, adaptive constant) are always passed as a fixed block so the host does not need matching NLTYPE conditionals.
    , const float fastNLMh, const float fastNLMgamma, const float fastNLMp, const float fastNLMq, const float fastNLMc, const float fastNLMs
#endif
#endif
#ifdef FASTRDP
    , IMAGE3D d_imNLM TEX11
#ifdef FASTRDPCORNERS
    , CONSTANT float* d_swWeight BUF17
#endif
#if !defined(METAL)
    , const float fastRDPgamma
#endif
#ifdef PRIORREF
    , IMAGE3D d_urefNLM TEX12
#endif
#endif // FASTRDP
#ifdef FASTGGMRF
    , IMAGE3D d_imNLM TEX11
    , CONSTANT float* d_swWeight BUF17
#if !defined(METAL)
    , const float fastGGMRFp, const float fastGGMRFq, const float fastGGMRFc, const float fastGGMRFpqc
#endif
#endif // FASTGGMRF
#ifdef FASTHYPER
    , IMAGE3D d_imNLM TEX11
    , CONSTANT float* d_swWeight BUF17
#if !defined(METAL)
    , const float fastHYPERsigma
#endif
#endif // FASTHYPER
#ifdef FASTTV
    , IMAGE3D d_imNLM TEX11
#if !defined(METAL)
    , const float fastTVsigma
    , const float fastTVsmooth
#endif
#endif // FASTTV
#if !defined(METAL)
#if FASTALG == 0
    , const float fastTheta, const float fastTau
#else
    , const float fastLambda, const float fastAlpha
#endif
    , const float fastBeta, const float fastEpps, const uchar fastPositivity
    // largeDim offsets
    , const LONG fastImOffset, const int fastPriorZOffset, const uchar fastStep
#endif
#ifdef FASTREGREUSE
    , CLGLOBAL float* CLRESTRICT d_priorGradStore BUF28
#if !defined(METAL)
    , const uchar fastRegReuse
#endif
#endif
#endif // END FASTPDHG
#if defined(METAL) && defined(FASTPDHG) && (defined(FASTNLMLOCAL) || defined(FASTSWLOCAL))
    , uint3 fastThreadgroupLane [[thread_position_in_threadgroup]]
    , uint3 fastThreadgroupPosition [[threadgroup_position_in_grid]]
#endif
#if defined(METAL)
    , uint3 temp_i [[thread_position_in_grid]] // global id
#endif
) {
#if defined(METAL) // Unpack scalar parameters
	UNPACK_SCALAR_PARAMS_4_BP(scalarParams);
#ifdef FDK
	const LONG d_angleOffset = CLONG_rtz(dSize5.x);
	const LONG d_nProjectionsFDK = CLONG_rtz(dSize5.y);
#endif
	int GID0 = temp_i.x;
	int GID1 = temp_i.y;
	int GID2 = temp_i.z;
#endif
#if defined(METAL) && defined(FASTPDHG)
  UNPACK_SCALAR_PARAMS_FASTPDHG(scalarParams);
#endif
#ifdef HELICAL
    const int nVoxels = NVOXELSHELICAL;
#else
    const int nVoxels = NVOXELS;
#endif
    const int3 i = MINT3(GID0, GID1, GID2 * nVoxels);

#ifdef PYTHON
	const uint3 d_N = make_uint3(d_Nx, d_Ny, d_Nz);
#endif
#if defined(FASTPDHG) && defined(FASTNLM) && defined(FASTNLMLOCAL) // START FASTNLMLOCAL
    // Cache the NLM neighborhood before the bounds check so the barrier is reached by all work-items. The
    // estimate is not written by this kernel (the update goes to d_OSEM), so the cache stays valid.
    LOCAL float lCacheF[NLM_TILEX * NLM_TILEY * NLM_TILEZ];
#ifdef NLMREF
    LOCAL float lCacheRefF[NLM_TILEX * NLM_TILEY * NLM_TILEZ];
#endif
    if (fastStep != 0u && fastBeta != FLOAT_ZERO && ii == 0
#ifdef FASTREGREUSE
        // The gradient is not computed when the stored one is reused, so the cache is not needed (uniform over the grid, the barrier is still reached by all)
        && fastRegReuse == 0u
#endif
        )
        fastFillNLMCache(lCacheF,
#ifdef NLMREF
            lCacheRefF,
#endif
            d_imNLM,
#ifdef NLMREF
            d_urefNLM,
#endif
            CINT(i.z), fastPriorZOffset,
            FAST_CACHE_COORDS
        );
    BARRIER
#endif // END FASTNLMLOCAL
#if defined(FASTPDHG) && defined(FASTSWLOCAL) // START FASTSWLOCAL
    LOCAL float lCacheSW[SW_TILEX * SW_TILEY * SW_TILEZ];
    if (fastStep != 0u && fastBeta != FLOAT_ZERO && ii == 0
#ifdef FASTREGREUSE
        // The gradient is not computed when the stored one is reused, so the cache is not needed (uniform over the grid, the barrier is still reached by all)
        && fastRegReuse == 0u
#endif
        )
        fastFillSWCache(lCacheSW, d_imNLM, CINT(i.z), fastPriorZOffset,
            FAST_CACHE_COORDS
        );
    BARRIER
#endif // END FASTSWLOCAL
    if (i.x >= d_N.x || i.y >= d_N.y || i.z >= d_N.z)
        return;
    size_t idx = GID0 + GID1 * d_N.x + GID2 * nVoxels * d_N.y * d_N.x;
#if defined(MASKBP) && !defined(MASKBP3D)
    if (ii == 0) {
		const int maskVal = readMaskBP(maskBP, i, d_N);
        if (maskVal == 0)
            return;
    }
#endif
#ifdef MASKBP3D
    // 3D mask: each z-plane of the voxel block has its own mask value, the block returns only if all of them are zero
    int maskZ[nVoxels];
    {
        bool anyMask = (ii != 0);
        for (int zz = 0; zz < nVoxels; zz++) {
            maskZ[zz] = 1;
            if (ii == 0) {
                if (i.z + zz < CINT(d_N.z)) {
                    const int3 iMask = MINT3(i.x, i.y, i.z + zz);
                    maskZ[zz] = readMaskBP(maskBP, iMask, d_N);
                }
                else
                    maskZ[zz] = 0;
                if (maskZ[zz] != 0)
                    anyMask = true;
            }
        }
        if (!anyMask)
            return;
    }
#endif
#ifdef PYTHON
	const float2 d_dPitch = make_float2(d_dPitchX, d_dPitchY);
	const float3 d_d = make_float3(d_dx, d_dy, d_dz);
	const float3 b = make_float3(bx, by, bz);
#endif
    float temp[nVoxels];
    float wSum[nVoxels];
    for (int zz = 0; zz < nVoxels; zz++) {
        temp[zz] = 0.f;
        if (no_norm == 0u)
            wSum[zz] = 0.f;
    }
    float3 dV = CFLOAT3(i) * d_d + d_d / 2.f + b;
    const float2 koko = MFLOAT2(CFLOAT(d_size_x) * d_dPitch.x, CFLOAT(d_sizey) * d_dPitch.y );
    const float2 indeksi = MFLOAT2(CFLOAT(d_size_x) / 2.f, CFLOAT(d_sizey) / 2.f );
#ifdef HELICAL
	const float thetaSpan = koko.x / r;
#endif
#ifdef PROJWINDOW
    // Only the projections in this range can reach the detector from this axial block
    const int kkEnd = d_projWindow[GID2 * 2 + 1];
    for (int kk = d_projWindow[GID2 * 2]; kk < kkEnd; kk++) {
#elif STYPE == 12
    for (int kk = 0; kk < d_nProjections; kk += 2) {
#else
    for (int kk = 0; kk < d_nProjections; kk++) {
#endif
        float3 d1, d2, d3;
        float3 s;
        d1 = CMFLOAT3(d_xyz[kk * 6 + 3], d_xyz[kk * 6 + 4], d_xyz[kk * 6 + 5]);
#ifdef HELICAL
        const float zMax = d1.z + koko.y / 2.f;
        const float zMin = d1.z - koko.y / 2.f;
        if (dV.z + d_d.z * (NVOXELSHELICAL - 1) > zMax || dV.z + d_d.z * (NVOXELSHELICAL - 1) < zMin)
            continue;
#endif
        s = CMFLOAT3(d_xyz[kk * 6], d_xyz[kk * 6 + 1], d_xyz[kk * 6 + 2]);
// TODO: Improve helical part
#ifdef HELICAL
	    const float angle = d_uv[kk];
        const float cosA = COSF(angle);
        const float sinA = SINF(angle);
        const float xc = d1.x - r * cosA;
        const float yc = d1.y + r * sinA;
        const float pz = (CFLOAT(kk) + 0.5f) / CFLOAT(d_nProjections);
        float3 v = dV - s;
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NVOXELSHELICAL
#endif
        for (int zz = 0; zz < NVOXELSHELICAL; zz++) {
            const uint ind = i.z + zz;
            if (ind >= d_N.z)
                break;
#if NVOXELSHELICAL > 1
            int3 ii = {0, 0, zz};
            dV = CFLOAT3(i + ii) * d_d + d_d / 2.f + b;
            v = dV - s;
            if (dV.z > zMax || dV.z < zMin) {
                // v.z += d_d.z;
                continue;
            }
#endif
            float theta = 0.f;
            float3 intersection;
            int hit = rayArcIntersection(s, v, xc, yc, r, cosA, sinA, zMin, zMax, thetaSpan, &theta, &intersection);
            if (hit == 0)
                continue;
            float px, py;
            normalizeCurvedCoordinates(intersection, zMin, zMax, thetaSpan,	theta, &px, &py);
            float yVar = 0.f;
            if (px > 1.f || py > 1.f || pz > 1.f || px < 0.f || py < 0.f || pz < 0.f)
                continue;
#if defined(USEIMAGES) && defined(NORM)
            yVar = interpNormWeighted(d_forw, kk, d_norm, px, py, pz, d_size_x, d_sizey, d_nProjections);
#elif defined(USEIMAGES)
#if defined(CUDA) || defined(HIP)
            yVar = tex3D<float>(d_forw, px, py, pz);
#elif defined(METAL)
            yVar = d_forw.sample(samplerForw, float3(px, py, pz)).r;
#else
            yVar = read_imagef(d_forw, samplerIm, CFLOAT4(px, py, pz, 0.f)).w;
#endif
#else
            const LONG indX = CLONG_rtz(px * CFLOAT(d_size_x));
            const LONG indY = CLONG_rtz(py * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
            const LONG indZ = CLONG_rtz(pz * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
            yVar = d_forw[indX + indY + indZ];
#endif
#if defined(NORM) && !defined(USEIMAGES)
            const LONG indX = CLONG_rtz(px * CFLOAT(d_size_x));
            const LONG indY = CLONG_rtz(py * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
            const LONG indZ = CLONG_rtz(pz * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
            yVar *= d_norm[indX + indY + indZ];
#endif
            const float L = DISTANCE(intersection, s);
            const float l1 = dot(v, v);
            const float weight = (L * L * L) / (l1)*kerroin;
            temp[zz] += yVar * weight;
            if (no_norm == 0u)
                wSum[zz] += weight;
            // v.z += d_d.z;
        }
#else
	// This part could be slightly improved with precomputation but the benefits are rather marginal
#if defined(PITCH)
        const float3 apuX = CMFLOAT3(d_uv[kk * NA], d_uv[kk * NA + 1], d_uv[kk * NA + 2]) * indeksi.x;
        const float3 apuY = CMFLOAT3(d_uv[kk * NA + 3], d_uv[kk * NA + 4], d_uv[kk * NA + 5]) * indeksi.y;
#else
        const float3 apuX = MFLOAT3(indeksi.x * d_uv[kk * NA], indeksi.x * d_uv[kk * NA + 1], 0.f);
        const float3 apuY = MFLOAT3(0.f, 0.f, indeksi.y * d_dPitch.y);
#endif
        d2 = apuX - apuY;
        d3 = d1 - apuX - apuY;
        const float3 normX = NORMALIZE(apuX) / koko.x;
        const float3 normY = NORMALIZE(apuY) / koko.y;
        const float3 cP = CROSS(d2, d3 - d1);
        const float pz = (CFLOAT(kk) + 0.5f) / CFLOAT(d_nProjections);
        const float dApu = d_d.z * cP.z;
#ifdef PARALLEL
        // Parallel beam: all rays of projection kk are parallel to dirP = (detector centre - source centre) (the source is shifted with
        // the detector pixel, see getDetectorCoordinatesCT). The ray through a voxel is therefore dV + dirP * t. The ray origin s is
        // moved to the voxel of the first z-plane of this block and shifted by d_d.z per z-plane, so no loop over the detector pixels is needed
        const float3 dirP = NORMALIZE(d1 - s);
        s = dV;
#endif
        float upperPart = dot(cP, s - d1);
#if defined(PARALLEL) && !defined(FDK)
        // Constant per projection. |cP| = 2 * indeksi.x * indeksi.y * pixelArea, and |dot(cP, dirP)| / (2 * indeksi.x * indeksi.y) is the area of the
        // detector pixel perpendicular to the ray, so the weight is voxelVolume / (pixelArea perpendicular to the ray)
        const float kerroinP = (d_d.x * d_d.y * d_d.z) * (2.f * indeksi.x * indeksi.y) / FABS(dot(cP, dirP));
#elif !defined(PARALLEL) && !defined(FDK)
        // Exact per-projection scaling. cP = CROSS(d2, d3 - d1) = -2 * CROSS(apuX, apuY), so |cP| = 2 * indeksi.x * indeksi.y * pixelArea
        // and |upperPart| / |cP| is the perpendicular distance from the source to the detector plane. Hence
        // voxelVolume / (pixelArea * sourceToDetector) = (d_d.x * d_d.y * d_d.z) * (2 * indeksi.x * indeksi.y) / |upperPart|
        // This is valid for custom detector vectors (PITCH), tilted detectors and per-projection source-detector distances
        const float kerroinP = (d_d.x * d_d.y * d_d.z) * (2.f * indeksi.x * indeksi.y) / FABS(upperPart);
#endif
#ifdef PARALLEL
        const float3 v = dirP;
        const float lowerPart = -dot(v, cP);
#else
        float3 v = dV - s;
        float lowerPart = -dot(v, cP);
#ifndef USEMAD
        const float vApu = v.x * v.x + v.y * v.y;
#else
        const float vApu = FMAD(v.x, v.x, v.y * v.y);
#endif
#endif
#if STYPE == 12
        float3 d1_2, d2_2, d3_2;
        float3 s_2;
        const int uu = kk + 1;
        s_2 = CMFLOAT3(d_xyz[uu * 6], d_xyz[uu * 6 + 1], d_xyz[uu * 6 + 2]);
        d1_2 = CMFLOAT3(d_xyz[uu * 6 + 3], d_xyz[uu * 6 + 4], d_xyz[uu * 6 + 5]);
#if defined(PITCH)
        const float3 apuX_2 = CMFLOAT3(d_uv[uu * NA], d_uv[uu * NA + 1], d_uv[uu * NA + 2]) * indeksi.x;
        const float3 apuY_2 = CMFLOAT3(d_uv[uu * NA + 3], d_uv[uu * NA + 4], d_uv[uu * NA + 5]) * indeksi.y;
#else
        const float3 apuX_2 = MFLOAT3(indeksi.x * d_uv[uu * NA], indeksi.x * d_uv[uu * NA + 1], 0.f);
        const float3 apuY_2 = MFLOAT3(0.f, 0.f, indeksi.y * d_dPitch.y);
#endif
        d2_2 = apuX_2 - apuY_2;
        d3_2 = d1_2 - apuX_2 - apuY_2;
        const float3 normX_2 = NORMALIZE(apuX_2) / koko.x;
        const float3 normY_2 = NORMALIZE(apuY_2) / koko.y;
        const float3 cP_2 = CROSS(d2_2, d3_2 - d1_2);
        const float pz_2 = (CFLOAT(uu) + 0.5f) / CFLOAT(d_nProjections);
        const float dApu_2 = d_d.z * cP_2.z;
#ifdef PARALLEL
        const float3 dirP_2 = NORMALIZE(d1_2 - s_2);
        s_2 = dV;
#endif
        float upperPart_2 = dot(cP_2, s_2 - d1_2);
#if defined(PARALLEL) && !defined(FDK)
        const float kerroinP_2 = (d_d.x * d_d.y * d_d.z) * (2.f * indeksi.x * indeksi.y) / FABS(dot(cP_2, dirP_2));
#elif !defined(PARALLEL) && !defined(FDK)
        const float kerroinP_2 = (d_d.x * d_d.y * d_d.z) * (2.f * indeksi.x * indeksi.y) / FABS(upperPart_2);
#endif
#ifdef PARALLEL
        const float3 v_2 = dirP_2;
        const float lowerPart_2 = -dot(v_2, cP_2);
#else
        float3 v_2 = dV - s_2;
        float lowerPart_2 = -dot(v_2, cP_2);
#ifndef USEMAD
        const float vApu_2 = v_2.x * v_2.x + v_2.y * v_2.y;
#else
        const float vApu_2 = FMAD(v_2.x, v_2.x, v_2.y * v_2.y);
#endif
#endif
#endif
#if !defined(__CUDACC__) && !defined(__HIPCC__)
#pragma unroll NVOXELS
#endif
        for (int zz = 0; zz < NVOXELS; zz++) {
            const uint ind = i.z + zz;
            if (ind >= d_N.z)
                break;
            const float t = DIVIDE(upperPart, lowerPart);
#ifndef USEMAD
            float3 p = s + v * t;
#else
            float3 p = FMAD3(t, v, s);
#endif
#ifndef PARALLEL
#ifndef USEMAD
            const float l1 = vApu + v.z * v.z;
#else
            const float l1 = FMAD(v.z, v.z, vApu);
#endif
#endif
#ifdef FDK
#ifdef PARALLEL
            // Parallel beam: no distance weighting (magnification 1). Valid for 180 and 360 degree parallel scans, the 0.5 is the same
            // ramp filter normalisation as in the cone beam branch below with fdkMag = 1
            const float weight = (M_PI_F / (CFLOAT(d_nProjectionsFDK) * d_dPitch.x)) * 0.5f;
#else
            // FDK distance weight (SAD_k / U)^2 from the actual source position s of this projection (not from the projection angle):
            // SAD_k^2 = s.x^2 + s.y^2 and U, the distance of the voxel from the source along the central ray (the direction from the
            // source to the axis of rotation through the origin), U = (SAD_k^2 - dV.x * s.x - dV.y * s.y) / SAD_k. This is valid for any
            // rotation direction, start angle, source orbit radius and detector axis orientation (custom coordinates)
            float weight = s.x * s.x + s.y * s.y;
            // Magnification SDD_k / SAD_k of this projection: SDD_k = (d1 - s) . (-s) / SAD_k (d1 = detector centre)
            const float fdkMag = -((d1.x - s.x) * s.x + (d1.y - s.y) * s.y) / weight;
            weight = weight / (weight - dV.x * s.x - dV.y * s.y);
            // The ramp filter of rampFilt() is 2|f| (f in cycles per detector sample, i.e. normalized to 1 at the Nyquist frequency). The
            // FDK needs |nu| in cycles per mm in the plane of the axis of rotation, |nu| = |f| * magnification / dPitch. Together with the
            // factor pi / N of the 360 degree angular integration (Parker weights include the actual angular step) this gives the
            // constant pi / (N * dPitch) * magnification / 2
            weight = (weight * weight) * (M_PI_F / (CFLOAT(d_nProjectionsFDK) * d_dPitch.x)) * (0.5f * fdkMag);
#endif
#elif defined(PARALLEL)
            const float weight = kerroinP;
#else
            const float L = DISTANCE(p, s);
            const float weight = (L * L * L) / (l1)*kerroinP;
#endif
            p -= d3;
            float px = dot(p, normX);
            float py = dot(p, normY);
            float yVar = 0.f;
#ifdef USEIMAGES
            const bool onDet = px <= 1.f && py <= 1.f && pz <= 1.f && px >= 0.f && py >= 0.f && pz >= 0.f;
#else
            const bool onDet = px < 1.f && py < 1.f && pz < 1.f && px >= 0.f && py >= 0.f && pz >= 0.f;
#endif
#if defined(USEIMAGES) && defined(NORM)
            if (onDet)
                yVar = interpNormWeighted(d_forw, kk, d_norm, px, py, pz, d_size_x, d_sizey, d_nProjections);
#elif defined(USEIMAGES)
#ifdef LAYEREDBP
            if (onDet)
                yVar = LAYFETCH(d_forw, px, py, kk);
#elif defined(CUDA) || defined(HIP)
            if (onDet)
                yVar = tex3D<float>(d_forw, px, py, pz);
#elif defined(METAL)
            if (onDet)
                yVar = d_forw.sample(samplerForw, float3(px, py, pz)).r;
#else
            if (onDet)
                yVar = read_imagef(d_forw, samplerIm, CFLOAT4(px, py, pz, 0.f)).w;
#endif
#else
            if (onDet) {
                const LONG indX = CLONG_rtz(px * CFLOAT(d_size_x));
                const LONG indY = CLONG_rtz(py * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
                const LONG indZ = CLONG_rtz(pz * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
                yVar = d_forw[indX + indY + indZ];
            }
#endif
#if defined(NORM) && !defined(USEIMAGES)
            if (px < 1.f && py < 1.f && pz < 1.f && px >= 0.f && py >= 0.f && pz >= 0.f) {
				const LONG indX = CLONG_rtz(px * CFLOAT(d_size_x));
				const LONG indY = CLONG_rtz(py * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
				const LONG indZ = CLONG_rtz(pz * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
				yVar *= d_norm[indX + indY + indZ];
            }
            else
                yVar = 0.f;
#endif
#if STYPE == 12
            const float t_2 = DIVIDE(upperPart_2, lowerPart_2);
#ifndef USEMAD
            float3 p_2 = s_2 + v_2 * t_2;
#else
            float3 p_2 = FMAD3(t_2, v_2, s_2);
#endif
#ifdef PARALLEL
#ifdef FDK
            const float weight_2 = weight;
#else
            const float weight_2 = kerroinP_2;
#endif
#else
#ifndef USEMAD
            const float l1_2 = vApu_2 + v_2.z * v_2.z;
#else
            const float l1_2 = FMAD(v_2.z, v_2.z, vApu_2);
#endif
            const float L_2 = DISTANCE(p_2, s_2);
#ifndef FDK
            const float weight_2 = (L_2 * L_2 * L_2) / (l1_2)*kerroinP_2;
#else
            const float weight_2 = (L_2 * L_2 * L_2) / (l1_2)*kerroin;
#endif
#endif
            p_2 -= d3_2;
            float px_2 = dot(p_2, normX_2);
            float py_2 = dot(p_2, normY_2);
            float yVar_2 = 0.f;
#ifdef USEIMAGES
            const bool onDet_2 = px_2 <= 1.f && py_2 <= 1.f && pz_2 <= 1.f && px_2 >= 0.f && py_2 >= 0.f && pz_2 >= 0.f;
#else
            const bool onDet_2 = px_2 < 1.f && py_2 < 1.f && pz_2 < 1.f && px_2 >= 0.f && py_2 >= 0.f && pz_2 >= 0.f;
#endif
#if defined(USEIMAGES) && defined(NORM)
            if (onDet_2)
                yVar_2 = interpNormWeighted(d_forw, uu, d_norm, px_2, py_2, pz_2, d_size_x, d_sizey, d_nProjections);
#elif defined(USEIMAGES)
#ifdef LAYEREDBP
            if (onDet_2)
                yVar_2 = LAYFETCH(d_forw, px_2, py_2, uu);
#elif defined(CUDA) || defined(HIP)
            if (onDet_2)
                yVar_2 = tex3D<float>(d_forw, px_2, py_2, pz_2);
#elif defined(METAL)
            if (onDet_2)
                yVar_2 = d_forw.sample(samplerForw, float3(px_2, py_2, pz_2)).r;
#else
            if (onDet_2)
                yVar_2 = read_imagef(d_forw, samplerIm, CFLOAT4(px_2, py_2, pz_2, 0.f)).w;
#endif
#else
            if (onDet_2) {
                const LONG indX = CLONG_rtz(px_2 * CFLOAT(d_size_x));
                const LONG indY = CLONG_rtz(py_2 * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
                const LONG indZ = CLONG_rtz(pz_2 * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
                yVar_2 = d_forw[indX + indY + indZ];
            }
#endif
#if defined(NORM) && !defined(USEIMAGES)
            if (px_2 < 1.f && py_2 < 1.f && pz_2 < 1.f && px_2 >= 0.f && py_2 >= 0.f && pz_2 >= 0.f) {
                const LONG indX_2 = CLONG_rtz(px_2 * CFLOAT(d_size_x));
                const LONG indY_2 = CLONG_rtz(py_2 * CFLOAT(d_sizey)) * CLONG_rtz(d_size_x);
                const LONG indZ_2 = CLONG_rtz(pz_2 * CFLOAT(d_nProjections)) * CLONG_rtz(d_sizey) * CLONG_rtz(d_size_x);
                yVar_2 *= d_norm[indX_2 + indY_2 + indZ_2];
            }
            else
                yVar_2 = 0.f;
#endif
#endif
#ifdef OFFSET
            float TT;
            float Tloc = T[kk];
            if (Tloc > koko.x / 2.f) {
                px = FABS(px - 1.f);
                // px = (1.f - px);
                TT = koko.x - Tloc;
            }
            else
                TT = Tloc;
            // if (px < 0.5f)
                // px = fabs(px - 1.f);
                // px = (1.f - px);
            // TT *= 2.0f;
            px *= koko.x;
            px -= TT;
#if STYPE == 12
            float TT_2;
            float Tloc_2 = T[uu];
            if (Tloc_2 > koko.x / 2.f) {
                px_2 = FABS(px_2 - 1.f);
                TT_2 = koko.x - Tloc_2;
            }
            else
                TT_2 = Tloc_2;
            // TT_2 *= .5f;
            px_2 *= koko.x;
            px_2 -= TT_2;
#endif
#endif
            float w = 1.f;
#if STYPE == 12
            float w_2 = 1.f;
            if (onDet || onDet_2) {
#else
            if (onDet) {
#endif
#ifdef OFFSET
#if STYPE == 12
                if (px_2 <= TT_2 && px_2 >= -TT_2) {
                    w_2 = .5f * (1.f + SINF(M_PI_F * px_2 / (TT_2 * 2.f)));
                }
                else if (px_2 < -TT_2) {
                    w_2 = 0.f;
                }
#endif
                if (px <= TT && px >= -TT) {
#ifdef OFFSETSQRT
                    // Square root of the redundancy weight: sqrt(.5f * (1 + sin(a))) = sin(a / 2 + pi / 4)
                    w = SINF(M_PI_F * (px + TT) / (TT * 4.f));
#else
                    w = .5f * (1.f + SINF(M_PI_F * px / (TT * 2.f)));
#endif
                    // w = (.5f * (SINF((M_PI_F * atan2(px, R)) / (2.f * atan2(TT, R))) + 1.f));
                }
                else if (px < -TT) {
                    w = 0.f;
                }
#endif
#if STYPE == 12
                temp[zz] += ((w * yVar * weight + w_2 * yVar_2 * weight_2) / (w + w_2));
                if (no_norm == 0u)
                    wSum[zz] += (w * weight * (onDet ? 1.f : 0.f) + w_2 * weight_2 * (onDet_2 ? 1.f : 0.f)) / (w + w_2);
#else
                temp[zz] += w * yVar * weight;
                if (no_norm == 0u)
                    wSum[zz] += w * weight;
#endif
            }
#ifdef PARALLEL
            // The ray direction is constant, the ray origin moves one voxel up in z
            s.z += d_d.z;
            upperPart += dApu;
#else
            v.z += d_d.z;
            lowerPart -= dApu;
#endif
#if STYPE == 12
#ifdef PARALLEL
            s_2.z += d_d.z;
            upperPart_2 += dApu_2;
#else
            v_2.z += d_d.z;
            lowerPart_2 -= dApu_2;
#endif
#endif
        }
#endif
    }

	// Start the fastPDHG computations
#ifdef FASTPDHG // START FASTPDHG
    if (fastStep != 0u) {
#if defined(MASKBP3D)
        // The fused update has no mask, so the values of the masked voxels of this thread are stored here and restored after the update
        float keepOSEM[nVoxels];
#if FASTALG == 0
        float keepU[nVoxels];
#endif
        float keepSumm[nVoxels];
        {
            size_t idxK = idx;
            for (int zz = 0; zz < nVoxels; zz++) {
                if (i.z + zz >= CINT(d_N.z))
                    break;
                if (maskZ[zz] == 0) {
                    keepOSEM[zz] = d_OSEM[idxK + fastImOffset];
#if FASTALG == 0
                    keepU[zz] = d_U[idxK];
#endif
                    if (no_norm == 0u)
                        keepSumm[zz] = d_Summ[idxK];
                }
                idxK += d_N.y * d_N.x;
            }
        }
#endif
        fastPDHGUpdate(temp, wSum, i, idx, d_N, nVoxels, no_norm, ii,
#if defined(FASTNLMLOCAL) || defined(FASTSWLOCAL)
            FAST_LOCAL_COORDS,
#endif
            fastImOffset, fastPriorZOffset,
#if FASTALG == 0
            d_U,
#endif
            d_OSEM, d_Summ,
#if FASTPRECOND > 0
            d_precond,
#endif
#ifdef FASTNLM
            d_gaussian,
#ifdef FASTNLMLOCAL
            lCacheF,
#ifdef NLMREF
            lCacheRefF,
#endif
#else
            d_imNLM,
#ifdef NLMREF
            d_urefNLM,
#endif
#endif
            fastNLMh,
#if NLTYPE >= 3
            fastNLMgamma,
#endif
#if NLTYPE == 6
            fastNLMp, fastNLMq, fastNLMc,
#endif
#ifdef NLMADAPTIVE
            fastNLMs,
#endif
#endif // FASTNLM
#ifdef FASTSWLOCAL
            lCacheSW,
#endif
#ifdef FASTRDP
            d_imNLM,
#ifdef FASTRDPCORNERS
            d_swWeight,
#endif
            fastRDPgamma,
#ifdef PRIORREF
            d_urefNLM,
#endif
#endif // FASTRDP
#ifdef FASTGGMRF
            d_imNLM,
            d_swWeight,
            fastGGMRFp, fastGGMRFq, fastGGMRFc, fastGGMRFpqc,
#endif // FASTGGMRF
#ifdef FASTHYPER
            d_imNLM,
            d_swWeight,
            fastHYPERsigma,
#endif // FASTHYPER
#ifdef FASTTV
            d_imNLM,
            fastTVsigma,
            fastTVsmooth,
#endif // FASTTV
#if FASTALG == 0
            fastTheta, fastTau,
#else
            fastLambda, fastAlpha,
#endif
            fastBeta, fastEpps, fastPositivity
#ifdef FASTREGREUSE
            , d_priorGradStore, fastRegReuse
#endif
            );
#if defined(MASKBP3D)
        {
            size_t idxK = idx;
            for (int zz = 0; zz < nVoxels; zz++) {
                if (i.z + zz >= CINT(d_N.z))
                    break;
                if (maskZ[zz] == 0) {
                    d_OSEM[idxK + fastImOffset] = keepOSEM[zz];
#if FASTALG == 0
                    d_U[idxK] = keepU[zz];
#endif
                    if (no_norm == 0u)
                        d_Summ[idxK] = keepSumm[zz];
                }
                idxK += d_N.y * d_N.x;
            }
        }
#endif
        return;
    }
#endif // END FASTPDHG
    for (int zz = 0; zz < nVoxels; zz++) {
        const uint ind = i.z + zz;
        if (ind >= d_N.z)
            break;
#ifdef MASKBP3D
        if (maskZ[zz] != 0) {
#endif
            d_OSEM[idx] += temp[zz];

            if (no_norm == 0u)
                d_Summ[idx] = wSum[zz];
#ifdef MASKBP3D
        }
#endif
        idx += d_N.y * d_N.x;
    }
}
#endif // END BP
