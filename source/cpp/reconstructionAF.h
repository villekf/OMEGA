/******************************************************************************************************************************************
* Matrix free computations for OMEGA.
* This is the main reconstruction file for ArrayFire reconstruction. Can utilize OpenCL, CUDA/HIP, or Metal as the backend. All the main 
* operations are performed in this file.
* Unlike the non-OpenCL versions, this one uses (32-bit) floats and thus can be slightly more inaccurate.
*
* Copyright (C) 2019-2026 Ville-Veikko Wettenhovi
*
* This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
*
* This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
******************************************************************************************************************************************/
#pragma once
#define AFTYPE afHost
#include "functions.hpp"
#ifdef MATLAB
#include "mfunctions.h"
#endif
#include "subiterStep.h"
#include "computeForwardProject.h"
#include "iterStep.h"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <random>
#include <vector>

/// <summary>
/// Loads one subset of a TOF-resolved randoms/scatter term to the device. The layout is the same as with the TOF measurements, i.e. the TOF bin is
/// the slow index and each bin has the data of the subset in the same order as the measurements
/// </summary>
/// <param name="sc_ra the TOF-resolved randoms/scatter data (all bins)"></param>
/// <param name="n number of elements of the subset in one TOF bin"></param>
/// <param name="start offset of the subset in the first TOF bin"></param>
/// <param name="binStride number of elements in one TOF bin of the whole data (kokoNonTOF)"></param>
/// <param name="nBins number of TOF bins"></param>
/// <returns>The subset data (n * nBins elements, bin is the slow index)</returns>
template <typename R>
inline af::array loadTOFAdditive(const R* sc_ra, const int64_t n, const size_t start, const size_t binStride, const int64_t nBins) {
	af::array out = af::constant(0.f, static_cast<dim_t>(n) * static_cast<dim_t>(nBins), f32);
	for (int64_t to = 0; to < nBins; to++)
		out(af::seq(static_cast<double>(n * to), static_cast<double>(n * (to + 1) - 1))) = af::array(n, &sc_ra[start + binStride * to], AFTYPE).as(f32);
	return out;
}

/// <summary>
/// Start (in elements, TOF bin 0) of subset nInd of timestep t in TOF sinogram data ordered as
/// [non-TOF measurements, TOF bins, timesteps]. pituus is cumulative over all timesteps, i.e. it already
/// contains the start of the timestep in non-TOF units, so the frame-local offset is used and the frame
/// start is kokoTOF * t.
/// </summary>
inline size_t tofSubsetStart(const int64_t* pituus, const int64_t nInd, const uint32_t t, const uint32_t subsets, const int64_t scale, const size_t kokoTOF) {
	return static_cast<size_t>((pituus[nInd] - pituus[static_cast<int64_t>(t) * subsets]) * scale) + kokoTOF * static_cast<size_t>(t);
}

/// <summary>
/// The main reconstruction function. This function performs all the image reconstruction duties. First it transfers the
/// necessary variables and builds the necessary kernels. After this, it performs any necessary precomputations and then
/// performs the image reconstruction with all the selected features. All the image reconstruction procedures are 
/// performed on the device (GPU). When the computations are done, the results are transfered back to host.
/// </summary>
/// <param name="z_det the z coordinates for the detectors (PET and SPECT) or the directional vectors for the detector panel pixels (CT)"></param>
/// <param name="x the x/y/z coordinates for the detectors (PET and SPECT) or source and detector (CT). z-coordinate applies only for CT"></param>
/// <param name="Sin measurement data (sinogram or projection images)"></param>
/// <param name="sc_ra randoms and/or scatter data. Input nullptr if no randoms/scatter correction."></param>
/// <param name="inputScalars various scalar parameters defining the build and projection parameters"></param>
/// <param name="device selected device number"></param>
/// <param name="pituus cumulative sum of the number of measurements/sinograms/projection images per subset. Has to start at 0"></param>
/// <param name="w_vec specifies algorithm and prior parameters"></param>
/// <param name="MethodList specifies the algorithms and priors used"></param>
/// <param name="header_directory the path to the kernel and header files"></param>
/// <param name="x0 Initial value(s), in case of multi-resolution reconstruction should contain ALL volumes"></param>
/// <param name="cell mxArray where the output is stored (only used in MATLAB/Octave reconstruction), otherwise the output (float*) pointer array for the reconstructions"></param>
/// <param name="FPcell mxArray where the forward projections are stored (only used in MATLAB/Octave reconstruction), otherwise the (float*) pointer array for the forward projections (optional)"></param>
/// <param name="atten attenuation correction images (optional)"></param>
/// <param name="norm normalization correction data (optional)"></param>
/// <param name="extraCorr additional correction vector (optional)"></param>
/// <param name="size_gauss For PSF, the length of the Gaussian kernel vector (optional, required for PSF)"></param>
/// <param name="xy_index subset indices for subset types 3, 6 and 7, x/y dimensions (optional, depends on the selected subset type)"></param>
/// <param name="z_index same as above but for z dimension (optional, depends on the selected subset type)"></param>
/// <param name="residual float* pointer to optional primal-dual gap values, valid only for PDHG type algorithms"></param>
/// <param name="L detector numbers for each ray/LOR. Used by raw data (optional, required for raw data)"></param>
/// <param name="n_rekos Number of selected reconstruction algorithms. NOT USED AT THE MOMENT! (optional)"></param>
/// <returns></returns>
template <typename T, typename F, typename R>
int reconstructionAF(const float* z_det, const float* x, const F* Sin, const R* sc_ra, scalarStruct inputScalars, const uint32_t device,
    const int64_t* pituus, Weighting& w_vec, RecMethods& MethodList, const char* header_directory, const float* x0, T* cell, 
    T* FPcell = nullptr, const float* atten = nullptr, const float* norm = nullptr, const float* extraCorr = nullptr, const size_t size_gauss = 0,
	const uint32_t* xy_index = nullptr, const uint16_t* z_index = nullptr, float* residual = nullptr, const uint16_t* L = nullptr, uint32_t n_rekos = 1) {

	if (DEBUG) {
		mexPrint("start\n");
	}
#ifdef CPU
	// The CPU projector has no per-event TOF bin, it would write all the TOF bins into a one-bin buffer
	if (inputScalars.listmode && inputScalars.TOF) {
		mexPrint("List-mode TOF reconstruction is not supported with the CPU implementation!");
		return -1;
	}
	// The CPU projector never offsets the measurements, coordinates or corrections by the time step
	if (inputScalars.Nt > 1) {
		mexPrint("Dynamic (multi-frame) reconstruction is not supported with the CPU implementation!");
		return -1;
	}
	// Raw (non-list-mode) data needs the detector pair list L, which the CPU projector does not read (the same raw/list-mode distinction
	// as the GPU, where the detector pairs are used if and only if raw == 1 and listmode != 1, see ProjectorClass.h)
	if (inputScalars.raw && inputScalars.listmode != 1) {
		mexPrint("Raw data reconstruction is not supported with the CPU implementation!");
		return -1;
	}
	// Only the improved Siddon projector (projector type 1/11) is implemented on the CPU
	if (inputScalars.FPType != 1 || inputScalars.BPType != 1) {
		mexPrint("Only projector type 1 (improved Siddon) is supported with the CPU implementation!");
		return -1;
	}
	// The CPU projector computes the linear voxel indices in signed 32-bit integers (e.g. the voxel index of the axis-parallel rays in
	// perpendicular_elements_par), i.e. the image can have at most INT32_MAX voxels
	{
		const uint64_t nVoxelsCPU = static_cast<uint64_t>(inputScalars.Nx[0]) * static_cast<uint64_t>(inputScalars.Ny[0]) * static_cast<uint64_t>(inputScalars.Nz[0]);
		if (nVoxelsCPU > static_cast<uint64_t>(INT32_MAX)) {
			mexPrintBase("The CPU projector supports at most %u voxels (Nx * Ny * Nz). Use a GPU implementation for larger images.\n", static_cast<uint32_t>(INT32_MAX));
			return -1;
		}
	}
#endif
	// The sensitivity image of list-mode PET data is computed over all detector pairs, but the measurement-based attenuation has one value
	// for each measurement (event), i.e. it would be indexed past its end. SPECT attenuation is always an image and CT has no list-mode
	if (!inputScalars.CT && !inputScalars.SPECT && inputScalars.listmode > 0 && inputScalars.computeSensImag && inputScalars.attenuation_correction &&
		!inputScalars.CTAttenuation) {
		mexPrint("List-mode reconstruction cannot compute the sensitivity image with measurement-based attenuation (CT_attenuation = false). Use an attenuation image (CT_attenuation = true) or disable the computation of the sensitivity image (compute_sensitivity_image = false).");
		return -1;
	}
	int curDev = af::getDevice();
	if (curDev != device)
		af::setDevice(device);

	if (inputScalars.verbose >= 3 || DEBUG) {
		mexPrintVar("Compute device set using device number ", af::getDevice());
	}

	// Struct containing ArrayFire arrays containing the image estimates and other necessary vectors/matrices
	AF_im_vectors vec;
	float* apuF, *apuM = nullptr, *apuU = nullptr, *apuD = nullptr;
	// Owners of the largeDim host buffers, so that early returns do not leak them. apuM, apuU and apuD point to these
	std::vector<float> apuMVec, apuUVec, apuDVec;
	// Leading halo of the next chunk for the priors (largeDim)
	std::vector<float> apuPr;


	if (MethodList.COSEM || MethodList.ACOSEM || MethodList.OSLCOSEM > 0 || MethodList.ECOSEM) {
		// Complete data
		vec.C_co.resize(inputScalars.Nt);
		vec.C_coSum.resize(inputScalars.Nt);
		for (uint32_t tt = 0; tt < inputScalars.Nt; tt++) {
			auto& frame = vec.C_co[tt];
			auto& frameSum = vec.C_coSum[tt];
			frame.reserve(inputScalars.nMultiVolumes + 1);
			frameSum.reserve(inputScalars.nMultiVolumes + 1);
			for (int ii = 0; ii <= inputScalars.nMultiVolumes; ++ii) {
				frame.emplace_back(af::constant(0.f, inputScalars.im_dim[ii], inputScalars.subsets));
				frameSum.emplace_back(af::constant(0.f, inputScalars.im_dim[ii]));
			}
		}
	}
	std::random_device rd;
	std::mt19937 rng(rd());
	if (inputScalars.seed >= 0)
		rng.seed(static_cast<std::mt19937::result_type>(inputScalars.seed));
	std::uniform_int_distribution<int> distribution(0, inputScalars.subsets - 1);

	af::dtype dType = af::dtype::f32;
	if (sizeof(F) == sizeof(uint16_t))
		dType = af::dtype::u16;
	else if (sizeof(F) == sizeof(uint8_t))
		dType = af::dtype::u8;

	int status = 0;

	bool break_iter = false;

	uint32_t t0 = 0u;
	uint32_t iter0 = 0u;

	uint8_t compute_norm_matrix = 0u;
	float mem_portions;
	if (inputScalars.raw == 1u)
		mem_portions = 0.1f;
	else
		mem_portions = 0.2f;

	// The projector type 6 reads the per-view arrays of dynamic data at the offset of the frame, see setFrameViewsType6
	if (inputScalars.projector_type == 6)
		setFrameViewsType6(inputScalars, w_vec, pituus);

	// Decide, once and up front, whether the sensitivity image (vec.Summ) genuinely needs a separate
	// slot per timestep. The common case (including every Nt == 1 run) is a single shared slot: only
	// image-based attenuation with one image per timestep, or a multiplicative corrVector with one
	// frame per timestep, make the sensitivity image itself differ across timesteps. A SPECT normalization
	// that holds the projections of all the frames and differs between them does as well (see
	// sensNormPerTimestep below; the projector type 6 weights it on the host, the matrix-free projectors
	// would need a per-timestep d_norm, which this tree does not have: d_norm[kk] is a single buffer shared
	// by all timesteps). Measurement-domain (sinogram) attenuation is a single buffer shared by all
	// timesteps (d_atten[kk]), randoms/scatter are additive and never reach the
	// sensitivity image, and neither TOF nor masks nor PSF vary per timestep. This mirrors the exact
	// per-timestep detection ProjectorClass.h already uses at each site that actually reads these inputs
	// (e.g. "size_atten > im_dim[0]" gates every d_attenB/d_attenIm[timestep] use).
	const bool sensAttenPerTimestep = inputScalars.attenuation_correction && inputScalars.CTAttenuation &&
		inputScalars.size_atten > static_cast<size_t>(inputScalars.im_dim[0]);
	// corrVector/extraCorr per-timestep frames: size_scat is the TOTAL element count across all Nt
	// frames (see mfunctions.h/OpenCL_matrixfree.cpp), while kokoNonTOF is exactly one timestep's frame
	// size (same quantity Sin/sc_ra are offset by by "kokoNonTOF * timestep"). size_scat > kokoNonTOF
	// therefore means more than one frame's worth of data was actually supplied.
	const bool sensCorrVectorPerTimestep = inputScalars.scatter == 1U &&
		inputScalars.size_scat > static_cast<size_t>(inputScalars.kokoNonTOF);
	// SPECT (projector types 1, 2, 6 and their hybrids) with a normalization that holds the projections of all the frames (one image per projection of
	// every frame, which is how the host code of dynamic data gives a normalization that is not the same for the frames, and also one that is repeated
	// for them): the normalization is a weight of the sensitivity image (type6Weights for the projector type 6, the normalization buffer of the backprojection
	// kernel for the others), which therefore differs between the frames when their normalizations differ. Frames with the same normalization share the
	// sensitivity image as before. (The normalization images of the detector heads, nRowsD * nColsD * nHeads, are the same for every frame and fail
	// the size test below). pituus counts the projections of the subsets of all the frames for every projector type
	bool sensNormPerTimestep = false;
	if (inputScalars.SPECT && inputScalars.normalization_correction && inputScalars.Nt > 1U && norm != nullptr && inputScalars.size_norm > 1ULL) {
		const size_t nDetNorm = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
		if (nDetNorm > 0ULL && inputScalars.size_norm == nDetNorm * static_cast<size_t>(pituus[inputScalars.subsets * inputScalars.Nt] - pituus[0])) {
			const size_t len0 = static_cast<size_t>(pituus[inputScalars.subsets] - pituus[0]) * nDetNorm;
			for (uint32_t ttNorm = 1U; ttNorm < inputScalars.Nt && !sensNormPerTimestep; ttNorm++) {
				const size_t start = static_cast<size_t>(pituus[ttNorm * inputScalars.subsets] - pituus[0]) * nDetNorm;
				const size_t len = static_cast<size_t>(pituus[(ttNorm + 1U) * inputScalars.subsets] - pituus[ttNorm * inputScalars.subsets]) * nDetNorm;
				sensNormPerTimestep = len != len0 || std::memcmp(norm, norm + start, len0 * sizeof(float)) != 0;
			}
		}
	}
	const size_t totalViews = static_cast<size_t>(pituus[static_cast<size_t>(inputScalars.Nt) * inputScalars.subsets]);
	const size_t firstFrameViews = static_cast<size_t>(pituus[inputScalars.subsets]);
	const bool frameProjectionGeometry = (inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0 &&
		totalViews > firstFrameViews && inputScalars.size_of_x == totalViews * 6;
	const bool frameProjectionMask = inputScalars.maskFP && totalViews > firstFrameViews && inputScalars.maskFPZ == totalViews &&
		!(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads);
	const bool sensGeomPerTimestep = inputScalars.projector_type == 6 ? geometryDiffersBetweenFramesType6(w_vec) : frameProjectionGeometry;
	// SPECT list-mode sensitivity uses view weights from each frame.
	const bool frameSpecificSPECTSensitivity = inputScalars.SPECT && inputScalars.listmode > 0 && inputScalars.computeSensImag;
	// The dedicated list-mode precompute shares one sensitivity image for modalities other than SPECT.
	const bool sensListmodePrecomputeOnly = inputScalars.listmode > 0 && inputScalars.computeSensImag && !frameSpecificSPECTSensitivity;
	// The CT OSEM-type subset sensitivities are backprojections of measured data.
	const bool sensCTDataPerTimestep = inputScalars.CT && (MethodList.OSEM || MethodList.ROSEM || MethodList.OSLOSEM || MethodList.ROSEMMAP);
	const bool frameSpecificOperator = sensAttenPerTimestep || sensCorrVectorPerTimestep || sensNormPerTimestep || sensGeomPerTimestep || frameProjectionMask;
	// List-mode data without a precomputed sensitivity image: the sensitivity image (Summ) and D are backprojections of ones over the
	// events of the frame, and the frames have different events, so both differ per frame
	const bool sensListmodeEventsPerTimestep = inputScalars.listmode > 0 && !inputScalars.computeSensImag;
	inputScalars.sensPerTimestep = inputScalars.Nt > 1U && !sensListmodePrecomputeOnly &&
		(frameSpecificOperator || frameSpecificSPECTSensitivity || sensCTDataPerTimestep || sensListmodeEventsPerTimestep);
	// The full sensitivity image D is computed for every timestep only when the frame-specific operator (attenuation, scatter/corrVector,
	// normalization, geometry or forward projection mask), the SPECT list-mode sensitivity or the list-mode events (without a precomputed
	// sensitivity image) differ per frame. The CT data term is deliberately excluded, because D does not depend on the data
	inputScalars.DPerTimestep = inputScalars.Nt > 1U && !inputScalars.largeDim && !sensListmodePrecomputeOnly &&
		(frameSpecificOperator || frameSpecificSPECTSensitivity || sensListmodeEventsPerTimestep);

	// For the sensitivity-image-needed memory check below: with a shared sensitivity image the memory
	// footprint is unchanged from the Nt == 1 case (one slot reused by every timestep); with per-timestep
	// slots it scales by Nt.
	float image_bytes = static_cast<float>(inputScalars.im_dim[0] * inputScalars.subsets) *
		(inputScalars.sensPerTimestep ? static_cast<float>(inputScalars.Nt) : 1.f);

	size_t ll = 0ULL;

	double totTime = 0., iterTime = 0., cumulativeTime = 0.;
	
	
	if (DEBUG) {
		mexPrintBase("dx = %f\n", inputScalars.dx[0]);
		mexPrintBase("dy = %f\n", inputScalars.dy[0]);
		mexPrintBase("dz = %f\n", inputScalars.dz[0]);
		mexPrintBase("bx = %f\n", inputScalars.bx[0]);
		mexPrintBase("by = %f\n", inputScalars.by[0]);
		mexPrintBase("bz = %f\n", inputScalars.bz[0]);
		mexPrintBase("Nx = %u\n", inputScalars.Nx[0]);
		mexPrintBase("Ny = %u\n", inputScalars.Ny[0]);
		mexPrintBase("Nz = %u\n", inputScalars.Nz[0]);
		mexPrintBase("nProjections = %u\n", inputScalars.nProjections);
		mexPrintBase("nRowsD = %u\n", inputScalars.nRowsD);
		mexPrintBase("nColsD = %u\n", inputScalars.nColsD);
		mexPrintBase("im_dim[0] = %u\n", inputScalars.im_dim[0]);
		mexPrintBase("subsetType = %u\n", inputScalars.subsetType);
		mexPrintBase("useImages = %u\n", inputScalars.useImages);
		mexPrintBase("useMAD = %u\n", inputScalars.useMAD);
		mexPrintBase("seed = %ll\n", inputScalars.seed);
		mexPrintBase("flat = %f\n", inputScalars.flat);
		mexPrintBase("dL = %f\n", inputScalars.dL);
		mexPrintBase("epps = %f\n", inputScalars.epps);
		if (inputScalars.projector_type == 4 || inputScalars.projector_type == 44) {
			mexPrintBase("d_Scale4x = %f\n", inputScalars.d_Scale4[0].x);
			mexPrintBase("d_Scale4y = %f\n", inputScalars.d_Scale4[0].y);
			mexPrintBase("d_Scale4z = %f\n", inputScalars.d_Scale4[0].z);
		}
		mexEval();
	}

	if (DEBUG) {
		mexPrintBase("iter0 = %u\n", iter0);
		mexEval();
	}

	uint64_t totDim = std::accumulate(inputScalars.im_dim.begin(), inputScalars.im_dim.end(), (uint64_t)0);

	int64_t nBins = inputScalars.nBins;
	if (inputScalars.listmode && inputScalars.TOF)
		nBins = 1;

	// Number of measurements in each subset
	std::vector<int64_t> length(inputScalars.subsets * inputScalars.Nt);
	std::vector<int64_t> lengthFull(inputScalars.subsets * inputScalars.Nt);
	std::vector<int64_t> lengthTOF(inputScalars.subsets * inputScalars.Nt);
	std::vector<int64_t> totLength(inputScalars.Nt);

    uint32_t totInd = 0;
    for (uint32_t tt = 0; tt < inputScalars.Nt; tt++) {
        for (uint32_t kk = 0; kk < inputScalars.subsets; kk++) {
            length[totInd] = pituus[totInd + 1u] - pituus[totInd];
            lengthTOF[totInd] = length[totInd] * nBins;
            lengthFull[totInd] = length[totInd];
            if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
                lengthFull[totInd] *= static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD);
            if (DEBUG) {
                mexPrintBase("pituus[totInd + 1u] = %d\n", pituus[totInd + 1u]);
                mexPrintBase("pituus[totInd] = %d\n", pituus[totInd]);
                mexPrintBase("length[totInd] = %d\n", length[totInd]);
                mexPrintBase("lengthTOF[totInd] = %d\n", lengthTOF[totInd]);
                mexPrintBase("lengthFull[totInd] = %d\n", lengthFull[totInd]);
                mexPrintBase("totInd = %d\n", totInd);
                mexEval();
            }
            totInd++;
        }
        totLength[tt] = pituus[inputScalars.subsets + inputScalars.subsets * tt];
    }
    // True when the timesteps (frames) have an identical operator, i.e. the per-timestep precomputations (M, power method)
    // give the same result for every frame and are computed only once. This is the case for PET sinogram data with
    // equally sized frames. Measurement-domain normalisation/attenuation are shared by all frames in the reconstruction
    // library (per-frame ones are rejected), and per-frame image attenuation/corrVector make DPerTimestep true.
    // largeDim is excluded since it processes the images through host buffers.
    bool framesShareOperatorTmp = inputScalars.Nt > 1U && !inputScalars.DPerTimestep && inputScalars.listmode == 0 && !inputScalars.CT &&
        !inputScalars.SPECT && !inputScalars.largeDim;
    for (uint32_t tt = 1; framesShareOperatorTmp && tt < inputScalars.Nt; tt++)
        for (uint32_t ll = 0; ll < inputScalars.subsets; ll++)
            if (lengthFull[ll + tt * inputScalars.subsets] != lengthFull[ll] || length[ll + tt * inputScalars.subsets] != length[ll])
                framesShareOperatorTmp = false;
    const bool framesShareOperator = framesShareOperatorTmp;
	af::array apu_sum, E, indices, rowInd, values, meanBP, meanBPOSEM, meanFP, OSEMapu;

	if ((MethodList.MRAMLA || MethodList.MBSREM) && inputScalars.Nt > 1U)
		E = af::constant(1.f, inputScalars.kokoTOF, 1);

	inputScalars.subsetsUsed = inputScalars.subsets;
	// The number of image subvolumes of largeDim is independent of the number of measurement subsets. The value 0 (not set) uses 32 subvolumes
	// (at most one for each slice). Every later use reads the resolved value
	inputScalars.nSlabFP = 0U;
	inputScalars.slabPrior = false;
	if (inputScalars.largeDim) {
		if (inputScalars.nChunks == 0U)
			inputScalars.nChunks = std::min<uint32_t>(32U, inputScalars.Nz[0]);
	}
	else {
		// Without largeDim a value of nChunks above one divides the forward projection of the projector types 1, 4 and 5 into this many z-slabs
		// (see forwardProjectionAFOpenCL). The decision is made here, before the projector kernels are built, as the kernels are compiled for the
		// slab mode. The slabs are used for CT without PSF, with CUDA, HIP and OpenCL (projector type 5 only with CUDA and HIP). Projector type 4
		// always uses images (not buffers), see addProjector, and type 1 needs useImages. Type 5 with the mean forward projection is excluded. The
		// slab count cannot exceed half of the number of slices. With multi-resolution volumes only the main volume (volume 0) is divided, the other
		// volumes are forward projected as a whole. The priors that read the forward projection image cache (NLM, RDP, hyperbolic, GGMRF, TV, and
		// the fused fastPDHG prior) are allowed: the cache holds only one slab, so with the projector types 1 and 4 they read a full-size image of
		// their own (slabPrior), and the type 5 priors have a copy of their own anyway
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
#if defined(OPENCL)
		const bool slabTypeOK = inputScalars.FPType == 4 || (inputScalars.FPType == 1 && inputScalars.useImages);
#else
		const bool slabTypeOK = inputScalars.FPType == 4 || (inputScalars.FPType == 1 && inputScalars.useImages) || (inputScalars.FPType == 5 && !inputScalars.meanFP);
#endif
		if (inputScalars.nChunks > 1U && inputScalars.nChunks <= inputScalars.Nz[0] / 2U && inputScalars.CT && !inputScalars.use_psf && slabTypeOK)
			inputScalars.nSlabFP = inputScalars.nChunks;
		inputScalars.slabPrior = inputScalars.nSlabFP > 0U && inputScalars.FPType != 5 && largeDimHaloPrior(MethodList);
#endif
		if (inputScalars.nSlabFP > 0U) {
			if (inputScalars.verbose >= 2)
				mexPrintBase("Forward projection in %u z-slabs%s%s\n", inputScalars.nSlabFP, inputScalars.nMultiVolumes > 0U ? " (only the main volume)" : "",
					inputScalars.slabPrior ? ", the prior reads a full-size image of its own" : "");
		}
		else if (inputScalars.nChunks > 1U && inputScalars.verbose >= 2)
			mexPrint("The forward projection is not divided into slabs (nChunks is ignored): it needs CUDA, HIP or OpenCL, CT, projector type 1 (with images), 4 or 5 (type 5 without meanFP and not with OpenCL), no PSF, and nChunks of at most half of the number of slices\n");
	}
	// For custom prior
	// TODO: Re-add support for custom priors
	//if (MethodList.CUSTOM) {
	//	inputScalars.osa_iter0 = (uint32_t)mxGetScalar(getField(options, 0, "osa_iter"));
	//	iter0 = (uint32_t)mxGetScalar(getField(options, 0, "iter"));
	//	t0 = (uint32_t)mxGetScalar(getField(options, 0, "tt"));
	//}

	if (DEBUG) {
		mexPrintBase("subsetsUsed = %u\n", inputScalars.subsetsUsed);
		mexPrintBase("totLength[0] = %d\n", totLength[0]);
		mexEval();
	}

	uint32_t nIter = 1;
	// Create a vector holding the forward projections, if applicable
	std::vector<std::vector<std::vector<float>>> FPEstimates;
	if (inputScalars.storeFP) {
		// One entry per (iteration, subset, timestep), the timestep is the slowest index: [iter][subset + timestep * subsets]
		FPEstimates.resize(inputScalars.Niter);
		for (uint32_t ii = 0; ii < inputScalars.Niter; ii++) {
			FPEstimates[ii].resize(inputScalars.subsets * inputScalars.Nt);
			for (uint32_t tt = 0; tt < inputScalars.Nt; tt++)
				for (uint32_t kk = 0; kk < inputScalars.subsets; kk++)
					FPEstimates[ii][kk + tt * inputScalars.subsets].resize(length[kk + tt * inputScalars.subsets]);
		}
	}
	// Adjust the number of reconstruction methods and create the output vector containing all the estimates
	// E.g. using ECOSEM, the OSEM and COSEM estimates are needed even if they were not selected
	// Note that in OMEGA v2, the support for multiple algorithms at the same time has been dropped
	// This means that this step is currently unnecessary
	// TODO: Re-add support for multiple algorithms
	inputScalars.nRekos = n_rekos;
	uint32_t n_rekos2 = n_rekos;
	if (MethodList.ECOSEM) {
		if (!MethodList.OSEM && !MethodList.COSEM) {
			n_rekos++;
			n_rekos2 += 2u;
		}
		else if (!MethodList.OSEM || !MethodList.COSEM)
			n_rekos2++;
		else if (MethodList.OSEM && MethodList.COSEM)
			n_rekos--;
	}

    w_vec.D.resize(inputScalars.Nt);
    w_vec.M.resize(inputScalars.Nt);
    w_vec.betaLSQR.resize(inputScalars.Nt);
    w_vec.alphaLSQR.resize(inputScalars.Nt);
    w_vec.thetaLSQR.resize(inputScalars.Nt);
    w_vec.rhoLSQR.resize(inputScalars.Nt);
    w_vec.phiLSQR.resize(inputScalars.Nt);
    w_vec.betaFISTA = std::vector<float>(inputScalars.Nt, 1.f);
    w_vec.tFISTA = std::vector<float>(inputScalars.Nt, 1.f);
    w_vec.tNFista = std::vector<float>(inputScalars.Nt, 1.f);
    w_vec.alphaBB.resize(inputScalars.Nt);
	vec.rhs_os.resize(inputScalars.Nt);
    vec.im_os.resize(inputScalars.Nt);
    vec.uCP.resize(inputScalars.Nt);
    vec.pCP.resize(inputScalars.Nt);
    vec.p0CP.resize(inputScalars.Nt);
    vec.rhsCP.resize(inputScalars.Nt);
    vec.dU.resize(inputScalars.Nt);
    vec.dUt.resize(inputScalars.Nt);
    vec.wLSQR.resize(inputScalars.Nt);
    vec.fLSQR.resize(inputScalars.Nt);
    vec.f0POCS.resize(inputScalars.Nt);
    vec.uFISTA.resize(inputScalars.Nt);
    vec.xFISTA.resize(inputScalars.Nt);
    vec.xFISTAAcc.resize(inputScalars.Nt);
    vec.imBB.resize(inputScalars.Nt);
    vec.gradBB.resize(inputScalars.Nt);

    for (int tt = 0; tt < inputScalars.Nt; tt++) {
	    vec.im_os[tt].resize(inputScalars.nMultiVolumes + 1);
        vec.rhs_os[tt].resize(inputScalars.nMultiVolumes + 1);
    }
	if (inputScalars.use_psf)
		vec.im_os_blurred.resize(inputScalars.nMultiVolumes + 1);
	inputScalars.nRekos2 = n_rekos2;

	if (DEBUG) {
		mexPrintBase("n_rekos2 = %u\n", n_rekos2);
		mexPrintBase("n_rekos = %u\n", n_rekos);
		mexPrintBase("kokoTOF = %u\n", inputScalars.kokoTOF);
		mexPrintBase("nBins = %u\n", nBins);
		mexEval();
	}

	// For the sensitivity image of the whole measurement domain, i.e. no subsets
	uint64_t fullMSize = pituus[inputScalars.subsetsUsed];
	if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
		fullMSize *= (static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD));

	// TODO: Add proper support for 64-bit indices
	if (MethodList.NLM || MethodList.MRP || MethodList.ProxTV || MethodList.RDP || (MethodList.TV && !w_vec.data.TV_use_anatomical) || 
        MethodList.ProxTGV || MethodList.GGMRF)
		inputScalars.use64BitIndices = inputScalars.im_dim[0] > 2147483647LL;

	// Check whether fastPDHG can be used
	// This computes all image domain components in one go, except for BSREM
	checkFastPDHG(inputScalars, w_vec, MethodList);


#ifdef CPU
	// CPU rotation cannot represent the separate grids required by multi-resolution type 6.
	if (inputScalars.projector_type == 6 && inputScalars.nMultiVolumes > 0) {
		mexPrint("Multi-resolution volumes are not supported with the SPECT projector type 6 on the CPU backend");
		return -1;
	}
#endif
	// Stochastic subset selection rewrites subsets to one, invalidating the per-frame subset indexing.
	if (inputScalars.stochastic && inputScalars.Nt > 1u && inputScalars.subsets > 1u) {
		mexPrint("Stochastic subset selection is not supported with dynamic data (more than one time step)");
		return -1;
	}
	// These methods need a sensitivity image for each subset, but stochastic
	// selection does not necessarily visit every subset in the first iteration.
	if (inputScalars.stochastic && inputScalars.subsets > 1u && (MethodList.OSEM || MethodList.ECOSEM || MethodList.ROSEM || MethodList.RBI || MethodList.RBIOSL ||
		MethodList.DRAMA || MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS) &&
		!(inputScalars.listmode > 0 && inputScalars.computeSensImag && !w_vec.computeD)) {
		mexPrint("Stochastic subset selection is not supported with OSEM, ECOSEM, ROSEM, RBI, OSL-RBI, DRAMA, OSL-OSEM, ROSEM-MAP, SART or ASD-POCS, which need a separate sensitivity image for every subset. Use an algorithm with a full-data sensitivity image or preconditioner (e.g. BSREM, MBSREM, PKMA, PDHG)");
		return -1;
	}

	// The sensitivity image of list-mode data is computed over all detector pairs, so the normalization has to be either a sinogram that is looked up
	// with the detector and ring pair (normSens with its lookup tables) or a full pair table (normSens). A multiplicative scatter/corrVector has no such lookup
	if (inputScalars.listmode > 0 && inputScalars.computeSensImag &&
		((inputScalars.normalization_correction && !inputScalars.normSensLookup && !inputScalars.normSensFull) || inputScalars.scatter)) {
		mexPrint("The sensitivity image of list-mode data needs a sinogram normalization (normSens with its lookup tables, index-based data) or a pair normalization table (normSens), and multiplicative scatter/corrVector is not supported with it\n");
		return -1;
	}

	// The RDP reference weights are precomputed and stored for the full volume, while largeDim computes the prior per subvolume
	// (chunk), so the chunks would read the wrong slices of the reference. Only the regular RDP is supported with largeDim. Python
	// rejects this already in OMEGAErrorCheck, MATLAB only when options.errorChecking is true
	if (inputScalars.largeDim && MethodList.RDP && w_vec.RDP_anatomical) {
		mexPrint("Anatomical weighting for RDP (RDP_use_anatomical) is not supported with largeDim! Only the regular RDP can be used with largeDim\n");
		return -1;
	}


	// Per-frame (time-varying) corrections. With dynamic sinogram/projection data (more than one time step) a static (single-frame) normalization or
	// measurement-domain attenuation is shared by all the frames. One that holds the data of every frame (more than one frame of measurements,
	// kokoNonTOF is one frame) is not supported here: the buffers d_norm/d_atten (ProjectorClass) and the sensitivity images are built from the
	// first frame only, so every frame would be reconstructed with the corrections of the first frame. The hosts reject this already (projectorClass.m,
	// reconstructions_main in recomain.py), this is the last line of defence. Image-based attenuation can differ between the frames, and the Python
	// projector operators support per-frame normalization and measurement-domain attenuation
	if (inputScalars.Nt > 1U && inputScalars.listmode == 0 && !inputScalars.largeDim && inputScalars.kokoNonTOF > 0ULL) {
		// Projector type 6 keeps the earlier test (one image per view of all the frames, see setFrameViewsType6 in functions.hpp): its measurements can be a cropped
		// detector window, so the size of one frame of measurements is not the size of one frame of the normalization
		bool normAllFrames = inputScalars.size_norm > inputScalars.kokoNonTOF;
		if (inputScalars.projector_type == 6 && pituus != nullptr)
			normAllFrames = inputScalars.size_norm == static_cast<size_t>(pituus[inputScalars.subsets * inputScalars.Nt] - pituus[0]) * static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
		if (inputScalars.normalization_correction && inputScalars.size_norm > 1ULL && normAllFrames && !(inputScalars.SPECT && inputScalars.normZ == inputScalars.nHeads)) {
			mexPrint("Per-frame (time-varying) normalization is not supported by the reconstruction with dynamic data: every frame would use the normalization of the first frame. Supply a single-frame normalization, which is shared by all the frames.");
			return -1;
		}
		if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation && inputScalars.size_atten > inputScalars.kokoNonTOF) {
			mexPrint("Per-frame (time-varying) measurement-domain attenuation is not supported by the reconstruction with dynamic data: every frame would use the attenuation of the first frame. Supply a single-frame attenuation, which is shared by all the frames, or an image-based attenuation (which can differ between the frames).");
			return -1;
		}
	}

	// The square root of the offset redundancy weights (applied on both the forward and backward projection) is supported only for the linearised least-squares
	// algorithms with the GPU projector types 4 and 5. The script side has resolved the flag, here it can only be turned off
	bool offsetSqrtNarrowed = false;
	if (inputScalars.offsetSqrt) {
		const bool lsAlg = MethodList.LSQR || MethodList.CGLS || MethodList.FISTA || MethodList.FISTAL1 || MethodList.PDHG || MethodList.PDHGL1 ||
			MethodList.PDDY || MethodList.SART || MethodList.POCS || MethodList.BB;
		bool ok = inputScalars.offset && inputScalars.CT && lsAlg && !MethodList.FDK && !inputScalars.largeDim && inputScalars.listmode == 0 &&
			inputScalars.Nt == 1U && inputScalars.projector_type != 6 && (inputScalars.BPType == 4 || inputScalars.BPType == 5) &&
			!(inputScalars.subsetsUsed > 1 && inputScalars.subsetType > 0 && inputScalars.subsetType < 8) && inputScalars.subsetType != 12;
#ifdef CPU
		ok = false;
#endif
		if (!ok) {
			inputScalars.offsetSqrt = false;
			offsetSqrtNarrowed = true;
			if (inputScalars.verbose > 0)
				mexPrint("The square root offset weighting is not supported with the selected algorithm/configuration. Using the standard offset weighting in the backprojection only.");
		}
	}

	// Report which offset redundancy weighting is in use (the narrowing note above already covers the case where the square root weighting was turned off)
	if (inputScalars.offset && inputScalars.CT && inputScalars.verbose >= 1) {
		if (MethodList.FDK)
			mexPrint("Offset correction: redundancy weights applied in the FDK backprojection");
		else if (inputScalars.offsetSqrt)
			mexPrint("Offset correction: square-root redundancy weights applied to the forward projection, backprojection and measurements");
		else if (!offsetSqrtNarrowed)
			mexPrint("Offset correction: redundancy weights applied in the backprojection only");
	}


	// The temporal priors write only the dUt gradient, which ASD-POCS never reads
	if (MethodList.POCS && (MethodList.TemporalSmoothness || MethodList.TemporalTV)) {
		mexPrint("Temporal priors are not supported with ASD-POCS\n");
		return -1;
	}

	// The exact PDDY iteration (Salim, Condat, Mishchenko and Richtarik, JOTA 2022) is implemented for one subset only, without
	// image-based preconditioning or adaptive step sizes
	if (MethodList.PDDY) {
		if (inputScalars.subsets > 1 || inputScalars.subsetsUsed > 1 || inputScalars.stochastic || inputScalars.largeDim) {
			mexPrint("PDDY is only supported without subsets\n");
			return -1;
		}
		if (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2] || w_vec.precondTypeIm[3] || w_vec.precondTypeIm[4]
			|| w_vec.precondTypeIm[5] || w_vec.precondTypeIm[6]) {
			mexPrint("Image-based preconditioners are not supported with PDDY\n");
			return -1;
		}
		if (inputScalars.adaptiveType > 0) {
			mexPrint("Adaptive step sizes are not supported with PDDY\n");
			return -1;
		}
	}

	// The FMH neighborhood lines (directions and their weights) are defined for a cubic neighborhood
	if (MethodList.FMH && !(w_vec.Ndx == w_vec.Ndy && (w_vec.Ndz == 0U || w_vec.Ndz == w_vec.Ndx))) {
		mexPrint("FMH requires Ndx == Ndy and Ndz equal to 0 or Ndx\n");
		return -1;
	}

	// With regEveryIter > 1 the last computed prior gradient is reused between the computations. With largeDim the stored
	// gradient belongs to another image chunk
	if (inputScalars.largeDim && inputScalars.regEveryIter > 1) {
		mexPrint("regEveryIter > 1 is not supported with largeDim\n");
		return -1;
	}

	// With largeDim the image passed to the update is a chunk whose size changes between calls, so the stored previous iterate is invalid
	if (inputScalars.largeDim && inputScalars.FISTAAcceleration) {
		mexPrint("FISTA acceleration is not supported with largeDim\n");
		return -1;
	}

	// Options that largeDim does not support. The subvolumes are processed one at a time, so everything that needs the whole volume or an
	// arbitrary subset of the measurements at once is rejected
	if (inputScalars.largeDim) {
		if (inputScalars.stochastic) {
			mexPrint("Stochastic subset selection is not supported with largeDim!\n");
			return -1;
		}
		// The measurements and the randoms/scatter data are read in the stored order, either with a stride (subset types 1-7) or in contiguous blocks
		// (subset types 0 and 8). Subset type 1 of PET sinogram data is read with a mapped index (largeDimType1Index), as its angle-fastest order
		// differs from the stored order
		if (!MethodList.FDK && inputScalars.subsetsUsed > 1 && inputScalars.subsetType != 0 && inputScalars.subsetType != 8
			&& !(inputScalars.subsetType == 1 && !inputScalars.CT && !inputScalars.SPECT && inputScalars.listmode == 0 && inputScalars.raw == 0)) {
			mexPrint("Only subset types 0 and 8, and 1 with PET sinogram data, are supported with largeDim!\n");
			return -1;
		}
		if (inputScalars.adaptiveType > 0 && MethodList.CPType) {
			mexPrint("Adaptive primal-dual step sizes are not supported with largeDim!\n");
			return -1;
		}
		if (!MethodList.FDK && (w_vec.precondTypeIm[2] || w_vec.precondTypeIm[4] || w_vec.precondTypeIm[6])) {
			mexPrint("The IEM, gradient-based and curvature-based image preconditioners (precondTypeImage(3), (5) and (7) in MATLAB) are not supported with largeDim!\n");
			return -1;
		}
		if (inputScalars.Nt > 1U && !MethodList.FDK) {
			mexPrint("Dynamic reconstruction is not supported with largeDim!\n");
			return -1;
		}
		if (MethodList.PKMA && inputScalars.relaxScaling) {
			mexPrint("Relaxation scaling (relaxationScaling) is not supported with largeDim!\n");
			return -1;
		}
		// The attenuation of a ray is exp(-line integral over the whole ray), but each subvolume sees only the part of the ray inside it. For PET
		// data the factors are precomputed from the attenuation image, subvolume by subvolume, before the reconstruction (see below). That is not
		// implemented for SPECT, whose attenuation is applied along the ray inside the projector
		if (inputScalars.attenuation_correction && inputScalars.SPECT) {
			mexPrint("Attenuation correction of SPECT data is not supported with largeDim!\n");
			return -1;
		}
		// List-mode data has no measurement-domain layout to store the precomputed factors in (and the sensitivity image of list-mode data is
		// computed over all detector pairs)
		if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && inputScalars.listmode > 0) {
			mexPrint("Attenuation correction with an attenuation image is not supported with list-mode data and largeDim! Use precomputed attenuation factors (CT_attenuation = false).\n");
			return -1;
		}
		// The line integral kernel of the precomputation is a single-ray one
		if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && !inputScalars.CT && inputScalars.n_rays * inputScalars.n_rays3D > 1) {
			mexPrint("Multi-ray projection with an attenuation image is not supported with largeDim! Use precomputed attenuation factors (CT_attenuation = false).\n");
			return -1;
		}
		// The line integral kernel exists only for the projector types 1 and 4 (the weights of the types 2 and 3 are not path lengths)
		if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && !inputScalars.CT && !inputScalars.SPECT &&
			(inputScalars.FPType == 2 || inputScalars.FPType == 3)) {
			mexPrint("Attenuation correction with an attenuation image is not supported with the forward projectors 2 and 3 and largeDim! Use precomputed attenuation factors (CT_attenuation = false).\n");
			return -1;
		}
		// Without the total length (useTotLength) the forward projection would be normalized by the length of the ray inside each subvolume
		// instead of the length of the whole ray
		if (!inputScalars.CT && !inputScalars.useTotLength) {
			mexPrint("useTotLength = false is not supported with largeDim for PET and SPECT data!\n");
			return -1;
		}
		// largeDim always needs at least two subvolumes; an explicit nChunks of 1, or an image of one slice, is rejected
		if (inputScalars.nChunks < 2U) {
			mexPrint("largeDim needs at least two subvolumes: set options.nChunks above 1, or leave it unset (0) for 32 subvolumes. The image must also have at least two slices!\n");
			return -1;
		}
		// A 3D backprojection/prior mask is read with the slice indices of the subvolume, i.e. the wrong slices (2D masks are fine)
		if ((inputScalars.maskBP || inputScalars.maskPriorOnly) && inputScalars.maskBPZ > 1U) {
			mexPrint("A 3D backprojection/prior mask is not supported with largeDim! Use a 2D (transaxial) mask instead.\n");
			return -1;
		}
		if (inputScalars.Nz[0] / inputScalars.nChunks == 0U) {
			mexPrint("The number of subvolumes (nChunks, 32 if not set) cannot exceed the number of slices with largeDim!\n");
			return -1;
		}
		// The depth of the neighboring slices that the priors read from the next subvolume (same as in largeDimCreate)
		if (inputScalars.nChunks > 1U && largeDimHaloPrior(MethodList)) {
			uint32_t haloSlices = w_vec.Ndz;
			if (MethodList.NLM)
				haloSlices = w_vec.Ndz + w_vec.Nlz;
			else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor))
				haloSlices = 1U;
			if (haloSlices > inputScalars.Nz[0] / inputScalars.nChunks) {
				mexPrint("The prior neighborhood is larger than the largeDim subvolumes! Use fewer subvolumes (nChunks, 32 if not set).\n");
				return -1;
			}
		}
	}

	// Create the projector class that handles the projectors and all OpenCL/CUDA/Metal related functions
	// Projector types 2 and 3: the end point check of the tube is built into the kernels only when a detector is inside the image
	if (inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 2 || inputScalars.BPType == 3)
		inputScalars.orthClip = orthClipNeeded(inputScalars, x, z_det, w_vec.listCoord, pituus);
	// CT normalization with count-based algorithms (host gain): the normalization is a detector gain on the blank scan,
	// ybar = flat * n * exp(-FP) (+ randoms), so it is applied on the host to the exp(-FP) term in computeForwardStep and the kernels
	// are compiled without -DNORM and without the normalization buffer
	const bool ctHostNorm = inputScalars.CT && inputScalars.normalization_correction && inputScalars.size_norm > 1ULL && inputScalars.listmode == 0 &&
		(MethodList.OSEM || MethodList.ROSEM || MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.RAMLA || MethodList.BSREM || MethodList.RBI ||
		MethodList.RBIOSL || MethodList.DRAMA || MethodList.MBSREM || MethodList.MRAMLA || MethodList.SPS || MethodList.PKMA || MethodList.SAGA);
	if (ctHostNorm)
		inputScalars.normalization_correction = 0;
	// Largest number of projections in any subset/time step (decides whether the layered CT BP texture can be used)
	inputScalars.maxProjPerCall = length.empty() ? 0 : *std::max_element(length.begin(), length.end());
	inputScalars.maxProjPerFrame = 0;
	for (size_t tt = 0; tt < static_cast<size_t>(inputScalars.Nt); tt++) {
		int64_t frameProj = 0;
		for (size_t ss = 0; ss < static_cast<size_t>(inputScalars.subsets) && tt * static_cast<size_t>(inputScalars.subsets) + ss < length.size(); ss++)
			frameProj += length[tt * static_cast<size_t>(inputScalars.subsets) + ss];
		inputScalars.maxProjPerFrame = (std::max)(inputScalars.maxProjPerFrame, frameProj);
	}
	// Attenuation correction with an attenuation image and largeDim (PET). The ray is clipped to the current subvolume, so the attenuation of the
	// whole ray, exp(-integral of the attenuation along the ray), is not known in any one subvolume: each subvolume would multiply its own part of
	// the ray with the attenuation inside that subvolume only. The line integral of the attenuation image is additive over the subvolumes, though.
	// The line integrals of all the measurements are therefore computed first with a temporary projector (a raw forward projection of the
	// attenuation image, subvolume by subvolume) and converted to the attenuation factors. The reconstruction then uses these like precomputed
	// measurement-based attenuation factors (CT_attenuation = false)
	std::vector<float> attenLD;
#ifndef CPU
	if (inputScalars.largeDim && inputScalars.attenuation_correction && inputScalars.CTAttenuation && !inputScalars.CT && !MethodList.FDK) {
		if (inputScalars.verbose >= 1)
			mexPrint("Precomputing the attenuation factors of the measurements from the attenuation image (largeDim)");
		const auto tStartAtt = std::chrono::steady_clock::now();
		// Same geometry and projector as the reconstruction, but only the line integral of the input image is wanted: none of the corrections, the
		// TOF bins or the image-domain features (the attenuation image is not blurred, masked or divided into multi-resolution volumes)
		scalarStruct inputAtt = inputScalars;
		inputAtt.attenuation_correction = 0U;
		inputAtt.normalization_correction = 0U;
		inputAtt.randoms_correction = 0U;
		inputAtt.scatter = 0U;
		inputAtt.TOF = false;
		inputAtt.nBins = 1;
		inputAtt.TOFsubsets = 1U;
		inputAtt.randomsTOF = false;
		inputAtt.global_factor = 1.f;
		inputAtt.maskFP = false;
		inputAtt.maskBP = false;
		inputAtt.maskPriorOnly = false;
		inputAtt.priorMask = false;
		inputAtt.use_psf = false;
		inputAtt.nMultiVolumes = 0U;
		inputAtt.useExtendedFOV = false;
		inputAtt.eFOV = false;
		inputAtt.fastPDHG = false;
		inputAtt.PWLS = false;
		inputAtt.computeSensImag = false;
		inputAtt.osa_iter0 = 0U;
		inputAtt.largeDimAttenLI = true;
		// The priors are not used, so their kernels and buffers are not created
		RecMethods methodsAtt = MethodList;
		methodsAtt.NLM = methodsAtt.MRP = methodsAtt.Quad = methodsAtt.Huber = methodsAtt.L = methodsAtt.FMH = methodsAtt.WeightedMean = methodsAtt.TV = false;
		methodsAtt.AD = methodsAtt.APLS = methodsAtt.TGV = methodsAtt.RDP = methodsAtt.GGMRF = methodsAtt.ProxTV = methodsAtt.ProxTGV = false;
		methodsAtt.hyperbolic = methodsAtt.TemporalSmoothness = methodsAtt.TemporalTV = methodsAtt.prior = false;
		// The layout of the measurement-domain factors is the same as that of the attenuation buffers of the projector (see createAndWriteBuffers)
		const size_t attVecSize = ((inputScalars.PET || inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) ?
			static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD) : 1ULL;
		attenLD.assign(static_cast<size_t>(fullMSize), 1.f);
		{
			// The projector setup may modify the weighting struct, the reconstruction needs the original
			Weighting w_att = w_vec;
			ProjectorClass projAtt;
			status = projAtt.addProjector(inputAtt, w_att, methodsAtt, header_directory);
			if (status != 0)
				return -1;
			status = projAtt.createBuffers(inputAtt, w_att, x, z_det, xy_index, z_index, L, pituus, nullptr, nullptr, nullptr, length, methodsAtt);
			if (status != 0)
				return -1;
			if (largeDimCreate(inputAtt, methodsAtt, w_att) != 0)
				return -1;
			status = projAtt.initializeKernel(inputAtt, w_att);
			if (status != 0) {
				mexPrint("Failed to initialize kernel");
				return -1;
			}
			af::sync();
			AF_im_vectors vecAtt;
			vecAtt.im_os.resize(1);
			vecAtt.im_os[0].resize(1);
			const af::array gAtt = af::constant(0.f, 1, 1);
			const bool directAtt = largeDimDirectFP(inputAtt);
			for (uint32_t kk = 0U; kk < inputAtt.subsetsUsed; kk++) {
				const uint64_t mSizeAtt = static_cast<uint64_t>(length[kk]) * static_cast<uint64_t>(attVecSize);
				af::array outputFP = af::constant(0.f, static_cast<dim_t>(mSizeAtt));
				// The line integral of the subvolume is added to outputFP. The image of the subvolume includes the neighboring slices (im_dim[0] covers them)
				for (int ii = 0; ii < static_cast<int>(inputAtt.nChunks); ii++) {
					largeDimFirstFP(inputAtt, projAtt, ii);
					const size_t chunkStartFP = largeDimChunkStartFP(inputAtt, ii);
					if (directAtt) {
						// Upload the chunk from host memory straight into the cached image
						status = forwardProjectionAFOpenCL(vecAtt, inputAtt, w_att, outputFP, kk, 0, length, gAtt, mSizeAtt, projAtt, 0, pituus, &atten[chunkStartFP]);
						if (status != 0)
							return -1;
						continue;
					}
					vecAtt.im_os[0][0] = af::array(inputAtt.im_dim[0], &atten[chunkStartFP], afHost);
					status = forwardProjectionAFOpenCL(vecAtt, inputAtt, w_att, outputFP, kk, 0, length, gAtt, mSizeAtt, projAtt, 0, pituus);
					if (status != 0)
						return -1;
					// Return the chunk buffer to the device if the next chunk has a different size, so that only one stale size is cached
					if (largeDimNextSizeDiffersFP(inputAtt, ii)) {
						vecAtt.im_os[0][0] = af::array();
						af::sync();
						af::deviceGC();
					}
				}
				largeDimLast(inputAtt, projAtt);
				vecAtt.im_os[0][0] = af::array();
				// The attenuation factor is exp(-line integral). The measurements with no intersection with the image get the value one
				outputFP = af::exp(-outputFP);
				outputFP.eval();
				outputFP.host(&attenLD[static_cast<size_t>(pituus[kk]) * attVecSize]);
				outputFP = af::array();
			}
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
			af::sync();
			if (inputAtt.FPType != 5 && !inputAtt.useBuffers)
				releaseFPImageCache(projAtt, 0);
#endif
		}
		// The temporary projector is destroyed above, release its device memory before the reconstruction projector is created
		af::sync();
		af::deviceGC();
		// From here on the attenuation is the measurement-based one, with one factor for each measurement (same layout as the measurements)
		inputScalars.CTAttenuation = false;
		inputScalars.size_atten = attenLD.size();
		atten = attenLD.data();
		if (inputScalars.verbose >= 1) {
			const std::chrono::duration<double> tDiffAtt = std::chrono::steady_clock::now() - tStartAtt;
			mexPrintBase("Precomputed the attenuation factors of the measurements for largeDim in %f s\n", tDiffAtt.count());
		}
	}
#endif
	ProjectorClass proj;
	status = proj.addProjector(inputScalars, w_vec, MethodList, header_directory);
	if (status != 0)
		return -1;

	// Page-locked host buffers of the largeDim transfers (CUDA and HIP). The locks are released on every return path. A buffer that could not
	// be page-locked uses the ArrayFire host copies
	bool pinF = false, pinU = false, pinM = false, pinD = false;
#if defined(CUDA) || defined(HIP)
	LargeDimHostLock lockF, lockU, lockM, lockD;
	// Device-resident image and uCP chunks of the largeDim reconstruction (CUDA and HIP). The first nResident subvolumes stay on the device between
	// the sub-iterations, so their host transfers are skipped. nResident is decided after the first sub-iteration from the smallest free
	// device memory that was observed (resFreeMin): -1 not decided yet, 0 none. isRes tells whether a chunk currently is on the device
	std::vector<af::array> resIm, resU;
	std::vector<char> isRes;
	int nResident = -1;
	size_t resFreeMin = SIZE_MAX;
#endif

#ifndef CPU
	// The regularization specific parameters of fastPDHG are constant throughout the reconstruction
	if (inputScalars.fastPDHG && proj.fastNLMUsed) {
		proj.fastNLM[0] = w_vec.h2;
		proj.fastNLM[1] = w_vec.RDP_gamma;
		proj.fastNLM[2] = w_vec.GGMRF_p;
		proj.fastNLM[3] = w_vec.GGMRF_q;
		proj.fastNLM[4] = w_vec.GGMRF_c;
		proj.fastNLM[5] = w_vec.NLAdaptiveConstant;
	}

	// Multi-resolution backprojections can now run concurrently
	// This creates the multi-volume/side queues/streams
    // GPU only! Though CPUs using OpenCL also utilize this
	if (inputScalars.nMultiVolumes > 0 && !inputScalars.largeDim) {
		status = proj.initSideQueues(inputScalars.nMultiVolumes + 1);
		if (status != 0)
			return -1;
	}
#endif

	if (inputScalars.verbose >= 3 || DEBUG)
		mexPrint("Projector class object created");

#ifndef CPU
	// Global memory
	const int64_t mem = proj.getGlobalMem();
	// Is the sensitivity image needed?
	if (((static_cast<float>(mem) * mem_portions) < image_bytes && !MethodList.CUSTOM) && inputScalars.listmode == 0) {
		if ((MethodList.OSEM || MethodList.ECOSEM || MethodList.ROSEM || MethodList.RBI || MethodList.RBIOSL || MethodList.DRAMA || 
            MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS))
			compute_norm_matrix = 1u;
	}
	else if ((MethodList.OSEM || MethodList.ECOSEM || MethodList.ROSEM || MethodList.RBI || MethodList.RBIOSL || MethodList.DRAMA || 
        MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS ||
		(inputScalars.listmode == 1 && inputScalars.computeSensImag)))
		compute_norm_matrix = 2u;
#else
	if ((MethodList.OSEM || MethodList.ECOSEM || MethodList.ROSEM || MethodList.RBI || MethodList.RBIOSL || MethodList.DRAMA || 
        MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS ||
		(inputScalars.listmode == 1 && inputScalars.computeSensImag)))
		compute_norm_matrix = 2u;

#endif

	if (compute_norm_matrix == 0)
		proj.no_norm = 1;
	else if (compute_norm_matrix > 0 && (inputScalars.CT && (MethodList.OSEM || MethodList.ROSEM || MethodList.OSLOSEM || MethodList.ROSEMMAP))) {
		proj.no_norm = 1;
		if (inputScalars.randoms_correction)
			compute_norm_matrix = 1U;
		else
			compute_norm_matrix = 2U;
	}

	if (MethodList.NLM || MethodList.MRP || MethodList.ProxTV || MethodList.RDP || MethodList.TV || MethodList.ProxTGV ||
        MethodList.GGMRF || MethodList.Quad || MethodList.APLS || MethodList.FMH || MethodList.Huber || MethodList.hyperbolic || MethodList.L || 
        MethodList.WeightedMean || MethodList.TGV || MethodList.TemporalSmoothness || MethodList.TemporalTV || MethodList.AD)
		MethodList.prior = true;

	if (DEBUG) {
		mexPrintBase("nProjections = %d\n", w_vec.nProjections);
		mexPrintBase("nColsD = %u\n", inputScalars.nColsD);
		mexPrintBase("nRowsD = %u\n", inputScalars.nRowsD);
		mexPrintBase("subsetsUsed = %u\n", inputScalars.subsetsUsed);
		mexPrintBase("CT = %u\n", inputScalars.CT);
		mexPrintBase("PET = %u\n", inputScalars.PET);
		mexPrintBase("nLayers = %u\n", inputScalars.nLayers);
		mexPrintBase("listmode = %u\n", inputScalars.listmode);
		mexPrintBase("computeSensImag = %u\n", inputScalars.computeSensImag);
		mexPrintBase("im_dim = %u\n", inputScalars.im_dim[0]);
		mexPrintBase("compute_norm_matrix = %u\n", compute_norm_matrix);
		mexPrintBase("w_vec.computeD = %d\n", w_vec.computeD);
		mexPrintBase("w_vec.computeM = %d\n", w_vec.computeM);
		mexPrintBase("MethodList.prior = %d\n", MethodList.prior);
		mexEval();
	}

	// Sensitivity image
	// Save the images if there was enough memory
	// 64-bit atomic operations require signed 64-bit integers
	// 32-bit atomic operations require signed 32-bit integers
    vec.Summ.resize(inputScalars.Nt);
    // Only slot 0 is needed when the sensitivity image is shared across timesteps (the common case);
    // allocate the subset/multi-volume arrays for every timestep only when sensPerTimestep requires it.
    for (uint32_t timestep = 0; timestep < (inputScalars.sensPerTimestep ? inputScalars.Nt : 1U); timestep++) {
        if (compute_norm_matrix == 2u) {
            vec.Summ[timestep].resize(inputScalars.nMultiVolumes + 1);
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                vec.Summ[timestep][ii].resize(inputScalars.subsetsUsed);
                if (inputScalars.atomic_64bit)
                    std::fill(vec.Summ[timestep][ii].begin(), vec.Summ[timestep][ii].end(), af::constant(0LL, inputScalars.im_dim[ii], 1, s64));
                else if (inputScalars.atomic_32bit)
                    std::fill(vec.Summ[timestep][ii].begin(), vec.Summ[timestep][ii].end(), af::constant(0, inputScalars.im_dim[ii], 1, s32));
                else
                    std::fill(vec.Summ[timestep][ii].begin(), vec.Summ[timestep][ii].end(), af::constant(0.f, inputScalars.im_dim[ii], 1));
                proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
            }
        } else {
            if (inputScalars.computeSensImag && inputScalars.listmode == 1) {
                vec.Summ[timestep].resize(1);
                vec.Summ[timestep][0].resize(inputScalars.subsetsUsed);
                proj.memSize += (sizeof(float) * inputScalars.im_dim[0]);
            }
            else if (compute_norm_matrix == 1u) {
                vec.Summ[timestep].resize(inputScalars.nMultiVolumes + 1);
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                    vec.Summ[timestep][ii].resize(1);
                    proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
                }
            }
        }
    }

	if (DEBUG) {
		mexPrintBase("w_vec.MBSREM_prepass = %u\n", w_vec.MBSREM_prepass);
		mexPrintBase("inputScalars.subsets = %u\n", inputScalars.subsets);
		mexPrintBase("inputScalars.osa_iter0 = %u\n", inputScalars.osa_iter0);
		mexPrintBase("inputScalars.size_of_x = %u\n", inputScalars.size_of_x);
		mexPrintBase("nProjections = %d\n", w_vec.nProjections);
		mexPrintBase("inputScalars.pitch = %d\n", inputScalars.pitch);
		mexPrintBase("inputScalars.useHelical = %d\n", inputScalars.useHelical);
		mexPrintBase("inputScalars.randoms_correction = %d\n", inputScalars.randoms_correction);
		mexPrintBase("inputScalars.scatter = %d\n", inputScalars.scatter);
		mexPrintBase("nColsD = %d\n", inputScalars.nColsD);
		mexPrintBase("nRowsD = %d\n", inputScalars.nRowsD);
		mexPrintBase("dPitchX = %f\n", w_vec.dPitchX);
		mexPrintBase("dPitchY = %f\n", w_vec.dPitchY);
		mexPrintBase("helicalRadius = %f\n", inputScalars.helicalRadius);
		mexEval();
	}

#ifndef CPU
	// Is there sufficient memory to load TOF data to the GPU memory?
	if (inputScalars.loadTOF && inputScalars.listmode == 0) {
		// A TOF-resolved randoms/scatter term is loaded to the device as well, i.e. the TOF data takes twice the memory
		const double tofDataBytes = static_cast<double>(inputScalars.kokoTOF * sizeof(float)) * ((inputScalars.randoms_correction && inputScalars.randomsTOF) ? 2. : 1.);
		if (static_cast<double>(mem) * 0.7 < tofDataBytes && inputScalars.TOF)
			inputScalars.loadTOF = false;
		else if (MethodList.CPType && static_cast<double>(mem) * 0.4 < tofDataBytes && inputScalars.TOF)
			inputScalars.loadTOF = false;
	}
#else
	inputScalars.loadTOF = true;
#endif

	inputScalars.TOFsubsets = inputScalars.subsetsUsed;
	if (!inputScalars.loadTOF || inputScalars.largeDim)
		inputScalars.TOFsubsets = 1U;

	// PWLS computes the weights from the measurements, which must therefore be on the device for every subset
	if (inputScalars.PWLS && (!inputScalars.CT || inputScalars.largeDim || !inputScalars.loadTOF || inputScalars.Nt > 1 || !(MethodList.PDHG || MethodList.PDDY))) {
		mexPrint("PWLS is supported only with CT data and PDHG or PDDY, without largeDim, with loadTOF and a single time step");
		return -1;
	}

	// Projector type 4 is not an adjoint pair for CT (Joseph forward projection, voxel-driven backprojection). The mismatch is large on
	// poorly observed image modes (volume edges and corners), and the primal-dual iteration can amplify it when it is weakly damped:
	// with the diagonal measurement preconditioner Sigma = 1 / (A1) is small and the iteration diverges within a few hundred iterations;
	// with many subsets it drifts slowly. The voxel-driven type 4 backprojection with another forward projector (e.g. 14 or 54) is much
	// further from an adjoint pair and diverges even without preconditioning. Positivity, or an adjoint pair (projector type 1 or 5),
	// avoids this (diagnosed 2026-11)
	if (MethodList.CPType && inputScalars.CT && (inputScalars.FPType == 4 || inputScalars.BPType == 4) && !inputScalars.enforcePositivity && inputScalars.verbose > 0) {
		if (inputScalars.BPType == 4 && inputScalars.FPType != 4)
			mexPrint("Warning: the type 4 CT backprojection is far from the adjoint of the selected forward projection. Without enforcePositivity, PDHG-type algorithms can diverge even without preconditioning. Enable enforcePositivity or use projector type 1 or 5");
		else if (w_vec.precondTypeMeas[0])
			mexPrint("Warning: projector type 4 is not an adjoint forward/backprojection pair for CT. Without enforcePositivity, PDHG-type algorithms with the diagonal measurement preconditioner (precondTypeMeas[0]) can diverge. Enable enforcePositivity or use projector type 1 or 5");
		else if (inputScalars.subsetsUsed > 1)
			mexPrint("Warning: projector type 4 is not an adjoint forward/backprojection pair for CT. Without enforcePositivity, PDHG-type algorithms with subsets can drift slowly over many iterations. Enable enforcePositivity or use projector type 1 or 5");
	}

	if (DEBUG && !inputScalars.CT) {
		mexPrintBase("TOFsubsets = %d\n", inputScalars.TOFsubsets);
		mexPrintBase("nBins = %d\n", nBins);
		mexPrintBase("TOF = %d\n", inputScalars.TOF);
		mexPrintBase("loadTOF = %d\n", inputScalars.loadTOF);
		mexEval();
	}

	// Initialize measurement and randoms data arrays.
    std::vector<std::vector<af::array>> mData(inputScalars.TOFsubsets);
    for (uint32_t to = 0; to < inputScalars.TOFsubsets; to++) {
        mData[to].resize(inputScalars.Nt);
        for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
            if (!inputScalars.largeDim && !MethodList.FDK) {
                if (inputScalars.subsetsUsed > 1 && (inputScalars.subsetType < 8 && inputScalars.subsetType > 0)) {
                    mData[to][timestep] = af::constant(0, lengthTOF[to + timestep * inputScalars.subsets], dType);
                    proj.memSize += (sizeof(float) * lengthTOF[to + timestep * inputScalars.subsets]);
                } else {
                    mData[to][timestep] = af::constant(0, inputScalars.nRowsD * inputScalars.nColsD * lengthTOF[to + timestep * inputScalars.subsets], dType);
                    proj.memSize += (sizeof(float) * inputScalars.nRowsD * inputScalars.nColsD * lengthTOF[to + timestep * inputScalars.subsets]);
                }
            }
        }
    }

    std::vector<std::vector<af::array>> aRand(inputScalars.Nt);
    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
        aRand[timestep].resize(inputScalars.TOFsubsets);
        if (inputScalars.randoms_correction) {
            for (int kk = inputScalars.osa_iter0; kk < inputScalars.TOFsubsets; kk++) {
                if (inputScalars.randomsTOF) {
                    // TOF-resolved additive term, same layout as the TOF measurements (see the loading of Sin below)
                    const int nInd = kk + timestep * inputScalars.subsets;
                    if (inputScalars.subsetsUsed > 1 && (inputScalars.subsetType < 8 && inputScalars.subsetType > 0)) {
                        aRand[timestep][kk] = loadTOFAdditive(sc_ra, length[nInd],
                            tofSubsetStart(pituus, nInd, timestep, inputScalars.subsets, 1, inputScalars.kokoTOF), inputScalars.kokoNonTOF, inputScalars.nBins); // pituus is cumulative over timesteps; tofSubsetStart gives the frame-local offset + kokoTOF * timestep
                        proj.memSize += (sizeof(float) * length[nInd] * inputScalars.nBins);
                    } else {
                        aRand[timestep][kk] = loadTOFAdditive(sc_ra, inputScalars.nRowsD * inputScalars.nColsD * length[nInd],
                            tofSubsetStart(pituus, nInd, timestep, inputScalars.subsets, static_cast<int64_t>(inputScalars.nRowsD) * inputScalars.nColsD, inputScalars.kokoTOF), inputScalars.kokoNonTOF, inputScalars.nBins);
                        proj.memSize += (sizeof(float) * inputScalars.nRowsD * inputScalars.nColsD * length[nInd] * inputScalars.nBins);
                    }
                } else if ((inputScalars.subsetsUsed > 1 && (inputScalars.subsetType < 8 && inputScalars.subsetType > 0)) || inputScalars.listmode > 0) {
                    aRand[timestep][kk] = af::array(length[kk + timestep * inputScalars.subsets], &sc_ra[pituus[kk + timestep * inputScalars.subsets]], AFTYPE);
                    proj.memSize += (sizeof(float) * length[kk + timestep * inputScalars.subsets]);
                } else {
                    aRand[timestep][kk] = af::array(inputScalars.nRowsD * inputScalars.nColsD * length[kk + timestep * inputScalars.subsets], 
                        &sc_ra[pituus[kk + timestep * inputScalars.subsets] * inputScalars.nRowsD * inputScalars.nColsD], AFTYPE);
                    proj.memSize += (sizeof(float) * inputScalars.nRowsD * inputScalars.nColsD * length[kk + timestep * inputScalars.subsets]);
                }
            }
        }
    }


	// The projector type 6 applies the multiplicative corrections from the host arrays (see type6Weights)
	w_vec.normHost = norm;
	w_vec.corrHost = extraCorr;
	if (inputScalars.projector_type == 6 && w_vec.maskBP != nullptr) {
		if (!prepareMaskBPType6(inputScalars, w_vec))
			return -1;
		if (!w_vec.maskBPVol.empty() && w_vec.maskPrior == w_vec.maskBP)
			w_vec.maskPrior = w_vec.maskBPVol.front().front().data();
	}


	// Host-side normalization (gain) of CT with count-based algorithms, one array per subset (static over the time steps),
	// same layout as the device normalization buffer: length[kk] * nRowsD * nColsD values starting at pituus[kk] * nRowsD * nColsD
	std::vector<af::array> aNorm;
	if (ctHostNorm) {
		const size_t normVec = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
		aNorm.resize(inputScalars.subsets);
		for (uint32_t kk = 0; kk < inputScalars.subsets; kk++) {
			aNorm[kk] = af::array(static_cast<dim_t>(length[kk] * normVec), &norm[pituus[kk] * normVec]);
			proj.memSize += (sizeof(float) * length[kk] * normVec);
		}
	}
	// CT normalization with linearized data (the flag was cleared above for the count-based algorithms): the backprojection type 5 applies
	// the normalization of each subset to the projections before the integral image is formed, same layout as above
	w_vec.normBP5.clear();
	if (inputScalars.CT && inputScalars.normalization_correction && inputScalars.size_norm > 1ULL && inputScalars.listmode == 0 && inputScalars.BPType == 5) {
		const size_t normVec = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
		w_vec.normBP5.resize(inputScalars.subsets);
		for (uint32_t kk = 0; kk < inputScalars.subsets; kk++) {
			w_vec.normBP5[kk] = af::array(static_cast<dim_t>(length[kk] * normVec), &norm[pituus[kk] * normVec]);
			proj.memSize += (sizeof(float) * length[kk] * normVec);
		}
	}


	// Create OpenCL buffers, CUDA/HIP arrays or Metal buffers
	if (inputScalars.SPECT && inputScalars.listmode > 0 && inputScalars.computeSensImag) {
		if (inputScalars.size_of_x % 6 != 0 || inputScalars.size_z % 2 != 0 ||
			inputScalars.size_of_x / 6 != inputScalars.size_z / 2) {
			std::fprintf(stderr, "Listmode SPECT sensitivity requires six x coordinates and two z coordinates per projection frame.\n");
			return -1;
		}
		const size_t sensitivityViews = inputScalars.size_of_x / 6;
		if (w_vec.detectorVectorSize != sensitivityViews) {
			std::fprintf(stderr, "Listmode SPECT sensitivity requires one DetectorVector entry per full projection frame.\n");
			return -1;
		}
		const size_t expectedWeightCount = sensitivityViews * static_cast<size_t>(inputScalars.Nt);
		if (!inputScalars.sensitivityViewWeights.empty()) {
			if (inputScalars.sensitivityViewWeights.size() != expectedWeightCount) {
				std::fprintf(stderr, "sensitivityViewWeights must have one row per full projection frame and one column per timestep.\n");
				return -1;
			}
			for (const float weight : inputScalars.sensitivityViewWeights) {
				if (!std::isfinite(weight) || weight < 0.f) {
					std::fprintf(stderr, "sensitivityViewWeights must contain finite, non-negative values.\n");
					return -1;
				}
			}
		}
		else if (inputScalars.Nt == 1) {
			// A static scan uses its full projection geometry with unit view weights.
			inputScalars.sensitivityViewWeights.assign(expectedWeightCount, 1.f);
		}
		else {
			std::fprintf(stderr, "Dynamic listmode SPECT sensitivity requires per-view timing, temporalBinIndex, or sensitivityViewWeights for every frame.\n");
			return -1;
		}
	}
	status = proj.createBuffers(inputScalars, w_vec, x, z_det, xy_index, z_index, L, pituus, atten, norm, extraCorr, length, MethodList);
	if (status != 0) return -1;

	// The square roots of the offset redundancy weights for the forward projections. Needed before the measurement data are loaded, since the data are weighted as well
	if (inputScalars.offsetSqrt)
		computeOffsetSqrtWeights(inputScalars, w_vec, length, pituus);

	// Special case for large dimensional reconstructions, i.e. cases where the image volume/measurements don't fit into the device memory
	// The z-slabs of the regular-path type 1 and 4 forward projection use the subvolume layout of largeDim
	if (inputScalars.largeDim || (inputScalars.nSlabFP > 0U && (inputScalars.FPType == 4 || inputScalars.FPType == 1))) {
#if defined(CPU)
		// The CPU median filter still writes the full image and has no chunk output range.
		if (inputScalars.largeDim && MethodList.MRP) {
			mexPrint("The median root prior with largeDim requires a GPU backend\n");
			return -1;
		}
#endif
		if (largeDimCreate(inputScalars, MethodList, w_vec) != 0)
			return -1;
	}

	// Load measurement data into device memory
    // If loadTOF = false, then only the first subset is loaded
    // Sin is [rows, cols, views, TOF bin, frame]. pituus already holds the frame start (views of the earlier frames), so the offset of (subset, TOF bin, frame)
    // only needs the TOF bin offset (kokoNonTOF * bin) and the whole-frame offset minus the part pituus already contains: (kokoTOF - kokoNonTOF) * frame
	if (!inputScalars.largeDim) {
        for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
            int status = 0;
            if (inputScalars.verbose >= 3 || DEBUG) {
                mexPrintBase("Loading measurement/randoms/scatter data for timestep %u\n", timestep);
                mexEval();
            }
            for (int kk = inputScalars.osa_iter0; kk < inputScalars.TOFsubsets; kk++) {
                int nInd = kk + timestep * inputScalars.subsets;
                if ((inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) || inputScalars.listmode > 0) {
                    if (inputScalars.TOF && inputScalars.listmode == 0) {
                        for (int64_t to = 0; to < inputScalars.nBins; to++) {
                            mData[kk][timestep](af::seq(length[nInd] * to, length[nInd] * (to + 1) - 1)) = af::array(length[nInd], 

                                &Sin[tofSubsetStart(pituus, nInd, timestep, inputScalars.subsets, 1, inputScalars.kokoTOF) + inputScalars.kokoNonTOF * to], AFTYPE); // pituus is cumulative over timesteps; tofSubsetStart gives the frame-local offset + kokoTOF * timestep

                        }
                        proj.memSize += (sizeof(float) * length[nInd] * inputScalars.nBins);
                    } else {
                        mData[kk][timestep]= af::array(length[nInd], &Sin[pituus[nInd]], AFTYPE);
                        proj.memSize += (sizeof(float) * length[nInd]);
                    }
                } else {
                    if (inputScalars.TOF && inputScalars.listmode == 0) {
                        for (int64_t to = 0; to < inputScalars.nBins; to++)
                            mData[kk][timestep](af::seq(inputScalars.nRowsD* inputScalars.nColsD* length[nInd] * to, 
                                inputScalars.nRowsD * inputScalars.nColsD* length[nInd] * (to + 1) - 1)) =
                            af::array(length[nInd] * inputScalars.nRowsD * inputScalars.nColsD, 

                                &Sin[tofSubsetStart(pituus, nInd, timestep, inputScalars.subsets, static_cast<int64_t>(inputScalars.nRowsD) * inputScalars.nColsD, inputScalars.kokoTOF) + inputScalars.kokoNonTOF * to], AFTYPE);

                        proj.memSize += (sizeof(float) * length[nInd] * inputScalars.nRowsD * inputScalars.nColsD * inputScalars.nBins);
                    } else {
                        mData[kk][timestep] = af::array(inputScalars.nRowsD * inputScalars.nColsD * length[nInd], 
                            &Sin[pituus[nInd] * inputScalars.nRowsD * inputScalars.nColsD], AFTYPE);
                        if (inputScalars.offsetSqrt)
                            applyOffsetSqrtW(mData[kk][timestep], inputScalars, w_vec, kk);
                        proj.memSize += (sizeof(float) * inputScalars.nRowsD * inputScalars.nColsD * length[nInd]);
                    }
                }
            }
        }
	}

	// Gaussian kernel for PSF
	af::array g;
	if (inputScalars.use_psf) {
		g = af::array(size_gauss, inputScalars.gaussian, AFTYPE);
		g = af::moddims(g, inputScalars.g_dim_x * 2u + 1u, inputScalars.g_dim_y * 2u + 1u, inputScalars.g_dim_z * 2u + 1u);
	}
	if (DEBUG) {
		mexPrintBase("g_elements = %u\n", g.elements());
		mexEval();
	}

	if (w_vec.MBSREM_prepass)
		w_vec.MBSREM_prepass = false;

#ifndef CPU
	if (inputScalars.projector_type != 6) {
		// Input constant data to the kernels
		status = proj.initializeKernel(inputScalars, w_vec);
		if (status != 0) {
			mexPrint("Failed to initialize kernel");
			return -1;
		}
		af::sync();
	}
#endif

	if (inputScalars.verbose >= 2 || DEBUG) {
		af::sync();
		proj.tStartAll = std::chrono::steady_clock::now();
	}

    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
	    initializeProxPriors(MethodList, inputScalars, vec, timestep);

	if (inputScalars.verbose >= 3 || DEBUG)
		mexPrint("Constant kernel variables set");

	// Compute values needed for MBSREM, MRAMLA and SPS.
    // CT count model: the algorithms that always receive intensity (count) data in Sin
    const bool ctCountModel = inputScalars.CT && (MethodList.OSEM || MethodList.ROSEM || MethodList.OSLOSEM || MethodList.ROSEMMAP || MethodList.COSEM || MethodList.ECOSEM ||
        MethodList.ACOSEM || MethodList.OSLCOSEM > 0 || MethodList.RAMLA || MethodList.BSREM || MethodList.RBI || MethodList.RBIOSL || MethodList.DRAMA ||
        MethodList.PKMA || MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.SAGA);

    // Curvature bound of the prior for the SPS / preconditioner type 6 step (main volume only)
    float priorKappa = 0.f;

    // Sets the images of the time step tt to ones (A * 1)
    auto setImagesToOnes = [&](const uint32_t tt) {
        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
            if (inputScalars.use_psf)
                vec.im_os_blurred[ii] = af::constant(1.f, inputScalars.im_dim[ii], af_dtype::f32);
            vec.im_os[tt][ii] = af::constant(1.f, inputScalars.im_dim[ii], af_dtype::f32);
        }
    };

    // Forward projects the images that are currently in vec.im_os[tt] (all volumes) over ONE subset (ll) into the flat array out
    // (lengthFull[indD] * nBins elements, summed over the volumes). uuSub is the (type 6) projection offset of the first projection of the
    // subset, the same offset is used for all the volumes
    auto forwardOneSubset = [&](const uint32_t tt, const uint32_t ll, const int64_t uuSub, af::array& out) -> int {
        int statusF = 0;
        const int indD = ll + tt * inputScalars.subsets;
        out = af::constant(0.f, lengthFull[indD] * nBins, 1, af_dtype::f32);
        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
            af::array oneInput;
            if (inputScalars.projector_type == 6) {
                oneInput = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD], af_dtype::f32); // The projectors accumulate into the output, so it starts from zero
                forwardProjectionType6(oneInput, w_vec, vec, inputScalars, length[indD], uuSub, proj, ii, atten, tt);
                if (type6Status(proj) != 0) return -1;
            }
            else {
                oneInput = af::constant(0.f, lengthFull[indD] * nBins, 1, af_dtype::f32); // The projectors accumulate into the output, so it starts from zero
                statusF = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, oneInput, ll, tt, length, g, lengthFull[indD], proj, ii, pituus);
                if (statusF != 0) return -1;
            }
            out += af::flat(oneInput);
        }
        out.eval();
        return 0;
    };

    // Forward projects the images that are currently in vec.im_os[tt] (all volumes) over all the subsets into one flat array. The
    // subsets are stored one after another. uu is the (type 6) projection offset, which is advanced by the number of projections of each subset
    auto forwardAllSubsets = [&](const uint32_t tt, int64_t& uu, af::array& Eout) -> int {
        int statusF = 0;
        if (inputScalars.projector_type == 6)
            Eout = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, inputScalars.nProjections);
        else
            Eout = af::constant(0.f, inputScalars.kokoTOF);
        int64_t alku = 0;
        for (uint32_t ll = 0; ll < inputScalars.subsetsUsed; ll++) {
            int indD = ll + tt * inputScalars.subsets;
            af::array oneSubset;
            statusF = forwardOneSubset(tt, ll, uu, oneSubset);
            if (statusF != 0) return -1;
            if (inputScalars.projector_type == 6)
                uu += length[indD];
            Eout(af::seq(alku, alku + lengthFull[indD] * nBins - 1)) += oneSubset;
            if (DEBUG) {
                mexPrintBase("E = %f\n", af::sum<float>(Eout));
                mexPrintBase("E.dims(0) = %d\n", Eout.dims(0));
                mexEval();
            }
            alku += lengthFull[indD] * nBins;
            Eout.eval();
        }
        Eout = af::flat(Eout);
        return 0;
    };

    // Computes the curvature preconditioner dP (preconditioner type 6 / SPS) of the time step tt:
    // dP = subsets / (backprojection of (A * 1) .* c + prior curvature), with c the ray curvature (see below).
    // The computation is done one subset at a time, so that nothing larger than the data of one subset is created on the device.
    // useCurrentImage: the reference image of the curvature (CT count model) is the current estimate vec.im_os[tt], otherwise
    // the initial image x0 (setup). The images in vec.im_os[tt] and vec.im_os_blurred are restored before returning.
    // Eones: an already computed A * 1 over all the subsets (the setup reuses the one needed for MBSREM epsilon),
    // if Eones is null A * 1 is computed here subset by subset
    auto computeCurvatureDP = [&](const uint32_t tt, const bool useCurrentImage, const af::array* Eones) -> int {
        int statusD = 0;
        // The TOF-resolved additive term has as many elements as the measurements
        const size_t randSize = inputScalars.randomsTOF ? inputScalars.kokoTOF : inputScalars.kokoNonTOF;
        // Save the state that is overwritten (af::array copies are reference counted, rebinding the vector element does not modify the saved handle)
        std::vector<af::array> savedIm(inputScalars.nMultiVolumes + 1), savedBlurred(inputScalars.nMultiVolumes + 1);
        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
            savedIm[ii] = vec.im_os[tt][ii];
            if (inputScalars.use_psf)
                savedBlurred[ii] = vec.im_os_blurred[ii];
        }
        bool noNorm = false;
        // Leaves everything as found
        auto finish = [&](const int s) -> int {
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                vec.im_os[tt][ii] = savedIm[ii];
                if (inputScalars.use_psf)
                    vec.im_os_blurred[ii] = savedBlurred[ii];
            }
            if (noNorm)
                proj.no_norm = 0;
            return s;
        };
        w_vec.dP[tt].resize(inputScalars.nMultiVolumes + 1);
        if (inputScalars.verbose >= 3 || DEBUG)
            mexPrint("Starting computation of dP for preconditioner type 6");

        // Image handles (reference counted, swapping them into vec.im_os is free). With a PSF the blurred image used by the forward
        // projection is computed from vec.im_os inside forwardProjectionAFOpenCL
        std::vector<af::array> onesIm(inputScalars.nMultiVolumes + 1), refIm(inputScalars.nMultiVolumes + 1);
        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
            onesIm[ii] = af::constant(1.f, inputScalars.im_dim[ii], af_dtype::f32);

        // Ray curvature c_i of the CT data term, dP uses the backprojection of c .* (A * 1):
        // - count model (Sin holds the intensities y, randoms/scatter rho = r / flat are in the units of the blank scan):
        //   c = max(y - r, 0)^2 / y with r = flat * rho (and c = 0 where y <= 0), the precomputed curvature at l* = log(flat / (y - r)) of
        //   Erdogan and Fessler 1999 (eq. 23). Without randoms this is max(y, 0).
        //   The curvature is computed from the data, so it is not a bound for a ray where the current estimate predicts a larger
        //   mean than the data. The initial image safeguard below raises c where the model curvature of the reference image is larger
        // - linear data with PWLS: c is the PWLS weight of the linearized data l, c = PWLSWeights(l)
        // - linear data without PWLS: c = 1 (the data term is a plain least squares one), E = A * 1 is used as is
        // - linear data with the diagonal measurement preconditioner (precondTypeMeas[0]): c = sqrt(PWLSWeights(l)) / (A * 1) with PWLS and 1 / (A * 1) without
        bool useSafeguard = false;
        if (inputScalars.CT && ctCountModel) {
            if (inputScalars.largeDim) {
                if (inputScalars.verbose >= 2 && !useCurrentImage)
                    mexPrint("Skipping the curvature initial image safeguard (largeDim)");
            }
            else {
                // Host-side detector gain (same arrays and ordering as in computeForwardStep: one array per subset)
                bool gainOk = true;
                if (ctHostNorm) {
                    for (uint32_t ll = 0; ll < inputScalars.subsetsUsed; ll++) {
                        const int indD = ll + tt * inputScalars.subsets;
                        if (ll >= aNorm.size() || static_cast<int64_t>(aNorm[ll].elements()) != lengthFull[indD] * nBins) {
                            gainOk = false;
                            break;
                        }
                    }
                }
                if (!gainOk) {
                    if (inputScalars.verbose >= 1)
                        mexPrint("Skipping the curvature initial image safeguard (the detector gain does not match the data layout)");
                }
                else {
                    useSafeguard = true;
                    // x_ref is the initial image (setup) or the current estimate (refresh)
                    int64_t dSum = 0LL;
                    for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                        if (useCurrentImage)
                            refIm[ii] = savedIm[ii];
                        else {
                            refIm[ii] = af::array(inputScalars.im_dim[ii], &x0[dSum], AFTYPE);
                            refIm[ii].eval();
                        }
                        dSum += inputScalars.im_dim[ii];
                    }
                }
            }
        }
        bool sizeWarned = false;

        // Accumulators of the subset backprojections and of the far initial image warning
        std::vector<af::array> acc(inputScalars.nMultiVolumes + 1);
        double sumBefore = 0., sumAfter = 0.;
        int64_t alku = 0;
        for (uint32_t ll = 0; ll < inputScalars.subsetsUsed; ll++) {
            const int indD = ll + tt * inputScalars.subsets;
            const int64_t len = lengthFull[indD] * nBins;
            // Projection offset of the first projection of this subset (type 6), the same one that the main loop uses for the subset
            int64_t uuSub = 0;
            if (inputScalars.projector_type == 6)
                for (uint32_t kk = 0; kk < ll; kk++)
                    uuSub += length[tt * inputScalars.subsets + kk];

            // The projection-sized temporaries of steps 1 and 2 (A * 1, the measurements, the randoms, the curvature, the reference forward
            // projection) are scoped to this block, so that only inputM is alive when the backprojection of step 3 allocates its own
            // projection-sized buffers
            af::array inputM;
            {
                // 1. A * 1 of this subset
                af::array Esub;
                if (Eones != nullptr)
                    Esub = (*Eones)(af::seq(static_cast<double>(alku), static_cast<double>(alku + len - 1)));
                else {
                    for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                        vec.im_os[tt][ii] = onesIm[ii];
                    statusD = forwardOneSubset(tt, ll, uuSub, Esub);
                    if (statusD != 0)
                        return finish(-1);
                }
                Esub = af::flat(Esub);

                // 2. Curvature of this subset
                af::array Sino = af::array(len, &Sin[inputScalars.kokoTOF * tt + alku], AFTYPE).as(f32);
                if (inputScalars.CT) {
                    af::array c;
                    bool useC = true;
                    if (ctCountModel) {
                        const af::array y = Sino;
                        af::array rand;
                        // Without randoms the subtracted term is zero, so no constant array is created for it
                        af::array yr;
                        if (inputScalars.randoms_correction) {
                            rand = af::array(len, &sc_ra[randSize * tt + alku], AFTYPE);
                            const af::array r = inputScalars.flat * af::flat(rand.as(f32));
                            yr = (af::max)(y - r, 0.f);
                        }
                        else
                            yr = (af::max)(y, 0.f);
                        const af::array pos = y > 0.f;
                        c = af::select(pos, yr * yr / af::select(pos, y, 1.f), 0.f);
                        // Initial image safeguard
                        if (useSafeguard) {
                            // l0 = A * x_ref
                            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                                vec.im_os[tt][ii] = refIm[ii];
                            af::array l0;
                            statusD = forwardOneSubset(tt, ll, uuSub, l0);
                            if (statusD != 0)
                                return finish(-1);
                            if (l0.elements() != c.elements()) {
                                if (inputScalars.verbose >= 1 && !sizeWarned)
                                    mexPrint("Skipping the curvature initial image safeguard (the forward projection size does not match the data)");
                                sizeWarned = true;
                            }
                            else {
                                l0 = (af::max)(l0, 0.f);
                                af::array e0 = af::exp(-l0);
                                if (ctHostNorm)
                                    e0 = aNorm[ll] * e0;
                                // Model curvature flat * e0 * max(1 - y * r / ybar^2, 0) of the reference image, ybar = flat * (e0 + rho)
                                af::array hdd = inputScalars.flat * e0;
                                if (inputScalars.randoms_correction) {
                                    const af::array rho = af::flat(rand.as(f32));
                                    const af::array ybar = inputScalars.flat * (e0 + rho);
                                    const af::array ratio = af::select(ybar > 0.f, y * inputScalars.flat * rho / (ybar * ybar), 0.f);
                                    hdd = hdd * (af::max)(1.f - ratio, 0.f);
                                }
                                if (inputScalars.verbose > 0)
                                    sumBefore += static_cast<double>(af::sum<float>(c));
                                c = (af::max)(c, hdd);
                                if (inputScalars.verbose > 0)
                                    sumAfter += static_cast<double>(af::sum<float>(c));
                            }
                        }
                    }
                    else if (inputScalars.PWLS) {
                        af::array l;
                        if (inputScalars.usingLinearizedData)
                            l = Sino;
                        else
                            l = af::log(inputScalars.flat / (af::max)(Sino, inputScalars.flat * 1e-6f));
                        c = PWLSWeights(l, inputScalars);
                        // With the diagonal measurement preconditioner the iterated operator is A^T (W^(1/2) / M) A with M = A * 1 = E,
                        // so the curvature of a ray is sqrt(c) / E and c .* E becomes sqrt(c)
                        if (w_vec.precondTypeMeas[0]) {
                            Esub = af::select(Esub > 0.f, af::sqrt(af::flat(c)), 0.f);
                            useC = false;
                        }
                    }
                    else {
                        useC = false;
                        // With the diagonal measurement preconditioner the iterated operator is A^T (1 / M) A with M = A * 1 = E,
                        // so the curvature of a ray is 1 / E and c .* E becomes one (this equals the image preconditioner type 0)
                        if (w_vec.precondTypeMeas[0])
                            Esub = af::select(Esub > 0.f, af::constant(1.f, Esub.dims(), f32), af::constant(0.f, Esub.dims(), f32));
                    }
                    if (useC)
                        Esub *= af::flat(c);
                    inputM = Esub.as(f32);
                }
                else {
                    af::array EE = af::constant(0.f, Sino.elements());
                    EE(Sino > 0.f) = Esub(Sino > 0.f) / Sino(Sino > 0.f);
                    inputM = EE.as(f32);
                }
                inputM.eval();
            }

            // 3. Backprojection of this subset, dP is accumulated as the sum of the subset backprojections
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                // computeIntegralImage modifies its input in place, so each volume gets its own copy when there are several volumes
                af::array inputMii = (inputScalars.nMultiVolumes > 0) ? inputM.copy() : inputM;
                computeIntegralImage(inputScalars, w_vec, length[indD], inputMii, meanBP, indD);
                const bool restoreNoNorm = (proj.no_norm == 0);
                if (restoreNoNorm) {
                    proj.no_norm = 1;
                    noNorm = true;
                }
                if (inputScalars.projector_type == 6) {
                    backprojectionType6(inputMii, w_vec, vec, inputScalars, length[indD], uuSub, proj, tt, ll, 0, 0, 0, ii, atten);
                    if (type6Status(proj) != 0) return finish(-1);
                }
                else {
                    // dP backprojects E over the events (not the sensitivity image over all detector pairs)
                    statusD = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, inputMii, ll, tt, length, lengthFull[indD],
                        meanBP, g, proj, false, ii, pituus);
                    if (statusD != 0)
                        return finish(-1);
                }
                if (restoreNoNorm) {
                    proj.no_norm = 0;
                    noNorm = false;
                }
                if (ll == 0)
                    acc[ii] = vec.rhs_os[tt][ii].copy();
                else
                    acc[ii] = acc[ii] + vec.rhs_os[tt][ii];
                acc[ii].eval();
            }
            alku += len;
        }
        if (inputScalars.verbose > 0 && sumAfter > 2. * sumBefore)
            mexPrint("Warning: the initial image is far from the measured data, the curvature preconditioner (type 6 / SPS) is conservative. Use a better initial image (e.g. FDK) or set curvatureRefresh > 0");

        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
            // dP = subsets / (sum over the subsets of the backprojections + curvScale * beta * kappa)
            // Each sub-iteration uses the subset data gradient. For the methods with the per-subiteration prior beta / subsets
            // (the subsetScale list in computeOSEstimates) the prior curvature scaled by subsets is beta * kappa (curvScale = 1).
            // For the other users of dP (PDHG family, FISTA) the prior keeps the full beta, so the curvature term is
            // subsets * beta * kappa (curvScale = subsets). The prior is applied to the main volume only
            const float curvScale = (MethodList.OSLOSEM || MethodList.RBIOSL || MethodList.PKMA || MethodList.MBSREM || MethodList.MRAMLA || MethodList.SPS || MethodList.SAGA)
                ? 1.f : static_cast<float>(inputScalars.subsetsUsed);
            if (ii == 0 && priorKappa > 0.f)
                w_vec.dP[tt][ii] = static_cast<float>(inputScalars.subsetsUsed) / (acc[ii]
                    + curvScale * w_vec.beta * priorKappa);
            else
                w_vec.dP[tt][ii] = static_cast<float>(inputScalars.subsetsUsed) / acc[ii];
            // A voxel with zero curvature is not seen by any ray with data (empty voxel), a step of 1 there would be many orders of
            // magnitude too large, so the step of such voxels is set to zero
            w_vec.dP[tt][ii](af::isNaN(w_vec.dP[tt][ii])) = 0.f;
            w_vec.dP[tt][ii](af::isInf(w_vec.dP[tt][ii])) = 0.f;
            w_vec.dP[tt][ii].eval();
            // The memory is counted only when dP is created (not when it is refreshed)
            if (!useCurrentImage)
                proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
        }
        // Release the volume-sized temporaries of the computation (savedIm is kept, finish restores it). The cached buffers of the
        // projection-sized and volume-sized temporaries of the subset loop would otherwise stay allocated during the iterations
        // (about 2.5 GB at a 1436 x 1436 detector with 25 projections per subset). This runs only in the setup and at the
        // curvatureRefresh iterations, so the cost of the garbage collection is not paid in every iteration
        acc.clear();
        onesIm.clear();
        refIm.clear();
        // finish restores vec.im_os (which still refers to the last swapped-in image) before the garbage collection
        const int statusFinish = finish(0);
        af::sync();
        af::deviceGC();
        if (DEBUG || inputScalars.verbose >= 3)
            mexPrint("dP computation finished");
        return statusFinish;
    };

    if ((MethodList.MBSREM || MethodList.MRAMLA || MethodList.SPS || w_vec.precondTypeIm[6])) {
        if (inputScalars.verbose >= 3)
            mexPrint("Starting computation of E for MBSREM/MRAMLA/SPS");

        int status = 0;

        // Resize vectors
        w_vec.epsilon_mramla.resize(inputScalars.Nt);
        w_vec.dP.resize(inputScalars.Nt);

        if ((w_vec.precondTypeIm[6] || MethodList.SPS) && w_vec.beta > 0.f) {
            bool unboundedPrior = false;
            priorKappa = separablePriorCurvature(MethodList, w_vec, unboundedPrior);
            if (unboundedPrior && inputScalars.verbose > 0)
                mexPrint("Warning: no curvature bound is available for the selected prior; the SPS / preconditioner type 6 step uses the data curvature only and may diverge with large beta");
            if (inputScalars.verbose >= 3)
                mexPrintBase("Prior curvature bound kappa = %f\n", priorKappa);
        }

        // Loop through each time-step
        for (uint32_t tt = t0; tt < inputScalars.Nt; tt++) {
            // The projection-sized device arrays are created only when the MBSREM/MRAMLA epsilon needs them. The curvature
            // preconditioner works one subset at a time
            af::array rand;
            if (!inputScalars.CT && inputScalars.randoms_correction) {
                // The TOF-resolved additive term has as many elements as the measurements
                const size_t randSize = inputScalars.randomsTOF ? inputScalars.kokoTOF : inputScalars.kokoNonTOF;
                rand = af::array(randSize, &sc_ra[randSize * tt], AFTYPE);
            }
            const bool needDP = (w_vec.precondTypeIm[6] || MethodList.SPS);
            const bool needEps = !inputScalars.CT && (MethodList.MBSREM || MethodList.MRAMLA || MethodList.SPS) &&
                (inputScalars.randoms_correction == 0 || !af::allTrue<bool>(rand > 0));
            af::array E;
            if (needEps) {
                af::array Sino = af::array(inputScalars.kokoTOF, &Sin[inputScalars.kokoTOF * tt], AFTYPE).as(f32);
                int64_t uu = 0;
                setImagesToOnes(tt);
                status = forwardAllSubsets(tt, uu, E);
                if (status != 0) return -1;
                if (inputScalars.verbose >= 3 || DEBUG)
                    mexPrint("Computing epsilon value for MBSREM/MRAMLA");
                w_vec.epsilon_mramla[tt] = MBSREM_epsilon(Sino, E, inputScalars.epps, inputScalars.randoms_correction, rand, inputScalars.TOF, nBins, inputScalars.CT, inputScalars.randomsTOF);
                if (inputScalars.verbose >= 3 || DEBUG)
                    mexPrint("Epsilon value for MBSREM/MRAMLA computed");
            }
            if (needDP) {
                status = computeCurvatureDP(tt, false, needEps ? &E : nullptr);
                if (status != 0) return -1;
                if (DEBUG) {
                    const float med = af::median<float>(w_vec.dP[tt][0]);
                    for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                        mexPrintBase("normi = %f\n", af::norm(w_vec.dP[tt][ii]));
                        mexPrintBase("median = %f\n", af::median<float>(w_vec.dP[tt][ii]));
                        mexPrintBase("mediansuhde = %f\n", af::median<float>(w_vec.dP[tt][ii]) / med);
                        mexPrintBase("ii = %d\n", ii);
                        mexEval();
                    }
                }
            }
            //proj.memSize -= (sizeof(float) * inputScalars.kokoTOF);
        }
        if (inputScalars.verbose >= 3 || DEBUG)
                mexPrint("E computation finished");
        if (status != 0) return -1;
    }

    if (inputScalars.largeDim) {
#ifdef MATLAB
        apuF = getSingles(cell, "solu");
#else
        apuF = cell;
#endif
        if (MethodList.CPType) {
            apuMVec.assign(inputScalars.kokoTOF, 0.f);
            apuUVec.assign(inputScalars.im_dim[0], 0.f);
            apuM = apuMVec.data();
            apuU = apuUVec.data();
        }
        if (largeDimHaloPrior(MethodList)) {
            // Only the last startPr elements of a chunk are needed as the halo of the next chunk
            uint32_t maxStartPr = 0U;
            for (uint32_t kk = 0; kk < inputScalars.nChunks; kk++)
                maxStartPr = std::max(maxStartPr, inputScalars.lDimStruct.startPr[kk]);
            apuPr.resize(maxStartPr);
        }
#if defined(CUDA) || defined(HIP)
        // FDK keeps its transfers of the image buffer on the ArrayFire host copies
        if (!MethodList.FDK) {
            pinF = registerLargeDimBuffer(lockF, apuF, static_cast<size_t>(inputScalars.lDimStruct.cumDim[inputScalars.nChunks]), "of the image", inputScalars);
            if (MethodList.CPType) {
                pinM = registerLargeDimBuffer(lockM, apuM, apuMVec.size(), "of the dual variable", inputScalars);
                pinU = registerLargeDimBuffer(lockU, apuU, apuUVec.size(), "of uCP", inputScalars);
            }
        }
#endif
    }

    const bool CTOSEMBranch = inputScalars.CT && (MethodList.ACOSEM || MethodList.OSLCOSEM > 0 || MethodList.OSEM || MethodList.COSEM || MethodList.ECOSEM ||
        MethodList.ROSEM || MethodList.OSLOSEM || MethodList.ROSEMMAP);
#if defined(CUDA) || defined(HIP) || defined(OPENCL) || defined(METAL)
    const bool concurrentBP = inputScalars.nMultiVolumes > 0 && !CTOSEMBranch;
#else
    const bool concurrentBP = false;
#endif
    
    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
        // Compute sensitivity image for the whole measurement domain.
        if ((w_vec.computeD || (inputScalars.listmode > 0 && inputScalars.computeSensImag)) && (timestep == 0 || inputScalars.DPerTimestep)) {
            if (DEBUG || inputScalars.verbose >= 3)
                mexPrint("Starting computation of sensitivity image (D)");
            w_vec.D[timestep].resize(inputScalars.nMultiVolumes + 1);
            uint8_t apuN = proj.no_norm;
            proj.no_norm = 1;
            int64_t uu = 0;
            if (inputScalars.largeDim) {
                apuDVec.assign(inputScalars.im_dim[0], 0.f);
                apuD = apuDVec.data();
#if defined(CUDA) || defined(HIP)
                if (!MethodList.FDK)
                    pinD = registerLargeDimBuffer(lockD, apuD, apuDVec.size(), "of the sensitivity image", inputScalars);
#endif
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                    if (ii == 0) {
                        // Chunk loop outermost: the subset sum stays on the device and each chunk is downloaded once
                        for (int kk = 0; kk < inputScalars.nChunks; kk++) {
                            largeDimFirst(inputScalars, proj, kk);
                            af::array imApu;
                            for (uint32_t subIter = 0; subIter < inputScalars.subsetsUsed; subIter++) {
                                int indD = subIter + timestep * inputScalars.subsets;
                                af::array oneInput = af::constant(1.f, lengthFull[indD] * nBins);
                                status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, oneInput, subIter, timestep, length,
                                    lengthFull[indD], meanBP, g, proj, false, 0, pituus);
                                if (status != 0) {
                                    return -1;
                                }
                                if (subIter == 0)
                                    imApu = vec.rhs_os[timestep][0].copy();
                                else
                                    imApu += vec.rhs_os[timestep][0];
                                imApu.eval();
                            }
                            if (inputScalars.subsetsUsed > 1)
                                imApu /= static_cast<float>(inputScalars.subsetsUsed);
                            imApu(imApu == 0.f) = 1.f;
                            imApu.eval();
                            imApu.host(&apuD[inputScalars.lDimStruct.cumDim[kk]]);
                        }
                        largeDimLast(inputScalars, proj);
                    } else {
                        for (uint32_t subIter = 0; subIter < inputScalars.subsetsUsed; subIter++) {
                            int indD = subIter + timestep * inputScalars.subsets;
                            af::array oneInput;
                            oneInput = af::constant(1.f, lengthFull[indD] * nBins);
                            status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, oneInput, subIter, timestep, length, lengthFull[indD], 
                                meanBP, g, proj, false, ii, pituus);
                            if (status != 0) {
                                return -1;
                            }
                            if (subIter == 0)
                                w_vec.D[timestep][ii] = vec.rhs_os[timestep][ii].as(f32);
                            else {
                                w_vec.D[timestep][ii] += vec.rhs_os[timestep][ii].as(f32);
                            }
                            w_vec.D[timestep][ii].eval();
                        }
                    }
                }
                for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
                    if (inputScalars.subsetsUsed > 1)
                        w_vec.D[timestep][ii] /= static_cast<float>(inputScalars.subsetsUsed);
                    w_vec.D[timestep][ii](w_vec.D[timestep][ii] == 0.f) = 1.f;
                    w_vec.D[timestep][ii].eval();
                }
            }
            else {
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                    if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
                        uint64_t m_size;
                        af::array oneInput;
                        if (inputScalars.SPECT) {
                            const size_t sensitivityViews = inputScalars.size_of_x / 6;
                            m_size = static_cast<uint64_t>(inputScalars.nRowsD) * inputScalars.nColsD * sensitivityViews;
                            const float* frameWeights = inputScalars.sensitivityViewWeights.data() + sensitivityViews * timestep;
                            oneInput = af::array(static_cast<dim_t>(sensitivityViews), frameWeights, afHost);
                        }
                        else {
                            m_size = static_cast<uint64_t>(inputScalars.det_per_ring) * inputScalars.det_per_ring * inputScalars.rings * inputScalars.rings;
                            if (inputScalars.nLayers > 1)
                                m_size *= static_cast<uint64_t>(inputScalars.nLayers) * inputScalars.nLayers;
                            oneInput = af::constant(0.f, 1, 1);
                        }
                        if (DEBUG) {
                            mexPrintBase("m_size = %u\n", m_size);
                            mexPrintBase("inputScalars.det_per_ring = %u\n", inputScalars.det_per_ring);
                            mexPrintBase("inputScalars.rings = %u\n", inputScalars.rings);
                            mexEval();
                        }
                        status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, oneInput, 0, timestep, length, m_size, meanBP, g, 
                            proj, true, ii, pituus);
                        if (status != 0) {
                            return -1;
                        }
                        // The per-subset sensitivity is the unclamped backprojection divided by the number of subsets, floored at epps like the other projectors
                        const af::array sensRaw = vec.rhs_os[timestep][ii].as(f32);
                        vec.rhs_os[timestep][ii](vec.rhs_os[timestep][ii] < inputScalars.epps) = inputScalars.epps;
                        if (w_vec.computeD) {
                            w_vec.D[timestep][ii] = vec.rhs_os[timestep][ii].as(f32);
                            w_vec.D[timestep][ii].eval();
                        }
                        // The algorithms that use D may also need the per-subset sensitivity image (e.g. RBI, DRAMA), so Summ is
                        // always filled when slots exist. no_norm is set after this, so Summ is never accumulated later
                        if (vec.Summ[timestep].size() > static_cast<size_t>(ii)) {
                            for (size_t kk = 0; kk < vec.Summ[timestep][ii].size(); kk++) {
                                vec.Summ[timestep][ii][kk] = sensRaw / static_cast<float>(inputScalars.subsets);
                                vec.Summ[timestep][ii][kk](vec.Summ[timestep][ii][kk] < inputScalars.epps) = inputScalars.epps;
                                vec.Summ[timestep][ii][kk].eval();
                                if (DEBUG)
                                    mexPrintBase("sum(vec.Summ[timestep][ii][kk]) = %f\n", af::sum<float>(vec.Summ[timestep][ii][kk]));
                            }
                        }
                    } else {
                        // Every volume goes through the same projections, so the first projection of
                        // the subset starts from the beginning again for each of them
                        uu = 0;
                        for (uint32_t subIter = 0; subIter < inputScalars.subsetsUsed; subIter++) {
                            int indD = subIter + timestep * inputScalars.subsets;
                            af::array oneInput;
                            if (SENSSCALE && inputScalars.CT)
                                oneInput = af::flat(mData[subIter][timestep]);
                            else if (inputScalars.PWLS) // K^T 1 = A^T W^{1/2} 1 with K = W^{1/2} A
                                oneInput = af::sqrt(PWLSWeights(af::flat(mData[subIter][timestep]), inputScalars));
                            else
                                oneInput = af::constant(1.f, lengthFull[indD] * nBins);
                            computeIntegralImage(inputScalars, w_vec, length[indD], oneInput, meanBP, indD);
                            oneInput.eval();
                            if (inputScalars.projector_type == 6) {
                                backprojectionType6(oneInput, w_vec, vec, inputScalars, length[indD], uu, proj, timestep, subIter, 0, 0, 0, ii, atten);
                                if (type6Status(proj) != 0)
                                    return -1;
                            }
                            else {
                                status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, oneInput, subIter, timestep, length, 
                                    lengthFull[indD], meanBP, g, proj, false, ii, pituus);
                                if (status != 0) {
                                    return -1;
                                }
                            }
                            if (subIter == 0)
                                w_vec.D[timestep][ii] = vec.rhs_os[timestep][ii].as(f32);
                            else {
                                w_vec.D[timestep][ii] += vec.rhs_os[timestep][ii].as(f32);
                            }
                            w_vec.D[timestep][ii].eval();
                            if (inputScalars.projector_type == 6)
                                uu += length[indD];
                        }
                    }
                }
                if (w_vec.computeD) {
                    for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                        if (inputScalars.subsetsUsed > 1)
                            w_vec.D[timestep][ii] /= static_cast<float>(inputScalars.subsetsUsed);
                        if (DEBUG)
                            mexPrintBase("sum(w_vec.D[timestep][ii]) = %f\n", af::sum<float>(w_vec.D[timestep][ii]));
                        w_vec.D[timestep][ii](w_vec.D[timestep][ii] == 0.f) = 1.f;
                        w_vec.D[timestep][ii].eval();
                        proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
                    }
                }
            }
            proj.no_norm = apuN;
            if (inputScalars.listmode > 0 && inputScalars.computeSensImag)
                proj.no_norm = 1;
            if (DEBUG || inputScalars.verbose >= 3)
                mexPrint("D computation finished");
        }

        // Compute the measurement sensitivity image for each subset.
        if (w_vec.computeM && framesShareOperator && timestep > t0) {
            // The frames share the operator, so M is the same. The arrays are read-only after this, so a shallow copy
            // (reference counted by ArrayFire) is enough and no extra memory is used
            w_vec.M[timestep] = w_vec.M[t0];
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                vec.im_os[timestep][ii] = af::constant(1.f, inputScalars.im_dim[ii]);
            if (inputScalars.verbose >= 3)
                mexPrint("M shared with the first timestep");
        }
        else if (w_vec.computeM) {
            if (inputScalars.verbose >= 3)
                mexPrint("Starting computation of measurement sensitivity image (M)");
            int64_t uu = 0;
            for (uint32_t ll = 0; ll < inputScalars.subsetsUsed; ll++) {
                int indD = ll + timestep * inputScalars.subsets;
                w_vec.M[timestep].push_back(af::constant(0.f, lengthFull[indD] * nBins, 1));
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                    af::array oneInput;
                    if (inputScalars.use_psf) {
                        vec.im_os_blurred[ii] = af::constant(1.f, inputScalars.im_dim[ii]);
                    }
                    vec.im_os[timestep][ii] = af::constant(1.f, inputScalars.im_dim[ii]);
                    // The forward projectors accumulate into the output array, so it has to start from zero
                    if (inputScalars.projector_type == 6) {
                        oneInput = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD]);
                        forwardProjectionType6(oneInput, w_vec, vec, inputScalars, length[indD], uu, proj, ii, atten, timestep);
                        if (type6Status(proj) != 0)
                            return -1;
                    }
                    else {
                        oneInput = af::constant(0.f, lengthFull[indD] * nBins, 1);
                        status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, oneInput, ll, timestep, length, g, lengthFull[indD], proj, ii, pituus);
                        if (status != 0) {
                            return - 1;
                        }
                    }
                    // The type-6 projection is a 3-D array (nRowsD x nColsD x views), M is a vector
                    if (inputScalars.projector_type == 6)
                        oneInput = af::flat(oneInput);
                    w_vec.M[timestep][ll] += oneInput;
                    if (DEBUG) {
                        mexPrintBase("w_vec.M[timestep][ll] = %f\n", af::sum<float>(w_vec.M[timestep][ll]));
                        mexPrintBase("w_vec.M[timestep][ll].dims(0) = %d\n", w_vec.M[timestep][ll].dims(0));
                        mexEval();
                    }
                }
                // Every volume projects the same subset, so the first projection of the subset only
                // moves on once all of them are done
                if (inputScalars.projector_type == 6)
                    uu += length[indD];
                w_vec.M[timestep][ll].eval();
                w_vec.M[timestep][ll](w_vec.M[timestep][ll] == 0.f) = 1.f;
                proj.memSize += (sizeof(float) * lengthFull[indD] * nBins);
            }
            if (inputScalars.verbose >= 3)
                mexPrint("M computation finished");
        }
    }
    
    // Use power method to compute the tau/primal value, if necessary
    if ((MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1) && w_vec.tauCP[0][0] == 0.f) {
        for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
            if (framesShareOperator && timestep > 0U) {
                // Identical operator for every frame: copy all per-timestep outputs of the power method from the first one
                w_vec.tauCP[timestep] = w_vec.tauCP[0];
                w_vec.tauCP2[timestep] = w_vec.tauCP2[0];
                w_vec.sigmaCP[timestep] = w_vec.sigmaCP[0];
                w_vec.sigma2CP[timestep] = w_vec.sigma2CP[0];
                w_vec.LCP[timestep] = w_vec.LCP[0];
                w_vec.LCP2[timestep] = w_vec.LCP2[0];
                continue;
            }
            status = powerMethod(inputScalars, w_vec, length, proj, vec, MethodList, pituus, timestep, g, apuF, apuD, atten,
                inputScalars.PWLS ? af::array(af::flat(mData[0][timestep])) : af::array());
            if (status != 0) {
                return -1;
            }
        }
    }
        
    if ((inputScalars.verbose >= 3 && (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1)) || DEBUG) {
        mexPrintVarf("Primal step size (tau) is ", w_vec.tauCP[0][0]);
        mexPrintVarf("Dual step size (sigma) is ", w_vec.sigmaCP[0][0]);
    }

    // Compute the necessary precomputations for the RDP reference image method: https://doi.org/10.1109/TMI.2019.2913889
    if (MethodList.RDP && w_vec.RDPLargeNeighbor && w_vec.RDP_anatomical) {
        w_vec.RDPref.resize(inputScalars.Nt);
        // The forward/backprojections of this precomputation must not accumulate the sensitivity image: with no_norm == 0 the BP
        // kernels add to d_Summ, which is not yet bound here (illegal address on CUDA, and on OpenCL the result changed by 13 %
        // even with beta = 0)
        const uint8_t noNormRDPRef = proj.no_norm;
        proj.no_norm = 1;
        for (uint32_t timestep = t0; timestep < inputScalars.Nt; timestep++) {
			int64_t uu = 0;
			w_vec.RDPref[timestep] = af::constant(0.f, inputScalars.im_dim[0]);
			for (uint32_t ll = 0; ll < inputScalars.subsetsUsed; ll++) {
                int indD = ll + timestep * inputScalars.subsets;
				// NOTE: the projectors accumulate into the output, so these start-from-one arrays give (A*1 + 1) and (A*ref + 1); the +1 acts as a floor for rays with a zero reference forward projection and is kept until a principled floor (e.g. ybar = A*ref + background) is decided
				af::array oneInput1, oneInput2;
				const int64_t uuSub = uu; // the first view of the subset (both forward projections and the backprojection go through the same views)
				vec.im_os[timestep][0] = af::constant(1.f, inputScalars.im_dim[0]);
				if (inputScalars.projector_type == 6) {
					oneInput1 = af::constant(1.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD]);
					forwardProjectionType6(oneInput1, w_vec, vec, inputScalars, length[indD], uuSub, proj, 0, atten, timestep);
					if (type6Status(proj) != 0)
						return -1;
				}
				else {
					oneInput1 = af::constant(1.f, lengthFull[indD] * nBins, 1);
					status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, oneInput1, ll, timestep, length, g, lengthFull[indD], proj, 0, pituus);
					if (status != 0) {
						return -1;
					}
				}
				vec.im_os[timestep][0] = af::array(inputScalars.im_dim[0], w_vec.RDP_ref);
				if (inputScalars.projector_type == 6) {
					oneInput2 = af::constant(1.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD]);
					forwardProjectionType6(oneInput2, w_vec, vec, inputScalars, length[indD], uuSub, proj, 0, atten, timestep);
					if (type6Status(proj) != 0)
						return -1;
				}
				else {
					oneInput2 = af::constant(1.f, lengthFull[indD] * nBins, 1);
					status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, oneInput2, ll, timestep, length, g, lengthFull[indD], proj, 0, pituus);
					if (status != 0) {
						return -1;
					}
				}
				// Load the subset's measurements exactly as the main data loader does (CT/SPECT/sinogram data have nRowsD * nColsD
				// elements per projection/sinogram index); before, apuData had only length elements per bin, so CT failed with a size mismatch
				// pituus is cumulative over timesteps: sinogram data uses the frame-local offset + kokoTOF * timestep (tofSubsetStart), list-mode data the cumulative event offset
				af::array apuData = af::constant(0.f, lengthFull[indD] * nBins);
				if ((inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) || inputScalars.listmode > 0)
					for (int64_t to = 0; to < nBins; to++)

						apuData(af::seq(length[indD] * to, length[indD] * (to + 1) - 1)) = af::array(length[indD],
							&Sin[(inputScalars.listmode > 0 ? static_cast<size_t>(pituus[indD]) : tofSubsetStart(pituus, indD, timestep, inputScalars.subsets, 1, inputScalars.kokoTOF)) + inputScalars.kokoNonTOF * to], AFTYPE).as(f32);
				else
					for (int64_t to = 0; to < nBins; to++)
						apuData(af::seq(lengthFull[indD] * to, lengthFull[indD] * (to + 1) - 1)) = af::array(lengthFull[indD],
							&Sin[tofSubsetStart(pituus, indD, timestep, inputScalars.subsets, static_cast<int64_t>(inputScalars.nRowsD) * inputScalars.nColsD, inputScalars.kokoTOF) + inputScalars.kokoNonTOF * to], AFTYPE).as(f32);

				oneInput1 = (apuData / (oneInput2 * oneInput2)) * oneInput1;
				af::eval(oneInput1);
				if (inputScalars.projector_type == 6) {
					backprojectionType6(oneInput1, w_vec, vec, inputScalars, length[indD], uuSub, proj, timestep, ll, 0, 0, 0, 0, atten);
					if (type6Status(proj) != 0)
						return -1;
				}
				else {
					// The type 5 backprojection takes the integral image of the projections; oneInput1 is not used after this
					computeIntegralImage(inputScalars, w_vec, length[indD], oneInput1, meanBP, indD);
					status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, oneInput1, ll, timestep, length, lengthFull[indD], meanBP, 
                        g, proj, false, 0, pituus);
					if (status != 0) {
						return -1;
					}
				}
				if (inputScalars.projector_type == 6)
					uu += length[indD];
				// Accumulate the backprojection over the subsets (the result then does not depend on the number of subsets)
				w_vec.RDPref[timestep] += vec.rhs_os[timestep][0];
				af::eval(w_vec.RDPref[timestep]);
			}
			// The kernels weight each voxel pair with the geometric mean of the reference values of the two voxels,
			// sqrt(k_j * k_k) = sqrt(k_j) * sqrt(k_k). Store the square root, so that the kernels only need to multiply.
			// With kappa = sqrt(sum of the backprojections over the subsets), the stored value is sqrt(kappa)
			// The type 5 backprojection can give small negative values (float32 integral image rounding) where the true value is zero, which would make the roots NaN
			w_vec.RDPref[timestep](w_vec.RDPref[timestep] < 0.f) = 0.f;
			w_vec.RDPref[timestep] = af::sqrt(af::sqrt(w_vec.RDPref[timestep] + inputScalars.epps));
			af::eval(w_vec.RDPref[timestep]);
            proj.memSize += (sizeof(float) * inputScalars.im_dim[0]);
			if (DEBUG) {
				mexPrintBase("w_vec.RDPref[timestep] = %f\n", af::sum<float>(w_vec.RDPref[timestep]));
				mexEval();
				if (af::anyTrue<bool>(af::isNaN(w_vec.RDPref[timestep])))
					return -1;
				if (af::anyTrue<bool>(af::isInf(w_vec.RDPref[timestep])))
					return -1;
			}
		}
		proj.no_norm = noNormRDPRef;
#ifndef CPU
		// fastPDHG fuses the prior into the backprojection kernel and never calls RDPAF, so the (constant, Nt == 1) reference
		// must be uploaded here once. Before, the kernel read an uninitialised image (OpenCL) or a nonexistent texture (CUDA/HIP)
		if (inputScalars.fastPDHG && proj.fastNLMUsed && inputScalars.useImages && !inputScalars.largeDim) {
#if defined(CUDA) || defined(HIP)
			CUdeviceptr* d_ref = transferAF(w_vec.RDPref[0]);
			status = proj.transferTex(inputScalars, d_ref, true, inputScalars.Nz[0]);
			w_vec.RDPref[0].unlock();
			if (status != 0) {
				mexPrint("Failed to upload the RDP reference image for fastPDHG\n");
				return -1;
			}
			proj.RDPRefPersistent = true;
#elif defined(METAL)
			AFDEVBUFF_t d_ref = transferAF(w_vec.RDPref[0]);
			status = proj.transferTex(inputScalars, d_ref, true, inputScalars.Nz[0]);
			w_vec.RDPref[0].unlock();
			if (status != 0) {
				mexPrint("Failed to upload the RDP reference image for fastPDHG\n");
				return -1;
			}
			proj.RDPRefPersistent = true;
#elif defined(OPENCL)
			status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*w_vec.RDPref[0].device<cl_mem>(), true), proj.d_RDPrefI, 0, proj.origin, proj.region);
			w_vec.RDPref[0].unlock();
			if (status != CL_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to upload the RDP reference image for fastPDHG\n");
				return -1;
			}
#endif
		}
#endif
    }
#ifndef CPU
	if (inputScalars.fastPDHG) {
		af::sync();
		for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
			for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
				// Clear the backprojection output memory such that it no longer takes space when using fastPDHG
				vec.rhs_os[timestep][ii] = af::constant(0.f, 1);
			}
		af::deviceGC();
		if (DEBUG)
			mexPrint("rhs_os released (fastPDHG)");
	}
#endif

    // Initial values
    if (!inputScalars.largeDim && !MethodList.FDK) {
        for (int tt = 0; tt < inputScalars.Nt; tt++) {
            int64_t dSum = 0LL;
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                vec.im_os[tt][ii] = af::array(inputScalars.im_dim[ii], &x0[dSum], AFTYPE);
                // Mask the initial image so voxels excluded from updates do not contribute to forward projection.
                if (w_vec.maskBP != nullptr && (ii == 0 || inputScalars.projector_type == 6 || hasPackedSpectMaskBP(inputScalars))) {
                    af::array maskX0;
                    if (!maskBPArray(maskX0, inputScalars, w_vec, ii, tt))
                        return -1;
                    vec.im_os[tt][ii] *= maskX0.as(vec.im_os[tt][ii].type());
                }
                dSum += inputScalars.im_dim[ii];
                vec.im_os[tt][ii].eval();
                proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
                if (DEBUG) {
                    mexPrintBase("dSum = %d\n", dSum);
                    mexPrintBase("vec.im_os[ii = %f\n", af::sum<float>(vec.im_os[tt][ii]));
                    mexPrintBase("max(vec.im_os[ii) = %f\n", af::max<float>(vec.im_os[tt][ii]));
                    mexPrintBase("min(vec.im_os[ii) = %f\n", af::min<float>(vec.im_os[tt][ii]));
                    mexPrintBase("ii = %d\n", ii);
                    mexPrintBase("inputScalars.im_dim[ii] = %d\n", inputScalars.im_dim[ii]);
                    mexEval();
                }
            }
        }
    }


    if (inputScalars.stochastic) {
        inputScalars.subsets = 1;
    }

    // FDK only computations
    if (MethodList.FDK) {
        for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
			inputScalars.Niter = 0;
			// Regular FDK
			if (!inputScalars.largeDim) {
				// Number of measurements of this frame (the sizes can differ between the frames)
				const int indD0 = timestep * inputScalars.subsets;
				fullMSize = pituus[indD0 + inputScalars.subsetsUsed] - pituus[indD0];
				if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
					fullMSize *= (static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD));
				mData[0][timestep] = mData[0][timestep].as(f32);
				status = applyMeasPreconditioning(w_vec, inputScalars, mData[0][timestep], proj, timestep, 0);
				if (status != 0)
					return -1;
				computeIntegralImage(inputScalars, w_vec, length[indD0], mData[0][timestep], meanBP, indD0);
				status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, mData[0][timestep], 0, timestep, length, fullMSize, meanBP, g, 
                    proj, false, 0, pituus);
				if (status != 0)
					return -1;
			} else {
				// Large-dimensional case
				bool FDK = false;
				if (inputScalars.CT)
					FDK = true;
				// The host image buffer holds all the frames one after another, this is the one of the current frame
				float* apuFt = apuF + static_cast<size_t>(timestep) * static_cast<size_t>(inputScalars.im_dim[0]);
				// loop through "subsets"
				// The measurements are divided into inputScalars.subsets parts and the image volume into inputScalars.nChunks parts
				// Loop through the measurement "subsets"
				for (int kk = 0; kk < inputScalars.subsets; kk++) {
                    int indD = kk + timestep * inputScalars.subsets;
					fullMSize = length[indD] * (static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD));
					mData[0][timestep] = af::array(inputScalars.nRowsD * inputScalars.nColsD * length[indD],
                        &Sin[pituus[indD] * inputScalars.nRowsD * inputScalars.nColsD], AFTYPE).as(f32);
					// Linearize the data unless the user input is already linearized
					if (!inputScalars.usingLinearizedData)
						// Floor the measurement at flat * 1e-6 so zero/negative intensities cannot give Inf/NaN
						mData[0][timestep] = af::log(inputScalars.flat / af::max(mData[0][timestep], inputScalars.flat * 1e-6f));
					if (DEBUG) {
						mexPrintBase("mData[0][0] = %f\n", af::sum<float>(mData[0][0]));
						mexPrintBase("mData[0][0] = %f\n", af::max<float>(mData[0][0]));
						mexPrintBase("mData[0][0] = %f\n", af::min<float>(mData[0][0]));
						mexPrintBase("kk = %d\n", kk);
						mexPrintBase("length[kk] = %d\n", length[kk]);
						mexPrintBase("pituus[kk] = %d\n", pituus[kk]);
						mexEval();
					}
					status = applyMeasPreconditioning(w_vec, inputScalars, mData[0][timestep], proj, timestep, 0);
					if (status != 0)
						return -1;
					computeIntegralImage(inputScalars, w_vec, length[indD], mData[0][timestep], meanBP, indD);
					// Loop through the image volume for the current measurement "subset"
					for (int ii = 0; ii < inputScalars.nChunks; ii++) {
						largeDimFirst(inputScalars, proj, ii);
						if (FDK) {
							// The output buffer is zero before the first measurement chunk
							if (kk == 0)
								vec.rhs_os[timestep][0] = af::constant(0.f, inputScalars.lDimStruct.imDim[ii]);
							else
								vec.rhs_os[timestep][0] = af::array(inputScalars.lDimStruct.imDim[ii], &apuFt[inputScalars.lDimStruct.cumDim[ii]], afHost);
						}
						status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, mData[0][timestep], kk, timestep, length, fullMSize, 
                            meanBP, g, proj, false, 0, pituus, FDK);
						if (status != 0) {
							return -1;
						}
						if (!FDK && kk > 0)
							vec.rhs_os[timestep][0] += af::array(inputScalars.lDimStruct.imDim[ii], &apuFt[inputScalars.lDimStruct.cumDim[ii]], afHost);
						vec.rhs_os[timestep][0].eval();					
						if (DEBUG) {
							mexPrintBase("vec.rhs_os[timestep][0] = %f\n", af::sum<float>(vec.rhs_os[timestep][0]));
							mexPrintBase("vec.rhs_os[timestep][0] = %f\n", af::max<float>(vec.rhs_os[timestep][0]));
							mexPrintBase("vec.rhs_os[timestep][0] = %f\n", af::min<float>(vec.rhs_os[timestep][0]));
							mexPrintBase("ii = %d\n", ii);
							mexPrintBase("inputScalars.lDimStruct.imDim[ii] = %d\n", inputScalars.lDimStruct.imDim[ii]);
							mexPrintBase("inputScalars.lDimStruct.cumDim[ii]] = %d\n", inputScalars.lDimStruct.cumDim[ii]);
							mexEval();
						}
						vec.rhs_os[timestep][0].host(&apuFt[inputScalars.lDimStruct.cumDim[ii]]);
					}
					largeDimLast(inputScalars, proj);
				}
			}
		}
    }


	fflush(stdout);

    // The first sub-iteration of the largeDim reconstruction starts from the constant initial image. Store it in the host image buffer
    // (after the power method, which uses the buffer as work space) so that the forward projection can upload the chunks from it
    // directly, as in the later sub-iterations. The backprojection sweep of the first sub-iteration overwrites every chunk
    if (inputScalars.largeDim && !MethodList.FDK && iter0 == 0u && inputScalars.osa_iter0 == 0u)
        std::fill(apuF, apuF + static_cast<size_t>(inputScalars.lDimStruct.cumDim[inputScalars.nChunks]), 1e-4f);


    uint32_t ee = 0;
    
    // Loop through each iteration
    for (uint32_t iter = iter0; iter < inputScalars.Niter; iter++) {
        if (inputScalars.verbose >= 3 || DEBUG)
            mexPrintVar("Starting iteration ", iter + 1);
        if (inputScalars.subsetsUsed == 1 && (inputScalars.verbose >= 2 || DEBUG)) {
            af::sync();
            proj.tStartGlobal = std::chrono::steady_clock::now();
        }

        uint32_t curIter = 0;
        // Save the current iteration number if the current iteration is saved
        if (inputScalars.saveIter || inputScalars.saveIterationsMiddle > 0)
            curIter = iter;
        if (DEBUG) {
            mexPrintBase("curIter = %d\n", curIter);
            mexEval();
        }

        // Refresh the CT curvature preconditioner (type 6 / SPS) with the current estimate at the start of the first curvatureRefresh
        // iterations after the first one. At this point vec.im_os[tt] holds the current estimate of every algorithm that uses dP
        // (the updates are done in place on vec.im_os), and vec.rhs_os is overwritten by the next backprojection before it is read.
        // The stochastic subset selection is excluded, since it changes inputScalars.subsets (the per-subset data indexing of the lambda)
        if (ctCountModel && (w_vec.precondTypeIm[6] || MethodList.SPS) && !inputScalars.largeDim && !inputScalars.stochastic && iter >= 1U &&
            iter <= inputScalars.curvatureRefresh) {
            if (inputScalars.verbose >= 2)
                mexPrint("Refreshing the curvature preconditioner");
            for (uint32_t tt = t0; tt < inputScalars.Nt; tt++) {
                status = computeCurvatureDP(tt, true, nullptr);
                if (status != 0)
                    return -1;
            }
        }


        // Loop through the subsets
        for (uint32_t osa_iter = inputScalars.osa_iter0; osa_iter < inputScalars.subsetsUsed; osa_iter++) {
            inputScalars.currentSubset = osa_iter;
            if (inputScalars.stochastic) {
                osa_iter = distribution(rng);
                inputScalars.currentSubset = 0;
            }
            if (DEBUG || inputScalars.verbose >= 2) {
                af::sync();
                proj.tStartGlobal = std::chrono::steady_clock::now();
                if (DEBUG || inputScalars.verbose >= 3)
                    mexPrintVar("Starting sub-iteration ", osa_iter + 1);
            }
            uint32_t subIter = osa_iter;
            uint64_t m_size = length[subIter];

            // Loop through each time-step
            for (uint32_t tt = t0; tt < inputScalars.Nt; tt++) {
                int indD = osa_iter + tt * inputScalars.subsets;
                // Type 6 uses the subset's first view relative to the current frame.
                const int64_t uu = inputScalars.projector_type == 6
                    ? pituus[indD] - pituus[tt * inputScalars.subsets]
                    : 0;
                uint32_t timestepData = tt; // Data is indexed by timestepData. Streamed largeDim data uses slot 0.

                // Sensitivity image slot for this timestep, and whether this (subset, timestep) pass is
                // the one that should actually (re)compute it. With a shared sensitivity image (the
                // common case), only the first timestep processed for this subset (tt == t0) computes
                // it; every later timestep reuses that finalized image untouched (see the no_norm
                // save/restore below), since recomputing/re-finalizing it again per timestep is both
                // wasteful and, for atomics-based accumulation, actively wrong (it would re-accumulate
                // into an already-finalized float image using integer atomics).
                const uint32_t sIdx = inputScalars.sensPerTimestep ? tt : 0u;
                const bool computeSensThisTimestep = inputScalars.sensPerTimestep || (tt == t0);

                m_size = length[indD];
                if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
                    m_size = static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD) * length[indD];

				// Load TOF/measurement data if it wasn't preloaded
				// The data is loaded into the slot of its own timestep (computeOSEstimates indexes the data by timestep), or into
				// slot 0 if largeDim, which keeps only one frame in memory
				const uint32_t tLoad = inputScalars.largeDim ? 0U : tt;
				// LSQR keeps its Krylov vector u in the measurement array (1 subset), so the slot of a frame that has already
				// been visited must not be reloaded. Before the first visit the slot still holds the measurements
				const bool skipReloadLSQR = MethodList.LSQR && !inputScalars.largeDim && (iter > iter0 || osa_iter > inputScalars.osa_iter0);
				if ((((osa_iter > inputScalars.osa_iter0 || iter > iter0 || tt > t0) && !inputScalars.loadTOF) || inputScalars.largeDim) && !skipReloadLSQR) {
					// The largeDim branches below assign the whole array
					if (!inputScalars.largeDim) {
						if ((inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) || inputScalars.listmode > 0)
							mData[0][tLoad] = af::constant(0, lengthTOF[indD], dType);
						else
							mData[0][tLoad] = af::constant(0, inputScalars.nRowsD * inputScalars.nColsD * lengthTOF[indD], dType);
					}
					if (inputScalars.largeDim) {
						if (inputScalars.TOF && inputScalars.nBins > 1 && inputScalars.listmode == 0) {
							// TOF sinogram data: the TOF bins are stored one after another (the bin is the slow index, kokoNonTOF elements each). The subset
							// of every bin is read with the same pattern as the non-TOF data below, and stored in the same way (bin is the slow index)
							const size_t nRC = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
							const bool stridedLD = inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0;
							// Number of measurements of the subset in one TOF bin
							const size_t mBin = stridedLD ? static_cast<size_t>(length[indD]) : nRC * static_cast<size_t>(length[indD]);
							mData[0][tLoad] = af::constant(0, mBin * static_cast<size_t>(inputScalars.nBins), dType);
							for (int64_t to = 0; to < inputScalars.nBins; to++) {
								const size_t binStart = static_cast<size_t>(inputScalars.kokoNonTOF) * static_cast<size_t>(to);
								const double binLo = static_cast<double>(mBin * static_cast<size_t>(to));
								if (stridedLD) {
									std::vector<F> fptr(length[indD]);
									// Subset type 1 takes every subsetsUsed-th measurement with the angle fastest, which is not the stored order
									if (inputScalars.subsetType == 1) {
										for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
											fptr[ll2] = Sin[binStart + largeDimType1Index(static_cast<int64_t>(osa_iter) + ll2 * inputScalars.subsetsUsed, inputScalars)];
									}
									else {
										for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
											fptr[ll2] = Sin[binStart + osa_iter + ll2 * inputScalars.subsetsUsed];
									}
									mData[0][tLoad](af::seq(binLo, binLo + static_cast<double>(mBin) - 1.)) = af::array(length[indD], fptr.data(), AFTYPE);
								}
								// Subset type 0: contiguous blocks of whole projections
								else if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType == 0)
									mData[0][tLoad](af::seq(binLo, binLo + static_cast<double>(mBin) - 1.)) = af::array(mBin, &Sin[binStart + static_cast<size_t>(pituus[indD]) * nRC], AFTYPE);
								else if (inputScalars.subsetsUsed == 1)
									mData[0][tLoad](af::seq(binLo, binLo + static_cast<double>(mBin) - 1.)) = af::array(mBin, &Sin[binStart + static_cast<size_t>(osa_iter) * nRC], AFTYPE);
								else {
									// Upload each strided projection directly into the preallocated device array
									for (int64_t ii = 0; ii < length[indD]; ii++)
										mData[0][tLoad](af::seq(binLo + static_cast<double>(nRC * static_cast<size_t>(ii)), binLo + static_cast<double>(nRC * static_cast<size_t>(ii + 1)) - 1.)) = af::array(nRC,
											&Sin[binStart + static_cast<size_t>(osa_iter) * nRC + nRC * static_cast<size_t>(ii) * static_cast<size_t>(inputScalars.subsetsUsed)], AFTYPE);
								}
							}
						}
						else if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) {
							std::vector<F> fptr(length[indD]);
							// Subset type 1 takes every subsetsUsed-th measurement with the angle fastest, which is not the stored order
							if (inputScalars.subsetType == 1) {
								for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
									fptr[ll2] = Sin[largeDimType1Index(static_cast<int64_t>(osa_iter) + ll2 * inputScalars.subsetsUsed, inputScalars)];
							}
							else {
								for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
									fptr[ll2] = Sin[osa_iter + ll2 * inputScalars.subsetsUsed];
							}
							mData[0][tLoad] = af::array(length[indD], fptr.data(), AFTYPE);
						}
						// Subset type 0: contiguous blocks of whole projections
						else if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType == 0) {
							mData[0][tLoad] = af::array(inputScalars.nRowsD * inputScalars.nColsD * length[indD], &Sin[pituus[indD] * inputScalars.nRowsD * inputScalars.nColsD], AFTYPE);
						}
						else {
							const size_t nRC = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
							if (inputScalars.subsetsUsed == 1)
								mData[0][tLoad] = af::array(nRC * length[indD], &Sin[static_cast<size_t>(osa_iter) * nRC], AFTYPE);
							else {
								// Upload each strided projection directly into a preallocated device array
								mData[0][tLoad] = af::constant(0, nRC * length[indD], dType);
								for (int64_t ii = 0; ii < length[indD]; ii++)
									mData[0][tLoad](af::seq(static_cast<double>(nRC * static_cast<size_t>(ii)), static_cast<double>(nRC * static_cast<size_t>(ii + 1) - 1))) = af::array(nRC,
										&Sin[static_cast<size_t>(osa_iter) * nRC + nRC * static_cast<size_t>(ii) * static_cast<size_t>(inputScalars.subsetsUsed)], AFTYPE);
							}
						}
						if (inputScalars.CT && MethodList.CPType && !inputScalars.usingLinearizedData)
							// Floor the measurement at flat * 1e-6 so zero/negative intensities cannot give Inf/NaN
							mData[0][tLoad] = af::log(inputScalars.flat / af::max(mData[0][tLoad].as(f32), inputScalars.flat * 1e-6f));
					}
#ifndef CPU
					else if (inputScalars.listmode > 0) {
						mData[0][tLoad] = af::array(length[indD], &Sin[pituus[indD]], AFTYPE);
						if (inputScalars.indexBased)
							if (inputScalars.TOF)
								proj.loadCoord(osa_iter, inputScalars, length[indD], &w_vec.trIndex[pituus[indD] * 2], &w_vec.axIndex[pituus[indD] * 2],
									&w_vec.TOFIndices[pituus[indD]]);
							else
								proj.loadCoord(osa_iter, inputScalars, length[indD], &w_vec.trIndex[pituus[indD] * 2], &w_vec.axIndex[pituus[indD] * 2]);
						else
							if (inputScalars.TOF)
								proj.loadCoord(osa_iter, inputScalars, length[indD], &w_vec.listCoord[pituus[indD] * 6], &w_vec.listCoord[pituus[indD] * 6],
									&w_vec.TOFIndices[pituus[indD]]);
							else
								proj.loadCoord(osa_iter, inputScalars, length[indD], &w_vec.listCoord[pituus[indD] * 6]);
					}
#endif
					else {
						if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) {
							// pituus is cumulative over timesteps; for TOF data tofSubsetStart gives the frame-local offset + kokoTOF * tt (non-TOF data keeps pituus[indD])
							const size_t startM = inputScalars.TOF ? tofSubsetStart(pituus, indD, tt, inputScalars.subsets, 1, inputScalars.kokoTOF) : static_cast<size_t>(pituus[indD]);
							for (int64_t to = 0; to < inputScalars.nBins; to++)
								mData[0][tLoad](af::seq(length[indD] * to, length[indD] * (to + 1) - 1)) = af::array(length[indD], &Sin[startM + inputScalars.kokoNonTOF * to], AFTYPE);
						}
						else {
							// pituus is cumulative over timesteps; for TOF data tofSubsetStart gives the frame-local offset + kokoTOF * tt (non-TOF data keeps pituus[indD] * scale)
							const int64_t scaleM = static_cast<int64_t>(inputScalars.nRowsD) * inputScalars.nColsD;
							const size_t startM = inputScalars.TOF ? tofSubsetStart(pituus, indD, tt, inputScalars.subsets, scaleM, inputScalars.kokoTOF) : static_cast<size_t>(pituus[indD] * scaleM);
							for (int64_t to = 0; to < inputScalars.nBins; to++)
								mData[0][tLoad](af::seq(inputScalars.nRowsD* inputScalars.nColsD* length[indD] * to, inputScalars.nRowsD* inputScalars.nColsD* length[indD] * (to + 1) - 1)) =
								af::array(length[indD] * inputScalars.nRowsD * inputScalars.nColsD, &Sin[startM + inputScalars.kokoNonTOF * to], AFTYPE);

						}
					}
					if (inputScalars.randoms_correction) {
						// TOF-resolved additive term: one bin at a time, same as the measurements above
						if (inputScalars.randomsTOF) {
							if (inputScalars.subsetsUsed > 1 && (inputScalars.subsetType < 8 && inputScalars.subsetType > 0))
								aRand[tLoad][0] = loadTOFAdditive(sc_ra, length[indD],
									tofSubsetStart(pituus, indD, tt, inputScalars.subsets, 1, inputScalars.kokoTOF), inputScalars.kokoNonTOF, inputScalars.nBins); // frame-local offset + kokoTOF * tt
							else
								aRand[tLoad][0] = loadTOFAdditive(sc_ra, inputScalars.nRowsD * inputScalars.nColsD * length[indD],
									tofSubsetStart(pituus, indD, tt, inputScalars.subsets, static_cast<int64_t>(inputScalars.nRowsD) * inputScalars.nColsD, inputScalars.kokoTOF), inputScalars.kokoNonTOF, inputScalars.nBins);
						}
						else if (inputScalars.largeDim) {
							const size_t nRC = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
							// The randoms/scatter data are in the same order as the measurements, so they are read with the same subset pattern
							if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0) {
								// As for the measurements above, subset type 1 is read with the mapped index (the randoms and scatter data are not reordered on the host with largeDim)
								std::vector<R> rptr(length[indD]);
								if (inputScalars.subsetType == 1) {
									for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
										rptr[ll2] = sc_ra[static_cast<size_t>(largeDimType1Index(static_cast<int64_t>(osa_iter) + ll2 * inputScalars.subsetsUsed, inputScalars))];
								}
								else {
									for (int64_t ll2 = 0; ll2 < length[indD]; ll2++)
										rptr[ll2] = sc_ra[static_cast<size_t>(osa_iter) + static_cast<size_t>(ll2) * static_cast<size_t>(inputScalars.subsetsUsed)];
								}
								aRand[0][0] = af::array(length[indD], rptr.data(), AFTYPE).as(f32);
							}
							// Subset type 0: contiguous blocks of whole projections
							else if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType == 0) {
								aRand[0][0] = af::array(nRC * length[indD], &sc_ra[static_cast<size_t>(pituus[indD]) * nRC], AFTYPE).as(f32);
							}
							else {
								if (inputScalars.subsetsUsed == 1)
									aRand[0][0] = af::array(nRC * length[indD], &sc_ra[static_cast<size_t>(osa_iter) * nRC], AFTYPE).as(f32);
								else {
									// Upload each strided projection directly into a preallocated device array
									aRand[0][0] = af::constant(0, nRC * length[indD], f32);
									for (int64_t ii = 0; ii < length[indD]; ii++)
										aRand[0][0](af::seq(static_cast<double>(nRC * static_cast<size_t>(ii)), static_cast<double>(nRC * static_cast<size_t>(ii + 1) - 1))) = af::array(nRC,
											&sc_ra[static_cast<size_t>(osa_iter) * nRC + nRC * static_cast<size_t>(ii) * static_cast<size_t>(inputScalars.subsetsUsed)], AFTYPE).as(f32);
								}
							}
						}
						else if ((inputScalars.subsetsUsed > 1 && (inputScalars.subsetType < 8 && inputScalars.subsetType > 0)) || inputScalars.listmode > 0)
							aRand[tLoad][0] = af::array(length[indD], &sc_ra[pituus[indD]], AFTYPE).as(f32);
						else
							aRand[tLoad][0] = af::array(inputScalars.nRowsD * inputScalars.nColsD * length[indD], &sc_ra[pituus[indD] * inputScalars.nRowsD * inputScalars.nColsD], AFTYPE).as(f32);
					}
					subIter = 0U;
                    timestepData = tLoad;
					if (inputScalars.offsetSqrt && !inputScalars.largeDim && inputScalars.listmode == 0)
						applyOffsetSqrtW(mData[0][tLoad], inputScalars, w_vec, osa_iter);
					mData[0][tLoad].eval();
				}
				else if (skipReloadLSQR && ((osa_iter > inputScalars.osa_iter0 || iter > iter0 || tt > t0) && !inputScalars.loadTOF)) {
					subIter = 0U;
					timestepData = tLoad;
				}

				// Fill the sensitivity images with zeros, if necessary
				// Different versions depending on whether 64/32/float atomics are used
				// With a shared sensitivity image (!sensPerTimestep) and Nt > 1, this must happen only
				// once per (iter, subset) -- at tt == t0 -- since it is about to be recomputed from
				// scratch by this same timestep's backprojection below; zeroing it again for later
				// timesteps would erase the image tt == t0 just finished (and, for sensPerTimestep,
				// each timestep owns its own slot and zeroes it independently, same as before).
				if (compute_norm_matrix == 1u && proj.no_norm == 0 && computeSensThisTimestep) {
					for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
						if (inputScalars.atomic_64bit) {
							vec.Summ[sIdx][ii][0] = af::constant(0LL, inputScalars.im_dim[ii], 1, s64);
						}
						else if (inputScalars.atomic_32bit) {
							vec.Summ[sIdx][ii][0] = af::constant(0, inputScalars.im_dim[ii], 1, s32);
						}
						else
							vec.Summ[sIdx][ii][0] = af::constant(0.f, inputScalars.im_dim[ii], 1);
					}
				}

				// Krylov / gradient methods solve A*dx = b - A*x0 with x = x0 + dx, so with a nonzero initial image the
				// initialization uses the initial residual b - A*x0 instead of the measurements
				af::array residual0;
				if ((MethodList.LSQR || MethodList.CGLS || MethodList.BB) && iter == 0 && osa_iter == 0 && !inputScalars.largeDim) {
					bool x0NonZero = false;
					for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++)
						if (af::anyTrue<bool>(vec.im_os[tt][ll] != 0.f))
							x0NonZero = true;
					if (x0NonZero) {
						if (inputScalars.verbose >= 3)
							mexPrint("Computing the initial residual b - A*x0");
						af::array fp0;
						if (inputScalars.projector_type != 6) {
							fp0 = af::constant(0.f, m_size * nBins);
							// The forward projection accumulates over the volumes and applies the PSF internally
							for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++) {
								status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, fp0, osa_iter, tt, length, g, m_size, proj, ll, pituus);
								if (status != 0)
									return -1;
							}
						}
						else {
							fp0 = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD]);
							for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++) {
								forwardProjectionType6(fp0, w_vec, vec, inputScalars, length[indD], 0, proj, ll, atten, tt);
								if (type6Status(proj) != 0)
									return -1;
							}
						}
						residual0 = mData[subIter][timestepData].as(f32) - af::flat(fp0);
						residual0.eval();
					}
				}

				// Initialize some algorithms, such as the initial steps of LSQR
				for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
					status = initializationStep(w_vec, mData[subIter][timestepData], vec, proj, inputScalars, length, m_size, MethodList, iter, meanBP, pituus, tt, g, osa_iter, ii, residual0, atten);
					if (status != 0)
						return -1;
				}


				// Forward projections
                if (!inputScalars.largeDim) {
                    float* FPapu = nullptr;
                    // ACOSEM / OSL-COSEM type 1 scale the image with sum(y) - sum(r), as the additive term is not part of ACOSEM_rhs = sum(A*x)
                    if ((MethodList.ACOSEM || MethodList.OSLCOSEM == 1u) && !inputScalars.CT) {
                        if (w_vec.ACOSEMrandSum.size() < inputScalars.Nt)
                            w_vec.ACOSEMrandSum.resize(inputScalars.Nt, 0.f);
                        if (!inputScalars.randoms_correction)
                            w_vec.ACOSEMrandSum[tt] = 0.f;
                        else {
                            w_vec.ACOSEMrandSum[tt] = af::sum<float>(aRand[timestepData][subIter]);
                            // The randoms are repeated for every TOF bin (see computeForwardStep)
                            if (inputScalars.TOF && !inputScalars.randomsTOF && inputScalars.listmode == 0)
                                w_vec.ACOSEMrandSum[tt] *= static_cast<float>(nBins);
                        }
                    }
				    if (inputScalars.projector_type != 6) {                        
						af::array outputFP;
						outputFP = af::constant(0.f, m_size * nBins);
						// The stored forward projections are the unweighted ones also when the square root offset weighting is used
						const bool storeRawFP = inputScalars.storeFP && inputScalars.offsetSqrt;
						af::array rawFP;
						if (storeRawFP)
							rawFP = af::constant(0.f, m_size * nBins);
						for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
							status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, tt, length, g, m_size, proj, ii, pituus, nullptr, storeRawFP ? &rawFP : nullptr);
							if (status != 0) {
								return -1;
							}
						}
						if (DEBUG) {
							mexPrintBase("outputFP.elements() = %d\n", outputFP.elements());
							mexPrintBase("mData[subIter][timestepData].elements() = %d\n", mData[subIter][timestepData].elements());
							mexPrintBase("outputFP = %f\n", af::sum<float>(outputFP));
							mexPrintBase("min(outputFP) = %f\n", af::min<float>(outputFP));
							mexPrintBase("max(outputFP) = %f\n", af::max<float>(outputFP));
							mexEval();
						}
						if (inputScalars.storeFP) {
							af::array& storedFP = storeRawFP ? rawFP : outputFP;
							storedFP.eval();
							FPEstimates[iter][osa_iter + tt * inputScalars.subsets].resize(storedFP.elements());
							FPapu = FPEstimates[iter][osa_iter + tt * inputScalars.subsets].data();
							if (DEBUG) {
								mexPrintBase("FPEstimates[iter][osa_iter].size() = %d\n", FPEstimates[iter][osa_iter + tt * inputScalars.subsets].size());
								mexEval();
							}
							storedFP.host(FPapu);
							storedFP.eval();
							af::sync();
						}
						//if (inputScalars.storeResidual) {
						//	residual[iter * inputScalars.subsets + osa_iter] = af::norm(outputFP - mData[subIter]);
						//	residual[iter * inputScalars.subsets + osa_iter] = residual[iter * inputScalars.subsets + osa_iter] * residual[iter * inputScalars.subsets + osa_iter] * .5f;
						//}
						status = computeForwardStep(MethodList, mData[subIter][timestepData], outputFP, m_size, inputScalars, w_vec, aRand[timestepData][subIter], vec, proj, tt, iter, osa_iter, 0, residual, aNorm.empty() ? af::array() : aNorm[osa_iter]);
						if (status != 0)
							return -1;
						if (DEBUG) {
							mexPrintBase("outputFP = %f\n", af::sum<float>(outputFP));
							mexPrintBase("max(outputFP) = %f\n", af::max<float>(outputFP));
							mexEval();
						}
						// OSEMapu has to be formed before outputFP is replaced with its integral image
						if (CTOSEMBranch && inputScalars.randoms_correction)
							OSEMapu = (mData[subIter][timestepData].as(f32) * outputFP) / (outputFP + aRand[timestepData][subIter]);
						// adapTypeA must hold the projection-domain data, so copy it before outputFP is replaced with its integral image
						if (inputScalars.adaptiveType == 2 && MethodList.CPType)
							vec.adapTypeA = outputFP.copy();
						computeIntegralImage(inputScalars, w_vec, length[indD], outputFP, meanBP, indD);
						if (CTOSEMBranch) {
							if (inputScalars.randoms_correction) {
								computeIntegralImage(inputScalars, w_vec, length[indD], OSEMapu, meanBPOSEM, indD);
							}
							else if (iter == 0) {
								OSEMapu = mData[subIter][timestepData].as(f32);
								computeIntegralImage(inputScalars, w_vec, length[indD], OSEMapu, meanBPOSEM, indD);
							}
						}
						// Setup the fastPDHG to account for also everything after backprojection itself
#ifndef CPU
						if (inputScalars.fastPDHG) {
							setFastPDHGSubIterParams(proj, inputScalars, w_vec, MethodList, tt, iter, osa_iter);
						}
#endif
						// With a shared sensitivity image (!sensPerTimestep) and Nt > 1, only tt == t0 should
						// actually populate/finalize vec.Summ for this subset; later timesteps must reuse
						// the image tt == t0 already finalized, untouched. Forcing no_norm here (for the
						// duration of this timestep's backprojection(s) and their transferControl calls,
						// both immediate below and, for concurrentBP, the deferred ones after
						// joinSideQueues) makes the backprojection kernel skip the atomic sensitivity
						// accumulation entirely (it would otherwise re-accumulate into an already-
						// finalized float image using integer atomics -- undefined behaviour, and a
						// possible OOB write for 64-bit atomics) and makes transferControl below just
						// unlock the (still-valid, already-finalized) image instead of re-finalizing it.
						const uint8_t savedNoNormTT = proj.no_norm;
						if (!computeSensThisTimestep)
							proj.no_norm = 1u;
						for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
							if (CTOSEMBranch && computeSensThisTimestep) {
								if (inputScalars.randoms_correction || iter == 0 || (compute_norm_matrix == 1u && proj.no_norm == 0)) {
									status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, OSEMapu, osa_iter,tt,  length, m_size, meanBPOSEM, g, proj, false, ii, pituus);
									if (compute_norm_matrix == 1u) {
										vec.Summ[sIdx][ii][0] = af::select(vec.rhs_os[tt][ii] < inputScalars.epps, inputScalars.epps, vec.rhs_os[tt][ii]);
										vec.Summ[sIdx][ii][0].eval();
									}
									else if (compute_norm_matrix == 2u) {
										vec.Summ[sIdx][ii][osa_iter] = af::select(vec.rhs_os[tt][ii] < inputScalars.epps, inputScalars.epps, vec.rhs_os[tt][ii]);
										vec.Summ[sIdx][ii][osa_iter].eval();
									}
								}
							}
							if (compute_norm_matrix == 1u)
								transferSensitivityImage(vec.Summ[sIdx][ii][0], proj);
							else if (compute_norm_matrix == 2u)
								transferSensitivityImage(vec.Summ[sIdx][ii][osa_iter], proj);
							status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, osa_iter, tt, length, m_size, meanBP, g, proj, false, ii, pituus, false,
								concurrentBP ? ii + 1 : 0, !concurrentBP, ii == 0 || CTOSEMBranch);
							if (status != 0) {
								if (compute_norm_matrix == 1u) {
									vec.Summ[sIdx][ii][0].unlock();
								}
								else if (compute_norm_matrix == 2) {
									vec.Summ[sIdx][ii][osa_iter].unlock();
								}
								proj.no_norm = savedNoNormTT;
								return -1;
							}
							if (!concurrentBP)
								transferControl(vec, inputScalars, g, w_vec, tt, compute_norm_matrix, proj.no_norm, osa_iter, ii);
							// With a PSF the blurred backprojections are not exactly zero in voxels without sensitivity (the convolution of larger kernels
							// has round-off of about 1e-7 of the maximum), and the ratio of two such values is meaningless
							if (CTOSEMBranch)
								guardCTOSEMSensitivity(vec, inputScalars, tt, compute_norm_matrix, osa_iter, ii);
						}
#ifndef CPU
						if (concurrentBP) {
							// Make sure that the concurrent queues/streams are complete before moving on
							status = proj.joinSideQueues();
							if (status != 0)
								return -1;
							for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
								finalizeBackwardProjectionAF(vec, inputScalars, w_vec, MethodList, outputFP, meanBP, g, proj, tt, ii);
								transferControl(vec, inputScalars, g, w_vec, tt, compute_norm_matrix, proj.no_norm, osa_iter, ii);
							}
						}
#endif
						// Reset only after the deferred finalization, which still needs to know that fastPDHG bound the estimate
#ifndef CPU
						if (inputScalars.fastPDHG) {
							proj.fastStep = 0;
						}
#endif
						proj.no_norm = savedNoNormTT;
					} else if (inputScalars.projector_type == 6) { // SPECT rotation-based projector
                        af::array fProj = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[indD]);
                        if (DEBUG) {
                            mexPrintBase("length[indD] = %d\n", length[indD]);
                            mexPrintBase("uu = %d\n", uu);
                            mexEval();
                        }
                        forwardProjectionType6All(fProj, w_vec, vec, inputScalars, length[indD], uu, proj, atten, tt);
                        if (type6Status(proj) != 0)
                            return -1;
                        fProj.eval();
                        fProj = af::flat(fProj);
                        // The floor only guards the divisions of the measurements by the forward projection (EM/Poisson family). The
                        // least-squares and primal-dual algorithms form a residual with signed projections, which the floor would destroy
                        const bool divideByFP = MethodList.OSEM || MethodList.MRAMLA || MethodList.RAMLA || MethodList.ROSEM || MethodList.RBI || MethodList.DRAMA ||
                            MethodList.COSEM || MethodList.ECOSEM || MethodList.ACOSEM || MethodList.OSLCOSEM > 0 || MethodList.OSLOSEM || MethodList.ROSEMMAP ||
                            MethodList.RBIOSL || MethodList.MBSREM || MethodList.BSREM || MethodList.PKMA || MethodList.SPS || MethodList.SAGA;
                        const bool residualForm = MethodList.LSQR || MethodList.CGLS || MethodList.BB || MethodList.SART || MethodList.POCS || MethodList.CPType ||
                            MethodList.PDHG || MethodList.PDDY || MethodList.PDHGKL || MethodList.PDHGL1 || MethodList.FISTA || MethodList.FISTAL1;
                        if (divideByFP || !residualForm)
                            fProj = af::select(fProj < inputScalars.epps, inputScalars.epps, fProj);
                        if (inputScalars.storeFP) {
                            fProj.eval();
                            FPEstimates[iter][osa_iter + tt * inputScalars.subsets].resize(fProj.elements());
                            FPapu = FPEstimates[iter][osa_iter + tt * inputScalars.subsets].data();
                            if (DEBUG) {
                                mexPrintBase("FPEstimates[iter][osa_iter].size() = %d\n", FPEstimates[iter][osa_iter + tt * inputScalars.subsets].size());
                                mexPrintBase("fProj.elements() = %d\n", fProj.elements());
                                mexEval();
                            }
                            fProj.host(FPapu);
                        }
                        status = computeForwardStep(MethodList, mData[subIter][timestepData], fProj, m_size, inputScalars, w_vec, aRand[timestepData][subIter], vec, proj, tt, iter, osa_iter, 0, nullptr, aNorm.empty() ? af::array() : aNorm[osa_iter]);
                        if (status != 0)
                            return -1;
                        backprojectionType6All(fProj, w_vec, vec, inputScalars, length[indD], uu, proj, tt, osa_iter, iter, compute_norm_matrix, iter0, atten, sIdx, computeSensThisTimestep);
                        if (type6Status(proj) != 0)
                            return -1;
                    }
                }

                // Forward projections
                if (inputScalars.largeDim) {
                    if (DEBUG)
                        mexPrintVar("Starting largeDim ", inputScalars.largeDim);
                    af::array outputFP = af::constant(0.f, m_size * nBins);
                    // For the supported algorithms (primal-dual and PKMA) the backprojection and the estimate update read only outputFP, so
                    // the arrays that they do not need can be released before the backprojection sweep
                    const bool releaseLD = largeDimReleasesArrays(MethodList);
#if defined(CUDA) || defined(HIP)
                    // The image chunks can stay on the device only when the sub-iteration has no other consumer of the host image: no
                    // multi-resolution volumes and the direct ray-based forward projection. With a prior, the neighboring slices that
                    // the prior reads are kept up to date in the host image buffer (see the write-back of the kept chunks below)
                    const bool resHasU = MethodList.CPType;
                    const bool resEligible = inputScalars.largeDim && inputScalars.largeDimResidency && !MethodList.FDK
                        && inputScalars.nMultiVolumes == 0 && inputScalars.FPType == 4 && !inputScalars.useBuffers && !inputScalars.use_psf
                        && releaseLD;
                    // The smallest free device memory during the sub-iteration is needed for deciding the number of resident chunks
                    const bool resSample = resEligible && nResident < 0;
#endif
                    // Upload the chunks from host memory straight into the cached image (no device copy of the chunk)
                    const bool directFP = largeDimDirectFP(inputScalars);
                    // The BP sweep below re-creates im_os, so release the stale chunk
                    if (directFP)
                        vec.im_os[tt][0] = af::array();
                    for (int ii = 0; ii < inputScalars.nChunks; ii++) {
                        // The image of the subvolume includes the neighboring slices (im_dim[0] covers them)
                        largeDimFirstFP(inputScalars, proj, ii);
                        const size_t chunkStartFP = largeDimChunkStartFP(inputScalars, ii);
#if defined(CUDA) || defined(HIP)
                        if (ii < nResident && isRes[ii]) {
                            // The image of the subvolume is on the device. Build the forward projection image from it and the neighboring
                            // slices, which are always valid in the host image buffer
                            const size_t sliceFP = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]);
                            af::array padded = resIm[ii];
                            if (inputScalars.lDimStruct.haloLo > 0U)
                                padded = af::join(0, af::array(static_cast<dim_t>(inputScalars.lDimStruct.haloLo * sliceFP), &apuF[chunkStartFP], afHost), padded);
                            if (inputScalars.lDimStruct.haloHi > 0U)
                                padded = af::join(0, padded, af::array(static_cast<dim_t>(inputScalars.lDimStruct.haloHi * sliceFP),
                                    &apuF[static_cast<size_t>(inputScalars.lDimStruct.cumDim[ii] + inputScalars.lDimStruct.imDim[ii])], afHost));
                            vec.im_os[tt][0] = padded;
                            padded = af::array();
                            status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, tt, length, g, m_size, proj, 0, pituus);
                            if (status != 0) {
                                return -1;
                            }
                            vec.im_os[tt][0] = af::array();
                            if (resSample)
                                resFreeMin = std::min(resFreeMin, largeDimFreeDeviceMem());
                            continue;
                        }
#endif
                        if (directFP) {
                            status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, tt, length, g, m_size, proj, 0, pituus, &apuF[chunkStartFP]);
                            if (status != 0) {
                                return -1;
                            }
#if defined(CUDA) || defined(HIP)
                            if (resSample)
                                resFreeMin = std::min(resFreeMin, largeDimFreeDeviceMem());
#endif
                            continue;
                        }
                        if (iter == 0 && osa_iter == 0)
                            vec.im_os[tt][0] = af::constant(1e-4f, inputScalars.im_dim[0]);
                        else
                            vec.im_os[tt][0] = af::array(inputScalars.im_dim[0], &apuF[chunkStartFP], afHost);
                        status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, tt, length, g, m_size, proj, 0, pituus);
                        if (status != 0) {
                            return -1;
                        }
                        // Return the chunk buffer to the device if the next chunk has a different size, so that only one stale size is cached
                        if (largeDimNextSizeDiffersFP(inputScalars, ii)) {
                            vec.im_os[tt][0] = af::array();
                            af::sync();
                            af::deviceGC();
                        }
                    }
                    for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
                        if (iter == 0 && osa_iter == 0)
                            vec.im_os[tt][ii] = af::constant(1e-4f, inputScalars.im_dim[ii]);
                        status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, tt, length, g, m_size, proj, ii, pituus);
                        if (status != 0) {
                            return -1;
                        }
                    }
                    largeDimLast(inputScalars, proj);
                    // The backprojection sweep below re-creates the chunk image (the device memory is returned by the af::deviceGC() below)
                    if (!directFP && !MethodList.POCS)
                        vec.im_os[tt][0] = af::array();
                    if (MethodList.CPType) {
                        if (iter > 0) {
                            if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0)
                                status = ldUpload(vec.pCP[tt][0], &apuM[pituus[indD] * nBins], static_cast<size_t>(m_size * nBins), proj, pinM);
                            else
                                status = ldUpload(vec.pCP[tt][0], &apuM[inputScalars.nRowsD * inputScalars.nColsD * pituus[indD] * nBins], static_cast<size_t>(m_size * nBins), proj, pinM);
                            if (status != 0)
                                return -1;
                        }
                        else
                            vec.pCP[tt][0] = af::constant(0.f, m_size * nBins);
                    }
                    if (DEBUG || inputScalars.verbose >= 3) {
                        proj.tStartLocal = std::chrono::steady_clock::now();
                    }
                    status = computeForwardStep(MethodList, mData[0][tt], outputFP, m_size, inputScalars, w_vec, aRand[tt][0], vec, proj, tt, iter, 0);
                    if (status != 0)
                        return -1;
#if defined(CUDA) || defined(HIP)
                    if (resSample)
                        resFreeMin = std::min(resFreeMin, largeDimFreeDeviceMem());
#endif
                    if (MethodList.CPType) {
                        if (inputScalars.subsetsUsed > 1 && inputScalars.subsetType < 8 && inputScalars.subsetType > 0)
                            status = ldDownload(vec.pCP[tt][0], &apuM[pituus[osa_iter] * nBins], proj, pinM);
                        else
                            status = ldDownload(vec.pCP[tt][0], &apuM[inputScalars.nRowsD * inputScalars.nColsD * pituus[indD] * nBins], proj, pinM);
                        if (status != 0)
                            return -1;
                    }

                    // Release what the backprojection sweep does not need, so that it does not add to the device memory peak. The
                    // measurements, pCP and p0CP are re-created at the start of the next sub-iteration, before they are read
                    if (releaseLD) {
                        mData[0][0] = af::array();
                        if (MethodList.CPType) {
                            vec.pCP[tt][0] = af::array();
                            vec.p0CP[tt] = af::array();
                        }
                    }
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
                    // The backprojection sweep does not read the forward projection image cache (the priors use their own copy of the
                    // chunk), and the next forward projection sweep re-creates it
                    if (inputScalars.FPType != 5 && !inputScalars.useBuffers) {
                        af::sync();
                        releaseFPImageCache(proj, 0);
                    }
#endif
                    af::deviceGC();

                    const int multiVol = inputScalars.nMultiVolumes;
                    inputScalars.nMultiVolumes = 0;
                    const bool priorHalo = largeDimHaloPrior(MethodList);
                    // Only set the fastPDHG components once as they stay constant for each subvolume
#ifndef CPU
                    if (inputScalars.fastPDHG) {
                        setFastPDHGSubIterParams(proj, inputScalars, w_vec, MethodList, tt, iter, osa_iter);
                    }
#endif
                    // The automatic relaxation parameter of PKMA is the ratio of the norms of the initial image and its backprojection over the whole volume,
                    // so it is computed from all subvolumes before the first update (same condition as in PKMA)
                    if (MethodList.PKMA && inputScalars.computeRelaxation && iter == 0 && inputScalars.currentSubset == 0) {
                        double sumIm = 0., sumRhs = 0.;
                        for (int ii = 0; ii < inputScalars.nChunks; ii++) {
                            largeDimFirst(inputScalars, proj, ii);
                            vec.im_os[tt][0] = af::constant(1e-4f, inputScalars.lDimStruct.imDim[ii]);
                            if (w_vec.computeD)
                                w_vec.D[DIndex(inputScalars, tt)][0] = af::array(inputScalars.lDimStruct.imDim[ii], &apuD[inputScalars.lDimStruct.cumDim[ii]], afHost);
                            // The measurement-domain input is the same for every subvolume, so its texture is filled for the first one only
                            status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, osa_iter, tt, length, m_size, meanBP, g, proj, false, 0, pituus, false, 0, true, ii == 0, ii);
                            if (status != 0)
                                return -1;
                            status = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[tt][0], vec.im_os[tt][0], proj, tt, 0, 0);
                            if (status != 0)
                                return -1;
                            sumIm += static_cast<double>(af::dot<float>(vec.im_os[tt][0], vec.im_os[tt][0]));
                            sumRhs += static_cast<double>(af::dot<float>(vec.rhs_os[tt][0], vec.rhs_os[tt][0]));
                        }
                        largeDimLast(inputScalars, proj);
                        w_vec.lambda[tt][iter] = static_cast<float>(std::sqrt(sumIm / sumRhs)) * .25f;
                    }
                    for (int ii = 0; ii < inputScalars.nChunks; ii++) {
                        largeDimFirst(inputScalars, proj, ii);
#if defined(CUDA) || defined(HIP)
                        if (ii < nResident && isRes[ii]) {
                            // The chunk is moved from the resident arrays (a second handle would keep the old buffer alive through the update).
                            // With a prior, the neighboring slices are added from the host as in the upload below: the pre-update tail of the
                            // previous chunk (apuPr) and the head of the next chunk
                            vec.im_os[tt][0] = resIm[ii];
                            resIm[ii] = af::array();
                            if (priorHalo) {
                                if (ii > 0 && inputScalars.lDimStruct.startPr[ii] > 0)
                                    vec.im_os[tt][0] = af::join(0, af::array(static_cast<dim_t>(inputScalars.lDimStruct.startPr[ii]), apuPr.data(), afHost), vec.im_os[tt][0]);
                                if (inputScalars.lDimStruct.endPr[ii] > 0)
                                    vec.im_os[tt][0] = af::join(0, vec.im_os[tt][0], af::array(static_cast<dim_t>(inputScalars.lDimStruct.endPr[ii]),
                                        &apuF[static_cast<size_t>(inputScalars.lDimStruct.cumDim[ii] + inputScalars.lDimStruct.imDim[ii])], afHost));
                            }
                            if (resHasU) {
                                vec.uCP[tt][0] = resU[ii];
                                resU[ii] = af::array();
                            }
                        }
                        else {
#endif
                        if (iter == 0 && osa_iter == 0) {
                            vec.im_os[tt][0] = af::constant(1e-4f, inputScalars.lDimStruct.imDimPr[ii]);
                        }
                        else
                            if (ii > 0 && inputScalars.lDimStruct.startPr[ii] > 0 && priorHalo) {
                                status = ldUpload(vec.im_os[tt][0], apuPr.data(), static_cast<size_t>(inputScalars.lDimStruct.startPr[ii]),
                                    &apuF[inputScalars.lDimStruct.cumDim[ii]], static_cast<size_t>(inputScalars.lDimStruct.imDim[ii] + inputScalars.lDimStruct.endPr[ii]), proj, pinF);
                                if (status != 0)
                                    return -1;
                            }
                            else {
                                status = ldUpload(vec.im_os[tt][0], &apuF[inputScalars.lDimStruct.cumDimPr[ii]], static_cast<size_t>(inputScalars.lDimStruct.imDimPr[ii]), proj, pinF);
                                if (status != 0)
                                    return -1;
                            }
                        if (iter == 0 && osa_iter == 0 && MethodList.CPType) {
                            // With subsets uCP is the dual accumulator A^T p and starts at zero (subsetsUsed > 1 is the
                            // subset PDHG path, independent of the number of subvolumes); without subsets it is the primal iterate.
                            if (inputScalars.subsetsUsed > 1)
                                vec.uCP[tt][0] = af::constant(0.f, inputScalars.lDimStruct.imDim[ii]);
                            else
                                vec.uCP[tt][0] = vec.im_os[tt][0](af::seq(0, inputScalars.lDimStruct.imDim[ii] - 1)).copy();
                        }
                        else if (MethodList.CPType) {
                            status = ldUpload(vec.uCP[tt][0], &apuU[inputScalars.lDimStruct.cumDim[ii]], static_cast<size_t>(inputScalars.lDimStruct.imDim[ii]), proj, pinU);
                            if (status != 0)
                                return -1;
                        }
#if defined(CUDA) || defined(HIP)
                        }
#endif
                        if (w_vec.computeD) {
                            status = ldUpload(w_vec.D[DIndex(inputScalars, tt)][0], &apuD[inputScalars.lDimStruct.cumDim[ii]], static_cast<size_t>(inputScalars.lDimStruct.imDim[ii]), proj, pinD);
                            if (status != 0)
                                return -1;
                        }
                        // The measurement-domain input is the same for every subvolume, so its texture is filled for the first one only
                        status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, osa_iter, tt, length, m_size, meanBP, g, proj, false, 0, pituus, false, 0, true, ii == 0, ii);
                        if (status != 0)
                            return -1;
                        // Normally this trimming is done in computeOSEstimates, but fastPDHG skips that function completely
                        if (inputScalars.fastPDHG && vec.im_os[tt][0].elements() > inputScalars.lDimStruct.imDim[ii]) {
                            if (ii == 0)
                                vec.im_os[tt][0] = vec.im_os[tt][0](af::seq(0, inputScalars.lDimStruct.imDim[ii] - 1));
                            else if (ii < inputScalars.nChunks - 1)
                                vec.im_os[tt][0] = vec.im_os[tt][0](af::seq(inputScalars.lDimStruct.startPr[ii], inputScalars.lDimStruct.imDim[ii] - 1 + inputScalars.lDimStruct.endPr[ii]));
                            else
                                vec.im_os[tt][0] = vec.im_os[tt][0](af::seq(inputScalars.lDimStruct.startPr[ii], af::end));
                        }
                        status = computeOSEstimates(vec, w_vec, MethodList, iter, osa_iter, inputScalars, length, break_iter,
                            pituus, g, proj, mData[0], m_size, compute_norm_matrix, 0, inputScalars.largeDim, ii, atten);
                        if (status != 0)
                            return -1;
                        if (inputScalars.enforcePositivity && inputScalars.subsetsUsed > 1 && !MethodList.CPType) {
                            vec.im_os[tt][0] = af::select(vec.im_os[tt][0] < inputScalars.epps, inputScalars.epps, vec.im_os[tt][0]);
                        }
                        if (DEBUG) {
                            mexPrintBase("inputScalars.lDimStruct.imDim[ii] = %u\n", inputScalars.lDimStruct.cumDim[ii]);
                            mexPrintBase("vec.rhs_os[tt][0].elements() = %u\n", vec.rhs_os[tt][0].elements());
                            mexEval();
                        }
                        // Save the pre-update tail of this chunk as the leading halo of the next chunk
                        if (priorHalo && ii < inputScalars.nChunks - 1 && (iter > 0 || osa_iter > 0) && inputScalars.lDimStruct.startPr[ii + 1] > 0) {
                            std::copy(apuF + inputScalars.lDimStruct.cumDim[ii + 1] - inputScalars.lDimStruct.startPr[ii + 1], apuF + inputScalars.lDimStruct.cumDim[ii + 1], apuPr.begin());
                        }
#if defined(CUDA) || defined(HIP)
                        if (resSample)
                            resFreeMin = std::min(resFreeMin, largeDimFreeDeviceMem());
                        // A chunk of another size than the subvolume is not kept on the device (the prior halo has been trimmed by the update)
                        if (ii < nResident && vec.im_os[tt][0].elements() == inputScalars.lDimStruct.imDim[ii]
                            && (!resHasU || vec.uCP[tt][0].elements() == inputScalars.lDimStruct.imDim[ii])) {
                            // Keep the updated chunk on the device. Only its edges are copied to the host image buffer: the
                            // forward projection of the neighboring subvolumes reads one slice at each end, and a prior also
                            // reads the halo of the neighboring subvolume (endPr of the previous one, startPr of the next one)
                            resIm[ii] = vec.im_os[tt][0];
                            resIm[ii].eval();
                            vec.im_os[tt][0] = af::array();
                            if (resHasU) {
                                resU[ii] = vec.uCP[tt][0];
                                resU[ii].eval();
                                vec.uCP[tt][0] = af::array();
                            }
                            isRes[ii] = 1;
                            const dim_t sliceBP = static_cast<dim_t>(inputScalars.Nx[0]) * static_cast<dim_t>(inputScalars.Ny[0]);
                            const dim_t chunkLen = static_cast<dim_t>(inputScalars.lDimStruct.imDim[ii]);
                            const dim_t headLen = std::min(chunkLen, std::max(sliceBP, ii > 0 ? static_cast<dim_t>(inputScalars.lDimStruct.endPr[ii - 1]) : static_cast<dim_t>(0)));
                            const dim_t tailLen = std::min(chunkLen, std::max(sliceBP, ii < static_cast<int>(inputScalars.nChunks) - 1 ? static_cast<dim_t>(inputScalars.lDimStruct.startPr[ii + 1]) : static_cast<dim_t>(0)));
                            af::array edge = resIm[ii](af::seq(0, headLen - 1)).copy();
                            edge.host(&apuF[inputScalars.lDimStruct.cumDim[ii]]);
                            edge = resIm[ii](af::seq(chunkLen - tailLen, chunkLen - 1)).copy();
                            edge.host(&apuF[inputScalars.lDimStruct.cumDim[ii] + chunkLen - tailLen]);
                        }
                        else {
                            // A chunk downloaded to the host is not resident, even if it was kept on the device before
                            if (ii < nResident)
                                isRes[ii] = 0;
#endif
                        status = ldDownload(vec.im_os[tt][0], &apuF[inputScalars.lDimStruct.cumDim[ii]], proj, pinF);
                        if (status != 0)
                            return -1;
                        if (MethodList.CPType) {
                            status = ldDownload(vec.uCP[tt][0], &apuU[inputScalars.lDimStruct.cumDim[ii]], proj, pinU);
                            if (status != 0)
                                return -1;
                        }
#if defined(CUDA) || defined(HIP)
                        }
#endif
                        // Return the chunk-sized buffers to the device, as the chunk sizes differ and the prior halos add to them
                        if (priorHalo)
                            af::deviceGC();
                        if (DEBUG) {
                            mexPrintBase("subset = %d\n", ii);
                            mexEval();
                        }
                    }
                    largeDimLast(inputScalars, proj);
                    inputScalars.nMultiVolumes = multiVol;
                    if (inputScalars.nMultiVolumes > 0) {
                        for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
                            if (iter == 0 && osa_iter == 0 && MethodList.CPType) {
                                // Zero start for the dual accumulator A^T p with subsets, initial image otherwise
                                if (inputScalars.subsetsUsed > 1)
                                    vec.uCP[tt].emplace_back(af::constant(0.f, vec.im_os[tt][ii].elements()));
                                else
                                    vec.uCP[tt].emplace_back(vec.im_os[tt][ii].copy());
                            }
                            // The backprojection input image of the last chunk is reused (newInput = false). With fastPDHG the kernel updates the volume
                            // itself: the fused parameters set before the chunk sweep hold for all volumes, and the step size is taken per volume
                            status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, osa_iter, tt, length, m_size, meanBP, g, proj, false, ii, pituus, false, 0, true, false);
                            if (status != 0)
                                return -1;
                            if (DEBUG) {
                                mexPrintBase("vol = %d\n", ii);
                                mexEval();
                            }
                        }
                        status = computeOSEstimates(vec, w_vec, MethodList, iter, osa_iter, inputScalars, length, break_iter,
                            pituus, g, proj, mData[0], m_size, compute_norm_matrix, 1, false, 0, atten);
                        if (status != 0)
                            return -1;
                        for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
                            if (inputScalars.enforcePositivity && inputScalars.subsetsUsed > 1 && !MethodList.CPType) {
                                vec.im_os[tt][ii] = af::select(vec.im_os[tt][ii] < inputScalars.epps, inputScalars.epps, vec.im_os[tt][ii]);
                            }
                        }
                    }
                    // Reset only after the extra volumes, which are updated by the fused kernel as well
#ifndef CPU
                    if (inputScalars.fastPDHG) {
                        proj.fastStep = 0;
                    }
#endif
                    // Release the chunk-sized arrays and the backprojection input texture. The next sub-iteration re-creates each
                    // of them before reading it (im_os and uCP per chunk from the host buffers, rhs_os in initializeRHS, D per chunk)
                    if (multiVol == 0 && releaseLD) {
                        vec.im_os[tt][0] = af::array();
                        vec.rhs_os[tt][0] = af::array();
                        if (MethodList.CPType)
                            vec.uCP[tt][0] = af::array();
                        if (w_vec.computeD)
                            w_vec.D[DIndex(inputScalars, tt)][0] = af::array();
                    }
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
                    af::sync();
                    proj.releaseBPInputImage();
#endif
                    af::deviceGC();
#if defined(CUDA) || defined(HIP)
                    if (resSample) {
                        // Decide how many subvolumes fit on the device next to the working memory of the sub-iteration
                        nResident = largeDimResidentCount(inputScalars, resHasU, resFreeMin, priorHalo);
                        if (nResident > 0) {
                            resIm.assign(static_cast<size_t>(inputScalars.nChunks), af::array());
                            resU.assign(static_cast<size_t>(inputScalars.nChunks), af::array());
                            isRes.assign(static_cast<size_t>(inputScalars.nChunks), 0);
                        }
                        if (inputScalars.verbose >= 2) {
                            mexPrintBase("Keeping %d of %u subvolumes on the device\n", nResident, inputScalars.nChunks);
                            mexEval();
                        }
                    }
#endif
                }
			} // End main timestep loop

            if (!inputScalars.largeDim) {
                // Update estimate for subset-based algorithms
                status = computeOSEstimates(vec, w_vec, MethodList, iter, osa_iter, inputScalars, length, break_iter, pituus, g, proj, mData[subIter], m_size, compute_norm_matrix, 0, false, 0, atten);
                if (status != 0) return -1;

                // Enforce positivity if applicable (all timesteps)
                if (inputScalars.enforcePositivity && inputScalars.subsetsUsed > 1 && !MethodList.CPType && !MethodList.POCS) {
                    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
						for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
							vec.im_os[timestep][ii] = af::select(vec.im_os[timestep][ii] < inputScalars.epps, inputScalars.epps, vec.im_os[timestep][ii]);
					}
                }
            }

            // Print elapsed time
            if (inputScalars.verbose > 0 && inputScalars.subsetsUsed > 1 && inputScalars.stochastic == false) {
                // The device computations are queued asynchronously: evaluate the estimates and wait for the device so that the message
                // is printed only when the sub-iteration has really finished
                if (!inputScalars.largeDim) {
                    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
                        for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                            vec.im_os[timestep][ii].eval();
                }
                af::sync();
                if (DEBUG || inputScalars.verbose >= 2) {
                    proj.tEndGlobal = std::chrono::steady_clock::now();
                    const std::chrono::duration<double> tDiff = proj.tEndGlobal - proj.tStartGlobal;
                    mexPrintBase("Sub-iteration %d complete in %f seconds\n", osa_iter + 1u, tDiff.count());
                    totTime += tDiff.count();
                }
                else
                    mexPrintBase("Sub-iteration %d complete\n", osa_iter + 1u);
                mexEval();
            }

            proj.memSize -= (sizeof(float) * totDim);

            if (break_iter || inputScalars.stochastic)
                break;


        } // End main subset loop

        if (!inputScalars.largeDim) {
            // Determine, once per real iteration (shared by all timesteps), whether this iteration's
            // estimate should be saved and to which output slot. This must NOT be recomputed per
            // timestep: the previous per-timestep "ee"/"tt" running counters advanced once per
            // (timestep, save) pair rather than once per iteration, which both misindexed saveNIter
            // for timestep > 0 (out-of-bounds/wrong-entry reads and missed saves) and produced an
            // interleaved output instead of the [Nx,Ny,Nz,Nt,saves] layout for Nt > 1.
            bool doSaveIter = false;
            uint32_t saveSlot = 0U;
            if (inputScalars.saveIter) {
                doSaveIter = true;
                saveSlot = iter + 1U; // Slot 0 is reserved for x0 (written inside computeOSEstimatesIter)
            }
            else if (inputScalars.saveIterationsMiddle > 0) {
                if (iter == inputScalars.Niter - 1) {
                    // The final iteration is always saved, into the last (reserved) slot
                    doSaveIter = true;
                    saveSlot = static_cast<uint32_t>(inputScalars.saveIterationsMiddle);
                }
                else if (static_cast<size_t>(ee) < inputScalars.saveIterationsMiddle && inputScalars.saveNIter[ee] == iter) {
                    doSaveIter = true;
                    saveSlot = ee;
                    ee++;
                }
            }
            // BSREM and ROSEM-MAP apply the temporal prior gradient in the MAP phase: evaluate it for all frames before any frame is updated
            if ((MethodList.BSREM || MethodList.ROSEMMAP) && (MethodList.TemporalSmoothness || MethodList.TemporalTV)) {
                status = applyTemporalPrior(vec, w_vec, MethodList, inputScalars, proj, true);
                if (status != 0) return -1;
            }
            for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
                // Compute some subset-based algorithms that require special operations after each iteration such as BSREM or ROSEM. Also copy the current iteration if needed.
                status = computeOSEstimatesIter(vec, w_vec, MethodList, inputScalars, iter, proj, g, cell, doSaveIter, saveSlot, x0, timestep);
                if (status != 0) return -1;
            }
        }

        if (compute_norm_matrix == 2u)
            proj.no_norm = 1u;

        if (inputScalars.verbose > 0) {
            // Evaluate the estimates and wait for the device so that the message is printed only when the iteration has really finished
            if (!inputScalars.largeDim) {
                for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
                    for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                        vec.im_os[timestep][ii].eval();
            }
            af::sync();
            if (DEBUG || inputScalars.verbose >= 2) {
                if (inputScalars.subsetsUsed == 1 && (inputScalars.verbose >= 2 || DEBUG)) {
                    proj.tEndGlobal = std::chrono::steady_clock::now();
                    const std::chrono::duration<double> tDiff = proj.tEndGlobal - proj.tStartGlobal;
                    totTime += tDiff.count();
                }
                iterTime = totTime - cumulativeTime;
                cumulativeTime += iterTime;
                mexPrintBase("Iteration %d complete in %f seconds\n", iter + 1u, iterTime);
                mexPrintBase("Estimated time left: %f seconds\n", iterTime * (inputScalars.Niter - 1 - iter));
            }
            else
                mexPrintBase("Iteration %d complete\n", iter + 1u);
            mexEval();
        }
        // No per-iteration deviceGC: ArrayFire frees its cached buffers when an allocation needs them, and per-iteration GC cost up to ~0.2 ms (CUDA) / 0.8 ms (OpenCL) per iteration in benchmarks (2026-11)
        if (break_iter)
            break;
    } // End main loop

#if defined(CUDA) || defined(HIP)
    // The resident chunks hold the current image, the host image buffer has only their first and last slices up to date
    for (size_t ii = 0; ii < isRes.size(); ii++) {
        if (!isRes[ii])
            continue;
        status = ldDownload(resIm[ii], &apuF[inputScalars.lDimStruct.cumDim[ii]], proj, pinF);
        if (status != 0)
            return -1;
        resIm[ii] = af::array();
        resU[ii] = af::array();
        isRes[ii] = 0;
    }
#endif

    if (w_vec.filteringOrig)
        w_vec.precondTypeMeas[1] = w_vec.filteringOrig;

    // Zero the voxels that no subset has seen in the final estimate (see seenMaskUsed). When iterations are saved the final image is written by
    // computeOSEstimatesIter (with the mask), so this is for the plain final output only
    if (!inputScalars.largeDim && !inputScalars.saveIter && inputScalars.saveIterationsMiddle == 0 && seenMaskUsed(MethodList, inputScalars)) {
        for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                applySeenMask(vec.im_os[timestep][ii], vec, inputScalars, timestep, ii);
                if (inputScalars.verbose >= 2 && timestep == 0 && vec.seenMask.size() > 0 && static_cast<size_t>(ii) < vec.seenMask[0].size() && !vec.seenMask[0][ii].isempty()) {
                    const int unseen = static_cast<int>(vec.seenMask[0][ii].elements() - af::count<uint32_t>(vec.seenMask[0][ii]));
                    mexPrintBase("Volume %d: %d never-seen voxels set to zero in the output\n", ii, unseen);
                    mexEval();
                }
            }
        }
    }

    if (!inputScalars.largeDim) {
#ifdef MATLAB // Transfer the device data to host MATLAB mxarray
        device_to_host(MethodList, vec, cell, FPcell, w_vec, 4, inputScalars, FPEstimates);
#else // Python equivalent
        device_to_host(MethodList, vec, cell, FPcell, inputScalars, FPEstimates);
#endif
    }
    
    // The largeDim host buffers (apuM, apuU, apuD) are owned by std::vectors and released automatically
    for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
        if (w_vec.computeD && (timestep == 0 || inputScalars.DPerTimestep))
            w_vec.D[timestep].clear();
        if (w_vec.computeM)
            w_vec.M[timestep].clear();
    }
    // Release all the remaining device data of the weighting struct. w_vec is owned by the caller and it stays alive until the
    // caller returns (after its own deviceGC), so without this the buffers (e.g. the curvature preconditioner dP, one volume per
    // time step) would remain locked and could not be freed by the deviceGC below. Nothing reads these after this point
    w_vec.dP.clear();
    w_vec.D.clear();
    w_vec.M.clear();
    w_vec.normBP5.clear();
    w_vec.preRef.clear();
    w_vec.gradF.clear();
    w_vec.RDPref.clear();
    w_vec.tr_offsets = af::array();
    w_vec.weights_quad = af::array();
    w_vec.weights_TV = af::array();
    w_vec.weights_huber = af::array();
    w_vec.fmh_weights = af::array();
    w_vec.a_L = af::array();
    w_vec.weighted_weights = af::array();
    w_vec.UU = af::array();
    w_vec.Amin = af::array();
    w_vec.weights_RDP = af::array();
    w_vec.gaussianNLM = af::array();
    w_vec.gFilter = af::array();
    w_vec.filter = af::array();
    w_vec.filterIm = af::array();
    w_vec.Ffilter = af::array();
    w_vec.filterNW = af::array();
    w_vec.data.refIm = af::array();

	af::sync();
	af::deviceGC();

	if (inputScalars.verbose >= 2 || DEBUG) {
		proj.tEndAll = std::chrono::steady_clock::now();
		const std::chrono::duration<double> tDiff = proj.tEndAll - proj.tStartAll;
		mexPrintBase("Reconstruction complete in %f seconds\n", tDiff.count());
	}

	return 0;
}
