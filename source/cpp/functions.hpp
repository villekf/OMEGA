/**************************************************************************
* Header for ArrayFire functions. Used by implementation 2.
*
* Copyright(C) 2019-2024 Ville - Veikko Wettenhovi
*
* This program is free software : you can redistribute it and/or modify
* it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or
* (at your option) any later version.
*
* This program is distributed in the hope that it will be useful,
* but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
* GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License
* along with this program. If not, see <https://www.gnu.org/licenses/>.
***************************************************************************/
#pragma once
#define NOMINMAX
#if defined(CUDA) || defined(HIP)
#include "ProjectorClass.h"
#if (defined(CUDA) || defined(HIP)) && !defined(_WIN32) && !defined(_WIN64) && !defined(WIN32)
#include <unistd.h>
#endif
#if defined(HIP)
// hipDeviceptr_t (== CUdeviceptr here) is void*, and ArrayFire does not export array::device<void*>(),
// so device<CUdeviceptr>() would be an unresolved external. Fetch the raw device pointer through an
// exported element type (float) and reinterpret it to CUdeviceptr* (void**); the pointer value is the
// device address, matching how the CUDA path uses device<CUdeviceptr>() (CUdeviceptr is an integer there).
#define transferAF(varA) reinterpret_cast<CUdeviceptr*>((varA).device<float>())
#else
#define transferAF(varA) (varA).device<CUdeviceptr>()
#endif
#elif defined(METAL)
#include "ProjectorClass.h"
#define transferAF(varA) NS::RetainPtr(reinterpret_cast<MTL::Buffer*>((varA).device<void>()))
#elif defined(CPU)
#include "ProjectorClassCPU.h"
#define transferAF(varA) varA.device<float>()
#else
#include "ProjectorClass.h"
#define transferAF(varA) cl::Buffer(*varA.device<cl_mem>(), true)
#endif
#define VAL 0.00001f
#ifndef M_PI
#define M_PI (3.14159265358979323846)
#endif

#pragma warning(disable : 4996)

// Index of the full sensitivity image D (w_vec.D) used by timestep: D is computed for every timestep only when the
// corrections differ per frame (inputScalars.DPerTimestep), otherwise the image of timestep 0 is shared
inline uint32_t DIndex(const scalarStruct& inputScalars, const uint32_t timestep) { return inputScalars.DPerTimestep ? timestep : 0u; }

/// <summary>
/// Determines whether the image-domain part of the subset-based PDHG/PKMA/MBSREM/BSREM update can be fused into the
/// projector type 4/5 backprojection kernel. The fused kernel never allocates the backprojection and skips the
/// algorithm specific functions and regularization after backprojection (except in the case of BSREM)
/// The fused step is used automatically whenever the configuration supports it; the decision is silent unless
/// DEBUG is defined, in which case a message states whether it was enabled and, if not, why. An explicit
/// inputScalars.fastPDHG = false disables it regardless of whether the configuration would otherwise support it.
/// </summary>
/// <param name="inputScalars various scalar parameters. inputScalars.fastPDHG is updated in place"></param>
/// <param name="w_vec specifies algorithm and prior parameters"></param>
/// <param name="MethodList specifies the algorithms and priors used"></param>
inline void checkFastPDHG(scalarStruct& inputScalars, const Weighting& w_vec, const RecMethods& MethodList) {
	if (!inputScalars.fastPDHG) {
		// Explicitly disabled by the user
		if (DEBUG)
			mexPrint("fastPDHG disabled: Turned off explicitly by the user.");
		return;
	}
#ifdef CPU
	inputScalars.fastPDHG = false;
#elif defined(METAL)
	// The fused step has no Metal implementation
	inputScalars.fastPDHG = false;
	if (DEBUG)
		mexPrint("fastPDHG disabled: not supported by the Metal backend.");
	return;
#else
	const char* reason = nullptr;
	// fastPDHG supports a limited number of algorithms: PDHG (and its KL/L1 variants) and some
	// Poisson-based algorithms PKMA/MBSREM/BSREM
	const bool fastPDHGAlgorithm = (MethodList.PDHG || MethodList.PDHGKL || MethodList.PDHGL1) && !MethodList.PDDY;
	const bool fastPoissonAlgorithm = MethodList.PKMA || MethodList.MBSREM || MethodList.BSREM;
	// Only the voxel-driven type 4 and type 5 backprojections compute one voxel per work-item, which is what
	// makes the image-domain update possible in the first place
	// All BPType 4/5 combinations are allowed
	if ((inputScalars.BPType != 4 && inputScalars.BPType != 5) || !inputScalars.CT)
		reason = "only backprojection types 4 and 5 (projector_type 4, 5, 14, 15, 24, 34, 44, 45, 54, 55, 74, 75) with CT data are supported";
	else if (!fastPDHGAlgorithm && !fastPoissonAlgorithm)
		reason = "only PDHG, PDHGKL, PDHGL1, PKMA, MBSREM and BSREM are supported (PDDY is not)";
	// The experimental relaxation parameter computations are not supported
	else if (MethodList.PKMA && (inputScalars.computeRelaxation || inputScalars.relaxScaling))
		reason = "PKMA with computeRelaxation or relaxScaling is not supported by the fused step";
	// fastPDHG is aimed at CT and thus there's no support for listmode
	else if (fastPoissonAlgorithm && inputScalars.listmode > 0)
		reason = "listmode data is not supported with the fused PKMA/MBSREM/BSREM step";
	else if (inputScalars.subsets <= 1 || inputScalars.stochastic)
		reason = "only the subset-based case is supported";
	else if (inputScalars.Nt > 1)
		reason = "dynamic (multiple time step) data is not supported";
	else if (inputScalars.adaptiveType > 0)
		reason = "adaptive step sizes (PDAdaptiveType) are not supported";
	else if (inputScalars.use_psf)
		reason = "PSF is not supported";
	// No atomics should be used with the voxel-based BPs
	else if (inputScalars.atomic_64bit || inputScalars.atomic_32bit)
		reason = "integer atomics are not supported";
	else if (inputScalars.FISTAAcceleration)
		reason = "FISTA acceleration is not supported";
	// When using extended FOV, the regularization is computed only for the main FOV/volume region
	// This is currently not supported with fastPDHG, however, multi-resolution can be used as the
	// volumes are computed separately
	else if ((inputScalars.useExtendedFOV || inputScalars.eFOV) && !inputScalars.multiResolution)
		reason = "the extended FOV without multi-resolution is not supported";
	// Only a limited number of regularization methods are supported, mainly due to the need to have a
	// separate kernel
	// Proximal TV/TGV are not included due to the more complicated structure despite having separate kernels
	else if (MethodList.MRP || MethodList.Quad || MethodList.Huber || MethodList.L || MethodList.FMH || MethodList.AD ||
		MethodList.APLS || MethodList.TGV || MethodList.WeightedMean ||
		MethodList.ProxTV || MethodList.ProxTGV)
		reason = "the only supported priors are NLM, RDP, GGMRF, hyperbolic and TV";
	// Anatomical reference images are not supported in any case
	// TODO: Add anatomical reference support? Not that relevant in CT
	else if (MethodList.TV && (w_vec.data.TV_use_anatomical || w_vec.data.TVtype == 6))
		reason = "anatomical/weighted TV is not supported by the fused step";
	// The use of images/textures is important with fastPDHG so those need to be enabled
	else if ((MethodList.NLM || MethodList.RDP || MethodList.GGMRF || MethodList.hyperbolic || MethodList.TV) && !inputScalars.useImages)
		reason = "NLM/RDP/GGMRF/hyperbolic/TV with the fused PDHG step requires images (useImages = true)";
	else if (MethodList.TemporalSmoothness || MethodList.TemporalTV)
		reason = "temporal priors are not supported";
	// Preconditioners 0 and 1 are computed in the kernel, the rest are not
	else if (w_vec.precondTypeIm[2] || w_vec.precondTypeIm[3] || w_vec.precondTypeIm[4] || w_vec.precondTypeIm[5] || w_vec.precondTypeIm[6])
		reason = "only the image-based preconditioners 0 and 1 are supported";
	else if (w_vec.precondTypeIm[0] && w_vec.precondTypeIm[1])
		reason = "only one image-based preconditioner can be used at a time";
	if (reason != nullptr) {
		inputScalars.fastPDHG = false;
		// The fused step is enabled automatically whenever it applies, so a configuration that does not
		// support it is not an error, print only for debugging purposes
		if (DEBUG) {
			mexPrintBase("fastPDHG disabled: %s. Using the regular (multi-step) path.\n", reason);
			mexEval();
		}
	}
	else {
		if (DEBUG)
			mexPrint("fastPDHG enabled: the image-domain update is fused into the backprojection kernel");
	}
#endif
}

/// <summary>
/// Sets the per-sub-iteration parameters needed by fastPDHG backprojection kernel
/// </summary>
#ifndef CPU
static inline void setFastPDHGSubIterParams(ProjectorClass& proj, const scalarStruct& inputScalars, const Weighting& w_vec,
	const RecMethods& MethodList, const int tt, const int iter, const int osa_iter) {
	const int64_t curIter = static_cast<int64_t>(osa_iter) + static_cast<int64_t>(inputScalars.subsets) * static_cast<int64_t>(iter);
	const int64_t curIterMax = static_cast<int64_t>(inputScalars.subsets) * static_cast<int64_t>(inputScalars.Niter) - 1;
	const bool computeReg = inputScalars.regEveryIter <= 1 || curIter == 0 || curIter == curIterMax
		|| (curIter % static_cast<int64_t>(inputScalars.regEveryIter)) == 0;
	proj.fastStep = 1;
	// PDHG
	if (proj.fastAlg == 0) {
		proj.fastTheta = static_cast<float>(inputScalars.subsetsUsed) * w_vec.thetaCP[tt][curIter];
		proj.fastTau = w_vec.tauCP[tt][0];
	}
	else {
		// Poisson algorithms (PKMA/MBSREM/BSREM)
		// Relaxation parameter
		proj.fastLambda = w_vec.lambda[tt][iter];
		if (MethodList.PKMA) {
			// Momentum parameter
			const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
			proj.fastAlpha = w_vec.alphaM[tt][kk];
		}
		else if (MethodList.MBSREM)
			// Upper bound
			proj.fastAlpha = w_vec.U;
		else // BSREM
			proj.fastAlpha = 1.f;
	}
	proj.fastEpps = inputScalars.epps;
	proj.fastPositivity = inputScalars.enforcePositivity ? 1 : 0;
	// If the regularization is not computed, set beta as zero
	// BSREM doesn't compute regularization as part of the backprojection kernel
	// The fused Poisson kernel does imOld + lambda * rhs for MBSREM (ascent direction), so the prior term must be subtracted
	// The Poisson algorithms (PKMA, MBSREM) combine one subset's data gradient with the prior on every subiteration, so beta is
	// scaled with 1 / subsets as in computeOSEstimates. PDHG keeps beta
	const float fastBetaScale = (proj.fastAlg != 0 && (MethodList.PKMA || MethodList.MBSREM)) ? 1.f / static_cast<float>(inputScalars.subsetsUsed) : 1.f;
	// With regEveryIter > 1 beta stays at its normal value on every subiteration: the gradient is either computed and stored (computeReg)
	// or the stored one is reused by the kernel (fastRegReuse), so beta must not be zeroed in the skipped subiterations
	const bool useReg = proj.fastNLMUsed && !MethodList.BSREM && (computeReg || proj.fastRegReuseUsed);
	proj.fastBeta = useReg ? (MethodList.MBSREM ? -w_vec.beta : w_vec.beta) * fastBetaScale : 0.f;
	proj.fastRegReuse = (proj.fastRegReuseUsed && !computeReg) ? 1 : 0;
}
#endif

// True if one of the priors that read the neighboring slices of a voxel through the image (NLM, RDP, hyperbolic, GGMRF, TV) is used. With largeDim
// the subvolumes of these priors include neighboring slices of the adjacent subvolumes, and the regular-path z-slab forward projection is not used
// with them, as they read the forward projection image cache
inline bool largeDimHaloPrior(const RecMethods& MethodList) {
	return MethodList.NLM || MethodList.RDP || MethodList.hyperbolic || MethodList.GGMRF || MethodList.TV;
}

// This function sets the variables needed for the special large dimensional reconstruction method
inline void largeDimCreate(scalarStruct& inputScalars, const RecMethods& MethodList, const Weighting& w_vec) {
	inputScalars.lDimStruct.Nz.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.NzPr.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.startPr.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.endPr.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.imDim.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.imDimPr.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.cumDim.resize(inputScalars.nChunks + 1);
	inputScalars.lDimStruct.cumDimPr.resize(inputScalars.nChunks + 1);
	inputScalars.lDimStruct.bz.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.bmaxZ.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.d_Scale4Z.resize(inputScalars.nChunks);
	inputScalars.lDimStruct.cumDim[0] = 0LL;
	inputScalars.lDimStruct.cumDimPr[0] = 0LL;
	const uint32_t intZ = inputScalars.Nz[0] / inputScalars.nChunks;
	const uint32_t remainder = inputScalars.Nz[0] % inputScalars.nChunks;
	for (int kk = 0; kk < inputScalars.nChunks; kk++) {
		if (kk == 0) {
			inputScalars.lDimStruct.Nz[kk] = intZ + remainder;
			inputScalars.lDimStruct.bz[kk] = inputScalars.bz[0];
		}
		else {
			inputScalars.lDimStruct.Nz[kk] = intZ;
			inputScalars.lDimStruct.bz[kk] = inputScalars.lDimStruct.bmaxZ[kk - 1];
		}
		inputScalars.lDimStruct.bmaxZ[kk] = inputScalars.lDimStruct.bz[kk] + inputScalars.lDimStruct.Nz[kk] * inputScalars.dz[0];
		if (largeDimHaloPrior(MethodList)) {
			inputScalars.lDimStruct.imDim[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk]);
			inputScalars.lDimStruct.cumDim[kk + 1] = inputScalars.lDimStruct.cumDim[kk] + inputScalars.lDimStruct.imDim[kk];
			if (kk < inputScalars.nChunks - 1 && kk > 0) {
				if (MethodList.NLM) {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz * 2U + w_vec.Nlz * 2U));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz * 2U + w_vec.Nlz * 2U;
				}
				else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor)) {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + 2U));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + 2U;
				}
				else {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz * 2U));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz * 2U;
				}
			}
			else {
				if (MethodList.NLM) {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz + w_vec.Nlz));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz + w_vec.Nlz;
				}
				else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor)) {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + 1));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + 1;
				}
				else {
					inputScalars.lDimStruct.imDimPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz));
					inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk] + w_vec.Ndz;
				}
			}
			if (kk == 0) {
				if (MethodList.NLM)
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (w_vec.Ndz + w_vec.Nlz);
				else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor))
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
				else
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * w_vec.Ndz;
				inputScalars.lDimStruct.startPr[kk] = 0;
			}
			else
				if (MethodList.NLM) {
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.cumDim[kk] + inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * (w_vec.Ndz + w_vec.Nlz);
					inputScalars.lDimStruct.startPr[kk] = (w_vec.Ndz + w_vec.Nlz) * static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
				}
				else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor)) {
					inputScalars.lDimStruct.startPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.cumDim[kk] + inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
				}
				else {
					inputScalars.lDimStruct.startPr[kk] = w_vec.Ndz * static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
					inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.cumDim[kk] + inputScalars.lDimStruct.imDim[kk] - static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * w_vec.Ndz;
				}
			if (kk == inputScalars.nChunks - 1)
				inputScalars.lDimStruct.endPr[kk] = 0U;
			else
				if (MethodList.NLM)
					inputScalars.lDimStruct.endPr[kk] = (w_vec.Ndz + w_vec.Nlz) * static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
				else if (MethodList.TV || (MethodList.RDP && !w_vec.RDPLargeNeighbor))
					inputScalars.lDimStruct.endPr[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
				else
					inputScalars.lDimStruct.endPr[kk] = w_vec.Ndz * static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
			// A single subvolume is the whole image, so it has no neighboring slices for the prior
			if (inputScalars.nChunks == 1U) {
				inputScalars.lDimStruct.imDimPr[kk] = inputScalars.lDimStruct.imDim[kk];
				inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk];
				inputScalars.lDimStruct.startPr[kk] = 0U;
				inputScalars.lDimStruct.endPr[kk] = 0U;
				inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.cumDim[kk + 1];
			}
		}
		else {
			inputScalars.lDimStruct.imDim[kk] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * static_cast<int64_t>(inputScalars.lDimStruct.Nz[kk]);
			inputScalars.lDimStruct.cumDim[kk + 1] = inputScalars.lDimStruct.cumDim[kk] + inputScalars.lDimStruct.imDim[kk];
			inputScalars.lDimStruct.imDimPr[kk] = inputScalars.lDimStruct.imDim[kk];
			inputScalars.lDimStruct.cumDimPr[kk + 1] = inputScalars.lDimStruct.cumDim[kk + 1];
			inputScalars.lDimStruct.NzPr[kk] = inputScalars.lDimStruct.Nz[kk];
		}
		inputScalars.lDimStruct.d_Scale4Z[kk] = 1.f / (static_cast<float>(inputScalars.lDimStruct.Nz[kk]) * inputScalars.dz[0]);
		if (DEBUG) {
			mexPrintBase("inputScalars.lDimStruct.NzPr[kk] = %u\n", inputScalars.lDimStruct.NzPr[kk]);
			mexPrintBase("inputScalars.lDimStruct.Nz[kk] = %u\n", inputScalars.lDimStruct.Nz[kk]);
			mexPrintBase("inputScalars.lDimStruct.imDim[kk] = %u\n", inputScalars.lDimStruct.imDim[kk]);
			mexPrintBase("inputScalars.lDimStruct.imDimPr[kk] = %u\n", inputScalars.lDimStruct.imDimPr[kk]);
			mexEval();
		}
	}
}

inline void largeDimFirst(scalarStruct& inputScalars, ProjectorClass& proj, const int iter) {
	if (iter == 0) {
		inputScalars.lDimStruct.NzOrig = inputScalars.Nz[0];
		inputScalars.lDimStruct.imDimOrig = inputScalars.im_dim[0];
#ifndef CPU
		inputScalars.lDimStruct.bzOrig = VEC_Z(proj.b[0]);
		inputScalars.lDimStruct.bmaxZOrig = VEC_Z(proj.bmax[0]);
		inputScalars.lDimStruct.d_Scale4ZOrig = VEC_Z(inputScalars.d_Scale4[0]);
#endif
	}
	inputScalars.Nz[0] = inputScalars.lDimStruct.Nz[iter];
	inputScalars.im_dim[0] = inputScalars.lDimStruct.imDim[iter];
#ifndef CPU
	VEC_Z(proj.d_N[0]) = inputScalars.lDimStruct.Nz[iter];
	VEC_Z(proj.b[0]) = inputScalars.lDimStruct.bz[iter];
	VEC_Z(proj.bmax[0]) = inputScalars.lDimStruct.bmaxZ[iter];
	VEC_Z(inputScalars.d_Scale4[0]) = inputScalars.lDimStruct.d_Scale4Z[iter];
#endif
	inputScalars.lDimStruct.bzClip = inputScalars.lDimStruct.bz[iter];
	inputScalars.lDimStruct.bmaxZClip = inputScalars.lDimStruct.bmaxZ[iter];
	inputScalars.lDimStruct.clipActive = true;
	inputScalars.lDimStruct.haloLo = 0U;
	inputScalars.lDimStruct.haloHi = 0U;
}

// Number of neighboring slices (0 or 1) below (haloLo) and above (haloHi) the subvolume iter in its forward projection image. Only the
// ray-based projector (type 4) has the clip extent, and Metal does not use the neighboring slices
inline void largeDimHaloFP(const scalarStruct& inputScalars, const int iter, uint32_t& haloLo, uint32_t& haloHi) {
#ifndef METAL
	const bool padFP = inputScalars.FPType == 4;
	haloLo = (padFP && iter > 0) ? 1U : 0U;
	haloHi = (padFP && static_cast<uint32_t>(iter) + 1U < inputScalars.nChunks) ? 1U : 0U;
#else
	haloLo = 0U;
	haloHi = 0U;
#endif
}

// Same as largeDimFirst, but for the forward projection. The image of the subvolume includes one neighboring slice on each side where the
// neighboring subvolume exists, so that the interpolation at the boundary of the subvolumes uses the slices of both subvolumes. The geometry
// describes the image with the neighboring slices, the ray is integrated only inside the subvolume itself (bzClip, bmaxZClip)
inline void largeDimFirstFP(scalarStruct& inputScalars, ProjectorClass& proj, const int iter) {
	largeDimFirst(inputScalars, proj, iter);
	uint32_t haloLo, haloHi;
	largeDimHaloFP(inputScalars, iter, haloLo, haloHi);
	const uint32_t NzTex = inputScalars.lDimStruct.Nz[iter] + haloLo + haloHi;
	inputScalars.Nz[0] = NzTex;
	inputScalars.im_dim[0] = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]) * static_cast<int64_t>(NzTex);
#ifndef CPU
	VEC_Z(proj.d_N[0]) = NzTex;
	VEC_Z(proj.b[0]) = inputScalars.lDimStruct.bz[iter] - static_cast<float>(haloLo) * inputScalars.dz[0];
	VEC_Z(proj.bmax[0]) = inputScalars.lDimStruct.bmaxZ[iter] + static_cast<float>(haloHi) * inputScalars.dz[0];
	VEC_Z(inputScalars.d_Scale4[0]) = 1.f / (static_cast<float>(NzTex) * inputScalars.dz[0]);
#endif
	inputScalars.lDimStruct.haloLo = haloLo;
	inputScalars.lDimStruct.haloHi = haloHi;
}

// Number of slices of the forward projection image of the subvolume iter, that is the subvolume with the neighboring slices (see largeDimFirstFP)
inline uint32_t largeDimPaddedNzFP(const scalarStruct& inputScalars, const int iter) {
	uint32_t haloLo, haloHi;
	largeDimHaloFP(inputScalars, iter, haloLo, haloHi);
	return inputScalars.lDimStruct.Nz[iter] + haloLo + haloHi;
}

// True if the forward projection image of the subvolume iter + 1 has a different size than that of the subvolume iter
inline bool largeDimNextSizeDiffersFP(const scalarStruct& inputScalars, const int iter) {
	return static_cast<uint32_t>(iter) + 1U < inputScalars.nChunks && largeDimPaddedNzFP(inputScalars, iter) != largeDimPaddedNzFP(inputScalars, iter + 1);
}

// Index of the first element of the forward projection image of the subvolume iter (including its lower neighboring slice) in the host image
// buffer. Valid after largeDimFirstFP(inputScalars, proj, iter)
inline size_t largeDimChunkStartFP(const scalarStruct& inputScalars, const int iter) {
	return static_cast<size_t>(inputScalars.lDimStruct.cumDim[iter]) - static_cast<size_t>(inputScalars.lDimStruct.haloLo) *
		static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]);
}

// Stored position of the measurement n of the subset type 1 order. Subset type 1 (index_maker.m in MATLAB, indices.py in Python) takes every
// subsets-th measurement counted in the (Nang, Ndist, NSinos) order, i.e. with the angle as the fastest index, while the PET sinogram data are
// stored in the (Ndist, Nang, NSinos) order, with the radial bin fastest. With largeDim the measurements, randoms and scatter data are not
// reordered on the host (the geometry and the other corrections are), so the stored position is computed here. For PET sinograms
// nRowsD = Ndist and nColsD = Nang. 64-bit integers, as the number of measurements can exceed 2^31
inline size_t largeDimType1Index(const int64_t n, const scalarStruct& inputScalars) {
	const int64_t Nang = static_cast<int64_t>(inputScalars.nColsD);
	const int64_t Ndist = static_cast<int64_t>(inputScalars.nRowsD);
	const int64_t a = n % Nang;
	const int64_t d = (n / Nang) % Ndist;
	const int64_t s = n / (Nang * Ndist);
	return static_cast<size_t>(d + Ndist * (a + Nang * s));
}

// True if the largeDim forward projection uploads the image chunks from host memory straight into the cached image (no device copy of the chunk)
inline bool largeDimDirectFP(const scalarStruct& inputScalars) {
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
	return inputScalars.FPType != 5 && !inputScalars.useBuffers && !inputScalars.use_psf;
#else
	return false;
#endif
}

// True for the algorithms whose largeDim backprojection and update read only outputFP (primal-dual algorithms and PKMA), so that the other
// device arrays can be released between the forward and backprojection sweeps
inline bool largeDimReleasesArrays(const RecMethods& MethodList) {
	return (MethodList.CPType || MethodList.PKMA) && !(MethodList.ACOSEM || MethodList.OSLCOSEM > 0u || MethodList.SART
		|| MethodList.POCS || MethodList.FISTA || MethodList.FISTAL1 || MethodList.LSQR || MethodList.CGLS || MethodList.BB || MethodList.SAGA);
}

inline void largeDimLast(scalarStruct& inputScalars, ProjectorClass& proj) {
	inputScalars.lDimStruct.clipActive = false;
	inputScalars.lDimStruct.haloLo = 0U;
	inputScalars.lDimStruct.haloHi = 0U;
	inputScalars.Nz[0] = inputScalars.lDimStruct.NzOrig;
	inputScalars.im_dim[0] = inputScalars.lDimStruct.imDimOrig;
#ifndef CPU
	VEC_Z(proj.d_N[0]) = inputScalars.lDimStruct.NzOrig;
	VEC_Z(proj.b[0]) = inputScalars.lDimStruct.bzOrig;
	VEC_Z(proj.bmax[0]) = inputScalars.lDimStruct.bmaxZOrig;
	VEC_Z(inputScalars.d_Scale4[0]) = inputScalars.lDimStruct.d_Scale4ZOrig;
#endif
}

// Fill the backprojection (aka right-hand side) with zeros
inline void initializeRHS(AF_im_vectors& vec, const scalarStruct& inputScalars, uint32_t timestep, const int ii = 0) {
	if (inputScalars.verbose >= 3)
		mexPrint("Initialize the backprojection output");
#if defined(OPENCL) || defined(METAL)
	if (inputScalars.atomic_64bit)
		vec.rhs_os[timestep][ii] = (af::constant(0LL, static_cast<size_t>(inputScalars.im_dim[ii]) * static_cast<size_t>(inputScalars.nRekos), 1, s64));
	else if (inputScalars.atomic_32bit)
		vec.rhs_os[timestep][ii] = (af::constant(0, static_cast<size_t>(inputScalars.im_dim[ii]) * static_cast<size_t>(inputScalars.nRekos), 1, s32));
	else
#endif
		vec.rhs_os[timestep][ii] = (af::constant(0.f, static_cast<size_t>(inputScalars.im_dim[ii]) * static_cast<size_t>(inputScalars.nRekos), 1));
	vec.rhs_os[timestep][ii].eval();
}

// Zero and symmetric padding of an array
inline af::array padding(const af::array& im, const uint32_t Nx, const uint32_t Ny, const uint32_t Nz, const uint32_t Ndx, const uint32_t Ndy, const uint32_t Ndz,
	const bool zero_pad = false, const uint32_t Nw = 1)
{
	af::array out;
	if (zero_pad == 1) {
		af::dtype type = im.type();
		if (Nz == 1) {
			//if (in.dims(1) == 1)
				//in = af::moddims(in, Nx, Ny, Nz, Nw);
			out = af::constant(0, Nx + 2 * Ndx, Ny + 2 * Ndy, 1, Nw, type);
			out(static_cast<double>(Ndx) + af::seq(static_cast<double>(out.dims(0))), static_cast<double>(Ndy) + af::seq(static_cast<double>(out.dims(1))), af::span, af::span) = af::moddims(im, Nx, Ny, Nz, Nw);
		}
		else {
			//if (out.dims(2) == 1)
				//out = af::moddims(out, Nx, Ny, Nz, Nw);
			out = af::constant(0, Nx + 2 * Ndx, Ny + 2 * Ndy, Nz + 2 * Ndz, Nw, type);
			out(static_cast<double>(Ndx) + af::seq(static_cast<double>(out.dims(0))), static_cast<double>(Ndy) + af::seq(static_cast<double>(out.dims(1))),
				static_cast<double>(Ndz) + af::seq(static_cast<double>(out.dims(2))), af::span) = af::moddims(im, Nx, Ny, Nz, Nw);
		}
	}
	else {
		out = im;
		if (out.dims(1) == 1)
			out = af::moddims(out, Nx, Ny, Nz, Nw);
		// Symmetric (mirrored) padding
		// The manual flip/join version built the padding with af::flip, but that fails on POCL devices
		// Requires AF 3.8 or newer
		const dim_t padX = static_cast<dim_t>(Ndx);
		const dim_t padY = static_cast<dim_t>(Ndy);
		const dim_t padZ = (Nz == 1) ? 0LL : static_cast<dim_t>(Ndz);
		if (padX > 0 || padY > 0 || padZ > 0)
			out = af::pad(out, af::dim4(padX, padY, padZ, 0), af::dim4(padX, padY, padZ, 0), AF_PAD_SYM);
	}
	return out;
}

// Compute the convolution of an array
inline af::array computeConvolution(const af::array& vec, const af::array& g, const scalarStruct& inputScalars, const Weighting& w_vec,
	const uint32_t nRekos = 1, const int ii = 0) {
	if (inputScalars.verbose >= 3)
		mexPrint("Starting PSF blurring");
	af::array apu = af::moddims(vec, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], nRekos);
	apu = padding(apu, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.g_dim_x + 1, inputScalars.g_dim_y + 1, inputScalars.g_dim_z + 1,
		false, inputScalars.nRekos2);
	apu = af::convolve3(apu, g);
	if (inputScalars.Nz[ii] > 1)
		apu = apu(af::seq(inputScalars.g_dim_x + 1, inputScalars.Nx[ii] + inputScalars.g_dim_x), af::seq(inputScalars.g_dim_y + 1, inputScalars.Ny[ii] + inputScalars.g_dim_y),
			af::seq(inputScalars.g_dim_z + 1, inputScalars.Nz[ii] + inputScalars.g_dim_z), af::span);
	else
		apu = apu(af::seq(inputScalars.g_dim_x + 1, inputScalars.Nx[ii] + inputScalars.g_dim_x), af::seq(inputScalars.g_dim_y + 1, inputScalars.Ny[ii] + inputScalars.g_dim_y),
			af::span, af::span);
	if (inputScalars.verbose >= 3)
		mexPrint("PSF blurring complete");
	return af::flat(apu);
}

/// <summary>
/// Transfer the sensitivity image from an ArrayFire array to an OpenCL buffer or CUDA device pointer
/// </summary>
/// <param name="apuSum the sensitivity image"></param>
/// <param name="proj the projector class object"></param>
/// <returns></returns>
inline void transferSensitivityImage(af::array& apuSum, ProjectorClass& proj) {
	apuSum.eval();
	if (proj.d_Summ.size() < 1)
		proj.d_Summ.emplace_back(transferAF(apuSum));
	else
		proj.d_Summ[0] = transferAF(apuSum);
}

/// <summary>
/// Transfer the backprojection from an ArrayFire array to an OpenCL buffer or CUDA device pointer
/// </summary>
/// <param name="rhs_os the backprojection"></param>
/// <param name="proj the projector class object"></param>
/// <returns></returns>
inline int transferRHS(af::array& rhs_os, ProjectorClass& proj) {
	if (DEBUG) {
		mexPrintBase("proj.vec_opencl.d_rhs_os.size() = %u\n", proj.vec_opencl.d_rhs_os.size());
		mexEval();
	}
	if (proj.vec_opencl.d_rhs_os.size() < 1)
		proj.vec_opencl.d_rhs_os.emplace_back(transferAF(rhs_os));
	else
		proj.vec_opencl.d_rhs_os[0] = transferAF(rhs_os);
	if (DEBUG) {
		mexPrintBase("proj.vec_opencl.d_rhs_os.size() = %u\n", proj.vec_opencl.d_rhs_os.size());
		mexEval();
	}
	return 0;
}

// Copies the given image into the forward projection image cache of volume ii. With useImages (and FPType != 5) the
// NLM/RDP/GGMRF/hyperbolic/TV priors read this cache (d_imageCache / FPTexCachePrior) instead of a copy of their input
// array. updateInputs fills the cache on each forward projection with the image of that timestep (the PSF-blurred one
// with use_psf), so without this copy the priors would see the last forward projected image: the last timestep of
// dynamic data, the blurred image with PSF, or the pre-update image (e.g. BSREM/ROSEMMAP, SART/POCS, PDDY).
// The next forward projection overwrites the cache again. No-op when the priors make their own copy (FPType == 5, no
// images, buffers) and on CPU/Metal. When no cache of matching size exists, returns -1 if strict, otherwise 0.
inline int refreshPriorImageCache(const af::array& im, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii = 0, const bool strict = false) {
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.useBuffers)
		return 0;
	if (proj.imageCacheDims.size() < static_cast<size_t>(ii + 1) * 3 || proj.imageCacheDims[ii * 3 + 2] == 0 ||
		proj.imageCacheDims[ii * 3] * proj.imageCacheDims[ii * 3 + 1] * proj.imageCacheDims[ii * 3 + 2] != static_cast<size_t>(im.elements())) {
		if (strict) {
			mexPrint("The prior image does not match the forward projection image cache\n");
			return -1;
		}
		return 0;
	}
	const size_t nx = proj.imageCacheDims[ii * 3], ny = proj.imageCacheDims[ii * 3 + 1], nz = proj.imageCacheDims[ii * 3 + 2];
	im.eval();
#if defined(CUDA) || defined(HIP)
	if (proj.FPArrayCache.size() <= static_cast<size_t>(ii)) {
		if (strict) {
			mexPrint("The forward projection image cache does not exist\n");
			return -1;
		}
		return 0;
	}
	CUdeviceptr* d_im = transferAF(im);
	CUDA_MEMCPY3D cpy3d;
	std::memset(&cpy3d, 0, sizeof(cpy3d));
	cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
	cpy3d.srcDevice = reinterpret_cast<CUdeviceptr>(d_im);
	cpy3d.srcPitch = nx * sizeof(float);
	cpy3d.srcHeight = ny;
	cpy3d.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
	cpy3d.dstArray = proj.FPArrayCache[ii];
	cpy3d.WidthInBytes = nx * sizeof(float);
	cpy3d.Height = ny;
	cpy3d.Depth = nz;
	const CUresult status = cuMemcpy3DAsync(&cpy3d, proj.CLCommandQueue[0]);
	im.unlock();
	if (status != CUDA_SUCCESS) {
		getErrorString(status);
		mexPrint("Failed to copy the prior image into the image cache\n");
		return -1;
	}
#else
	if (proj.d_imageCache.size() <= static_cast<size_t>(ii)) {
		if (strict) {
			mexPrint("The forward projection image cache does not exist\n");
			return -1;
		}
		return 0;
	}
	cl::detail::size_t_array region = { nx, ny, nz };
	cl_mem* d_im = im.device<cl_mem>();
	const cl_int status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*d_im, true), proj.d_imageCache[ii], 0, proj.origin, region);
	im.unlock();
	delete d_im;
	if (status != CL_SUCCESS) {
		getErrorString(status);
		mexPrint("Failed to copy the prior image into the image cache\n");
		return -1;
	}
#endif
#endif
	return 0;
}

#if defined(CUDA) || defined(HIP) || defined(OPENCL)
// Stores the dimensions of the cached forward projection image of volume ii (all zero: no cached image)
inline void setImageCacheDims(ProjectorClass& proj, const int ii, const size_t nx, const size_t ny, const size_t nz) {
	proj.imageCacheDims[ii * 3] = nx;
	proj.imageCacheDims[ii * 3 + 1] = ny;
	proj.imageCacheDims[ii * 3 + 2] = nz;
}
#endif

#if defined(CUDA) || defined(HIP)
// Release the cached image/texture of volume ii, which frees the device memory between the forward and backprojection sweeps
// of largeDim. The next ensureFPImageCache re-creates it. The caller must make sure that no kernel is still reading it
inline void releaseFPImageCache(ProjectorClass& proj, const int ii) {
	if (proj.imageCacheDims.size() < static_cast<size_t>(ii + 1) * 3 || proj.imageCacheDims[ii * 3 + 2] == 0)
		return;
	getErrorString(cuTexObjectDestroy(proj.FPTexCache[ii]));
	getErrorString(cuTexObjectDestroy(proj.FPTexCachePrior[ii]));
	getErrorString(cuArrayDestroy(proj.FPArrayCache[ii]));
	setImageCacheDims(proj, ii, 0, 0, 0);
}

// Create (or re-create if the dimensions changed) the cached image/texture used by the forward projection and set it as d_image_os
inline int ensureFPImageCache(const scalarStruct& inputScalars, ProjectorClass& proj, const int ii) {
	CUresult status = CUDA_SUCCESS;
	if (proj.FPTexCache.size() <= static_cast<size_t>(ii)) {
		proj.FPTexCache.resize(ii + 1);
		proj.FPArrayCache.resize(ii + 1);
		proj.FPTexCachePrior.resize(ii + 1);
		proj.imageCacheDims.resize((ii + 1) * 3, 0);
	}
	if (proj.imageCacheDims[ii * 3] != static_cast<size_t>(inputScalars.Nx[ii]) || proj.imageCacheDims[ii * 3 + 1] != static_cast<size_t>(inputScalars.Ny[ii]) || proj.imageCacheDims[ii * 3 + 2] != static_cast<size_t>(inputScalars.Nz[ii])) {
		if (proj.imageCacheDims[ii * 3 + 2] != 0) {
			// A forward projection of the previous subvolume may still be reading the old texture
			af::sync();
			getErrorString(cuCtxSynchronize());
			// Zeroes the dimensions, so that a failed re-creation below does not leave destroyed handles behind
			releaseFPImageCache(proj, ii);
		}
		CUDA_TEXTURE_DESC texDesc;
		CUDA_ARRAY3D_DESCRIPTOR_st arr3DDesc;
		CUDA_RESOURCE_DESC resDesc;
		CUDA_RESOURCE_VIEW_DESC viewDesc;
		std::memset(&texDesc, 0, sizeof(texDesc));
		std::memset(&resDesc, 0, sizeof(resDesc));
		std::memset(&arr3DDesc, 0, sizeof(arr3DDesc));
		std::memset(&viewDesc, 0, sizeof(viewDesc));
		arr3DDesc.Format = CUarray_format::CU_AD_FORMAT_FLOAT;
		arr3DDesc.NumChannels = 1;
		arr3DDesc.Height = inputScalars.Ny[ii];
		arr3DDesc.Width = inputScalars.Nx[ii];
		arr3DDesc.Depth = inputScalars.Nz[ii];
		status = cuArray3DCreate(&proj.FPArrayCache[ii], &arr3DDesc);
		CHECK(status, "Failed to create image array\n", -1);
		resDesc.resType = CUresourcetype::CU_RESOURCE_TYPE_ARRAY;
		resDesc.res.array.hArray = proj.FPArrayCache[ii];
		for (int dd = 0; dd < 3; dd++)
			texDesc.addressMode[dd] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
		texDesc.filterMode = inputScalars.FPType == 4 ? CUfilter_mode::CU_TR_FILTER_MODE_LINEAR : CUfilter_mode::CU_TR_FILTER_MODE_POINT;
		if (inputScalars.FPType == 4)
			texDesc.flags = CU_TRSF_NORMALIZED_COORDINATES;
		viewDesc.height = inputScalars.Ny[ii];
		viewDesc.width = inputScalars.Nx[ii];
		viewDesc.depth = inputScalars.Nz[ii];
		viewDesc.format = CUresourceViewFormat::CU_RES_VIEW_FORMAT_FLOAT_1X32;
		status = cuTexObjectCreate(&proj.FPTexCache[ii], &resDesc, &texDesc, &viewDesc);
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Image texture creation failed\n");
			getErrorString(cuArrayDestroy(proj.FPArrayCache[ii]));
			return -1;
		}
		// If FPType == 4, the texture fetching uses normalized coordinates while the priors require integers ones
		// Create another description of the same texture using integer coordinates with nearest neighbor interpolation
		CUDA_TEXTURE_DESC texDescPrior = texDesc;
		texDescPrior.filterMode = CUfilter_mode::CU_TR_FILTER_MODE_POINT;
		texDescPrior.flags = 0;
		status = cuTexObjectCreate(&proj.FPTexCachePrior[ii], &resDesc, &texDescPrior, &viewDesc);
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Prior image texture creation failed\n");
			getErrorString(cuTexObjectDestroy(proj.FPTexCache[ii]));
			getErrorString(cuArrayDestroy(proj.FPArrayCache[ii]));
			return -1;
		}
		setImageCacheDims(proj, ii, static_cast<size_t>(inputScalars.Nx[ii]), static_cast<size_t>(inputScalars.Ny[ii]), static_cast<size_t>(inputScalars.Nz[ii]));
	}
	proj.vec_opencl.d_image_os = proj.FPTexCache[ii];
	return 0;
}

// Copies the image described by the source fields of cpy3d (memory type and pointer) to the cached image/texture of volume ii, on the
// same stream as the forward projection
inline int copyToFPCache(CUDA_MEMCPY3D& cpy3d, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii, const char* errorMsg) {
	cpy3d.srcPitch = inputScalars.Nx[ii] * sizeof(float);
	cpy3d.srcHeight = inputScalars.Ny[ii];
	cpy3d.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
	cpy3d.dstArray = proj.FPArrayCache[ii];
	cpy3d.WidthInBytes = inputScalars.Nx[ii] * sizeof(float);
	cpy3d.Height = inputScalars.Ny[ii];
	cpy3d.Depth = inputScalars.Nz[ii];
	const CUresult status = cuMemcpy3DAsync(&cpy3d, proj.CLCommandQueue[0]);
	if (status != CUDA_SUCCESS) {
		getErrorString(status);
		mexPrint(errorMsg);
		return -1;
	}
	return 0;
}

// Copy the image directly from host memory to the cached image/texture (same stream as the forward projection)
inline int uploadHostToFPCache(const float* host, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii) {
	if (ensureFPImageCache(inputScalars, proj, ii) != 0)
		return -1;
	CUDA_MEMCPY3D cpy3d;
	std::memset(&cpy3d, 0, sizeof(cpy3d));
	cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_HOST;
	cpy3d.srcHost = host;
	return copyToFPCache(cpy3d, inputScalars, proj, ii, "Failed to copy image array\n");
}

// Copy a slab of a device array (srcDev points to its first element, the slab has Nz[ii] slices) directly to the cached image/texture. Used by the
// forward projection in z-slabs, so that the slab does not have to be extracted into a separate array first
inline int uploadDeviceSlabToFPCache(const CUdeviceptr srcDev, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii) {
	// The cached image is re-created when the slab size changes; no kernel may still be reading the old one
	if (proj.imageCacheDims.size() >= static_cast<size_t>(ii + 1) * 3 && proj.imageCacheDims[ii * 3 + 2] != 0 &&
		proj.imageCacheDims[ii * 3 + 2] != static_cast<size_t>(inputScalars.Nz[ii])) {
		af::sync();
		getErrorString(cuCtxSynchronize());
	}
	if (ensureFPImageCache(inputScalars, proj, ii) != 0)
		return -1;
	CUDA_MEMCPY3D cpy3d;
	std::memset(&cpy3d, 0, sizeof(cpy3d));
	cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
	cpy3d.srcDevice = srcDev;
	return copyToFPCache(cpy3d, inputScalars, proj, ii, "Failed to copy image slab\n");
}
#elif defined(OPENCL)
// Release the cached image of volume ii, which frees the device memory between the forward and backprojection sweeps
// of largeDim. The next ensureFPImageCache re-creates it. The caller must make sure that no kernel is still reading it
inline void releaseFPImageCache(ProjectorClass& proj, const int ii) {
	if (proj.imageCacheDims.size() < static_cast<size_t>(ii + 1) * 3 || proj.d_imageCache.size() <= static_cast<size_t>(ii))
		return;
	proj.d_imageCache[ii] = cl::Image3D();
	// d_image_os holds another reference to the cached image
	proj.vec_opencl.d_image_os = cl::Image3D();
	setImageCacheDims(proj, ii, 0, 0, 0);
}

// Create (or re-create if the dimensions changed) the cached image used by the forward projection and set it as d_image_os
inline int ensureFPImageCache(const scalarStruct& inputScalars, ProjectorClass& proj, const int ii) {
	int status = 0;
	cl::detail::size_t_array region = { inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii] };
	if (proj.d_imageCache.size() <= static_cast<size_t>(ii)) {
		proj.d_imageCache.resize(ii + 1);
		proj.imageCacheDims.resize((ii + 1) * 3, 0);
	}
	if (proj.imageCacheDims[ii * 3] != region[0] || proj.imageCacheDims[ii * 3 + 1] != region[1] || proj.imageCacheDims[ii * 3 + 2] != region[2]) {
		// Release the old image first, so that two images of different sizes do not coexist on the device. The memory object is
		// freed by the runtime after the commands that are already queued and use it have completed
		releaseFPImageCache(proj, ii);
		proj.d_imageCache[ii] = cl::Image3D(proj.CLContext, CL_MEM_READ_ONLY, proj.format, region[0], region[1], region[2], 0, 0, NULL, &status);
		if (status != CL_SUCCESS) {
			getErrorString(status);
			mexPrint("Failed to create input images\n");
			return -1;
		}
		else if (DEBUG)
			mexPrint("Input image created\n");
		setImageCacheDims(proj, ii, region[0], region[1], region[2]);
	}
	proj.vec_opencl.d_image_os = proj.d_imageCache[ii];
	return 0;
}

// Copy the image directly from host memory to the cached image (blocking write, same in-order queue as the forward projection)
inline int uploadHostToFPCache(const float* host, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii) {
	if (ensureFPImageCache(inputScalars, proj, ii) != 0)
		return -1;
	cl::detail::size_t_array region = { inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii] };
	const int status = proj.CLCommandQueue[0].enqueueWriteImage(proj.d_imageCache[ii], CL_TRUE, proj.origin, region, 0, 0, host);
	if (status != 0) {
		getErrorString(status);
		mexPrint("Image copy failed\n");
		return -1;
	}
	return 0;
}
#endif

#if defined(CUDA) || defined(HIP)
// Page-locks (registers) a host buffer for the lifetime of the object, so that the largeDim transfers between the host buffer and the
// device run as direct DMA copies instead of being staged through pageable memory. With CUDA, registration is made in the CUDA context
// that is current on the calling thread (the one used by ArrayFire and the projector); HIP registers the buffer for the current device
// and has no contexts. A failed registration is not an error: the buffer stays pageable and the transfers use the ArrayFire host copies.
// Non-copyable.
struct LargeDimHostLock {
	void* ptr = nullptr;
	CUcontext ctx = nullptr;
	bool registered = false;

	LargeDimHostLock() = default;
	LargeDimHostLock(const LargeDimHostLock&) = delete;
	LargeDimHostLock& operator=(const LargeDimHostLock&) = delete;
	~LargeDimHostLock() {
		unlock();
	}

	// Registers [p, p + bytes). First the exact range is tried, then the range rounded outward to the host page size
	bool lock(void* p, const size_t bytes) {
		unlock();
		if (p == nullptr || bytes == 0)
			return false;
#ifndef HIP
		CUcontext cur = nullptr;
		if (cuCtxGetCurrent(&cur) != CUDA_SUCCESS || cur == nullptr)
			return false;
#endif
		if (cuMemHostRegister(p, bytes, 0) == CUDA_SUCCESS) {
			ptr = p;
		}
		else {
#if defined(_WIN32) || defined(_WIN64) || defined(WIN32)
			const size_t page = 4096;
#else
			const long pageSys = sysconf(_SC_PAGESIZE);
			const size_t page = pageSys > 0 ? static_cast<size_t>(pageSys) : 4096;
#endif
			const uintptr_t begin = reinterpret_cast<uintptr_t>(p) / page * page;
			const uintptr_t end = (reinterpret_cast<uintptr_t>(p) + bytes + page - 1) / page * page;
			void* pr = reinterpret_cast<void*>(begin);
			if (cuMemHostRegister(pr, static_cast<size_t>(end - begin), 0) != CUDA_SUCCESS)
				return false;
			ptr = pr;
		}
#ifndef HIP
		ctx = cur;
#endif
		registered = true;
		return true;
	}

	// Unregisters the buffer (with CUDA in the context where it was registered) if it is registered
	void unlock() {
		if (!registered)
			return;
#ifdef HIP
		cuMemHostUnregister(ptr);
#else
		CUcontext cur = nullptr;
		const bool switched = cuCtxGetCurrent(&cur) == CUDA_SUCCESS && cur != ctx;
		if (switched)
			cuCtxSetCurrent(ctx);
		cuMemHostUnregister(ptr);
		if (switched)
			cuCtxSetCurrent(cur);
#endif
		ptr = nullptr;
		ctx = nullptr;
		registered = false;
	}
};

// Registers a largeDim host buffer. A failed registration only means that the transfers of the buffer use the ArrayFire host copies
inline bool registerLargeDimBuffer(LargeDimHostLock& hostLock, float* ptr, const size_t elements, const char* name, const scalarStruct& inputScalars) {
	const bool ok = hostLock.lock(ptr, elements * sizeof(float));
	if (!ok && inputScalars.verbose >= 2)
		mexPrintBase("The host buffer %s could not be page-locked, its transfers use pageable memory\n", name);
	return ok;
}

// Creates a device array of n0 + n1 floats (allocated without initialization), the n0 floats from host0 followed by the n1 floats from host1,
// and queues the copy from the page-locked host memory on the stream of the projector and ArrayFire, so the copy is ordered with the kernels.
// Used only for registered host buffers
inline int ldUploadPinned(af::array& out, const float* host0, const size_t n0, const float* host1, const size_t n1, ProjectorClass& proj) {
	out = af::array(static_cast<dim_t>(n0 + n1), af::dtype::f32);
	if (n0 + n1 == 0)
		return 0;
	CUdeviceptr* d_out = transferAF(out);
	CUresult status = CUDA_SUCCESS;
	// const_cast and the byte offset through char*: under HIP the source of hipMemcpyHtoDAsync is not const and CUdeviceptr is void*
	if (n0 > 0)
		status = cuMemcpyHtoDAsync(reinterpret_cast<CUdeviceptr>(d_out), const_cast<float*>(host0), n0 * sizeof(float), proj.CLCommandQueue[0]);
	if (status == CUDA_SUCCESS && n1 > 0)
		status = cuMemcpyHtoDAsync(reinterpret_cast<CUdeviceptr>(reinterpret_cast<char*>(d_out) + n0 * sizeof(float)), const_cast<float*>(host1), n1 * sizeof(float), proj.CLCommandQueue[0]);
	out.unlock();
	CHECK(status, "Failed to copy the host buffer to the device\n", -1);
	return 0;
}

// Single buffer version of the function above: the array is the n floats from host
inline int ldUploadPinned(af::array& out, const float* host, const size_t n, ProjectorClass& proj) {
	return ldUploadPinned(out, host, n, nullptr, 0, proj);
}

// Copies the device array to host memory on the stream of the projector and ArrayFire and waits for the copy, so the host data is
// complete when the function returns. device() returns a pointer to exactly the data of the array (ArrayFire makes a copy of an
// array that is a view of another array first). Used only for registered host buffers
inline int ldDownloadPinned(const af::array& in, float* host, ProjectorClass& proj) {
	if (in.type() != af::dtype::f32) {
		in.host(host);
		return 0;
	}
	in.eval();
	const size_t n = static_cast<size_t>(in.elements());
	if (n == 0)
		return 0;
	CUdeviceptr* d_in = transferAF(in);
	CUresult status = cuMemcpyDtoHAsync(host, reinterpret_cast<CUdeviceptr>(d_in), n * sizeof(float), proj.CLCommandQueue[0]);
	if (status == CUDA_SUCCESS)
		status = cuStreamSynchronize(proj.CLCommandQueue[0]);
	in.unlock();
	CHECK(status, "Failed to copy the device array to the host buffer\n", -1);
	return 0;
}

// Free device memory in bytes in the CUDA context that is current on the calling thread, or on the current HIP device (0 if it cannot be queried)
inline size_t largeDimFreeDeviceMem() {
	size_t freeBytes = 0, totalBytes = 0;
	if (cuMemGetInfo(&freeBytes, &totalBytes) != CUDA_SUCCESS)
		return 0;
	return freeBytes;
}

// Number of subvolumes (taken in order from the first one) whose image chunk, and uCP chunk if hasU, can be kept on the device between the
// sub-iterations. freeMin is the smallest free device memory that was observed during a sub-iteration without resident chunks. Room is
// left for the padded forward projection image, which is built on the device from a resident chunk (twice the largest padded chunk), and
// for the temporaries of the update (a fixed 512 MiB), plus one more padded chunk as a margin if a prior is used (priorHalo)
inline int largeDimResidentCount(const scalarStruct& inputScalars, const bool hasU, const size_t freeMin, const bool priorHalo) {
	size_t maxPaddedBytes = 0;
	for (int ii = 0; ii < static_cast<int>(inputScalars.nChunks); ii++) {
		const size_t paddedBytes = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]) *
			static_cast<size_t>(largeDimPaddedNzFP(inputScalars, ii)) * sizeof(float);
		maxPaddedBytes = std::max(maxPaddedBytes, paddedBytes);
	}
	size_t reserve = 2U * maxPaddedBytes + (static_cast<size_t>(512) << 20);
	// With a prior, room for one more padded prior chunk is left as a margin for the prior's padded input
	if (priorHalo) {
		int64_t maxPrElems = 0;
		for (int ii = 0; ii < static_cast<int>(inputScalars.nChunks); ii++)
			maxPrElems = std::max(maxPrElems, inputScalars.lDimStruct.imDimPr[ii]);
		reserve += static_cast<size_t>(maxPrElems) * sizeof(float);
	}
	const size_t budget = freeMin > reserve ? freeMin - reserve : 0U;
	size_t used = 0;
	int count = 0;
	for (int ii = 0; ii < static_cast<int>(inputScalars.nChunks); ii++) {
		used += static_cast<size_t>(inputScalars.lDimStruct.imDim[ii]) * sizeof(float) * (hasU ? 2U : 1U);
		if (used > budget)
			break;
		count++;
	}
	return count;
}
#endif

// largeDim host <-> device transfers of the image, uCP, pCP and D chunks. With a page-locked host buffer (CUDA or HIP, pinned == true) the
// copy is a direct transfer, otherwise it is the ArrayFire host copy
inline int ldUpload(af::array& out, const float* host, const size_t n, ProjectorClass& proj, const bool pinned) {
#if defined(CUDA) || defined(HIP)
	if (pinned)
		return ldUploadPinned(out, host, n, proj);
#endif
	out = af::array(static_cast<dim_t>(n), host, afHost);
	return 0;
}

// The array is the n0 floats from host0 followed by the n1 floats from host1
inline int ldUpload(af::array& out, const float* host0, const size_t n0, const float* host1, const size_t n1, ProjectorClass& proj, const bool pinned) {
#if defined(CUDA) || defined(HIP)
	if (pinned)
		return ldUploadPinned(out, host0, n0, host1, n1, proj);
#endif
	out = af::join(0, af::array(static_cast<dim_t>(n0), host0, afHost), af::array(static_cast<dim_t>(n1), host1, afHost));
	return 0;
}

inline int ldDownload(const af::array& in, float* host, ProjectorClass& proj, const bool pinned) {
#if defined(CUDA) || defined(HIP)
	if (pinned)
		return ldDownloadPinned(in, host, proj);
#endif
	in.host(host);
	return 0;
}

/// <summary>
/// Copy the current estimates from an ArrayFire array to an OpenCL image/CUDA texture. For branchless distance-driven, compute the integral images before copy
/// </summary>
/// <param name="vec image estimates and backprojection"></param>
/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
/// <param name="proj the projector class object"></param>
/// <param name="ii optional multi-resolution volume number, default is 0 (main volume)"></param>
/// <returns></returns>
inline int updateInputs(AF_im_vectors& vec, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii, const int timestep) {
#if defined(CUDA) || defined(HIP)
	CUresult status = CUDA_SUCCESS;
#elif defined(OPENCL)
	int status = 0;
	cl::detail::size_t_array region = { inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii] };
#elif defined(METAL)
	int status = 0;
#endif
	if (inputScalars.FPType == 5) {
		af::array im;
		af::array intIm = af::constant(0.f, inputScalars.Ny[ii] + 1, inputScalars.Nz[ii] + 1, inputScalars.Nx[ii]);
		if (inputScalars.meanFP) {
			im = af::reorder(af::moddims(vec.im_os[timestep][ii], inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.nRekos), 1, 2, 0);
			const af::array mFPXY = af::mean(af::mean(im, 0), 1);
			vec.meanFP = af::constant(0.f, inputScalars.Nx[ii] + inputScalars.Ny[ii]);
			vec.meanFP(af::seq(0, inputScalars.Nx[ii] - 1)) = af::flat(mFPXY);
			im -= af::tile(mFPXY, im.dims(0), im.dims(1));
			intIm(af::seq(1, af::end), af::seq(1, af::end), af::span) = af::sat(im);
			im.eval();
		}
		else
			intIm(af::seq(1, af::end), af::seq(1, af::end), af::span) = af::sat(af::reorder(af::moddims(vec.im_os[timestep][ii], inputScalars.Nx[ii],
				inputScalars.Ny[ii], inputScalars.Nz[ii] * inputScalars.nRekos), 1, 2, 0));
		intIm.eval();
		dim_t dim0 = intIm.dims(0);
		dim_t dim1 = intIm.dims(1);
		dim_t dim2 = intIm.dims(2);
		if (DEBUG) {
			mexPrintBase("dim0 = %u\n", dim0);
			mexPrintBase("dim1 = %u\n", dim1);
			mexPrintBase("dim2 = %u\n", dim2);
			mexPrintBase("af::sum<float>(intIm) = %f\n", af::sum<float>(intIm));
			mexPrintBase("af::sum<float>(vec.im_os[timestep][ii]) = %f\n", af::sum<float>(vec.im_os[timestep][ii]));
			mexEval();
		}
		intIm = af::flat(intIm);
#if defined(CUDA) || defined(HIP)
		if (proj.intTexCacheXY.size() <= static_cast<size_t>(ii)) {
			proj.intTexCacheXY.resize(ii + 1);
			proj.intArrayCacheXY.resize(ii + 1);
			proj.intImageCacheDimsXY.resize((ii + 1) * 3, 0);
		}
		if (proj.intImageLayeredXY.size() <= static_cast<size_t>(ii))
			proj.intImageLayeredXY.resize(ii + 1, 0);
		// 2D layered textures (one layer per slice) instead of 3D textures
		const bool layeredImXY = inputScalars.layeredFP5;
		if (proj.intImageCacheDimsXY[ii * 3] != static_cast<size_t>(dim0) || proj.intImageCacheDimsXY[ii * 3 + 1] != static_cast<size_t>(dim1) || proj.intImageCacheDimsXY[ii * 3 + 2] != static_cast<size_t>(dim2) ||
			(proj.intImageLayeredXY[ii] != 0) != layeredImXY) {
			if (proj.intImageCacheDimsXY[ii * 3 + 2] != 0) {
				getErrorString(cuTexObjectDestroy(proj.intTexCacheXY[ii]));
				getErrorString(cuArrayDestroy(proj.intArrayCacheXY[ii]));
			}
			CUDA_TEXTURE_DESC texDesc;
			CUDA_ARRAY3D_DESCRIPTOR_st arr3DDesc;
			CUDA_RESOURCE_DESC resDesc;
			CUDA_RESOURCE_VIEW_DESC viewDesc;
			std::memset(&texDesc, 0, sizeof(texDesc));
			std::memset(&resDesc, 0, sizeof(resDesc));
			std::memset(&arr3DDesc, 0, sizeof(arr3DDesc));
			std::memset(&viewDesc, 0, sizeof(viewDesc));
			arr3DDesc.Format = CUarray_format::CU_AD_FORMAT_FLOAT;
			arr3DDesc.NumChannels = 1;
			arr3DDesc.Height = dim1;
			arr3DDesc.Width = dim0;
			arr3DDesc.Depth = dim2;
			if (layeredImXY)
				arr3DDesc.Flags = CUDA_ARRAY3D_LAYERED;
			status = cuArray3DCreate(&proj.intArrayCacheXY[ii], &arr3DDesc);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to create integral array\n");
				return -1;
			}
			else if (DEBUG)
				mexPrint("Arrray creation completed\n");
			resDesc.resType = CUresourcetype::CU_RESOURCE_TYPE_ARRAY;
			resDesc.res.array.hArray = proj.intArrayCacheXY[ii];
			texDesc.addressMode[0] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.addressMode[1] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.addressMode[2] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.filterMode = CUfilter_mode::CU_TR_FILTER_MODE_LINEAR;
			texDesc.flags = CU_TRSF_NORMALIZED_COORDINATES;
			viewDesc.height = dim1;
			viewDesc.width = dim0;
			viewDesc.depth = dim2;
			viewDesc.format = CUresourceViewFormat::CU_RES_VIEW_FORMAT_FLOAT_1X32;
			// The resource view is not used with the layered texture
			status = cuTexObjectCreate(&proj.intTexCacheXY[ii], &resDesc, &texDesc, layeredImXY ? nullptr : &viewDesc);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
				mexPrint("Integral image xz copy failed\n");
				return -1;
			}
			else if (DEBUG)
				mexPrint("Texture creation completed\n");
			proj.intImageLayeredXY[ii] = layeredImXY ? 1 : 0;
			proj.intImageCacheDimsXY[ii * 3] = static_cast<size_t>(dim0);
			proj.intImageCacheDimsXY[ii * 3 + 1] = static_cast<size_t>(dim1);
			proj.intImageCacheDimsXY[ii * 3 + 2] = static_cast<size_t>(dim2);
		}
		proj.vec_opencl.d_image_os_int = proj.intTexCacheXY[ii];
		CUDA_MEMCPY3D cpy3d;
		std::memset(&cpy3d, 0, sizeof(cpy3d));
		cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
		cpy3d.srcDevice = reinterpret_cast<CUdeviceptr>(transferAF(intIm));
		cpy3d.srcPitch = dim0 * sizeof(float);
		cpy3d.srcHeight = dim1;
		cpy3d.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
		cpy3d.dstArray = proj.intArrayCacheXY[ii];
		cpy3d.WidthInBytes = dim0 * sizeof(float);
		cpy3d.Height = dim1;
		cpy3d.Depth = dim2;
		status = cuMemcpy3DAsync(&cpy3d, proj.CLCommandQueue[0]);
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Failed to copy integral array\n");
			return -1;
		}
		else if (DEBUG)
			mexPrint("Arrray copy completed\n");
#elif defined(OPENCL)
		region = { static_cast<cl_ulong>(dim0), static_cast<cl_ulong>(dim1), static_cast<cl_ulong>(dim2) };
		if (proj.d_intImageCacheXY.size() <= static_cast<size_t>(ii)) {
			proj.d_intImageCacheXY.resize(ii + 1);
			proj.intImageCacheDimsXY.resize((ii + 1) * 3, 0);
		}
		if (proj.intImageLayeredXY.size() <= static_cast<size_t>(ii))
			proj.intImageLayeredXY.resize(ii + 1, 0);
		// 2D image arrays (one layer per slice) instead of 3D images
		const bool layeredImXY = inputScalars.layeredFP5;
		if (proj.intImageCacheDimsXY[ii * 3] != region[0] || proj.intImageCacheDimsXY[ii * 3 + 1] != region[1] || proj.intImageCacheDimsXY[ii * 3 + 2] != region[2] ||
			(proj.intImageLayeredXY[ii] != 0) != layeredImXY) {
			if (layeredImXY) {
				// The image array is held as a generic image handle (the kernel argument is set from the cl::Image3D object)
				cl::Image2DArray layeredImage(proj.CLContext, CL_MEM_READ_ONLY, proj.format, region[2], region[0], region[1], 0, 0, NULL, &status);
				if (status == CL_SUCCESS)
					proj.d_intImageCacheXY[ii] = cl::Image3D(layeredImage(), true);
			}
			else
				proj.d_intImageCacheXY[ii] = cl::Image3D(proj.CLContext, CL_MEM_READ_ONLY, proj.format, region[0], region[1], region[2], 0, 0, NULL, &status);
			if (status != CL_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to create integral image\n");
				return -1;
			}
			proj.intImageLayeredXY[ii] = layeredImXY ? 1 : 0;
			proj.intImageCacheDimsXY[ii * 3] = region[0];
			proj.intImageCacheDimsXY[ii * 3 + 1] = region[1];
			proj.intImageCacheDimsXY[ii * 3 + 2] = region[2];
		}
		proj.vec_opencl.d_image_os_int = proj.d_intImageCacheXY[ii];
		cl_int status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*intIm.device<cl_mem>(), true), proj.vec_opencl.d_image_os_int, 0, proj.origin, region);
		if (status != 0) {
			getErrorString(status);
			mexPrint("Integral image xz copy failed\n");
			return -1;
		}
#elif defined(METAL)
		{
			auto source = transferAF(intIm);
			status = proj.makeImageTextureFromDevice(proj.vec_opencl.d_image_os_int, proj.imArray, source,
				static_cast<size_t>(dim0), static_cast<size_t>(dim1), static_cast<size_t>(dim2),
				BACKEND_TEXTURE_LINEAR, BACKEND_TEXTURE_NORMALIZED);
			if (status != 0) {
				mexPrint("Integral image xz copy failed\n");
				return -1;
			}
		}
#endif
		intIm.unlock();
		intIm = af::constant(0.f, inputScalars.Nx[ii] + 1, inputScalars.Nz[ii] + 1, inputScalars.Ny[ii]);
		if (inputScalars.meanFP) {
			im = af::reorder(af::moddims(vec.im_os[timestep][ii], inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.nRekos), 0, 2, 1, 3);
			const af::array mFPYZ = af::mean(af::mean(im, 0), 1);
			vec.meanFP(af::seq(inputScalars.Nx[ii], inputScalars.Nx[ii] + inputScalars.Ny[ii] - 1)) = af::flat(mFPYZ);
			im -= af::tile(mFPYZ, im.dims(0), im.dims(1));
			intIm(af::seq(1, af::end), af::seq(1, af::end), af::span) = af::sat(im);
		}
		else
			intIm(af::seq(1, af::end), af::seq(1, af::end), af::span) = af::sat(af::reorder(af::moddims(vec.im_os[timestep][ii], inputScalars.Nx[ii],
				inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.nRekos), 0, 2, 1, 3));
		dim0 = intIm.dims(0);
		dim1 = intIm.dims(1);
		dim2 = intIm.dims(2);
		intIm = af::flat(intIm);
#if defined(CUDA) || defined(HIP)
		if (proj.intTexCacheYZ.size() <= static_cast<size_t>(ii)) {
			proj.intTexCacheYZ.resize(ii + 1);
			proj.intArrayCacheYZ.resize(ii + 1);
			proj.intImageCacheDimsYZ.resize((ii + 1) * 3, 0);
		}
		if (proj.intImageLayeredYZ.size() <= static_cast<size_t>(ii))
			proj.intImageLayeredYZ.resize(ii + 1, 0);
		// 2D layered textures (one layer per slice) instead of 3D textures
		const bool layeredImYZ = inputScalars.layeredFP5;
		if (proj.intImageCacheDimsYZ[ii * 3] != static_cast<size_t>(dim0) || proj.intImageCacheDimsYZ[ii * 3 + 1] != static_cast<size_t>(dim1) || proj.intImageCacheDimsYZ[ii * 3 + 2] != static_cast<size_t>(dim2) ||
			(proj.intImageLayeredYZ[ii] != 0) != layeredImYZ) {
			if (proj.intImageCacheDimsYZ[ii * 3 + 2] != 0) {
				getErrorString(cuTexObjectDestroy(proj.intTexCacheYZ[ii]));
				getErrorString(cuArrayDestroy(proj.intArrayCacheYZ[ii]));
			}
			CUDA_TEXTURE_DESC texDesc;
			CUDA_ARRAY3D_DESCRIPTOR_st arr3DDesc;
			CUDA_RESOURCE_DESC resDesc;
			CUDA_RESOURCE_VIEW_DESC viewDesc;
			std::memset(&texDesc, 0, sizeof(texDesc));
			std::memset(&resDesc, 0, sizeof(resDesc));
			std::memset(&arr3DDesc, 0, sizeof(arr3DDesc));
			std::memset(&viewDesc, 0, sizeof(viewDesc));
			arr3DDesc.Format = CUarray_format::CU_AD_FORMAT_FLOAT;
			arr3DDesc.NumChannels = 1;
			arr3DDesc.Height = dim1;
			arr3DDesc.Width = dim0;
			arr3DDesc.Depth = dim2;
			if (layeredImYZ)
				arr3DDesc.Flags = CUDA_ARRAY3D_LAYERED;
			status = cuArray3DCreate(&proj.intArrayCacheYZ[ii], &arr3DDesc);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to create integral array\n");
				return -1;
			}
			else if (DEBUG)
				mexPrint("Arrray creation completed\n");
			resDesc.resType = CUresourcetype::CU_RESOURCE_TYPE_ARRAY;
			resDesc.res.array.hArray = proj.intArrayCacheYZ[ii];
			texDesc.addressMode[0] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.addressMode[1] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.addressMode[2] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
			texDesc.filterMode = CUfilter_mode::CU_TR_FILTER_MODE_LINEAR;
			texDesc.flags = CU_TRSF_NORMALIZED_COORDINATES;
			viewDesc.height = dim1;
			viewDesc.width = dim0;
			viewDesc.depth = dim2;
			viewDesc.format = CUresourceViewFormat::CU_RES_VIEW_FORMAT_FLOAT_1X32;
			// The resource view is not used with the layered texture
			status = cuTexObjectCreate(&proj.intTexCacheYZ[ii], &resDesc, &texDesc, layeredImYZ ? nullptr : &viewDesc);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
				mexPrint("Integral image yz copy failed\n");
				return -1;
			}
			else if (DEBUG)
				mexPrint("Texture creation completed\n");
			proj.intImageLayeredYZ[ii] = layeredImYZ ? 1 : 0;
			proj.intImageCacheDimsYZ[ii * 3] = static_cast<size_t>(dim0);
			proj.intImageCacheDimsYZ[ii * 3 + 1] = static_cast<size_t>(dim1);
			proj.intImageCacheDimsYZ[ii * 3 + 2] = static_cast<size_t>(dim2);
		}
		proj.vec_opencl.d_image_os = proj.intTexCacheYZ[ii];
		CUDA_MEMCPY3D cpy3dYZ;
		std::memset(&cpy3dYZ, 0, sizeof(cpy3dYZ));
		cpy3dYZ.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
		cpy3dYZ.srcDevice = reinterpret_cast<CUdeviceptr>(transferAF(intIm));
		cpy3dYZ.srcPitch = dim0 * sizeof(float);
		cpy3dYZ.srcHeight = dim1;
		cpy3dYZ.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
		cpy3dYZ.dstArray = proj.intArrayCacheYZ[ii];
		cpy3dYZ.WidthInBytes = dim0 * sizeof(float);
		cpy3dYZ.Height = dim1;
		cpy3dYZ.Depth = dim2;
		status = cuMemcpy3DAsync(&cpy3dYZ, proj.CLCommandQueue[0]);
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Failed to copy integral array\n");
			return -1;
		}
		else if (DEBUG)
			mexPrint("Arrray copy completed\n");
#elif defined(OPENCL)
		region = { static_cast<cl_ulong>(dim0), static_cast<cl_ulong>(dim1), static_cast<cl_ulong>(dim2) };
		if (proj.d_intImageCacheYZ.size() <= static_cast<size_t>(ii)) {
			proj.d_intImageCacheYZ.resize(ii + 1);
			proj.intImageCacheDimsYZ.resize((ii + 1) * 3, 0);
		}
		if (proj.intImageLayeredYZ.size() <= static_cast<size_t>(ii))
			proj.intImageLayeredYZ.resize(ii + 1, 0);
		// 2D image arrays (one layer per slice) instead of 3D images
		const bool layeredImYZ = inputScalars.layeredFP5;
		if (proj.intImageCacheDimsYZ[ii * 3] != region[0] || proj.intImageCacheDimsYZ[ii * 3 + 1] != region[1] || proj.intImageCacheDimsYZ[ii * 3 + 2] != region[2] ||
			(proj.intImageLayeredYZ[ii] != 0) != layeredImYZ) {
			if (layeredImYZ) {
				// The image array is held as a generic image handle (the kernel argument is set from the cl::Image3D object)
				cl::Image2DArray layeredImage(proj.CLContext, CL_MEM_READ_ONLY, proj.format, region[2], region[0], region[1], 0, 0, NULL, &status);
				if (status == CL_SUCCESS)
					proj.d_intImageCacheYZ[ii] = cl::Image3D(layeredImage(), true);
			}
			else
				proj.d_intImageCacheYZ[ii] = cl::Image3D(proj.CLContext, CL_MEM_READ_ONLY, proj.format, region[0], region[1], region[2], 0, 0, NULL, &status);
			if (status != CL_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to create integral image\n");
				return -1;
			}
			proj.intImageLayeredYZ[ii] = layeredImYZ ? 1 : 0;
			proj.intImageCacheDimsYZ[ii * 3] = region[0];
			proj.intImageCacheDimsYZ[ii * 3 + 1] = region[1];
			proj.intImageCacheDimsYZ[ii * 3 + 2] = region[2];
		}
		proj.vec_opencl.d_image_os = proj.d_intImageCacheYZ[ii];
		status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*intIm.device<cl_mem>(), true), proj.vec_opencl.d_image_os, 0, proj.origin, region);
		if (status != 0) {
			getErrorString(status);
			mexPrint("Integral image yz copy failed\n");
			return -1;
		}
#elif defined(METAL)
		{
			auto source = transferAF(intIm);
			status = proj.makeImageTextureFromDevice(proj.vec_opencl.d_image_os, proj.imArray, source,
				static_cast<size_t>(dim0), static_cast<size_t>(dim1), static_cast<size_t>(dim2),
				BACKEND_TEXTURE_LINEAR, BACKEND_TEXTURE_NORMALIZED);
			if (status != 0) {
				mexPrint("Integral image yz copy failed\n");
				return -1;
			}
		}
#endif
		intIm.unlock();
	}
	else {
#if defined(CUDA) || defined(HIP)
		if (inputScalars.useBuffers) {
			if (inputScalars.use_psf)
				proj.vec_opencl.d_im = transferAF(vec.im_os_blurred[ii]);
			else
				proj.vec_opencl.d_im = transferAF(vec.im_os[timestep][ii]);
		}
		else {
			CUdeviceptr* im;
			if (inputScalars.use_psf)
				im = transferAF(vec.im_os_blurred[ii]);
			else
				im = transferAF(vec.im_os[timestep][ii]);
				if (ensureFPImageCache(inputScalars, proj, ii) != 0)
					return -1;
			if (DEBUG) {
				mexPrintBase("vec.im_os[timestep][ii].elements() = %u\n", vec.im_os[timestep][ii].elements());
				mexPrintBase("inputScalars.Nx[ii] * sizeof(float) = %u\n", inputScalars.Nx[ii] * sizeof(float));
				mexPrintBase("inputScalars.Ny[ii] = %u\n", inputScalars.Ny[ii]);
				mexPrintBase("inputScalars.Nz[ii] = %u\n", inputScalars.Nz[ii]);
				mexPrintBase("elements = %u\n", inputScalars.Nz[ii] * inputScalars.Nx[ii] * inputScalars.Ny[ii]);
				mexEval();
			}
			CUDA_MEMCPY3D cpy3d;
			std::memset(&cpy3d, 0, sizeof(cpy3d));
			cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
			cpy3d.srcDevice = reinterpret_cast<CUdeviceptr>(im);
			cpy3d.srcPitch = inputScalars.Nx[ii] * sizeof(float);
			cpy3d.srcHeight = inputScalars.Ny[ii];
			cpy3d.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
			cpy3d.dstArray = proj.FPArrayCache[ii];
			cpy3d.WidthInBytes = inputScalars.Nx[ii] * sizeof(float);
			cpy3d.Height = inputScalars.Ny[ii];
			cpy3d.Depth = inputScalars.Nz[ii];
			status = cuMemcpy3DAsync(&cpy3d, proj.CLCommandQueue[0]);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to copy image array\n");
				return -1;
			}
			if (inputScalars.use_psf)
				vec.im_os_blurred[ii].unlock();
			else
				vec.im_os[timestep][ii].unlock();
		}
#elif defined(OPENCL)
		if (inputScalars.useBuffers) {
			if (inputScalars.use_psf)
				proj.vec_opencl.d_im = cl::Buffer(*vec.im_os_blurred[ii].device<cl_mem>(), true);
			else
				proj.vec_opencl.d_im = cl::Buffer(*vec.im_os[timestep][ii].device<cl_mem>(), true);
		}
		else {
				if (ensureFPImageCache(inputScalars, proj, ii) != 0)
					return -1;
			cl_mem* im;
			if (inputScalars.use_psf)
				im = vec.im_os_blurred[ii].device<cl_mem>();
			else
				im = vec.im_os[timestep][ii].device<cl_mem>();
			cl::Buffer d_im_os = cl::Buffer(*im, true);
			status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(d_im_os, proj.vec_opencl.d_image_os, 0, proj.origin, region);
			// Mod: no finish needed, same in-order queue as ArrayFire
			if (inputScalars.use_psf)
				vec.im_os_blurred[ii].unlock();
			else
				vec.im_os[timestep][ii].unlock();
			delete im;
			if (status != 0) {
				getErrorString(status);
				mexPrint("Image copy failed\n");
				return -1;
			}
			else if (DEBUG)
				mexPrint("Input copy succeeded\n");
		}
#elif defined(METAL)
		if (inputScalars.use_psf)
			proj.vec_opencl.d_im = transferAF(vec.im_os_blurred[ii]);
		else
			proj.vec_opencl.d_im = transferAF(vec.im_os[timestep][ii]);
		proj.vec_opencl.d_image_os.reset(); // The texture wraps the current volume buffer and dimensions.
#else
		if (inputScalars.use_psf)
			proj.vec_opencl.d_im_os = vec.im_os_blurred[ii].device<float>();
		else
			proj.vec_opencl.d_im_os = vec.im_os[timestep][ii].device<float>();
#endif
	}
	return 0;
}

// Helper function to transfer AF arrays into device vectors, call the actual forward projection function and move memory management back to AF
// If hostIm is not null (CUDA/HIP/OpenCL only, the caller guarantees no PSF), the image is uploaded from host memory directly to the cached image and im_os is not used
inline int forwardProjectionAFOpenCL(AF_im_vectors& vec, scalarStruct& inputScalars, Weighting& w_vec, af::array& outputFP, uint32_t osa_iter, uint32_t timestep,
	const std::vector<int64_t>& length, const af::array& g, uint64_t m_size, ProjectorClass& proj, const int ii = 0, const int64_t* pituus = nullptr,
	const float* hostIm = nullptr) {
	int status = 0;
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
	const bool directHost = hostIm != nullptr;
#else
	const bool directHost = false;
#endif
	if (inputScalars.use_psf) {
		const int nRekos = vec.im_os[timestep][ii].elements() / (inputScalars.im_dim[ii]);
		vec.im_os_blurred[ii] = computeConvolution(vec.im_os[timestep][ii], g, inputScalars, w_vec, nRekos, ii);
	}
	if (DEBUG) {
		mexPrintBase("outputFP.dims(0) = %d\n", outputFP.dims(0));
		mexPrintBase("outputFP.dims(1) = %d\n", outputFP.dims(1));
		mexEval();
	}
	proj.d_output = transferAF(outputFP);
#if defined(CUDA) || defined(HIP)
	// Forward projection of the main volume in z-slabs (nSlabFP, regular path without priors). Only the whole image of volume 0 is divided: the
	// slabs of a larger image than the volume (e.g. the neighboring slices of largeDim) or the direct host upload are not used here
	if (inputScalars.nSlabFP > 1U && ii == 0 && !directHost &&
		static_cast<size_t>(vec.im_os[timestep][0].elements()) == static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]) * static_cast<size_t>(inputScalars.Nz[0])) {
		const uint32_t nSlab = inputScalars.nSlabFP;
		const size_t sliceN = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]);
		if (inputScalars.FPType == 4) {
			// Projector type 4: every slab is the subvolume of the largeDim layout (largeDimCreate in reconstructionAF) with one neighboring slice on
			// each side (largeDimFirstFP), so that the interpolation at the slab boundaries is the same as without slabs. The kernel clips the ray to
			// the slab itself (-DLARGEDIM), so every slab adds only its own part of the line integrals to the output
			CUdeviceptr* imS = transferAF(vec.im_os[timestep][0]);
			for (uint32_t cc = 0; cc < nSlab; cc++) {
				largeDimFirstFP(inputScalars, proj, static_cast<int>(cc));
				const size_t startEl = largeDimChunkStartFP(inputScalars, static_cast<int>(cc));
				status = uploadDeviceSlabToFPCache(reinterpret_cast<CUdeviceptr>(reinterpret_cast<char*>(imS) + startEl * sizeof(float)), inputScalars, proj, 0);
				if (status == 0)
					status = proj.forwardProjection(inputScalars, w_vec, osa_iter, timestep, length, m_size, 0);
				if (status != 0)
					break;
			}
			largeDimLast(inputScalars, proj);
			vec.im_os[timestep][0].unlock();
			outputFP.unlock();
			return status;
		}
		else if (inputScalars.FPType == 5) {
			// Projector type 5: every slab is projected as an image of its own, with its own integral images. The geometry of the volume (number of
			// slices, start of the volume in z and the z scale of the footprints) is temporarily set to that of the slab. The kernel (-DSLABFP5)
			// skips the rays and slices whose footprints are outside of the slab, and the contributions of the slabs add up in the output
			const af::array fullIm = vec.im_os[timestep][0];
			const uint32_t NzFull = inputScalars.Nz[0];
			const int64_t imDimFull = inputScalars.im_dim[0];
			const float bzFull = VEC_Z(proj.b[0]);
			const auto dNzFull = VEC_Z(proj.d_N[0]);
			const float scaleZFull = VEC_Z(inputScalars.d_Scale[0]);
			// Same formula as in the frontend (dScaleZ = 1 / (dz * (Nz + 1))) for the number of slices of the slab
			const double dzD = static_cast<double>(inputScalars.dz[0]);
			const uint32_t baseNz = NzFull / nSlab;
			const uint32_t remNz = NzFull % nSlab;
			// True if the integral image texture exists with other dimensions than (d0, d1, d2), i.e. it is re-created for this slab
			const auto intCacheResized = [](const std::vector<size_t>& dims, const size_t d0, const size_t d1, const size_t d2) {
				return !dims.empty() && dims[2] != 0 && (dims[0] != d0 || dims[1] != d1 || dims[2] != d2);
			};
			uint32_t z0 = 0U;
			for (uint32_t cc = 0; cc < nSlab && status == 0; cc++) {
				const uint32_t nz = baseNz + (cc < remNz ? 1U : 0U);
				inputScalars.Nz[0] = nz;
				inputScalars.im_dim[0] = static_cast<int64_t>(sliceN) * static_cast<int64_t>(nz);
				VEC_Z(proj.d_N[0]) = nz;
				VEC_Z(proj.b[0]) = bzFull + static_cast<float>(z0) * inputScalars.dz[0];
				VEC_Z(inputScalars.d_Scale[0]) = static_cast<float>(1.0 / (dzD * static_cast<double>(nz + 1U)));
				vec.im_os[timestep][0] = fullIm(af::seq(static_cast<double>(static_cast<size_t>(z0) * sliceN), static_cast<double>(static_cast<size_t>(z0 + nz) * sliceN - 1)));
				// The integral image textures are re-created when the slab size changes, make sure no earlier kernel still uses them
				if (intCacheResized(proj.intImageCacheDimsXY, static_cast<size_t>(inputScalars.Ny[0] + 1U), static_cast<size_t>(nz + 1U), static_cast<size_t>(inputScalars.Nx[0])) ||
					intCacheResized(proj.intImageCacheDimsYZ, static_cast<size_t>(inputScalars.Nx[0] + 1U), static_cast<size_t>(nz + 1U), static_cast<size_t>(inputScalars.Ny[0]))) {
					af::sync();
					getErrorString(cuCtxSynchronize());
				}
				status = updateInputs(vec, inputScalars, proj, 0, timestep);
				if (status == 0)
					status = proj.forwardProjection(inputScalars, w_vec, osa_iter, timestep, length, m_size, 0);
				z0 += nz;
			}
			vec.im_os[timestep][0] = fullIm;
			inputScalars.Nz[0] = NzFull;
			inputScalars.im_dim[0] = imDimFull;
			VEC_Z(proj.d_N[0]) = dNzFull;
			VEC_Z(proj.b[0]) = bzFull;
			VEC_Z(inputScalars.d_Scale[0]) = scaleZFull;
			outputFP.unlock();
			return status;
		}
	}
#endif
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
	if (directHost)
		status = uploadHostToFPCache(hostIm, inputScalars, proj, ii);
	else
		status = updateInputs(vec, inputScalars, proj, ii, timestep);
#else
	status = updateInputs(vec, inputScalars, proj, ii, timestep);
#endif
	if (status != 0) {
		return -1;
	}
	proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
#ifndef CPU
	if (inputScalars.meanFP && inputScalars.FPType == 5)
		proj.d_meanFP = transferAF(vec.meanFP);
	status = proj.forwardProjection(inputScalars, w_vec, osa_iter, timestep, length, m_size, ii);
	if (inputScalars.useBuffers && !directHost) {
		if (inputScalars.use_psf)
			vec.im_os_blurred[ii].unlock();
		else
			vec.im_os[timestep][ii].unlock();
	}
#else
	// The CPU projector reads the image and writes the output through raw host pointers outside the ArrayFire queue
	af::sync();
	status = proj.forwardProjection(inputScalars, w_vec, osa_iter, timestep, length, pituus, ii);
	if (inputScalars.use_psf)
		vec.im_os_blurred[ii].unlock();
	else
		vec.im_os[timestep][ii].unlock();
#endif
	outputFP.unlock();
	if (inputScalars.meanFP && inputScalars.FPType == 5)
		vec.meanFP.unlock();
	proj.memSize -= (sizeof(float) * inputScalars.im_dim[ii]);
	return status;
}

#if defined(OPENCL)
// largeDim: (re)create the prior image only when the chunk depth changes, releasing the old image first
inline int ensureLargeDimPriorImage(ProjectorClass& proj, const size_t depth) {
	int status = CL_SUCCESS;
	if (proj.inputIDepth != depth) {
		proj.d_inputI = cl::Image3D();
		proj.inputIDepth = 0;
		proj.d_inputI = cl::Image3D(proj.CLContext, CL_MEM_READ_ONLY, proj.format, proj.region[0], proj.region[1], depth, 0, 0, NULL, &status);
		if (status == CL_SUCCESS)
			proj.inputIDepth = depth;
	}
	return status;
}
#endif

// Same as above, but for backprojection
inline int backwardProjectionAFOpenCL(AF_im_vectors& vec, scalarStruct& inputScalars, Weighting& w_vec, const RecMethods& MethodList, af::array& outputFP, uint32_t osa_iter, uint32_t timestep,
	std::vector<int64_t>& length, uint64_t m_size, af::array& meanBP, const af::array& g, ProjectorClass& proj, const bool compSens = false, const int ii = 0,
	const int64_t* pituus = nullptr, const bool FDK = false, const int queueIdx = 0, const bool finalize = true, const bool newInput = true, const int lDimChunk = -1) {
	int status = 0;
	outputFP.eval();
	// The fastPDHG directly updates the image estimate, so it needs the estimate itself, (possibly) the PDHG auxiliary image
	// and, when applicable, the sensitivity image of the preconditioner and the NLM patch weights
    // When fastPDHG is used, it writes the new estimate directly into im_os, so the usual RHS (backprojection output)
	// initialization is skipped
#ifndef CPU
	const bool fastStep = inputScalars.fastPDHG && proj.fastStep != 0;
	const bool fastPrecond = w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1];
#else
	// fastPDHG is not supported by the CPU implementation
	const bool fastStep = false;
#endif
	if (!FDK && !fastStep)
		initializeRHS(vec, inputScalars, timestep, ii);
	proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
	if (DEBUG) {
		mexPrintBase("ii = %u\n", ii);
		mexPrintBase("vec.rhs_os[timestep][ii].dims(0) = %u\n", vec.rhs_os[timestep][ii].dims(0));
		mexPrintBase("inputScalars.nRekos2 = %u\n", inputScalars.nRekos2);
		mexPrintBase("inputScalars.nRekos = %u\n", inputScalars.nRekos);
		mexPrintBase("outputFP = %f\n", af::sum<float>(outputFP));
		mexPrintBase("min(outputFP) = %f\n", af::min<float>(outputFP));
		mexPrintBase("max(outputFP) = %f\n", af::max<float>(outputFP));
		mexEval();
	}
	proj.d_output = transferAF(outputFP);
	if (DEBUG) {
		mexPrint("Transferring backprojection output\n");
	}
	if (fastStep)
		status = transferRHS(vec.im_os[timestep][ii], proj);
	else
		status = transferRHS(vec.rhs_os[timestep][ii], proj);
	if (status != 0) {
		return -1;
	}
	if (DEBUG)
		mexPrint("Backprojection output transfered\n");
#ifndef CPU
	// Only transfer if NLM is used. The patch weights are a single shared array (not per volume) and only the
	// main volume is regularized, so lock them once, for ii == 0. Locking them again for every volume would
	// leave several locks to be released by the single unlock below (concurrent multi-volume case).
	if (ii == 0 && inputScalars.fastPDHG && proj.fastNLMUsed && MethodList.NLM)
		proj.d_gaussianNLM = transferAF(w_vec.gaussianNLM);
	if (fastStep) {
		// There is no uCP (PDHG backprojection accumulator) for the Poisson algorithms (PKMA/MBSREM/BSREM)
		if (proj.fastAlg == 0)
			proj.d_U = transferAF(vec.uCP[timestep][ii]);
		// Primal step-size is per volume
		if (proj.fastAlg == 0)
			proj.fastTau = w_vec.tauCP[timestep][ii];
		// Preconditioner vector (sensitivity image)
		if (fastPrecond)
			proj.d_precond = transferAF(w_vec.D[DIndex(inputScalars, timestep)][ii]);
		// Stored prior gradient (regEveryIter > 1), only for the regularized main volume. It persists over the subiterations
		// and each timestep has its own one
		if (ii == 0 && proj.fastRegReuseUsed) {
			if (vec.priorGradStore.size() <= timestep)
				vec.priorGradStore.resize(std::max(static_cast<size_t>(inputScalars.Nt), static_cast<size_t>(timestep) + 1));
			if (vec.priorGradStore[timestep].elements() != static_cast<dim_t>(inputScalars.im_dim[0]))
				vec.priorGradStore[timestep] = af::constant(0.f, inputScalars.im_dim[0]);
			proj.d_priorGradStore = transferAF(vec.priorGradStore[timestep]);
		}
		// Include the subvolume information of largeDim
		if (inputScalars.largeDim && lDimChunk >= 0) {
			proj.fastImOffset = static_cast<int64_t>(inputScalars.lDimStruct.startPr[lDimChunk]);
			proj.fastPriorZOffset = static_cast<int>(inputScalars.lDimStruct.startPr[lDimChunk] / (inputScalars.Nx[0] * inputScalars.Ny[0]));
		}
		else {
			proj.fastImOffset = 0;
			proj.fastPriorZOffset = 0;
		}
		// Priors supported by fastPDHG require a copy of the current estimate as an image/texture
		// When using FPType == 5, the same image cannot be used as BDD uses integral images
		// In such cases, the image needs to be copied beforehand
		// This also applies to largeDim cases where the estimate is computed with subvolumes/chunks
		// Only the main volume is regularized, so the estimate image is created once, for ii == 0
		if (ii == 0 && proj.fastNLMUsed && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
#if defined(CUDA) || defined(HIP)
			uint32_t Nz = inputScalars.Nz[0];
			if (inputScalars.largeDim && lDimChunk >= 0)
				Nz = inputScalars.lDimStruct.NzPr[lDimChunk];
			if (proj.transferTex(inputScalars, proj.vec_opencl.d_rhs_os[0], false, Nz) != 0)
				return -1;
#elif defined(OPENCL)
			const size_t origRegionZ = proj.region[2];
			if (inputScalars.largeDim && lDimChunk >= 0) {
				proj.region[2] = inputScalars.lDimStruct.NzPr[lDimChunk];
				status = ensureLargeDimPriorImage(proj, proj.region[2]);
				OCL_CHECK(status, "Failed to create prior image\n", -1);
			}
			status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(proj.vec_opencl.d_rhs_os[0], proj.d_inputI, 0, proj.origin, proj.region);
			if (status != CL_SUCCESS) {
				getErrorString(status);
				mexPrint("Failed to copy the estimate into the prior image\n");
				return -1;
			}
			if (inputScalars.largeDim && lDimChunk >= 0)
				proj.region[2] = origRegionZ;
#endif
		}
	}
	if (inputScalars.meanBP && inputScalars.BPType == 5)
		proj.d_meanBP = transferAF(meanBP);
#if defined(CUDA) || defined(HIP)
	status = proj.backwardProjection(inputScalars, w_vec, osa_iter, timestep, length, m_size, MethodList, compSens, ii, 0, queueIdx, newInput);
#elif defined(OPENCL) || defined(METAL)
	status = proj.backwardProjection(inputScalars, w_vec, osa_iter, timestep, length, m_size, MethodList, compSens, ii, 0, -1, queueIdx, newInput);
#endif
	// Only unlock after all the queues/streams have finalized
	if (fastStep && finalize) {
		if (proj.fastAlg == 0)
			vec.uCP[timestep][ii].unlock();
		vec.im_os[timestep][ii].unlock();
		if (fastPrecond)
			w_vec.D[DIndex(inputScalars, timestep)][ii].unlock();
		if (ii == 0 && proj.fastRegReuseUsed)
			vec.priorGradStore[timestep].unlock();
#if defined(CUDA) || defined(HIP)
		// Destroy the texture if it's created above (only ever created for ii == 0)
		// TODO: Persistent image/texture for fastPDHG?
		if (ii == 0 && proj.fastNLMUsed && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			CUresult statusTex = cuTexObjectDestroy(proj.d_inputI);
			if (statusTex != CUDA_SUCCESS)
				getErrorString(statusTex);
			statusTex = cuArrayDestroy(proj.imArray);
			if (statusTex != CUDA_SUCCESS)
				getErrorString(statusTex);
		}
#endif
	}
	if (ii == 0 && finalize && inputScalars.fastPDHG && proj.fastNLMUsed && MethodList.NLM)
		w_vec.gaussianNLM.unlock();
#else
	// The CPU projector reads the image and writes the output through raw host pointers outside the ArrayFire queue
	af::sync();
	 status = proj.backwardProjection(inputScalars, w_vec, osa_iter, timestep, length, pituus, compSens, ii);
#endif
	if (!finalize)
		return status;
	if (!fastStep)
		vec.rhs_os[timestep][ii].unlock();
	outputFP.unlock();
	if (inputScalars.meanBP && inputScalars.BPType == 5)
		meanBP.unlock();
	if (status != 0) {
		return -1;
	}
	if (!fastStep) {
#if defined(OPENCL) || defined(METAL)
		if (inputScalars.atomic_64bit)
			vec.rhs_os[timestep][ii] = vec.rhs_os[timestep][ii].as(f32) / TH;
		else if (inputScalars.atomic_32bit)
			vec.rhs_os[timestep][ii] = vec.rhs_os[timestep][ii].as(f32) / TH32;
#endif
		if (inputScalars.use_psf) {
			const int nRekos = vec.rhs_os[timestep][ii].elements() / (inputScalars.im_dim[ii]);
			vec.rhs_os[timestep][ii] = computeConvolution(vec.rhs_os[timestep][ii], g, inputScalars, w_vec, nRekos, ii);
		}
		vec.rhs_os[timestep][ii].eval();
	}
	outputFP.eval();
	return status;
}

// Required as a separate step in the multi-queue/stream case as the unlocks need to be done after everything is done
inline int finalizeBackwardProjectionAF(AF_im_vectors& vec, const scalarStruct& inputScalars, const Weighting& w_vec, const RecMethods& MethodList, af::array& outputFP, af::array& meanBP,
	const af::array& g, ProjectorClass& proj, const uint32_t timestep, const int ii = 0) {
#ifndef CPU
	const bool fastStep = inputScalars.fastPDHG && proj.fastStep != 0;
#else
	// No CPU support
	const bool fastStep = false;
#endif
#ifndef CPU
	// The finalization is done only once all queues/streams have finished when using multi-resolution
	if (fastStep) {
		if (proj.fastAlg == 0)
			vec.uCP[timestep][ii].unlock();
		vec.im_os[timestep][ii].unlock();
		if (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1])
			w_vec.D[DIndex(inputScalars, timestep)][ii].unlock();
		if (ii == 0 && proj.fastRegReuseUsed)
			vec.priorGradStore[timestep].unlock();
#if defined(CUDA) || defined(HIP)
		// The estimate texture is only created for the main volume, so destroy it once
		if (ii == 0 && proj.fastNLMUsed && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			// The side-stream backprojections that sample this texture may still be in flight; after joinSideQueues the main stream waits for them
			getErrorString(cuStreamSynchronize(proj.CLCommandQueue[0]));
			CUresult statusTex = cuTexObjectDestroy(proj.d_inputI);
			if (statusTex != CUDA_SUCCESS)
				getErrorString(statusTex);
			statusTex = cuArrayDestroy(proj.imArray);
			if (statusTex != CUDA_SUCCESS)
				getErrorString(statusTex);
		}
#endif
	}
	// Gated exactly like the transfer in backwardProjectionAFOpenCL: the patch weights are a shared array,
	// locked once for the main volume and NOT tied to fastStep, so release them under the same condition.
	if (ii == 0 && inputScalars.fastPDHG && proj.fastNLMUsed && MethodList.NLM)
		w_vec.gaussianNLM.unlock();
#endif
	// fastPDHG binds im_os as the backprojection output, so rhs_os was never locked
	if (!fastStep)
		vec.rhs_os[timestep][ii].unlock();
	outputFP.unlock();
	if (inputScalars.meanBP && inputScalars.BPType == 5)
		meanBP.unlock();
	if (!fastStep) {
#if defined(OPENCL) || defined(METAL)
		if (inputScalars.atomic_64bit)
			vec.rhs_os[timestep][ii] = vec.rhs_os[timestep][ii].as(f32) / TH;
		else if (inputScalars.atomic_32bit)
			vec.rhs_os[timestep][ii] = vec.rhs_os[timestep][ii].as(f32) / TH32;
#endif
		if (inputScalars.use_psf) {
			const int nRekos = vec.rhs_os[timestep][ii].elements() / (inputScalars.im_dim[ii]);
			vec.rhs_os[timestep][ii] = computeConvolution(vec.rhs_os[timestep][ii], g, inputScalars, w_vec, nRekos, ii);
		}
		vec.rhs_os[timestep][ii].eval();
	}
	return 0;
}

// Metal does not yet expose the auxiliary projector-side prior kernels
// other than PDHG. Keep their API available so the common reconstruction
// driver reports an unsupported selection cleanly.
#ifdef METAL
inline int MRPAF(af::array&, af::array&, const scalarStruct&, ProjectorClass&, const uint32_t, const uint32_t, const uint32_t) { return -1; }
inline int NLMAF(af::array&, const af::array&, const scalarStruct&, Weighting&, ProjectorClass&, const float, const int = 0) { return -1; }
inline int RDPAF(af::array&, const af::array&, const scalarStruct&, const float, ProjectorClass&, const float, const af::array&, const Weighting&,
	const bool = false, const bool = false, const int = 0) { return -1; }
inline int GGMRFAF(af::array&, const af::array&, const scalarStruct&, const float, const float, const float, const float, ProjectorClass&,
	const float, const Weighting&, const int = 0) { return -1; }
inline int TVAF(af::array&, const af::array&, const scalarStruct&, const float, const TVdata&, ProjectorClass&, const float, const Weighting&, const int = 0) { return -1; }
inline int hyperAF(af::array&, const af::array&, const scalarStruct&, const float, ProjectorClass&, const float, const Weighting&, const int = 0) { return -1; }
inline int proxTVDivAF(const std::vector<af::array>&, af::array&, const scalarStruct&, ProjectorClass&, const uint32_t) { return -1; }
inline int proxTVGradAF(const af::array&, std::vector<af::array>&, const scalarStruct&, const float, const float, const std::vector<af::array>&, ProjectorClass&) { return -1; }
inline int proxTGVSymmDerivAF(const std::vector<af::array>&, std::vector<af::array>&, const scalarStruct&, const float, const float, ProjectorClass&) { return -1; }
inline int proxTGVDivAF(const std::vector<af::array>&, std::vector<af::array>&, std::vector<af::array>&, const scalarStruct&,
	const float, const float, ProjectorClass&) { return -1; }
inline int poissonUpdateAF(af::array&, const af::array&, const scalarStruct&, const float, const float, const float, ProjectorClass&, const int = 0) { return -1; }
#else

// Computes custom median root prior, OpenCL, CUDA or CPU
inline int MRPAF(af::array& padd, af::array& grad, const scalarStruct& inputScalars, ProjectorClass& proj, const uint32_t medx, const uint32_t medy, const uint32_t medz) {

	int status = 0;
	if (DEBUG) {
		mexPrintBase("padd = %f\n", af::sum<float>(padd));
	}
	proj.d_W = transferAF(grad);
	proj.d_inputB = transferAF(padd);
#ifndef CPU
	uint64_t global_size[3] = { static_cast<uint64_t>(padd.dims(0)), static_cast<uint64_t>(padd.dims(1)), static_cast<uint64_t>(padd.dims(2)) };
	status = proj.computeMRP(inputScalars, global_size);
	grad.unlock();
	padd.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.computeMRP(inputScalars, medx, medy, medz);
	grad.unlock();
	padd.unlock();
#endif
	return status;
}

// NLM
inline int NLMAF(af::array& grad, const af::array& im, const scalarStruct& inputScalars, Weighting& w_vec, ProjectorClass& proj, const float beta, const int kk = 0) {

	int status = 0;
#ifdef CPU
	// Accumulate the NLM gradient to the backprojection
	const af::array dUorig = grad.copy();
	// GPU NLM clamps the reads to the volume edge, the padding reproduces that. The padding is also applied in z for 2D images, since the
	// CPU kernel assumes the padded size Nz + 2 * (Ndz + Nlz) in z
	const dim_t padX = static_cast<dim_t>(w_vec.Ndx + w_vec.Nlx);
	const dim_t padY = static_cast<dim_t>(w_vec.Ndy + w_vec.Nly);
	const dim_t padZ = static_cast<dim_t>(w_vec.Ndz + w_vec.Nlz);
	const af::dim4 padDims(padX, padY, padZ, 0);
	const af::array imApu = af::pad(af::moddims(im, inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0]), padDims, padDims, AF_PAD_CLAMP_TO_EDGE);
	// The padded gradient buffer is only the output of the kernel (written for the interior voxels)
	grad = af::constant(0.f, imApu.dims(0), imApu.dims(1), imApu.dims(2));
#endif
	proj.d_W = transferAF(grad);
	proj.d_gaussianNLM = transferAF(w_vec.gaussianNLM);
#ifndef CPU
	if (!inputScalars.useImages) {
		proj.d_inputB = transferAF(im);
	}
	// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
	// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
	else if (inputScalars.FPType == 5 || inputScalars.largeDim) {
#if defined(CUDA) || defined(HIP)
		uint32_t Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		CUdeviceptr* input = transferAF(im);
		status = proj.transferTex(inputScalars, input, false, Nz);
#else
		if (inputScalars.largeDim) {
			proj.region[2] = inputScalars.lDimStruct.NzPr[kk];
			status = ensureLargeDimPriorImage(proj, proj.region[2]);
			OCL_CHECK(status, "Failed to create prior image\n", -1);
			if (DEBUG) {
				mexPrintBase("inputScalars.lDimStruct.NzPr[kk] = %u\n", inputScalars.lDimStruct.NzPr[kk]);
				mexPrintBase("inputScalars.lDimStruct.Nz[kk] = %u\n", inputScalars.lDimStruct.Nz[kk]);
				mexPrintBase("proj.region[2] = %u\n", proj.region[2]);
				mexPrintBase("im.elements() = %u\n", im.elements());
				mexPrintBase("grad.elements() = %u\n", grad.elements());
				mexEval();
			}
		}
		status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
		if (status != 0) {
			getErrorString(status);
			im.unlock();
			grad.unlock();
			w_vec.gaussianNLM.unlock();
			mexPrint("Failed to copy NLM image\n");
			return -1;
		}
		if (inputScalars.largeDim)
			proj.region[2] = inputScalars.Nz[0];
#endif
	}
	else {
		status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
		if (status != 0) {
			grad.unlock();
			w_vec.gaussianNLM.unlock();
			return -1;
		}
	}
	status = proj.computeNLM(inputScalars, w_vec, beta, kk);
	grad.unlock();
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.largeDim)
		im.unlock();
	w_vec.gaussianNLM.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.d_inputB = transferAF(imApu);
	status = proj.computeNLM(inputScalars, w_vec, beta);
	grad.unlock();
	imApu.unlock();
	w_vec.gaussianNLM.unlock();
	grad = grad(af::seq(w_vec.Ndx + w_vec.Nlx, inputScalars.Nx[0] + w_vec.Ndx + w_vec.Nlx - 1), af::seq(w_vec.Ndy + w_vec.Nly, inputScalars.Ny[0] + w_vec.Ndy + w_vec.Nly - 1), af::seq(w_vec.Ndz + w_vec.Nlz, inputScalars.Nz[0] + w_vec.Ndz + w_vec.Nlz - 1));
	grad = af::flat(grad);
	grad *= beta;
	grad += dUorig;
	grad.eval();
#endif
#ifdef OPENCL
	if (inputScalars.largeDim)
		proj.region[2] = inputScalars.Nz[0];
#endif
	return status;
}

// RDP
inline int RDPAF(af::array& grad, const af::array& im, const scalarStruct& inputScalars, const float gamma, ProjectorClass& proj, const float beta, const af::array& RDPref, const Weighting& w_vec,
	const bool RDPLargeNeighbor = false, const bool useRDPRef = false, const int kk = 0) {
	im.eval();
	int status = 0;
	proj.d_W = transferAF(grad);
#ifndef CPU
	// True when RDPref was locked (device pointer requested) and must be unlocked
	bool refLocked = false;
	if (inputScalars.useImages) {
#if defined(CUDA) || defined(HIP)
		// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
		// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
		if (inputScalars.FPType == 5 || inputScalars.largeDim) {
			uint32_t Nz = inputScalars.Nz[0];
			if (inputScalars.largeDim)
				Nz = inputScalars.lDimStruct.NzPr[kk];
			CUdeviceptr* input = transferAF(im);
			status = proj.transferTex(inputScalars, input, false, Nz);
		}
		else {
			status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
			if (status != 0) {
				grad.unlock();
				return -1;
			}
		}
		// With fastPDHG the reference texture was already uploaded once (RDPRefPersistent)
		if (RDPLargeNeighbor && useRDPRef && !proj.RDPRefPersistent) {
			refLocked = true;
			CUdeviceptr* inputRef = transferAF(RDPref);
			// The reference image is a full volume (it was created with depth 1 before, so every slice read the reference's first
			// slice) and has its own array so it does not overwrite imArray of the FPType 5 copy
			status = proj.transferTex(inputScalars, inputRef, true, inputScalars.Nz[0]);
			if (status != 0) {
				if (inputScalars.FPType == 5 || inputScalars.largeDim)
					im.unlock();
				grad.unlock();
				RDPref.unlock();
				mexPrint("Failed to copy the RDP reference image\n");
				return -1;
			}
		}
#else
		// The largeDim subvolume must match the predetermined (padded) size
		if (inputScalars.largeDim)
			proj.region[2] = inputScalars.lDimStruct.NzPr[kk];
		// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
		// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
		if (inputScalars.FPType == 5 || inputScalars.largeDim) {
			if (inputScalars.largeDim) {
				status = ensureLargeDimPriorImage(proj, proj.region[2]);
				OCL_CHECK(status, "Failed to create prior image\n", -1);
			}
			status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
			if (status != 0) {
				getErrorString(status);
				im.unlock();
				grad.unlock();
				mexPrint("Failed to copy RDP image\n");
				return -1;
			}
		}
		else {
			status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
			if (status != 0) {
				grad.unlock();
				return -1;
			}
		}
		if (RDPLargeNeighbor && useRDPRef) {
			refLocked = true;
			status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*RDPref.device<cl_mem>(), true), proj.d_RDPrefI, 0, proj.origin, proj.region);
			if (status != 0) {
				getErrorString(status);
				if (inputScalars.FPType == 5 || inputScalars.largeDim)
					im.unlock();
				grad.unlock();
				RDPref.unlock();
				mexPrint("Failed to copy RDP image\n");
				return -1;
			}
		}
#endif
	}
	else {
		proj.d_inputB = transferAF(im);
		if (RDPLargeNeighbor && useRDPRef) {
			refLocked = true;
			proj.d_RDPref = transferAF(RDPref);
		}
	}
	if (DEBUG) {
		mexPrintBase("im.elements() = %u\n", im.elements());
		mexPrintBase("sum(isnan(im)) = %f\n", af::sum<float>(isNaN(im)));
		mexEval();
	}
	status = proj.computeRDP(inputScalars, gamma, w_vec, beta, kk, RDPLargeNeighbor, useRDPRef);
	grad.unlock();
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.largeDim)
		im.unlock();
	if (refLocked)
		RDPref.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.d_inputB = transferAF(im);
	status = proj.computeRDP(inputScalars, gamma, beta, RDPLargeNeighbor, useRDPRef);
	grad.unlock();
	im.unlock();
#endif
#ifdef OPENCL
	if (inputScalars.largeDim)
		proj.region[2] = inputScalars.Nz[0];
#endif
	return status;
}

// GGMRF
inline int GGMRFAF(af::array& grad, const af::array& im, const scalarStruct& inputScalars, const float p, const float q, const float c, const float pqc, ProjectorClass& proj,
	const float beta, const Weighting& w_vec, const int kk = 0) {
	im.eval();
	int status = 0;
	proj.d_W = transferAF(grad);
#ifndef CPU
	if (!inputScalars.useImages) {
		proj.d_inputB = transferAF(im);
	}
	// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
	// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
	else if (inputScalars.FPType == 5 || inputScalars.largeDim) {
#if defined(CUDA) || defined(HIP)
		uint32_t Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		CUdeviceptr* input = transferAF(im);
		status = proj.transferTex(inputScalars, input, false, Nz);
#else
		if (inputScalars.largeDim) {
			proj.region[2] = inputScalars.lDimStruct.NzPr[kk];
			status = ensureLargeDimPriorImage(proj, proj.region[2]);
			OCL_CHECK(status, "Failed to create prior image\n", -1);
		}
		status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
		if (status != 0) {
			getErrorString(status);
			im.unlock();
			grad.unlock();
			mexPrint("Failed to copy GGMRF image\n");
			return -1;
		}
#endif
	}
	else {
		status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
		if (status != 0) {
			grad.unlock();
			return -1;
		}
	}
	if (DEBUG) {
		mexPrintBase("im.elements() = %u\n", im.elements());
		mexPrintBase("sum(isnan(im)) = %f\n", af::sum<float>(isNaN(im)));
		mexEval();
	}
	status = proj.computeGGMRF(inputScalars, p, q, c, pqc, w_vec, beta, kk);
	grad.unlock();
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.largeDim)
		im.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.d_inputB = transferAF(im);
	status = proj.computeGGMRF(inputScalars, p, q, c, pqc, beta);
	grad.unlock();
	im.unlock();
#endif
#ifdef OPENCL
	if (inputScalars.largeDim)
		proj.region[2] = inputScalars.Nz[0];
#endif
	return status;
}

// TV
inline int TVAF(af::array& grad, const af::array& im, const scalarStruct& inputScalars, const float sigma, const TVdata& data, ProjectorClass& proj, const float beta, const Weighting& w_vec, const int kk = 0) {
	im.eval();
	int status = 0;
	int type = 0;
	proj.d_W = transferAF(grad);
	if (data.TV_use_anatomical)
		proj.d_refIm = transferAF(data.refIm);
	float C = 0.f;
	if (data.TVtype == 5) {
		C = data.eta;
		type = 3;
	}
	else if (data.TVtype == 2) {
		C = data.T;
		type = 2;
	}
	else if ((data.TVtype == 1 && data.TV_use_anatomical))
		type = 1;
#ifndef CPU
	if (!inputScalars.useImages) {
		proj.d_inputB = transferAF(im);
	}
	// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
	// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
	else if (inputScalars.FPType == 5 || inputScalars.largeDim) {
#if defined(CUDA) || defined(HIP)
		uint32_t Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		CUdeviceptr* input = transferAF(im);
		status = proj.transferTex(inputScalars, input, false, Nz);
#else
		if (inputScalars.largeDim) {
			proj.region[2] = inputScalars.lDimStruct.NzPr[kk];
			status = ensureLargeDimPriorImage(proj, proj.region[2]);
			OCL_CHECK(status, "Failed to create prior image\n", -1);
		}
		status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
		if (status != 0) {
			getErrorString(status);
			im.unlock();
			grad.unlock();
			mexPrint("Failed to copy TV image\n");
			return -1;
		}
#endif
	}
	else {
		status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
		if (status != 0) {
			grad.unlock();
			if (data.TV_use_anatomical)
				data.refIm.unlock();
			return -1;
		}
	}
	if (DEBUG) {
		mexPrintBase("im.elements() = %u\n", im.elements());
		mexPrintBase("sum(isnan(im)) = %f\n", af::sum<float>(isNaN(im)));
		mexEval();
	}
	const float smooth = data.TVsmoothing;
	status = proj.TVGradient(inputScalars, sigma, smooth, w_vec, beta, kk, C, type);
	grad.unlock();
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.largeDim)
		im.unlock();
	if (data.TV_use_anatomical)
		data.refIm.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.d_inputB = transferAF(im);
	status = proj.TVGradient(inputScalars, data, sigma, data.TVsmoothing, beta, C, data.TVtype);
	grad.unlock();
	im.unlock();
	if (data.TV_use_anatomical)
		data.refIm.unlock();
#endif
#ifdef OPENCL
	if (inputScalars.largeDim)
		proj.region[2] = inputScalars.Nz[0];
#endif
	return status;
}

// Hyperbolic prior
inline int hyperAF(af::array& grad, const af::array& im, const scalarStruct& inputScalars, const float sigma, ProjectorClass& proj, const float beta, const Weighting& w_vec, const int kk = 0) {
	im.eval();
	int status = 0;
	int type = 0;
#ifndef CPU
	proj.d_W = transferAF(grad);
	if (!inputScalars.useImages) {
		proj.d_inputB = transferAF(im);
	}
	// FPType == 5 caches integral images, not the estimate, and largeDim caches the unpadded chunk, so the prior needs its
	// own (padded) copy. Otherwise the prior reads the forward projection image cache, refreshed here with the prior input
	else if (inputScalars.FPType == 5 || inputScalars.largeDim) {
#if defined(CUDA) || defined(HIP)
		uint32_t Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		CUdeviceptr* input = transferAF(im);
		status = proj.transferTex(inputScalars, input, false, Nz);
#else
		if (inputScalars.largeDim) {
			proj.region[2] = inputScalars.lDimStruct.NzPr[kk];
			status = ensureLargeDimPriorImage(proj, proj.region[2]);
			OCL_CHECK(status, "Failed to create prior image\n", -1);
		}
		status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
		if (status != 0) {
			getErrorString(status);
			im.unlock();
			grad.unlock();
			mexPrint("Failed to copy hyperbolic prior image\n");
			return -1;
		}
#endif
	}
	else {
		status = refreshPriorImageCache(im, inputScalars, proj, 0, true);
		if (status != 0) {
			grad.unlock();
			return -1;
		}
	}
	if (DEBUG) {
		mexPrintBase("im.elements() = %u\n", im.elements());
		mexPrintBase("sum(isnan(im)) = %f\n", af::sum<float>(isNaN(im)));
		mexEval();
	}
	status = proj.hyperGradient(inputScalars, sigma, w_vec, beta, kk);
	grad.unlock();
	if (!inputScalars.useImages || inputScalars.FPType == 5 || inputScalars.largeDim)
		im.unlock();
	if (status != 0) {
		return -1;
	}
#else
	proj.d_W = transferAF(grad);
	proj.d_inputB = transferAF(im);
	status = proj.hyperGradient(inputScalars, sigma, beta);
	grad.unlock();
	im.unlock();
#endif
#ifdef OPENCL
	if (inputScalars.largeDim)
		proj.region[2] = inputScalars.Nz[0];
#endif
	return status;
}


#ifndef CPU
// Proximal TV divergence
inline int proxTVDivAF(const std::vector<af::array>& grad, af::array& input, const scalarStruct& inputScalars, ProjectorClass& proj, const uint32_t timestep) {
	int status = 0;
	if (DEBUG) {
		mexPrintBase("input.dims(0) = %u\n", input.dims(0));
		mexPrintBase("grad[0].dims(0) = %u\n", grad[0].dims(0));
		mexPrintBase("grad[0].dims(1) = %u\n", grad[0].dims(1));
		mexPrintBase("grad[0].dims(2) = %u\n", grad[0].dims(2));
		mexEval();
	}
	proj.d_qX = transferAF(grad[0]);
	proj.d_qY = transferAF(grad[1]);
	proj.d_qZ = transferAF(grad[2]);
	proj.vec_opencl.d_rhs_os[0] = transferAF(input);
	status = proj.ProxTVDiv(inputScalars);
	grad[0].unlock();
	grad[1].unlock();
	grad[2].unlock();
	input.unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}

// Proximal TV gradient
inline int proxTVGradAF(const af::array& im, std::vector<af::array>& grad, const scalarStruct& inputScalars, const float sigma2, const float alpha, const std::vector<af::array>& v, ProjectorClass& proj) {
	int status = 0;
	if (DEBUG) {
		mexPrintBase("output.dims(0) = %u\n", grad[0].dims(0));
		mexPrintBase("im.dims(0) = %u\n", im.dims(0));
		mexPrintBase("im.dims(1) = %u\n", im.dims(1));
		mexPrintBase("im.dims(2) = %u\n", im.dims(2));
		mexEval();
	}
	const size_t vSize = v.size();
	proj.d_qX = transferAF(grad[0]);
	proj.d_qY = transferAF(grad[1]);
	proj.d_qZ = transferAF(grad[2]);
	proj.d_inputB = transferAF(im);
	if (v.size() > 0) {
		if (DEBUG) {
			mexPrintBase("v0.dims(0) = %u\n", v[0].dims(0));
			mexEval();
		}
		if (DEBUG) {
			mexPrintBase("v1.dims(0) = %u\n", v[1].dims(0));
			mexEval();
		}
		proj.d_vX = transferAF(v[0]);
		proj.d_vY = transferAF(v[1]);
		if (!inputScalars.TGV2D)
			proj.d_vZ = transferAF(v[2]);
	}
	status = proj.ProxTVGrad(inputScalars, sigma2, alpha, vSize);
	grad[0].unlock();
	grad[1].unlock();
	grad[2].unlock();
	im.unlock();
	if (v.size() > 0) {
		v[0].unlock();
		v[1].unlock();
		if (!inputScalars.TGV2D) {
			v[2].unlock();
		}
	}
	if (status != 0) {
		return -1;
	}
	return status;
}

// Proximal TGV symmetric derivative
inline int proxTGVSymmDerivAF(const std::vector<af::array>& v, std::vector<af::array>& q, const scalarStruct& inputScalars, const float sigma2, const float alpha, ProjectorClass& proj) {
	int status = 0;
	if (DEBUG) {
		mexPrintBase("input.dims(0) = %u\n", v[0].dims(0));
		if (!inputScalars.TGV2D)
			mexPrintBase("input2.dims(0) = %u\n", v[2].dims(0));
		mexPrintBase("im.dims(0) = %u\n", q[0].dims(0));
		mexPrintBase("im.dims(1) = %u\n", q[0].dims(1));
		mexPrintBase("im.dims(2) = %u\n", q[0].dims(2));
		mexPrintBase("q1.dims(0) = %u\n", q[1].dims(0));
		mexPrintBase("q2.dims(0) = %u\n", q[2].dims(0));
		if (!inputScalars.TGV2D) {
			mexPrintBase("q3.dims(0) = %u\n", q[3].dims(0));
			mexPrintBase("q5.dims(0) = %u\n", q[5].dims(0));
		}
		mexPrintBase("v.size() = %u\n", v.size());
		mexPrintBase("q.size() = %u\n", q.size());
		mexEval();
	}
	proj.d_rX = transferAF(q[0]);
	proj.d_rY = transferAF(q[1]);
	if (!inputScalars.TGV2D) {
		proj.d_rZ = transferAF(q[2]);
		proj.d_rXY = transferAF(q[3]);
		proj.d_rXZ = transferAF(q[4]);
		proj.d_rYZ = transferAF(q[5]);
	}
	else
		proj.d_rXY = transferAF(q[2]);
	proj.d_vX = transferAF(v[0]);
	proj.d_vY = transferAF(v[1]);
	if (!inputScalars.TGV2D)
		proj.d_vZ = transferAF(v[2]);
	status = proj.ProxTGVSymmDeriv(inputScalars, sigma2, alpha);
	v[0].unlock();
	v[1].unlock();
	if (!inputScalars.TGV2D)
		v[2].unlock();
	q[0].unlock();
	q[1].unlock();
	q[2].unlock();
	if (!inputScalars.TGV2D) {
		q[3].unlock();
		q[4].unlock();
		q[5].unlock();
	}
	if (status != 0) {
		return -1;
	}
	return status;
}

// Proximal TGV divergence
inline int proxTGVDivAF(const std::vector<af::array>& q, std::vector<af::array>& v, std::vector<af::array>& p, const scalarStruct& inputScalars,
	const float theta, const float tau, ProjectorClass& proj) {
	int status = 0;
	if (DEBUG) {
		mexPrintBase("v.dims(0) = %u\n", v[0].dims(0));
		mexPrintBase("q2.dims(0) = %u\n", q[0].dims(0));
		mexPrintBase("q2.dims(1) = %u\n", q[0].dims(1));
		mexPrintBase("q2.dims(2) = %u\n", q[0].dims(2));
		mexEval();
	}
	proj.d_rX = transferAF(q[0]);
	proj.d_rY = transferAF(q[1]);
	if (!inputScalars.TGV2D) {
		proj.d_rZ = transferAF(q[2]);
		proj.d_rXY = transferAF(q[3]);
		proj.d_rXZ = transferAF(q[4]);
		proj.d_rYZ = transferAF(q[5]);
	}
	else
		proj.d_rXY = transferAF(q[2]);
	proj.d_vX = transferAF(v[0]);
	proj.d_vY = transferAF(v[1]);
	if (!inputScalars.TGV2D)
		proj.d_vZ = transferAF(v[2]);
	proj.d_qX = transferAF(p[0]);
	proj.d_qY = transferAF(p[1]);
	proj.d_qZ = transferAF(p[2]);
	status = proj.ProxTGVDiv(inputScalars, theta, tau);
	v[0].unlock();
	v[1].unlock();
	if (!inputScalars.TGV2D)
		v[2].unlock();
	q[0].unlock();
	q[1].unlock();
	q[2].unlock();
	if (!inputScalars.TGV2D) {
		q[3].unlock();
		q[4].unlock();
		q[5].unlock();
	}
	p[0].unlock();
	p[1].unlock();
	p[2].unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}

// Poisson-estimate update kernel call for PKMA, MBSREM and BSREM
inline int poissonUpdateAF(af::array& im, const af::array& rhs, const scalarStruct& inputScalars, const float lambda, const float epps, const float alpha, ProjectorClass& proj, const int ii = 0) {
	int status = 0;
	proj.d_im = transferAF(im);
	proj.d_rhs = transferAF(rhs);
	status = proj.PoissonUpdate(inputScalars, lambda, epps, alpha, ii);
	rhs.unlock();
	im.unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}

#endif
#endif

#ifndef CPU
// Computes elementwise multiplication or division, depending on mult-variable
inline int elementWiseAF(const af::array& vector, af::array& input, const bool mult, ProjectorClass& proj, const bool D2 = false) {
	int status = 0;
	uint64_t gSize[3] = { static_cast<uint64_t>(input.dims(0)), static_cast<uint64_t>(input.dims(1)), static_cast<uint64_t>(input.dims(2)) };
	if (DEBUG) {
		mexPrintBase("vector.dims[0] = %u\n", vector.dims(0));
		mexPrintBase("vector.dims[1] = %u\n", vector.dims(1));
		mexPrintBase("vector.dims[2] = %u\n", vector.dims(2));
		mexPrintBase("input.dims[0] = %u\n", input.dims(0));
		mexPrintBase("input.dims[1] = %u\n", input.dims(1));
		mexPrintBase("input.dims[2] = %u\n", input.dims(2));
		mexEval();
	}
	proj.d_vector = transferAF(vector);
	proj.d_input = transferAF(input);
	status = proj.elementWiseComp(mult, gSize, D2);
	vector.unlock();
	input.unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}

// Same as above, but for PDHG
inline int PDHGUpdateAF(af::array& im, const af::array& rhs, const scalarStruct& inputScalars, AF_im_vectors& vec, const float epps, const float theta, const float tau, ProjectorClass& proj, const uint32_t timestep, const int ii = 0) {
	int status = 0;
	proj.d_im = transferAF(im);
	proj.d_rhs = transferAF(rhs);
	proj.d_U = transferAF(vec.uCP[timestep][ii]);
	status = proj.PDHGUpdate(inputScalars, epps, theta, tau, ii);
	rhs.unlock();
	im.unlock();
	vec.uCP[timestep][ii].unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}
#endif

#if !defined(CPU)
inline int rotateCustomAF(af::array& imrot, const af::array& im, const scalarStruct& inputScalars, ProjectorClass& proj, const float angle, const int ii = 0) {
	int status = 0;
	if (!inputScalars.useBuffers) {
#if defined(CUDA) || defined(HIP) || defined(METAL)
		AFDEVBUFF_t input = transferAF(im);
		status = proj.transferTex(inputScalars, input, false, inputScalars.Nz[0]);
#elif defined(OPENCL)
        status = proj.CLCommandQueue[0].enqueueCopyBufferToImage(cl::Buffer(*im.device<cl_mem>(), true), proj.d_inputI, 0, proj.origin, proj.region);
        if (status != 0) {
			getErrorString(status);
			im.unlock();
			mexPrint("Failed to copy rotation image\n");
			return -1;
		}
#endif
    } else {
        proj.d_im = transferAF(im);
    }
	proj.d_rhs = transferAF(imrot);
	const float cosa = std::cos(-angle);
	const float sina = std::sin(-angle);
	status = proj.rotateCustom(inputScalars, cosa, sina, ii);
	imrot.unlock();
	im.unlock();
	if (status != 0) {
		return -1;
	}
	return status;
}
#endif

// Various batch functions
inline af::array batchMinus(const af::array& lhs, const af::array& rhs) {
	return lhs - rhs;
}

inline af::array batchPlus(const af::array& lhs, const af::array& rhs) {
	return lhs + rhs;
}

inline af::array batchMul(const af::array& lhs, const af::array& rhs) {
	return lhs * rhs;
}

inline af::array batchDiv(const af::array& lhs, const af::array& rhs) {
	return lhs / rhs;
}

inline af::array batchNotEqual(const af::array& lhs, const af::array& rhs) {
	return lhs != rhs;
}

// Compute the epsilon value for the MBSREM/MRAMLA
inline float MBSREM_epsilon(const af::array& Sino, const af::array& D, const float epps = 1e-5f, const uint32_t randoms_correction = false, const af::array& rand = af::constant(0.1, 1, 1),
	const bool TOF = false, const int64_t nBins = 1, const bool CT = false, const bool randomsTOF = false) {
	float eps;
	if (CT) {
		af::array hk_summa = -af::exp(-Sino) / Sino - Sino;
		hk_summa(af::isNaN(hk_summa)) = 0.f;
		af::array P_Sino, apu, Iind;
		if (randoms_correction == 1u) {
			Iind = (Sino > 0.f & rand == 0.f);
			if (af::sum<float>(Iind) == 0.f)
				return 1e8f;
			P_Sino = Sino(Iind);
			apu = D + rand;
			apu = af::sum(-af::exp(-apu) / Sino - apu);
		}
		else {
			Iind = (Sino > 0.f);
			P_Sino = Sino(Iind);
			apu = af::sum(-af::exp(-D) / Sino - D);
		}
		if (randoms_correction == 1u)
			hk_summa = af::batchFunc(af::sum(hk_summa), hk_summa(Iind), batchMinus);
		else
			hk_summa = af::batchFunc(af::sum(hk_summa), hk_summa(Iind), batchMinus);
		af::array epsilon = (af::min)(P_Sino, af::log(af::batchFunc(apu, hk_summa, batchMinus) / P_Sino));
		eps = af::min<float>(epsilon);
	}
	else {
		af::array hk_summa = Sino * af::log(Sino) - Sino;
		hk_summa(af::isNaN(hk_summa)) = 0.f;
		af::array P_Sino, apu, Iind;
		if (TOF && randoms_correction) {
			// With a TOF-resolved additive term (randomsTOF) the randoms/scatter has the size of the TOF data and is not repeated for the bins
			af::array rInd = rand == 0.f;
			if (!randomsTOF)
				rInd = af::tile(rInd, nBins);
			const af::array Iind2 = Sino > 0.f & rInd;
			if (af::sum<float>(Iind2) == 0.f)
				return 1e8f;
			P_Sino = Sino(Iind2);
			apu = D + (randomsTOF ? rand : af::tile(rand, nBins));
			apu = af::sum(Sino * af::log(apu) - apu);
			hk_summa = af::batchFunc(af::sum(hk_summa), hk_summa(Iind2), batchMinus);
		}
		else {
			if (randoms_correction == 1u) {
				Iind = (Sino > 0.f & rand == 0.f);
				if (af::sum<float>(Iind) == 0.f)
					return 1e8f;
				P_Sino = Sino(Iind);
				apu = D + rand;
				apu = af::sum(Sino * af::log(apu) - apu);
			}
			else {
				Iind = (Sino > 0.f);
				P_Sino = Sino(Iind);
				apu = af::sum(Sino * af::log(D) - D);
			}
			if (randoms_correction == 1u)
				hk_summa = af::batchFunc(af::sum(hk_summa), hk_summa(Iind), batchMinus);
			else
				hk_summa = af::batchFunc(af::sum(hk_summa), hk_summa(Iind), batchMinus);
		}
		af::array epsilon = (af::min)(P_Sino, af::exp(af::batchFunc(apu, hk_summa, batchMinus) / P_Sino));
		eps = af::min<float>(epsilon);
	}
	eps = eps <= 0.f ? epps : eps;
	return eps;
}

inline af::array rotateHelperType6(const af::array im, const scalarStruct& inputScalars, ProjectorClass& proj, const float angleDeg, const int ii = 0) {
    af::array imrot;
    const float angleRad = angleDeg * static_cast<float>(M_PI) / 180.f;
#ifndef CPU
    imrot = af::constant(0.f, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);
    rotateCustomAF(imrot, im, inputScalars, proj, angleRad, ii);
#else
    imrot = af::rotate(im, angleRad, true, AF_INTERP_BILINEAR);
#endif
    return imrot;
}

inline af::array translateHelperType6(const af::array im, const int shift0, const int shift1, const int shift2) { // TODO: custom translation kernel
    af::array imtrans;
    imtrans = af::shift(im, shift0, shift1, shift2); // ArrayFire performs circular shift.
    if (shift0 > 0) {
        imtrans(af::seq(0, shift0 - 1), af::span, af::span) = 0.f;
    } else if (shift0 < 0) {
        imtrans(af::seq(af::end + shift0 + 1, af::end), af::span, af::span) = 0.f;
    }
    if (shift1 > 0) {
        imtrans(af::span, af::seq(0, shift1 - 1), af::span) = 0.f;
    } else if (shift1 < 0) {
        imtrans(af::span, af::seq(af::end + shift1 + 1, af::end), af::span) = 0.f;
    }
    if (shift2 > 0) {
        imtrans(af::span, af::span, af::seq(0, shift2 - 1)) = 0.f;
    } else if (shift2 < 0) {
        imtrans(af::span, af::span, af::seq(af::end + shift2 + 1, af::end)) = 0.f;
    }
    return imtrans;
}

// Resamples a dense attenuation map (covering the union bounding box of every multi-resolution
// volume, at volume 0's own, finest, voxel size) onto multi-resolution volume ii's own grid, using
// each side's PHYSICAL position (bx/by/bz) and voxel size (dx/dy/dz)
//
// Implemented as a mean-preserving box average via a 3D summed-area table (SAT): for each target
// voxel, the exact physical box it occupies is mapped into fractional source-map index space, the
// (zero-padded) SAT is trilinearly sampled at the box's 8 corners, and the standard inclusion-
// exclusion box-sum is divided by the box's volume (in source-voxel units) to get the mean mu. This
// is preferred over plain trilinear point-sampling of the map because multi-resolution side volumes
// are normally coarser than the map (multiResolutionScale < 1), so a single point sample would alias/
// under-sample the many source voxels each target voxel actually covers; the box average reduces to
// (numerically) the same result as point-sampling when a target voxel is no coarser than the source
// (its box collapses towards a single corner), so one formula covers both directions. Edge-clamping
// of the box corners only guards against floating-point spill a fraction of a voxel past the map's
// own edge -- the volumes are built to exactly tile the map's extent, so genuine out-of-map sampling
// should not otherwise occur.
inline af::array resampleAttenuationType6Volume(const af::array& attenMap, const scalarStruct& inputScalars, const int ii,
	const float bxMap, const float byMap, const float bzMap, const int NxMap, const int NyMap, const int NzMap) {
	if (ii == 0 && inputScalars.Nx[0] == static_cast<uint32_t>(NxMap) && inputScalars.Ny[0] == static_cast<uint32_t>(NyMap) &&
		inputScalars.Nz[0] == static_cast<uint32_t>(NzMap))
		return attenMap; // Identity: no multi-resolution split, the map already IS volume 0's own grid

	// Zero-padded 3D summed-area table: sat(i,j,k) = sum of every source voxel with index < (i,j,k)
	af::array sat = af::accum(af::accum(af::accum(attenMap, 0), 1), 2);
	sat = af::join(0, af::constant(0.f, 1, NyMap, NzMap), sat);
	sat = af::join(1, af::constant(0.f, NxMap + 1, 1, NzMap), sat);
	sat = af::join(2, af::constant(0.f, NxMap + 1, NyMap + 1, 1), sat);

	const int nx = inputScalars.Nx[ii], ny = inputScalars.Ny[ii], nz = inputScalars.Nz[ii];
	const float dx = inputScalars.dx[ii], dy = inputScalars.dy[ii], dz = inputScalars.dz[ii];
	const float bxV = inputScalars.bx[ii], byV = inputScalars.by[ii], bzV = inputScalars.bz[ii];
	const float dxMap = inputScalars.dx[0], dyMap = inputScalars.dy[0], dzMap = inputScalars.dz[0];

	// Physical voxel-boundary edges of volume ii along each axis, converted into fractional
	// map-index space (0..NMap) and clamped for numerical spill at the map's own boundary
	af::array xEdges = af::clamp((bxV + af::range(af::dim4(nx + 1), 0, f32) * dx - bxMap) / dxMap, 0.f, static_cast<float>(NxMap));
	af::array yEdges = af::clamp((byV + af::range(af::dim4(ny + 1), 0, f32) * dy - byMap) / dyMap, 0.f, static_cast<float>(NyMap));
	af::array zEdges = af::clamp((bzV + af::range(af::dim4(nz + 1), 0, f32) * dz - bzMap) / dzMap, 0.f, static_cast<float>(NzMap));

	af::array X = af::tile(af::moddims(xEdges, nx + 1, 1, 1), 1, ny + 1, nz + 1);
	af::array Y = af::tile(af::moddims(yEdges, 1, ny + 1, 1), nx + 1, 1, nz + 1);
	af::array Z = af::tile(af::moddims(zEdges, 1, 1, nz + 1), nx + 1, ny + 1, 1);

	// ArrayFire has no 3D interpolation primitive -- only af::approx1 (1D) and af::approx2 (2D)
	// exist, af::approx3 does not (any version). The SAT is therefore trilinearly sampled by
	// hand: floor/frac split each axis (mirroring projfunctions.py's
	// _type6_resample_attenuation_numpy floor/clip order exactly), the 8 integer corners
	// bracketing (X,Y,Z) are gathered via flat linear array indexing (af::array(idx) with idx
	// shaped like the query -- standard AF linear/gather indexing), and blended with the
	// fractional (fx,fy,fz) weights.
	af::array x0 = af::floor(X);
	af::array y0 = af::floor(Y);
	af::array z0 = af::floor(Z);
	af::array fx = X - x0, fy = Y - y0, fz = Z - z0;
	af::array x1 = af::min(x0 + 1.f, static_cast<double>(NxMap));
	af::array y1 = af::min(y0 + 1.f, static_cast<double>(NyMap));
	af::array z1 = af::min(z0 + 1.f, static_cast<double>(NzMap));

	const af::array satFlat = af::flat(sat);
	const long long strideY = static_cast<long long>(NxMap) + 1;
	const long long strideZ = strideY * (static_cast<long long>(NyMap) + 1);
	auto gatherCorner = [&](const af::array& xi, const af::array& yi, const af::array& zi) -> af::array {
		af::array idx = af::flat(xi + yi * static_cast<float>(strideY) + zi * static_cast<float>(strideZ)).as(u32);
		return af::moddims(satFlat(idx), xi.dims());
	};
	af::array c000 = gatherCorner(x0, y0, z0), c100 = gatherCorner(x1, y0, z0);
	af::array c010 = gatherCorner(x0, y1, z0), c110 = gatherCorner(x1, y1, z0);
	af::array c001 = gatherCorner(x0, y0, z1), c101 = gatherCorner(x1, y0, z1);
	af::array c011 = gatherCorner(x0, y1, z1), c111 = gatherCorner(x1, y1, z1);
	af::array c00 = c000 * (1.f - fx) + c100 * fx;
	af::array c10 = c010 * (1.f - fx) + c110 * fx;
	af::array c01 = c001 * (1.f - fx) + c101 * fx;
	af::array c11 = c011 * (1.f - fx) + c111 * fx;
	af::array c0 = c00 * (1.f - fy) + c10 * fy;
	af::array c1 = c01 * (1.f - fy) + c11 * fy;
	af::array satAtCorners = c0 * (1.f - fz) + c1 * fz;

	af::array boxSum =
		  satAtCorners(af::seq(1, nx), af::seq(1, ny), af::seq(1, nz))
		- satAtCorners(af::seq(0, nx - 1), af::seq(1, ny), af::seq(1, nz))
		- satAtCorners(af::seq(1, nx), af::seq(0, ny - 1), af::seq(1, nz))
		- satAtCorners(af::seq(1, nx), af::seq(1, ny), af::seq(0, nz - 1))
		+ satAtCorners(af::seq(0, nx - 1), af::seq(0, ny - 1), af::seq(1, nz))
		+ satAtCorners(af::seq(0, nx - 1), af::seq(1, ny), af::seq(0, nz - 1))
		+ satAtCorners(af::seq(1, nx), af::seq(0, ny - 1), af::seq(0, nz - 1))
		- satAtCorners(af::seq(0, nx - 1), af::seq(0, ny - 1), af::seq(0, nz - 1));

	af::array dXe = af::diff1(xEdges, 0);
	af::array dYe = af::diff1(yEdges, 0);
	af::array dZe = af::diff1(zEdges, 0);
	af::array volu = af::tile(af::moddims(dXe, nx, 1, 1), 1, ny, nz)
		* af::tile(af::moddims(dYe, 1, ny, 1), nx, 1, nz)
		* af::tile(af::moddims(dZe, 1, 1, nz), nx, ny, 1);
	volu(volu < 1e-6f) = 1e-6f; // Guard fully-clamped (degenerate, outside the map) voxels
	af::array resampled = boxSum / volu;
	resampled.eval();
	return resampled;
}

// NOTE: multi-resolution volumes (nMultiVolumes > 0) are not yet supported/validated
// Builds multi-resolution volume ii's own attenuation image from the host-provided attenuation map.
// The map is expected to cover the union bounding box of every multi-resolution volume (0..
// nMultiVolumes), at volume 0's own (finest) voxel size -- i.e. exactly the same "single dense array
// covering the full, pre-split FOV" convention already used for options.x0 / options.referenceImage
// with multi-resolution volumes. With nMultiVolumes == 0 the map IS volume 0's own grid and this is
// a plain, unchanged reinterpretation of the host buffer (bit-identical to the pre-existing
// behavior). CTAttenuation must be true: type 6's rotate-and-integrate attenuation model needs a full
// image-domain map, unlike the precomputed LOR/sinogram-domain attenuation factors used elsewhere
// when CTAttenuation is false, which this projector cannot consume.
inline af::array buildType6AttenuationVolume(const scalarStruct& inputScalars, const int ii, const float* atten) {
	if (!(inputScalars.attenuation_correction && inputScalars.CTAttenuation && (atten != nullptr)))
		return af::array();
	if (inputScalars.nMultiVolumes == 0)
		return af::array(inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0], atten);

	float bxMap = inputScalars.bx[0], byMap = inputScalars.by[0], bzMap = inputScalars.bz[0];
	float bxHi = inputScalars.bx[0] + inputScalars.Nx[0] * inputScalars.dx[0];
	float byHi = inputScalars.by[0] + inputScalars.Ny[0] * inputScalars.dy[0];
	float bzHi = inputScalars.bz[0] + inputScalars.Nz[0] * inputScalars.dz[0];
	for (int jj = 1; jj <= inputScalars.nMultiVolumes; jj++) {
		bxMap = (std::min)(bxMap, inputScalars.bx[jj]);
		byMap = (std::min)(byMap, inputScalars.by[jj]);
		bzMap = (std::min)(bzMap, inputScalars.bz[jj]);
		bxHi = (std::max)(bxHi, inputScalars.bx[jj] + inputScalars.Nx[jj] * inputScalars.dx[jj]);
		byHi = (std::max)(byHi, inputScalars.by[jj] + inputScalars.Ny[jj] * inputScalars.dy[jj]);
		bzHi = (std::max)(bzHi, inputScalars.bz[jj] + inputScalars.Nz[jj] * inputScalars.dz[jj]);
	}
	const int NxMap = static_cast<int>(std::lround((bxHi - bxMap) / inputScalars.dx[0]));
	const int NyMap = static_cast<int>(std::lround((byHi - byMap) / inputScalars.dy[0]));
	const int NzMap = static_cast<int>(std::lround((bzHi - bzMap) / inputScalars.dz[0]));
	const af::array attenMap = af::array(NxMap, NyMap, NzMap, atten);
	return resampleAttenuationType6Volume(attenMap, inputScalars, ii, bxMap, byMap, bzMap, NxMap, NyMap, NzMap);
}

// SPECT forward projection (projector type 6)
inline void forwardProjectionType6(af::array& fProj, const Weighting& w_vec, AF_im_vectors& vec, const scalarStruct& inputScalars,
	const int64_t length, const int64_t uu, ProjectorClass& proj, const int ii = 0, const float* atten = nullptr, const int timestep = 0) {
	if (DEBUG || inputScalars.verbose >= 3) {
		af::sync();
		proj.tStartLocal = std::chrono::steady_clock::now();
	}
	if (DEBUG || inputScalars.verbose >= 3)
		mexPrint("Starting SPECT forward projection");
	int64_t u1 = uu;
	const af::array apuArr = af::moddims(vec.im_os[timestep][ii], inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);

	// Pre-transfer/resample the attenuation volume if it doesn't yet exist (once per call, not
	// per projection angle below)
	af::array attenBase = buildType6AttenuationVolume(inputScalars, ii, atten);
	const bool useAtten = (inputScalars.attenuation_correction && inputScalars.CTAttenuation && (atten != nullptr));

	for (int kk = 0; kk < length; kk++) {
		af::array kuvaRot;

        // 1. Rotate the image
        kuvaRot = rotateHelperType6(apuArr, inputScalars, proj, -w_vec.swivelAngles[u1], ii);
        if (DEBUG || inputScalars.verbose > 2)
            mexPrint("Projector 6 FP step 1 complete");

        // 2. Translate the image
        if (w_vec.distInt2[u1] != 0)
            kuvaRot = translateHelperType6(kuvaRot, 0, -w_vec.distInt2[u1], 0);
        if (DEBUG || inputScalars.verbose > 2)
            mexPrint("Projector 6 FP step 2 complete");

        // 3. Process and apply attenuation image
        if (useAtten) {
            // 3.1. rotate attenuation map
            af::array attenuationImage = rotateHelperType6(attenBase, inputScalars, proj, -w_vec.swivelAngles[u1], ii);

            // 3.2 translate attenuation map, with the same shift as the emission volume above so that the
            // two stay aligned
            if (w_vec.distInt2[u1] != 0)
                attenuationImage = translateHelperType6(attenuationImage, 0, -w_vec.distInt2[u1], 0);

            // 3.3 accumulate attenuation
            attenuationImage = af::accum(attenuationImage, 0);

            // 3.4 multiply each accumulated element by voxel size and exponentiate attenuation
			attenuationImage = af::exp(-inputScalars.dx[ii] * attenuationImage);

            // 3.5 normalize attenuation map
            //af::array attenuationImageSum = af::sum(attenuationImage, 0) / inputScalars.Nx[0];
            //af::array ones = af::constant(1.0, attenuationImageSum.dims(), attenuationImageSum.type());
            //attenuationImageSum = af::select(attenuationImageSum == 0, ones, attenuationImageSum);
            //attenuationImage /= attenuationImageSum;

            // 3.6 pointwise multiply with image volume
            kuvaRot *= attenuationImage;
            af::eval(kuvaRot);
        }
        if (DEBUG || inputScalars.verbose > 2)
            mexPrint("Projector 6 FP step 3 complete");

        // 4. Convolve with detector PSF
        /* w_vec.distInt[u1] interpretation
            * A positive value indicates that the detector is inside the FOV
            * * After shift, set first w_vec.distInt[u1] elements through z-axis to zero
            * A negative value indicates that the detector is outside the FOV
            * * After shift, set last w_vec.distInt[u1] elements through z-axis to zero
        */
        af::array PSF = translateHelperType6(w_vec.gFilter, 0, 0, w_vec.distInt[u1]);
        PSF = PSF(af::span, af::span, af::seq(0, inputScalars.Nx[ii]-1));
        kuvaRot = af::reorder(kuvaRot, 2, 1, 0);
        kuvaRot = af::convolve2(kuvaRot, PSF);
        kuvaRot = af::reorder(kuvaRot, 2, 1, 0);
        //af::eval(kuvaRot);
        if (DEBUG || inputScalars.verbose > 2)
            mexPrint("Projector 6 FP step 4 complete");

        // 5. Sum
		//kuvaRot = af::reorder(kuvaRot, 2, 1, 0);
        kuvaRot = af::sum(kuvaRot, 0);
		kuvaRot = af::reorder(kuvaRot, 1, 2, 0);
        kuvaRot /= inputScalars.Nx[ii];
        if (DEBUG || inputScalars.verbose > 2)
            mexPrint("Projector 6 FP step 5 complete");

		fProj(af::span, af::span, kk) += kuvaRot.copy();
		u1++;
	}
	if (DEBUG || inputScalars.verbose >= 3) {
		proj.tEndLocal = std::chrono::steady_clock::now();
		const std::chrono::duration<double> tDiff = proj.tEndLocal - proj.tStartLocal;
		mexPrintBase("SPECT forward projection completed in %f seconds\n", tDiff.count());
		mexEval();
	}
}

// Backprojects a single projection angle. The PSF slice and the attenuation map depend only on the angle,
// so the caller builds them once and shares them between the measurement and the sensitivity image
inline af::array backProjectionType6Angle(const af::array& proj2D, const af::array& PSF, const af::array& attenuationImage,
    const bool useAtten, const Weighting& w_vec, const scalarStruct& inputScalars, ProjectorClass& proj, const int64_t u1, const int ii) {
    af::array kuvaRot = af::reorder(proj2D, 1, 0, 2); // Transpose the projection image

    // 1. Smear the input FP across the image volume
    kuvaRot = af::tile(kuvaRot, 1, 1, inputScalars.Nx[ii]); // Repeat through z-axis
    kuvaRot /= inputScalars.Nx[ii];

    // 2. Convolve with detector PSF. The forward projection applies the attenuation before the
    // convolution, so the adjoint has to apply the convolution first; the two do not commute
    kuvaRot = af::convolve2(kuvaRot, PSF);
    // Into the image volume layout, once, instead of transposing around each step below
    kuvaRot = reorder(kuvaRot, 2, 1, 0);

    // 3. Attenuation correction. Not evaluated here, the translation below forces evaluation on its own
    // through the indexed assignment, so an eval would only break the JIT fusion with the reorder above
    if (useAtten)
        kuvaRot *= attenuationImage;

    // 4. Translate the image
    if (w_vec.distInt2[u1] != 0)
        kuvaRot = translateHelperType6(kuvaRot, 0, w_vec.distInt2[u1], 0);
    af::eval(kuvaRot);

    // 5. Rotate the image
    kuvaRot = rotateHelperType6(kuvaRot, inputScalars, proj, w_vec.swivelAngles[u1], ii);
    af::eval(kuvaRot);
    return kuvaRot;
}

// Computes the rotation-based projector backprojection
// Currently this computes both the backprojection itself as well as the (optional) sensitivity image at the same time
inline af::array backProjectionType6Helper(const af::array &fProj, const Weighting& w_vec, const scalarStruct &inputScalars, ProjectorClass& proj, const int64_t length, uint32_t timestep, int64_t u1, const int ii, const float* atten = nullptr,
    const af::array* fProjSens = nullptr, af::array* outputSens = nullptr) {
    const af::array fp = af::moddims(fProj, inputScalars.nRowsD, inputScalars.nColsD, length);
    const bool compSens = (fProjSens != nullptr && outputSens != nullptr);
    af::array fpSens;
    if (compSens)
        fpSens = af::moddims(*fProjSens, inputScalars.nRowsD, inputScalars.nColsD, length);
	af::array output = af::constant(0.f, inputScalars.Nx[ii] * inputScalars.Ny[ii] * inputScalars.Nz[ii], 1);
    if (compSens)
        *outputSens = af::constant(0.f, inputScalars.Nx[ii] * inputScalars.Ny[ii] * inputScalars.Nz[ii], 1);

    const bool useAtten = (inputScalars.attenuation_correction && inputScalars.CTAttenuation && (atten != nullptr));
	// Pre-transfer/resample the attenuation image (once per call, not per projection angle below)
	af::array attenBase;
	if (useAtten)
		attenBase = buildType6AttenuationVolume(inputScalars, ii, atten);

    for (int kk = 0; kk < length; kk++) {
        /* N:=w_vec.distInt[u1] interpretation
            * A positive value indicates that the detector is inside the FOV
            * * After shift, set first N elements through z-axis to zero
            * A negative value indicates that the detector is outside the FOV
            * * After shift, set last N elements through z-axis to zero
        */
        af::array PSF = translateHelperType6(w_vec.gFilter, 0, 0, w_vec.distInt[u1]);
        PSF = PSF(af::span, af::span, af::seq(0, inputScalars.Nx[ii]-1));

        af::array attenuationImage;
        if (useAtten) {
            // Rotate the attenuation map, translate it with the same shift the forward projection applies,
            // accumulate along the projection direction and exponentiate
            attenuationImage = rotateHelperType6(attenBase, inputScalars, proj, -w_vec.swivelAngles[u1], ii);
            if (w_vec.distInt2[u1] != 0)
                attenuationImage = translateHelperType6(attenuationImage, 0, -w_vec.distInt2[u1], 0);
            attenuationImage = af::accum(attenuationImage, 0);
            attenuationImage = af::exp(-inputScalars.dx[ii] * attenuationImage);
        }

        const af::array slice = fp(af::span, af::span, kk);
        output += af::flat(backProjectionType6Angle(slice, PSF, attenuationImage, useAtten, w_vec, inputScalars, proj, u1, ii));
        if (compSens) {
            const af::array sliceSens = fpSens(af::span, af::span, kk);
            *outputSens += af::flat(backProjectionType6Angle(sliceSens, PSF, attenuationImage, useAtten, w_vec, inputScalars, proj, u1, ii));
        }
		u1++;
    }

    if (w_vec.maskBP != nullptr) { // Apply BP mask
        af::array maskBP = af::array(inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], w_vec.maskBP);
        output *= af::flat(maskBP);
        if (compSens)
            *outputSens *= af::flat(maskBP);
    }

    return output;
}

// SPECT backprojection (projector type 6)
// sensIdx is the vec.Summ timestep slot to use (0 for a shared sensitivity image, or the real timestep
// when inputScalars.sensPerTimestep is set -- see reconstructionAF.h). allowSensCompute additionally
// gates the sensitivity computation itself: with a shared sensitivity image and Nt > 1, only the first
// timestep processed for a given subset (tt == t0) should (re)compute/finalize it; the caller passes
// false for every later timestep so it reuses the already-finalized image untouched instead of
// overwriting it with its own (otherwise identical) computation.
inline void backprojectionType6(af::array& fProj, const Weighting& w_vec, AF_im_vectors& vec,
	const scalarStruct& inputScalars, const int64_t length, const int64_t uu, ProjectorClass& proj, uint32_t timestep, const uint32_t osa_iter = 0, const uint32_t iter = 0,
	const uint8_t compute_norm_matrix = 0, const uint32_t iter0 = 0, const int ii = 0, const float* atten = nullptr, const uint32_t sensIdx = 0, const bool allowSensCompute = true) {
	if (DEBUG || inputScalars.verbose >= 3)
		mexPrint("Starting SPECT backprojection");
	const bool compSens = allowSensCompute && ((iter == iter0 && compute_norm_matrix == 2) || compute_norm_matrix == 1);
	af::array sensProj, sensOut;
	if (compSens) {
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Computing sensitivity image");
		sensProj = af::constant(1.f, inputScalars.nRowsD, inputScalars.nColsD, length);
	}

    vec.rhs_os[timestep][ii] = backProjectionType6Helper(fProj, w_vec, inputScalars, proj, length, timestep, uu, ii, atten,
		compSens ? &sensProj : nullptr, compSens ? &sensOut : nullptr);
	vec.rhs_os[timestep][ii](vec.rhs_os[timestep][ii] < inputScalars.epps && vec.rhs_os[timestep][ii] >= 0.f) = inputScalars.epps;

	if (compSens) {
		if (compute_norm_matrix == 2) {
			vec.Summ[sensIdx][ii][osa_iter] = sensOut;
			vec.Summ[sensIdx][ii][osa_iter](vec.Summ[sensIdx][ii][osa_iter] < inputScalars.epps) = 1.f;
		} else {
			vec.Summ[sensIdx][ii][0] = sensOut;
			vec.Summ[sensIdx][ii][0](vec.Summ[sensIdx][ii][0] < inputScalars.epps) = 1.f;
		}
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Sensitivity image computed");
	}
	if (DEBUG || inputScalars.verbose >= 3)
		mexPrint("SPECT backprojection complete");
}


// Maximum number of complex elements of the zero-padded FFT buffer that is processed in one go by the 1D filtering.
// ArrayFire indexes with 32-bit integers internally, so arrays with 2^31 or more elements write out-of-bounds on evaluation. In
// addition, the element-wise complex multiplication/division kernel addresses the interleaved (real, imaginary) data with the
// index 2 * n + 1, which overflows a 32-bit index when n >= 2^30 (unless 64-bit indices are in use). The filtering is therefore
// done in chunks of projections such that the FFT buffer never exceeds this number of elements (2^29, i.e. 4 GiB of complex data,
// also keeps the peak GPU memory in check, since ArrayFire pads and converts the input to complex before the FFT). The limit can be
// changed at compile time (-DOMEGA_FILTER_CHUNK_ELEMENTS=...), e.g. for testing the chunking with small problems.
#ifndef OMEGA_FILTER_CHUNK_ELEMENTS
#define OMEGA_FILTER_CHUNK_ELEMENTS (static_cast<int64_t>(1) << 29)
#endif

// FFT-based 1D filtering of one block of data: FFT along the first dimension (zero-padded to dimmi), element-wise multiplication
// (mult = true) or division (mult = false) with the filter, inverse FFT and cropping to the original number of rows.
// The output is the real part, not flattened
inline int filterBlock1D(const af::array& filter, const af::array& in, af::array& out, ProjectorClass& proj, const dim_t dimmi, const bool mult) {
	int status = 0;
	af::array temp = af::fft(in, dimmi);
	temp.eval();
	if (DEBUG && mult) {
		mexPrintBase("temp = %f\n", af::sum<float>(temp));
		mexEval();
	}
#ifndef CPU
	status = elementWiseAF(filter, temp, mult, proj);
	if (status != 0)
		return -1;
#else
	if (mult)
		temp *= af::tile(filter, 1, temp.dims(1), temp.dims(2));
	else {
		temp /= af::tile(filter, 1, temp.dims(1), temp.dims(2));
		temp.eval();
	}
#endif
	if (DEBUG && mult) {
		mexPrintBase("temp = %f\n", af::sum<float>(temp));
		mexEval();
	}
	af::ifftInPlace(temp);
	temp.eval();
	out = af::real(temp(af::seq(0, in.dims(0) - 1), af::span, af::span));
	return 0;
}

// 1D filtering (mult = true) or filtering with division (mult = false) of the measurement data, processed in chunks along the
// last non-singleton dimension (projections, or dimension 1 for 2D data) so that the FFT buffer has at most
// OMEGA_FILTER_CHUNK_ELEMENTS elements. If the data fit in one chunk, the whole data are processed at once.
inline int filterChunked1D(const af::array& filter, af::array& input, ProjectorClass& proj, const dim_t dimmi, const bool mult) {
	int status = 0;
	const int64_t limit = static_cast<int64_t>(OMEGA_FILTER_CHUNK_ELEMENTS);
	const dim_t cd = (input.dims(2) > 1) ? 2 : 1;
	const dim_t nUnits = input.dims(cd);
	// Number of FFT buffer elements per projection (padded rows times the other dimensions)
	int64_t perUnit = static_cast<int64_t>(dimmi);
	for (dim_t d = 1; d < 4; d++) {
		if (d != cd)
			perUnit *= static_cast<int64_t>(input.dims(d));
	}
	if (perUnit > limit) {
		mexPrintBase("Filtering failed: a single projection requires %lld FFT elements, the maximum is %lld\n", static_cast<long long>(perUnit), static_cast<long long>(limit));
		return -1;
	}
	const dim_t chunk = (std::min<dim_t>)(nUnits, static_cast<dim_t>(limit / perUnit));
	if (chunk >= nUnits) {
		af::array out;
		status = filterBlock1D(filter, input, out, proj, dimmi, mult);
		if (status != 0)
			return -1;
		input = af::flat(out);
		return 0;
	}
	if (DEBUG) {
		mexPrintBase("Filtering in chunks of %lld projections (total %lld)\n", static_cast<long long>(chunk), static_cast<long long>(nUnits));
		mexEval();
	}
	// The filtered chunks are written back to the same array (the chunk being filtered is a copy), which avoids a second full-size array
	const af::dtype outType = (input.type() == f64) ? f64 : f32;
	if (input.type() != outType)
		input = input.as(outType);
	for (dim_t first = 0; first < nUnits; first += chunk) {
		const dim_t last = (std::min<dim_t>)(first + chunk, nUnits) - 1;
		af::array part, res;
		if (cd == 2)
			part = input(af::span, af::span, af::seq(first, last)).copy();
		else
			part = input(af::span, af::seq(first, last)).copy();
		status = filterBlock1D(filter, part, res, proj, dimmi, mult);
		if (status != 0)
			return -1;
		if (cd == 2)
			input(af::span, af::span, af::seq(first, last)) = res;
		else
			input(af::span, af::seq(first, last)) = res;
		input.eval();
	}
	input = af::flat(input);
	return 0;
}

// 1D filtering
inline int filtering(const af::array& filter, af::array& input, ProjectorClass& proj, const dim_t dimmi) {
	return filterChunked1D(filter, input, proj, dimmi, true);
}

// 2D filtering
inline int filtering2D(const af::array& filter, af::array& input, ProjectorClass& proj, const dim_t dimmi) {
	int status = 0;
	// The input is the image reshaped to Nx x Ny x Nz, so the crop after the padded FFT uses Nx and Ny
	const dim_t inDim0 = input.dims(0);
	const dim_t inDim1 = input.dims(1);
	if (DEBUG) {
		mexPrintBase("filter.dims(0) = %d\n", filter.dims(0));
		mexPrintBase("filter.dims(1) = %d\n", filter.dims(1));
		mexPrintBase("input.dims(0) = %d\n", input.dims(0));
		mexPrintBase("input.dims(1) = %d\n", input.dims(1));
		mexPrintBase("input.dims(2) = %d\n", input.dims(2));
		mexPrintBase("dimmi = %d\n", dimmi);
		mexEval();
	}
	af::array temp = af::fft2(input, dimmi, dimmi);
#ifndef CPU
	status = elementWiseAF(filter, temp, true, proj, true);
	if (status != 0)
		return -1;
#else
	// ArrayFire does not broadcast, the 2D filter has to be tiled over the slices
	temp *= af::tile(filter, 1, 1, temp.dims(2));
#endif
	ifft2InPlace(temp);
	input = af::flat(af::real(temp(af::seq(0, inDim0 - 1), af::seq(0, inDim1 - 1), af::span)));
	input.eval();
	return 0;
}

// 1D filtering with division
inline int filteringInverse(const af::array& filter, af::array& input, ProjectorClass& proj, const dim_t dimmi) {
	return filterChunked1D(filter, input, proj, dimmi, false);
}

// Image-based preconditioner 2
inline af::array precondIm2(const af::array& im, const af::array& D) {
	return im / D;
}

// Image-based preconditioner 3
inline af::array precondIm3(const af::array& im, const af::array& D, const af::array& ref) {
	return (af::max)(im, (af::max)(VAL, ref)) / D;
}

// Compute the gradient of an array
inline void computeGradient(const af::array& im, const scalarStruct& inputScalars, af::array& f, af::array& g, af::array& h, const int type = 0) {
	if (DEBUG) {
		mexPrintBase("im.dims(0) = %d\n", im.dims(0));
		mexPrintBase("im.dims(1) = %d\n", im.dims(1));
		mexPrintBase("im.dims(2) = %d\n", im.dims(2));
		mexEval();
	}
	// 1st order forward differences
	if (type == 0) {
		if (inputScalars.verbose >= 3)
			mexPrint("Starting forward difference gradient");
		f(af::seq(0, af::end - 1LL), af::span, af::span) = af::diff1(im);
		f(af::end, af::span, af::span) = -1.f * im(af::end, af::span, af::span);
		g(af::span, af::seq(0, af::end - 1LL), af::span) = af::diff1(im, 1);
		g(af::span, af::end, af::span) = -1.f * im(af::span, af::end, af::span);
		h(af::span, af::span, af::seq(0, af::end - 1LL)) = af::diff1(im, 2);
		h(af::span, af::span, af::end) = -1.f * im(af::span, af::span, af::end);
	}
	// 1st order backward differences
	else if (type == 1) {
		if (inputScalars.verbose >= 3)
			mexPrint("Starting backward difference gradient");
		f(af::seq(1, af::end), af::span, af::span) = -af::diff1(im);
		f(0, af::span, af::span) = -1.f * im(0, af::span, af::span);
		g(af::span, af::seq(1, af::end), af::span) = -af::diff1(im, 1);
		g(af::span, 0, af::span) = -1.f * im(af::span, 0, af::span);
		h(af::span, af::span, af::seq(1, af::end)) = -af::diff1(im, 2);
		h(af::span, af::span, 0) = -1.f * im(af::span, af::span, 0);
	}
	// 1st order central differences
	else {
		if (inputScalars.verbose >= 3)
			mexPrint("Starting central difference gradient");
		f = (af::shift(im, -1) - af::shift(im, 1)) * .5f;
		f(0, af::span, af::span) = im(1, af::span, af::span) - im(0, af::span, af::span);
		f(af::end, af::span, af::span) = im(af::end, af::span, af::span) - im(af::end - 1, af::span, af::span);
		g = (af::shift(im, 0, -1) - af::shift(im, 0, 1)) * .5f;
		g(af::span, 0, af::span) = im(af::span, 1, af::span) - im(af::span, 0, af::span);
		g(af::span, af::end, af::span) = im(af::span, af::end, af::span) - im(af::span, af::end - 1, af::span);
		h = (af::shift(im, 0, 0, -1) - af::shift(im, 0, 0, 1)) * .5f;
		h(af::span, af::span, 0) = im(af::span, af::span, 1) - im(af::span, af::span, 0);
		h(af::span, af::span, af::end) = im(af::span, af::span, af::end) - im(af::span, af::span, af::end - 1);
	}
	f = af::flat(f);
	g = af::flat(g);
	h = af::flat(h);
	f.eval();
	g.eval();
	h.eval();
	if (inputScalars.verbose >= 3)
		mexPrint("Gradient computed");
}

// Second order gradient
inline void computeSecondOrderGradient(af::array& f, af::array& g, af::array& h, const int type = 0) {
	// Second order derivatives
	if (type == 0) {
		f = af::shift(f, 1);
		g = af::shift(g, 0, 1);
		h = af::shift(h, 0, 0, 1);
	}
	else if (type == 1) {
		f = af::shift(f, -1);
		g = af::shift(g, 0, -1);
		h = af::shift(h, 0, 0, -1);
	}
	else {
		f = (af::shift(f, -1) - af::shift(f, 1)) * .5f;
		g = (af::shift(g, 0, -1) - af::shift(g, 0, 1)) * .5f;
		h = (af::shift(h, 0, 0, -1) - af::shift(h, 0, 0, 1)) * .5f;
	}
}

// Image-based preconditioner 4
inline void gradientPreconditioner(const scalarStruct& inputScalars, Weighting& w_vec, const af::array& input, const int ii = 0) {
	af::array f = af::constant(0.f, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);
	af::array g = af::constant(0.f, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);
	af::array h = af::constant(0.f, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);
	computeGradient(input, inputScalars, f, g, h, w_vec.derivType);
	if (DEBUG) {
		mexPrintBase("g.dims(0) = %d\n", g.dims(0));
		mexEval();
	}
	f = (af::max)(VAL, af::sqrt(f * f + g * g + h * h) / af::mean<float>(af::flat(input)));
	f = af::mean<float>(af::flat(f)) / f;
	f.eval();
	if (DEBUG) {
		mexPrintBase("f.dims(0) = %d\n", f.dims(0));
		mexEval();
	}
	w_vec.gradF[ii] = (af::min)(w_vec.gradV2, (af::max)(w_vec.gradV1, f));
}

// Compute the image-based preconditioning
inline int applyImagePreconditioning(Weighting& w_vec, const scalarStruct& inputScalars, af::array& input, const af::array& im, ProjectorClass& proj, uint32_t timestep, const int kk = 0, const int ii = 0) {
	int status = 0;
	if (w_vec.precondTypeIm[4] && kk >= w_vec.gradInitIter) {
		if (inputScalars.verbose >= 3)
			mexPrint("Applying gradient-based preconditioner, type 4");
		if (kk <= w_vec.gradFinalIter)
			gradientPreconditioner(inputScalars, w_vec, af::moddims(im, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]), ii);
		input *= w_vec.gradF[ii];
	}
	if (w_vec.precondTypeIm[3]) {
		if (inputScalars.verbose >= 3)
			mexPrint("Applying momentum-like preconditioner, type 3");
		input *= w_vec.alphaPrecond[kk];
	}
	if (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2]) {
		if (w_vec.precondTypeIm[0]) {
			if (inputScalars.verbose >= 3)
				mexPrint("Applying diagonal normalization preconditioner , type 0");
			input /= w_vec.D[DIndex(inputScalars, timestep)][ii];
		}
		else if (w_vec.precondTypeIm[1]) {
			if (inputScalars.verbose >= 3)
				mexPrint("Applying EM preconditioner, type 1");
			input *= precondIm2(im, w_vec.D[DIndex(inputScalars, timestep)][ii]);
		}
		else if (w_vec.precondTypeIm[2]) {
			if (inputScalars.verbose >= 3)
				mexPrint("Applying IEM preconditioner, type 2");
			input *= precondIm3(im, w_vec.D[DIndex(inputScalars, timestep)][ii], w_vec.preRef[ii]);
		}
	}
	if (w_vec.precondTypeIm[6]) {
		if (inputScalars.verbose >= 3)
			mexPrint("Applying curvature preconditioner , type 6");
		input *= w_vec.dP[timestep][ii];
	}
	if (w_vec.precondTypeIm[5] && kk <= w_vec.filterIter) {
		if (inputScalars.verbose >= 3)
			mexPrint("Applying filtering-based preconditioner, type 5");
		input = af::moddims(input, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii]);
		status = filtering2D(w_vec.filterIm, input, proj, inputScalars.Nf);
		if (status != 0)
			return -1;
	}
	input.eval();
	if (inputScalars.verbose >= 3 && (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2] || w_vec.precondTypeIm[3] ||
		(w_vec.precondTypeIm[4] && kk >= w_vec.gradInitIter) || w_vec.precondTypeIm[5] || w_vec.precondTypeIm[6]))
		mexPrint("Image-based preconditioning applied");
	return 0;
}

// Statistical weights of the CT penalized weighted least squares (PWLS) data term. The variance of the linearized data
// l = log(I0 / y) is approximately (y + s_e^2) / y^2, so w = y^2 / (y + s_e^2) with y = I0 exp(-l) (w = y without electronic
// noise). The linearization floors y at I0 * 1e-6, so w > 0 when I0 > 0
inline af::array PWLSWeights(const af::array& l, const scalarStruct& inputScalars) {
	af::array yEst = inputScalars.flat * af::exp(-l.as(f32));
	if (inputScalars.PWLSElectronicNoise > 0.f)
		yEst = yEst * yEst / (yEst + inputScalars.PWLSElectronicNoise);
	return yEst;
}

// Compute measurement-based preconditioning
inline int applyMeasPreconditioning(const Weighting& w_vec, const scalarStruct& inputScalars, af::array& input, ProjectorClass& proj, const uint32_t timestep, const uint32_t subIter = 0) {
	int status = 0;
	if (w_vec.precondTypeMeas[0] || w_vec.precondTypeMeas[1]) {
		if (inputScalars.verbose >= 3)
			mexPrint("Applying measurement-based preconditioning");
		if (w_vec.precondTypeMeas[1]) {
			if (inputScalars.verbose >= 3)
				mexPrint("Applying filtering-based preconditioner, type 1");
			if (DEBUG) {
				mexPrintBase("input.elements() = %d\n", input.elements());
				mexPrintBase("w_vec.filter.elements() = %d\n", w_vec.filter.elements());
				mexPrintBase("w_vec.filter = %f\n", af::sum<float>(w_vec.filter));
				mexPrintBase("inputScalars.nRowsD = %d\n", inputScalars.nRowsD);
				mexPrintBase("inputScalars.nColsD = %d\n", inputScalars.nColsD);
				mexPrintBase("input.elements() / (inputScalars.nRowsD * inputScalars.nColsD) = %d\n", input.elements() / (inputScalars.nRowsD * inputScalars.nColsD));
				mexEval();
			}
			if (inputScalars.subsetsUsed > 1 && (inputScalars.subsetType == 5 || inputScalars.subsetType == 4)) {
				if (inputScalars.subsetType == 4)
					input = af::moddims(input, inputScalars.nRowsD, input.elements() / inputScalars.nRowsD);
				else
					input = af::moddims(input, inputScalars.nColsD, input.elements() / inputScalars.nColsD);
			}
			else
				input = af::moddims(input, inputScalars.nRowsD, inputScalars.nColsD, input.elements() / (inputScalars.nRowsD * inputScalars.nColsD));
			input.eval();
			// filtering processes large inputs in chunks itself (see OMEGA_FILTER_CHUNK_ELEMENTS)
			status = filtering(w_vec.filter, input, proj, inputScalars.Nf);
			if (status != 0)
				return -1;
		}
		if (w_vec.precondTypeMeas[0]) {
			if (DEBUG) {
				mexPrintBase("w_vec.M[timestep][subIter].dims(0) = %d\n", w_vec.M[timestep][subIter].dims(0));
				mexPrintBase("input.dims(0) = %d\n", input.dims(0));
				mexEval();
			}
			if (inputScalars.verbose >= 3)
				mexPrint("Applying diagonal normalization preconditioner (1 / (A1)), type 0");
			input /= w_vec.M[timestep][subIter];
		}
		input.eval();
		if (inputScalars.verbose >= 3)
			mexPrint("Measurement-based preconditioning applied");
	}
	return 0;
}

inline void computeIntegralImage(const scalarStruct& inputScalars, const Weighting& w_vec, const int64_t length, af::array& outputFP, af::array& meanBP, const int64_t subset = 0) {
	if (inputScalars.BPType == 5) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Computing integral image for backprojection");
		if (DEBUG) {
			mexPrintBase("outputFP.dims(0) = %d\n", outputFP.dims(0));
			mexPrintBase("inputScalars.nRowsD = %d\n", inputScalars.nRowsD);
			mexPrintBase("inputScalars.nColsD = %d\n", inputScalars.nColsD);
			mexPrintBase("length = %d\n", length);
			mexEval();
		}
		outputFP = af::moddims(outputFP, inputScalars.nRowsD, inputScalars.nColsD, length);
		// The backprojection is A^T(n .* y): the normalization of the current subset is applied to the projections before the
		// integral image (and the mean subtraction) is formed, since the box sum cannot weight the individual pixels
		if (inputScalars.CT && inputScalars.normalization_correction && !w_vec.normBP5.empty()) {
			outputFP *= af::moddims(w_vec.normBP5[static_cast<size_t>(subset) % w_vec.normBP5.size()], inputScalars.nRowsD, inputScalars.nColsD, length);
			outputFP.eval();
		}
		if (inputScalars.meanBP) {
			meanBP = af::mean(af::mean(outputFP, 0), 1);
			outputFP -= af::tile(meanBP, inputScalars.nRowsD, inputScalars.nColsD, 1);
			outputFP.eval();
		}
		outputFP = af::sat(outputFP);
		outputFP = af::join(0, af::constant(0.f, 1, outputFP.dims(1), outputFP.dims(2)), outputFP);
		outputFP = af::flat(af::join(1, af::constant(0.f, outputFP.dims(0), 1, outputFP.dims(2)), outputFP));
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Integral images computed");
	}
}

// Compute deconvolution (deblur/sharpening)
inline void deblur(af::array& vec, const af::array& g, const scalarStruct& inputScalars, const Weighting& w_vec, const int ii = 0) {
	if (inputScalars.verbose >= 3)
		mexPrint("Starting deconvolution");
	af::array jelppi = padding(vec, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.g_dim_x + 1, inputScalars.g_dim_y + 1, inputScalars.g_dim_z + 1);
	af::array apu = padding(vec, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.g_dim_x + 1, inputScalars.g_dim_y + 1, inputScalars.g_dim_z + 1);
	for (uint32_t kk = 0U; kk < inputScalars.deblur_iterations; kk++) {
		af::array apu2 = af::convolve3(jelppi, g) + inputScalars.epps;
		apu2 = apu2(af::seq(inputScalars.g_dim_x + 1, inputScalars.Nx[ii] + inputScalars.g_dim_x), af::seq(inputScalars.g_dim_y + 1, inputScalars.Ny[ii] + inputScalars.g_dim_y),
			af::seq(inputScalars.g_dim_z + 1, inputScalars.Nz[ii] + inputScalars.g_dim_z));
		apu2 = padding(apu2, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.g_dim_x + 1, inputScalars.g_dim_y + 1, inputScalars.g_dim_z + 1);
		jelppi *= af::convolve3(apu / apu2, g);
		jelppi = jelppi(af::seq(inputScalars.g_dim_x + 1, inputScalars.Nx[ii] + inputScalars.g_dim_x), af::seq(inputScalars.g_dim_y + 1, inputScalars.Ny[ii] + inputScalars.g_dim_y),
			af::seq(inputScalars.g_dim_z + 1, inputScalars.Nz[ii] + inputScalars.g_dim_z));
		if (kk < inputScalars.deblur_iterations - 1)
			jelppi = padding(jelppi, inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], inputScalars.g_dim_x + 1, inputScalars.g_dim_y + 1, inputScalars.g_dim_z + 1);
	}
	vec = af::flat(jelppi);
	if (inputScalars.verbose >= 3)
		mexPrint("Deconvolution computed");
}

// The initialization steps for LSQR, CGLS, CP and FISTA algorithms
// Apply PSF blurring if applicable
// Krylov / gradient methods (LSQR, CGLS, BB) solve A*dx = b - A*x0 with x = x0 + dx. When the initial image x0 is nonzero,
// residual0 holds the initial residual b - A*x0 (empty when x0 = 0, in which case the measurements are used as such)
inline int initializationStep(Weighting& w_vec, af::array& mData, AF_im_vectors& vec, ProjectorClass& proj, scalarStruct& inputScalars, std::vector<int64_t>& length, uint64_t m_size, const RecMethods& MethodList, uint32_t curIter, af::array& meanBP, const int64_t* pituus, const uint32_t timestep, const af::array& g = af::constant(0.f, 1, 1), const uint32_t subIter = 0, const int ii = 0, const af::array& residual0 = af::array()) {
	if (MethodList.FISTA || MethodList.FISTAL1) {
		if (curIter == 0 && subIter == 0) {
			vec.uFISTA[timestep].emplace_back(vec.im_os[timestep][ii]);
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			vec.xFISTA[timestep].emplace_back(vec.im_os[timestep][ii].copy());
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
		}
		else {
			if (inputScalars.subsetsUsed == 1 || (subIter == 0 && curIter > 0))
				vec.im_os[timestep][ii] = vec.uFISTA[timestep][ii].copy();
		}
		vec.uFISTA[timestep][ii].eval();
	}
	if (curIter == 0) {
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Starting initialization step");
		int status = 0;
		uint64_t yy = 0u;
		af::array mDataApu;
		if (MethodList.LSQR && subIter == 0) {
			mData = mData.as(f32);
			if (DEBUG || inputScalars.verbose >= 3)
				mexPrint("Initializing LSQR");
			vec.fLSQR[timestep].emplace_back(vec.im_os[timestep][ii].copy());
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			if (ii == 0) {
				if (!residual0.isempty())
					mData = residual0.as(f32);
				w_vec.betaLSQR[timestep] = af::norm(mData);
				mData = mData / w_vec.betaLSQR[timestep];
			}
			if (DEBUG) {
				mexPrintBase("!!!!!!!!!!!!!!!mData = %f\n", af::sum<float>(mData));
				mexPrintBase("w_vec.betaLSQR[timestep] = %f\n", w_vec.betaLSQR[timestep]);
				mexEval();
			}
			if (inputScalars.projector_type == 6)
				backprojectionType6(mData, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
			else {
				if (inputScalars.BPType == 5) {
					mDataApu = mData;
					computeIntegralImage(inputScalars, w_vec, length[0], mData, meanBP, 0);
				}
				status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, mData, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
				if (status != 0) {
					return -1;
				}
				if (inputScalars.BPType == 5)
					mData = mDataApu;
			}
			if (DEBUG) {
				mexPrintBase("!!!!!!!!!!!!!!!!!!!!!!!vec.rhs_os[timestep] = %f\n", af::sum<float>(vec.rhs_os[timestep][ii]));
				mexEval();
			}
			if (ii == inputScalars.nMultiVolumes) {
				af::array temp;
				temp = vec.rhs_os[timestep][0];
				for (int ll = 1; ll <= inputScalars.nMultiVolumes; ll++)
					temp = af::join(0, temp, vec.rhs_os[timestep][ll]);
				w_vec.alphaLSQR[timestep] = af::norm(temp);
				for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++) {
					vec.im_os[timestep][ll] = vec.rhs_os[timestep][ll] / w_vec.alphaLSQR[timestep];
					vec.wLSQR[timestep].emplace_back(vec.im_os[timestep][ll].copy());
					proj.memSize += (sizeof(float) * inputScalars.im_dim[ll]);
				}
				if (DEBUG) {
					mexPrintBase("!!!!!!vec.im_os[timestep] = %f\n", af::sum<float>(vec.im_os[timestep][ii]));
					mexPrintBase("w_vec.alphaLSQR[timestep] = %f\n", w_vec.alphaLSQR[timestep]);
					mexEval();
				}
				w_vec.phiLSQR[timestep] = w_vec.betaLSQR[timestep];
				w_vec.rhoLSQR[timestep] = w_vec.alphaLSQR[timestep];
				if (DEBUG || inputScalars.verbose >= 3)
					mexPrint("LSQR initialization complete");
			}
		}
		else if (MethodList.BB && subIter == 0){
			mData = mData.as(f32);
			if (DEBUG || inputScalars.verbose >= 3)
				mexPrint("Initializing BB");
			// With a nonzero x0 the gradient is computed from the initial residual. A temporary is used, since BB needs
			// the measured data (mData) unchanged in the later iterations
			af::array bbTemp;
			af::array& bbData = residual0.isempty() ? mData : (bbTemp = residual0.as(f32));
			if (inputScalars.projector_type == 6)
				backprojectionType6(bbData, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
			else {
				if (inputScalars.BPType == 5) {
					mDataApu = bbData;
					computeIntegralImage(inputScalars, w_vec, length[0], bbData, meanBP, 0);
				}
				status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, bbData, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
				if (status != 0) {
					return -1;
				}
				if (inputScalars.BPType == 5)
					bbData = mDataApu;
			}
			if (vec.gradBB[timestep].size() < ii + 1) {
				vec.gradBB[timestep].emplace_back(-vec.rhs_os[timestep][ii].copy());
				proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			}
			else
				vec.gradBB[timestep][ii] = -vec.rhs_os[timestep][ii].copy();
			if (vec.imBB[timestep].size() < ii + 1) {
				vec.imBB[timestep].emplace_back(vec.im_os[timestep][ii].copy());
				proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			}
			else
				vec.imBB[timestep][ii] = vec.im_os[timestep][ii].copy();
			if (w_vec.alphaBB[timestep].size() < ii + 1)
				w_vec.alphaBB[timestep].emplace_back(1e-4f);
			vec.im_os[timestep][ii] = vec.im_os[timestep][ii] - w_vec.alphaBB[timestep][ii] * vec.gradBB[timestep][ii];
			vec.gradBB[timestep][ii].eval();
			vec.im_os[timestep][ii].eval();
			if (DEBUG || inputScalars.verbose >= 3)
				mexPrint("BB initialization complete");
		}
		else if (MethodList.CGLS && subIter == 0 && !inputScalars.largeDim) {
			if (DEBUG || inputScalars.verbose >= 3)
				mexPrint("Initializing CGLS");
			mData = mData.as(f32);
			// The residual of the initial image (b - A*x0) is used as the CGLS residual and as the backprojected vector
			if (!residual0.isempty()) {
				if (ii == 0)
					vec.rCGLS = residual0.as(f32).copy();
				mDataApu = residual0.as(f32).copy();
			}
			else {
				if (ii == 0)
					vec.rCGLS = mData;
				mDataApu = mData.copy();
			}
			vec.fCGLS.emplace_back(vec.im_os[timestep][ii].copy());
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			if (inputScalars.projector_type == 6)
				backprojectionType6(mDataApu, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
			else {
				if (inputScalars.BPType == 5) {
					computeIntegralImage(inputScalars, w_vec, length[0], mDataApu, meanBP, 0);
				}
				status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, mDataApu, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
				if (status != 0) {
					return -1;
				}
			}
			vec.im_os[timestep][ii] = vec.rhs_os[timestep][ii].copy();
			if (ii == inputScalars.nMultiVolumes) {
				for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++)
					w_vec.gammaCGLS += af::dot<float>(vec.rhs_os[timestep][ll], vec.rhs_os[timestep][ll]);
					//w_vec.gammaCGLS += af::sum<float>(vec.rhs_os[ll] * vec.rhs_os[ll]);
				if (DEBUG || inputScalars.verbose >= 3)
					mexPrint("CGLS initialization complete");
			}
		}
		if (MethodList.SAGA && inputScalars.currentSubset == 0) {
			if (ii == 0)
				vec.stochasticHelper.resize(inputScalars.nMultiVolumes + 1);
			vec.SAGASum.emplace_back(af::constant(0.f, vec.im_os[timestep][ii].elements()));
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			for (int uu = 0; uu < inputScalars.subsetsUsed; uu++) {
				vec.stochasticHelper[ii].emplace_back(af::constant(0.f, vec.im_os[timestep][ii].elements()));
				proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			}
		}
		if (MethodList.CPType) {
			if (DEBUG || inputScalars.verbose >= 3)
				mexPrint("Initializing PDHG algorithm");
			if (ii == 0 && !inputScalars.largeDim && inputScalars.currentSubset == 0) {
				vec.pCP[timestep].resize(inputScalars.subsetsUsed);
				for (int uu = 0; uu < inputScalars.subsetsUsed; uu++) {
					int indD = uu + timestep * inputScalars.subsets;
					uint64_t mSize = length[indD];
					if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
						mSize = static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD) * length[indD];
					if (inputScalars.listmode && inputScalars.TOF)
						vec.pCP[timestep][uu] = af::constant(0.f, mSize);
					else
						vec.pCP[timestep][uu] = af::constant(0.f, mSize * inputScalars.nBins);
					proj.memSize += (sizeof(float) * mSize * inputScalars.nBins);
				}
			}
			else if (ii == 0 && inputScalars.largeDim)
				vec.pCP[timestep].resize(1);
			if (DEBUG) {
				mexPrintBase("subIter = %d\n", subIter);
				mexEval();
			}
			if (inputScalars.currentSubset == 0 && !inputScalars.largeDim) {
				// With subsets uCP is the backprojected dual accumulator A^T p (p starts at zero), so it starts at zero;
				// without subsets it is the primal iterate and starts at the initial image.
				if (inputScalars.subsetsUsed > 1)
					vec.uCP[timestep].emplace_back(af::constant(0.f, vec.im_os[timestep][ii].elements()));
				else
					vec.uCP[timestep].emplace_back(vec.im_os[timestep][ii].copy());
				proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			}
			else if (inputScalars.currentSubset == 0 && inputScalars.largeDim)
				vec.uCP[timestep].resize(1);
			if (inputScalars.verbose >= 3)
				mexPrint("PDHG initialization complete");
		}
	}
	return 0;
}

// Compute the specific weight needed by ACOSEM
inline int computeACOSEMWeight(scalarStruct& inputScalars, std::vector<int64_t>& length, float& uu, uint32_t osa_iter, uint32_t timestep, const af::array& mData, uint64_t m_size, Weighting& w_vec, AF_im_vectors& vec,
	ProjectorClass& proj, const int64_t subSum, const int64_t* pituus, const af::array& g = af::constant(0.f, 1, 1)) { // TODO vectorize ACOSEM_rhs
	if (inputScalars.verbose >= 3)
		mexPrint("Computing ACOSEM weight");
	int status = 0;
	uu = af::sum<float>(mData.as(f32));
	// ACOSEM_rhs is the sum of the forward projection A*x without the additive randoms/scatter term, so the same term has to be
	// removed from the data sum: uu = sum(y) - sum(r) for the subset
	if (!inputScalars.CT && timestep < w_vec.ACOSEMrandSum.size())
		uu -= w_vec.ACOSEMrandSum[timestep];
	af::array outputFP;
	if (inputScalars.projector_type != 6) {
		if (inputScalars.listmode == 0)
			outputFP = af::constant(0.f, m_size * inputScalars.nBins);
		else
			outputFP = af::constant(0.f, m_size);
		status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, timestep, length, g, m_size, proj, 0, pituus);
		if (status != 0)
			return -1;
	}
	else {
		outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[osa_iter + inputScalars.subsets * timestep]);
		forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[osa_iter + inputScalars.subsets * timestep], subSum, proj, 0, nullptr, timestep);
	}
	if (inputScalars.CT)
		w_vec.ACOSEM_rhs = af::sum<float>(af::exp(-outputFP));
	else
		w_vec.ACOSEM_rhs = af::sum<float>(outputFP);
	if (inputScalars.verbose >= 3)
		mexPrint("ACOSEM weight computed");
	return 0;
}

// The power method
// Defined in priors.h (which includes this file)
inline float separablePriorCurvature(const RecMethods& MethodList, const Weighting& w_vec, bool& unbounded);

inline int powerMethod(scalarStruct& inputScalars, Weighting& w_vec, std::vector<int64_t>& length, ProjectorClass& proj,
	AF_im_vectors& vec, const RecMethods& MethodList, const int64_t* pituus, const uint32_t timestep, const af::array& g = af::constant(0.f, 1, 1),
	float* F = nullptr, float* apuD = nullptr, const float* atten = nullptr, const af::array& PWLSData = af::array()) { // TODO: vectorize LCP, LCP2
	int status = 0;
	std::vector<af::array> Summ;
	af::array meanBP;
	uint64_t m_size = length[0];
	if (inputScalars.verbose > 0) {
		mexPrintBase("Starting power method for timestep %u\n", timestep);
        mexEval();
	}
	if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
		m_size = static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD) * length[0];
	std::vector<float> tauCP(inputScalars.nMultiVolumes + 1, 0.f);
	af::randomEngine r(AF_RANDOM_ENGINE_DEFAULT, 1);
	// The power method of the largeDim reconstruction, run for the main volume and for the other volumes, if any. The projections and the iterate of the
	// main volume are handled in chunks. The result is written to tauCP. The without filtering pass of the filtering preconditioners uses the same routine;
	// withoutFiltering only selects the wording of the verbose output and that the memory of the volumes is not counted a second time
	const auto largeDimPower = [&](const bool withoutFiltering) -> int {
		int status = 0;
		// Random initial vector, normalized over the whole volume (not per subvolume). It is drawn slice by slice, so that the random sequence, and
		// with it the computed step size, does not depend on the number of subvolumes. Nz[0] is the slice count of the current subvolume here, so
		// the number of slices is taken from the subvolume layout
		double normSq = 0.;
		const size_t sliceN = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]);
		const size_t nSlicesLD = (static_cast<size_t>(inputScalars.lDimStruct.cumDim[inputScalars.nChunks - 1]) +
			static_cast<size_t>(inputScalars.lDimStruct.imDim[inputScalars.nChunks - 1])) / sliceN;
		for (size_t ss = 0; ss < nSlicesLD; ss++) {
			const af::array startSlice = af::abs(af::randn(sliceN, f32, r));
			normSq += static_cast<double>(af::dot<float>(startSlice, startSlice));
			startSlice.host(&F[ss * sliceN]);
		}
		float scaleF = static_cast<float>(1. / std::sqrt(normSq));
		// The forward projection of the main volume, from the chunks of the host buffer F, added to outputFP. The iterate in F is unnormalized and
		// its global scale is scaleF, so the projection is scaled by scaleF before anything else is added to outputFP
		const auto mainFPSweep = [&](af::array& outputFP) -> int {
			int statusFP = 0;
			if (DEBUG) {
				mexPrint("Starting largeDim\n");
			}
			// Upload the chunks from host memory straight into the cached image (no device copy of the chunk). The forward projection is
			// linear, so the projection of the unnormalized iterate is scaled by scaleF after the sweep
			const bool directFP = largeDimDirectFP(inputScalars);
			// The backprojection sweep below re-creates im_os, so release the stale chunk
			if (directFP)
				vec.im_os[timestep][0] = af::array();
			for (int ii = 0; ii < inputScalars.nChunks; ii++) {
				// The image of the subvolume includes the neighboring slices (im_dim[0] covers them)
				largeDimFirstFP(inputScalars, proj, ii);
				const size_t chunkStartFP = largeDimChunkStartFP(inputScalars, ii);
				if (directFP) {
					statusFP = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, 0, pituus, &F[chunkStartFP]);
					if (statusFP != 0)
						return -1;
					continue;
				}
				vec.im_os[timestep][0] = af::array(inputScalars.im_dim[0], &F[chunkStartFP], afHost) * scaleF;
				statusFP = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, 0, pituus);
				if (statusFP != 0)
					return -1;
				// Return the chunk buffer to the device if the next chunk has a different size, so that only one stale size is cached
				if (largeDimNextSizeDiffersFP(inputScalars, ii)) {
					vec.im_os[timestep][0] = af::array();
					af::sync();
					af::deviceGC();
				}
			}
			largeDimLast(inputScalars, proj);
			if (directFP) {
				outputFP *= scaleF;
				outputFP.eval();
			}
			// The backprojection sweep re-creates the chunk image
			vec.im_os[timestep][0] = af::array();
			// The backprojection sweep does not read the forward projection image cache, and the next forward projection sweep re-creates it
			af::sync();
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
			if (inputScalars.FPType != 5 && !inputScalars.useBuffers)
				releaseFPImageCache(proj, 0);
#endif
			af::deviceGC();
			return 0;
		};
		// The backprojection of outputFP into the main volume and the update of the iterate in F and of its scale scaleF. The dot products of the
		// iterate and its backprojection, summed over the chunks, are returned in upper and lower
		const auto mainBPSweep = [&](af::array& outputFP, const int kk, float& upper, float& lower) -> int {
			int statusBP = 0;
			upper = 0.f;
			lower = 0.f;
			double normSqBP = 0.;
			// The backprojection itself does not read the image. The image is read by the image-based preconditioners 1, 2 and 4 and by the dot
			// products below, so if the preconditioners do not read it, the chunk is loaded unnormalized and the dot products are scaled instead
			const bool scaledIm = w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2] || w_vec.precondTypeIm[4];
			for (int ii = 0; ii < inputScalars.nChunks; ii++) {
				largeDimFirst(inputScalars, proj, ii);
				vec.im_os[timestep][0] = af::array(inputScalars.lDimStruct.imDim[ii], &F[inputScalars.lDimStruct.cumDim[ii]], afHost);
				if (scaledIm)
					vec.im_os[timestep][0] *= scaleF;
				// The measurement-domain input is the same for every subvolume, so its texture is filled for the first one only
				statusBP = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, 0, pituus, false, 0, true, ii == 0);
				if (statusBP != 0)
					return -1;
				if (w_vec.computeD)
					w_vec.D[DIndex(inputScalars, timestep)][0] = af::array(inputScalars.lDimStruct.imDim[ii], &apuD[inputScalars.lDimStruct.cumDim[ii]], afHost);
				statusBP = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[timestep][0], vec.im_os[timestep][0], proj, timestep, kk, 0);
				if (statusBP != 0)
					return -1;
				// The dot products of an unnormalized chunk are scaled to the normalized iterate
				const float dotScale = scaledIm ? 1.f : scaleF;
				upper += dotScale * af::dot<float>(vec.im_os[timestep][0], vec.rhs_os[timestep][0]);
				lower += dotScale * dotScale * af::dot<float>(vec.im_os[timestep][0], vec.im_os[timestep][0]);
				normSqBP += static_cast<double>(af::dot<float>(vec.rhs_os[timestep][0], vec.rhs_os[timestep][0]));
				vec.rhs_os[timestep][0].host(&F[inputScalars.lDimStruct.cumDim[ii]]);
			}
			largeDimLast(inputScalars, proj);
			af::deviceGC();
			// The stored iterate is unnormalized; it is normalized globally (scaleF) when loaded in the next iteration
			scaleF = static_cast<float>(1. / std::sqrt(normSqBP));
			return 0;
		};
		for (int kk = 0; kk < w_vec.powerIterations; kk++) {
			tauCP[0] = 0.f;
			af::array outputFP = af::constant(0.f, m_size * inputScalars.nBins);
			if (inputScalars.listmode && inputScalars.TOF)
				outputFP = af::constant(0.f, m_size);
			status = mainFPSweep(outputFP);
			if (status != 0)
				return -1;
			status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
			if (status != 0)
				return -1;
			float upper = 0.f, lower = 0.f;
			status = mainBPSweep(outputFP, kk, upper, lower);
			if (status != 0)
				return -1;
			tauCP[0] = upper * static_cast<float>(inputScalars.subsets) / lower;
			if (inputScalars.verbose >= 2 || DEBUG) {
				if (withoutFiltering)
					mexPrintBase("Largest eigenvalue for the main volume without filtering at iteration %d is %f\n", kk, tauCP[0]);
				else if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]))
					mexPrintBase("Largest eigenvalue at iteration %d with filtering is %f\n", kk, tauCP[0]);
				else
					mexPrintBase("Largest eigenvalue at iteration %d is %f\n", kk, tauCP[0]);
				mexEval();
			}
		}
		// Release what the power method left on the device. The main loop re-creates the chunk image and the backprojection output before reading them
		if (inputScalars.nMultiVolumes == 0 && largeDimReleasesArrays(MethodList)) {
			vec.im_os[timestep][0] = af::array();
			vec.rhs_os[timestep][0] = af::array();
		}
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
		af::sync();
		proj.releaseBPInputImage();
#endif
		af::deviceGC();
		if (inputScalars.nMultiVolumes > 0) {
			for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
				if (ii > 0 && ii % 2 == 0 && inputScalars.im_dim[ii] == inputScalars.im_dim[ii - 1])
					vec.im_os[timestep][ii] = vec.im_os[timestep][ii - 1];
				else
					vec.im_os[timestep][ii] = af::abs(af::randn(inputScalars.im_dim[ii], f32, r));
				vec.im_os[timestep][ii] = vec.im_os[timestep][ii] / af::norm(vec.im_os[timestep][ii]);
				// The memory of the volumes is counted once, in the pass that runs first
				if (!withoutFiltering)
					proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
				vec.im_os[timestep][ii].eval();
				if (DEBUG) {
					mexPrintBase("ii = %d\n", ii);
					mexEval();
				}
			}
			// The iteration is the same as with the regular volumes: the projection of the main volume (its iterate continues from the iterations
			// above) and of all the other volumes is summed, and every volume is updated from the backprojection of the sum. The step size of
			// the main volume is not recomputed
			for (int kk = 0; kk < w_vec.powerIterations; kk++) {
				proj.memSize += (sizeof(float) * m_size);
				af::array outputFP;
				if (inputScalars.projector_type == 6)
					outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[0]);
				else
					if (inputScalars.listmode && inputScalars.TOF)
						outputFP = af::constant(0.f, m_size);
					else
						outputFP = af::constant(0.f, m_size * inputScalars.nBins);
				status = mainFPSweep(outputFP);
				if (status != 0)
					return -1;
				for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
					if (inputScalars.projector_type == 6) {
						forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, ii, atten, timestep);
						outputFP.eval();
						outputFP = af::flat(outputFP);
					}
					else {
						status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, ii, pituus);
					}
					if (status != 0)
						return -1;
				}
				if (DEBUG) {
					mexPrintBase("m_size = %d\n", m_size);
					mexEval();
				}
				status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
				if (status != 0)
					return -1;
				computeIntegralImage(inputScalars, w_vec, length[0], outputFP, meanBP);
				float upper = 0.f, lower = 0.f;
				status = mainBPSweep(outputFP, kk, upper, lower);
				if (status != 0)
					return -1;
				for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++) {
					proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
					if (inputScalars.projector_type == 6)
						backprojectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
					else
						status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
					if (status != 0)
						return -1;
					tauCP[ii] = (af::dot<float>(vec.im_os[timestep][ii], vec.rhs_os[timestep][ii]) * static_cast<float>(inputScalars.subsets)) / (af::dot<float>(vec.im_os[timestep][ii], vec.im_os[timestep][ii]));
					vec.im_os[timestep][ii] = vec.rhs_os[timestep][ii].copy();
					vec.im_os[timestep][ii] /= af::norm(vec.im_os[timestep][ii]);
					vec.im_os[timestep][ii].eval();
					vec.rhs_os[timestep][ii].eval();
					if (inputScalars.verbose >= 2 || DEBUG) {
						if (withoutFiltering)
							mexPrintBase("Largest eigenvalue for volume %d without filtering at iteration %d is %f\n", ii, kk, tauCP[ii]);
						else
							mexPrintBase("Largest eigenvalue for volume %d at iteration %d is %f\n", ii, kk, tauCP[ii]);
						mexEval();
					}
					proj.memSize -= (sizeof(float) * inputScalars.im_dim[ii]);
				}
				proj.memSize -= (sizeof(float) * m_size);
			}
		}
		return 0;
	};
	if (!inputScalars.largeDim) {
		for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
			if (ii > 0 && ii % 2 == 0 && inputScalars.im_dim[ii] == inputScalars.im_dim[ii - 1])
				vec.im_os[timestep][ii] = vec.im_os[timestep][ii - 1];
			else
				vec.im_os[timestep][ii] = af::abs(af::randn(inputScalars.im_dim[ii], f32, r));
			vec.im_os[timestep][ii] = vec.im_os[timestep][ii] / af::norm(vec.im_os[timestep][ii]);
			proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
			vec.im_os[timestep][ii].eval();
			if (DEBUG) {
				mexPrintBase("ii = %d\n", ii);
				mexEval();
			}
		}
	}
	if (!inputScalars.largeDim) {
		for (int kk = 0; kk < w_vec.powerIterations; kk++) {
			proj.memSize += (sizeof(float) * m_size);
			af::array outputFP;
			if (inputScalars.projector_type == 6) {
				outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[0]);
				forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, 0, atten, timestep);
				outputFP.eval();
				outputFP = af::flat(outputFP);
			}
			else {
				if (inputScalars.listmode && inputScalars.TOF)
					outputFP = af::constant(0.f, m_size);
				else
					outputFP = af::constant(0.f, m_size * inputScalars.nBins);
				status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, 0, pituus);
			}
			if (status != 0)
				return -1;
			if (DEBUG) {
				mexPrintBase("m_size = %d\n", m_size);
				mexEval();
			}
			status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
			if (status != 0)
				return -1;
			if (inputScalars.PWLS) {
				// K = W^{1/2} A. With the diagonal preconditioner Sigma = sigma / (W^{1/2} M) the operator is A^T (W^{1/2} / M) A
				// (outputFP is already divided by M), otherwise A^T W A
				if (PWLSData.elements() != outputFP.elements()) {
					mexPrint("PWLS: the size of the measurement data does not match the forward projection in the power method");
					return -1;
				}
				const af::array wPWLS = PWLSWeights(af::flat(PWLSData), inputScalars);
				if (w_vec.precondTypeMeas[0])
					outputFP *= af::sqrt(wPWLS);
				else
					outputFP *= wPWLS;
				outputFP.eval();
			}
			computeIntegralImage(inputScalars, w_vec, length[0], outputFP, meanBP, 0);
			proj.memSize += (sizeof(float) * inputScalars.im_dim[0]);
			if (inputScalars.projector_type == 6)
				backprojectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, 0);
			else
				status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, 0, pituus);
			if (status != 0)
				return -1;
			status = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[timestep][0], vec.im_os[timestep][0], proj, timestep, kk, 0);
			if (status != 0)
				return -1;
			tauCP[0] = (af::dot<float>(vec.im_os[timestep][0], vec.rhs_os[timestep][0]) * static_cast<float>(inputScalars.subsets)) / (af::dot<float>(vec.im_os[timestep][0], vec.im_os[timestep][0]));
			vec.im_os[timestep][0] = vec.rhs_os[timestep][0].copy();
			vec.im_os[timestep][0] /= af::norm(vec.im_os[timestep][0]);
			vec.im_os[timestep][0].eval();
			vec.rhs_os[timestep][0].eval();
			if ((inputScalars.verbose >= 2 || DEBUG)) {
				mexPrintBase("Largest eigenvalue for the main volume at iteration %d is %f\n", kk, tauCP[0]);
				mexEval();
			}
			proj.memSize -= (sizeof(float) * inputScalars.im_dim[0]);
			proj.memSize -= (sizeof(float) * m_size);
		}
		if (inputScalars.nMultiVolumes > 0) {
			for (int kk = 0; kk < w_vec.powerIterations; kk++) {
				proj.memSize += (sizeof(float) * m_size);
				af::array outputFP;
				if (inputScalars.projector_type == 6)
					outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[0]);
				else
					if (inputScalars.listmode && inputScalars.TOF)
						outputFP = af::constant(0.f, m_size);
					else
						outputFP = af::constant(0.f, m_size * inputScalars.nBins);
				for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
					if (inputScalars.projector_type == 6) {
						forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, ii, atten, timestep);
						outputFP.eval();
						outputFP = af::flat(outputFP);
					}
					else {
						status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, ii, pituus);
					}
					if (status != 0)
						return -1;
				}
				if (DEBUG) {
					mexPrintBase("m_size = %d\n", m_size);
					mexEval();
				}
				status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
				if (status != 0)
					return -1;
				if (inputScalars.PWLS) {
					// K = W^{1/2} A. With the diagonal preconditioner Sigma = sigma / (W^{1/2} M) the operator is A^T (W^{1/2} / M) A
					// (outputFP is already divided by M), otherwise A^T W A
					if (PWLSData.elements() != outputFP.elements()) {
						mexPrint("PWLS: the size of the measurement data does not match the forward projection in the power method");
						return -1;
					}
					const af::array wPWLS = PWLSWeights(af::flat(PWLSData), inputScalars);
					if (w_vec.precondTypeMeas[0])
						outputFP *= af::sqrt(wPWLS);
					else
						outputFP *= wPWLS;
					outputFP.eval();
				}
				computeIntegralImage(inputScalars, w_vec, length[0], outputFP, meanBP, 0);
				for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
					proj.memSize += (sizeof(float) * inputScalars.im_dim[ii]);
					if (inputScalars.projector_type == 6)
						backprojectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
					else
						status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
					if (status != 0)
						return -1;
					if (ii == 0) {
						status = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[timestep][ii], vec.im_os[timestep][ii], proj, timestep, kk, ii);
						if (status != 0)
							return -1;
					}
					if (ii > 0)
						tauCP[ii] = (af::dot<float>(vec.im_os[timestep][ii], vec.rhs_os[timestep][ii]) * static_cast<float>(inputScalars.subsets)) / (af::dot<float>(vec.im_os[timestep][ii], vec.im_os[timestep][ii]));
					vec.im_os[timestep][ii] = vec.rhs_os[timestep][ii].copy();
					vec.im_os[timestep][ii] /= af::norm(vec.im_os[timestep][ii]);
					vec.im_os[timestep][ii].eval();
					vec.rhs_os[timestep][ii].eval();
					if ((inputScalars.verbose >= 2 || DEBUG) && ii > 0) {
						mexPrintBase("Largest eigenvalue for volume %d at iteration %d is %f\n", ii, kk, tauCP[ii]);
						mexEval();
					}
					proj.memSize -= (sizeof(float) * inputScalars.im_dim[ii]);
				}
				proj.memSize -= (sizeof(float) * m_size);
			}
		}
	} else {
		status = largeDimPower(false);
		if (status != 0)
			return -1;
	}
	w_vec.tauCP[timestep] = tauCP;
	uint32_t subsets = 1;
	if (!inputScalars.stochastic)
		subsets = inputScalars.subsets;
	if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]) && w_vec.filterIter < subsets * inputScalars.Niter) {
		bool apuM = false;
		bool apuI = false;
		if (w_vec.precondTypeMeas[1]) {
			apuM = w_vec.precondTypeMeas[1];
			w_vec.precondTypeMeas[1] = false;
		}
		else if (w_vec.precondTypeIm[5]) {
			apuI = w_vec.precondTypeIm[5];
			w_vec.precondTypeIm[5] = false;
		}
		if (inputScalars.largeDim) {
			status = largeDimPower(true);
			if (status != 0)
				return -1;
		}
		else {
			for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
				if (ii > 0 && ii % 2 == 0 && inputScalars.im_dim[ii] == inputScalars.im_dim[ii - 1])
					vec.im_os[timestep][ii] = vec.im_os[timestep][ii - 1];
				else
					vec.im_os[timestep][ii] = af::abs(af::randn(inputScalars.im_dim[ii], f32, r));
				vec.im_os[timestep][ii] = vec.im_os[timestep][ii] / af::norm(vec.im_os[timestep][ii]);
			}
			for (int kk = 0; kk < w_vec.powerIterations; kk++) {
				af::array outputFP;
				if (inputScalars.projector_type == 6) {
					outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[0]);
					forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, 0, atten, timestep);
					outputFP.eval();
					outputFP = af::flat(outputFP);
				}
				else {
					if (inputScalars.listmode && inputScalars.TOF)
						outputFP = af::constant(0.f, m_size);
					else
						outputFP = af::constant(0.f, m_size * inputScalars.nBins);
					status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, 0, pituus);
				}
				if (status != 0)
					return -1;
				if (DEBUG) {
					mexPrint("Power forward projection complete\n");
					mexEval();
				}
				status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
				if (status != 0)
					return -1;
				computeIntegralImage(inputScalars, w_vec, length[0], outputFP, meanBP, 0);
				if (inputScalars.projector_type == 6)
					backprojectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, 0);
				else
					status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, 0, pituus);
				if (status != 0)
					return -1;
				status = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[timestep][0], vec.im_os[timestep][0], proj, timestep, kk, 0);
				if (status != 0)
					return -1;
				tauCP[0] = (af::dot<float>(vec.im_os[timestep][0], vec.rhs_os[timestep][0]) * static_cast<float>(inputScalars.subsetsUsed)) / (af::dot<float>(vec.im_os[timestep][0], vec.im_os[timestep][0]));
				vec.im_os[timestep][0] = vec.rhs_os[timestep][0].copy();
				vec.im_os[timestep][0] /= af::norm(vec.im_os[timestep][0]);
				vec.im_os[timestep][0].eval();
				vec.rhs_os[timestep][0].eval();
				if (inputScalars.verbose >= 2 || DEBUG) {
					mexPrintBase("Largest eigenvalue for the main volume without filtering at iteration %d is %f\n", kk, tauCP[0]);
					mexEval();
				}
			}
		}
		if (inputScalars.nMultiVolumes > 0 && !inputScalars.largeDim) {
			for (int kk = 0; kk < w_vec.powerIterations; kk++) {
				af::array outputFP;
				if (inputScalars.projector_type == 6)
					outputFP = af::constant(0.f, inputScalars.nRowsD, inputScalars.nColsD, length[0]);
				else
					if (inputScalars.listmode && inputScalars.TOF)
						outputFP = af::constant(0.f, m_size);
					else
						outputFP = af::constant(0.f, m_size * inputScalars.nBins);
				for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
					if (inputScalars.projector_type == 6) {
						forwardProjectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, ii, atten, timestep);
						outputFP.eval();
						outputFP = af::flat(outputFP);
					}
					else {
						status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, 0, timestep, length, g, m_size, proj, ii, pituus);
					}
					if (status != 0)
						return -1;
					if (DEBUG) {
						mexPrint("Power forward projection complete\n");
						mexEval();
					}
				}
				status = applyMeasPreconditioning(w_vec, inputScalars, outputFP, proj, timestep);
				if (status != 0)
					return -1;
				computeIntegralImage(inputScalars, w_vec, length[0], outputFP, meanBP, 0);
				for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
					if (inputScalars.projector_type == 6)
						backprojectionType6(outputFP, w_vec, vec, inputScalars, length[0], 0, proj, timestep, 0, 0, 0, 0, ii);
					else
						status = backwardProjectionAFOpenCL(vec, inputScalars, w_vec, MethodList, outputFP, 0, timestep, length, m_size, meanBP, g, proj, false, ii, pituus);
					if (status != 0)
						return -1;
					if (ii == 0) {
						status = applyImagePreconditioning(w_vec, inputScalars, vec.rhs_os[timestep][ii], vec.im_os[timestep][ii], proj, timestep, kk, ii);
						if (status != 0)
							return -1;
					}
					if (ii > 0)
						tauCP[ii] = (af::dot<float>(vec.im_os[timestep][ii], vec.rhs_os[timestep][ii]) * static_cast<float>(inputScalars.subsets)) / (af::dot<float>(vec.im_os[timestep][ii], vec.im_os[timestep][ii]));
					vec.im_os[timestep][ii] = vec.rhs_os[timestep][ii].copy();
					vec.im_os[timestep][ii] /= af::norm(vec.im_os[timestep][ii]);
					vec.im_os[timestep][ii].eval();
					vec.rhs_os[timestep][ii].eval();
					if (inputScalars.verbose >= 2 || DEBUG) {
						mexPrintBase("Largest eigenvalue for volume %d without filtering at iteration %d is %f\n", ii, kk, tauCP[ii]);
						mexEval();
					}
				}
			}
		}
        w_vec.tauCP2[timestep] = tauCP;
		if (apuM) {
			w_vec.precondTypeMeas[1] = apuM;
		}
		else if (apuI) {
			w_vec.precondTypeIm[5] = apuI;
		}
	}
	// The proximal TV and TGV priors are a part of the linear operator of PDHG, with their own dual step size (sigma2CP)
	// The primal step size thus has to fulfill tau * (sigma * ||A||^2 + sigma2 * ||D||^2) <= 1, where D is the operator of the prior
	// ||D||^2 <= 12 for the 3D gradient (4 per dimension) and <= 16 for the TGV operator [grad, -I; 0, symmetrized derivative]
	// The priors are computed only for the main volume
	float proxPriorNorm = 0.f;
	if (MethodList.CPType && (MethodList.ProxTGV || MethodList.TGV))
		proxPriorNorm = 16.f;
	else if (MethodList.CPType && MethodList.ProxTV)
		proxPriorNorm = 12.f;
	// Condat-Vu step condition with an explicit prior gradient for the PDHG family: 1/tau >= sigma*L_A + beta*L_R/2.
	// FISTA and FISTAL1 take no smooth prior. L_R is bounded by the same Gershgorin bound used for the SPS / preconditioner type 6 step.
	// Priors without a known bound keep the previous step size. Validated on CT 2026-11: without this, PDHG with the
	// measurement preconditioner diverged with quadratic beta >= 1e4, and without it at beta >= 1e5.
	float smoothPriorTerm = 0.f;
	if (w_vec.beta > 0.f && MethodList.CPType) {
		bool unboundedPrior = false;
		const float kappa = separablePriorCurvature(MethodList, w_vec, unboundedPrior);
		if (!unboundedPrior && kappa > 0.f)
			smoothPriorTerm = 0.5f * w_vec.beta * kappa;
	}
	if (inputScalars.verbose >= 2 && smoothPriorTerm > 0.f)
		mexPrintBase("Prior curvature term added to the primal step: %f\n", smoothPriorTerm);
	for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
		proj.memSize -= (sizeof(float) * inputScalars.im_dim[ii]);
		w_vec.sigmaCP[timestep][ii] = 1.f;
		if (ii > 0)
			w_vec.sigma2CP[timestep][ii] = 1.f;
		if (inputScalars.verbose > 0) {
			if (ii == 0) {
				if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]))
					mexPrintBase("Largest eigenvalue for main volume with filtering is %f\n", w_vec.tauCP[timestep][ii]);
				else
					mexPrintBase("Largest eigenvalue for main volume is %f\n", w_vec.tauCP[timestep][ii]);
				if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]) && w_vec.filterIter < inputScalars.subsets * inputScalars.Niter)
					mexPrintBase("Largest eigenvalue for main volume without filtering is %f\n", w_vec.tauCP2[timestep][ii]);
			}
			else {
				if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]))
					mexPrintBase("Largest eigenvalue for volume %d with filtering is %f\n", ii, w_vec.tauCP[timestep][ii]);
				else
					mexPrintBase("Largest eigenvalue for volume %d is %f\n", ii, w_vec.tauCP[timestep][ii]);
				if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]) && w_vec.filterIter < inputScalars.subsets * inputScalars.Niter)
					mexPrintBase("Largest eigenvalue for volume %d without filtering is %f\n", ii, w_vec.tauCP2[timestep][ii]);
			}
			mexEval();
		}
		w_vec.LCP[timestep].emplace_back(w_vec.tauCP[timestep][ii]);
		const float priorTerm = (ii == 0) ? (w_vec.sigma2CP[timestep][ii] * proxPriorNorm + smoothPriorTerm) : 0.f;
		w_vec.tauCP[timestep][ii] = 1.f / (w_vec.sigmaCP[timestep][ii] * w_vec.tauCP[timestep][ii] + priorTerm);
		if (w_vec.filterIter > 0 && (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5])) {
			w_vec.LCP2[timestep].emplace_back(w_vec.tauCP2[timestep][ii]);
			w_vec.tauCP2[timestep][ii] = 1.f / (w_vec.sigmaCP[timestep][ii] * w_vec.tauCP2[timestep][ii] + priorTerm);
		}
	}
	return 0;
}

// Allocate vectors for proximal TV, TGV and PDHG
inline void initializeProxPriors(const RecMethods& MethodList, const scalarStruct& inputScalars, AF_im_vectors& vec, const uint32_t timestep) {
	if (MethodList.ProxTV || MethodList.ProxTGV) {
		vec.qProxTV.resize(3);
		std::fill(vec.qProxTV.begin(), vec.qProxTV.end(), af::constant(0.f, static_cast<dim_t>(inputScalars.NxPrior) * static_cast<dim_t>(inputScalars.NyPrior) * static_cast<dim_t>(inputScalars.NzPrior)));
		for (int kk = 0; kk < vec.qProxTV.size(); kk++) {
			vec.qProxTV[kk].eval();
		}
	}
	if (MethodList.ProxTGV) {
		if (inputScalars.TGV2D) {
			vec.vProxTGV.resize(2);
			vec.qProxTGV.resize(3);
		}
		else {
			vec.vProxTGV.resize(3);
			vec.qProxTGV.resize(6);
		}
		std::fill(vec.qProxTGV.begin(), vec.qProxTGV.end(), af::constant(0.f, static_cast<dim_t>(inputScalars.NxPrior) * static_cast<dim_t>(inputScalars.NyPrior) * static_cast<dim_t>(inputScalars.NzPrior)));
		std::fill(vec.vProxTGV.begin(), vec.vProxTGV.end(), af::constant(0.f, static_cast<dim_t>(inputScalars.NxPrior) * static_cast<dim_t>(inputScalars.NyPrior) * static_cast<dim_t>(inputScalars.NzPrior)));
		for (int kk = 0; kk < vec.qProxTGV.size(); kk++) {
			vec.qProxTGV[kk].eval();
		}
		for (int kk = 0; kk < vec.vProxTGV.size(); kk++) {
			vec.vProxTGV[kk].eval();
		}
	}
	if (MethodList.CPType && inputScalars.adaptiveType >= 1)
		vec.rhsCP[timestep].resize(inputScalars.nMultiVolumes + 1);
}

// Transfer memory control back to ArrayFire
inline void transferControl(AF_im_vectors& vec, const scalarStruct& inputScalars, const af::array& g, const Weighting& w_vec, const uint32_t timestep, const uint8_t compute_norm_matrix = 2, const uint8_t no_norm = 1,
	const uint32_t osa_iter = 0, const int ii = 0) {
	// Sensitivity image slot for this timestep: 0 for a shared sensitivity image (the common case, and
	// always for Nt == 1), or the real timestep when inputScalars.sensPerTimestep requires a separate
	// slot per timestep (see reconstructionAF.h). When the caller passed no_norm == 1 because this
	// timestep's backprojection did not (re)compute the sensitivity image (shared-image case, timestep
	// other than the one that owns it for this subset), the no_norm == 0u guards below skip finalizing
	// it again -- only the unlock() runs, releasing the lock transferSensitivityImage took to pass the
	// (untouched) image to the backprojection kernel.
	const uint32_t sIdx = inputScalars.sensPerTimestep ? timestep : 0u;
	if (compute_norm_matrix == 1u) {
		vec.Summ[sIdx][ii][0].unlock();
		if (no_norm == 0u) {
#if defined(OPENCL) || defined(METAL)
			if (inputScalars.atomic_64bit)
				vec.Summ[sIdx][ii][0] = vec.Summ[sIdx][ii][0].as(f32) / TH;
			else if (inputScalars.atomic_32bit)
				vec.Summ[sIdx][ii][0] = vec.Summ[sIdx][ii][0].as(f32) / TH32;
#endif
			if (inputScalars.use_psf) {
				vec.Summ[sIdx][ii][0] = computeConvolution(vec.Summ[sIdx][ii][0], g, inputScalars, w_vec, 1, ii);
			}
			// Prevent division by zero
			vec.Summ[sIdx][ii][0](vec.Summ[sIdx][ii][0] < inputScalars.epps) = inputScalars.epps;
			vec.Summ[sIdx][ii][0].eval();
			if (DEBUG) {
				mexPrint("Sens image steps 1 done\n");
			}
		}
	}
	else if (compute_norm_matrix == 2) {
		vec.Summ[sIdx][ii][osa_iter].unlock();
		if (no_norm == 0u) {
#if defined(OPENCL) || defined(METAL)
			if (inputScalars.atomic_64bit) {
				vec.Summ[sIdx][ii][osa_iter] = vec.Summ[sIdx][ii][osa_iter].as(f32) / TH;
			}
			else if (inputScalars.atomic_32bit) {
				vec.Summ[sIdx][ii][osa_iter] = vec.Summ[sIdx][ii][osa_iter].as(f32) / TH32;
			}
#endif
			if (inputScalars.use_psf) {
				vec.Summ[sIdx][ii][osa_iter] = computeConvolution(vec.Summ[sIdx][ii][osa_iter], g, inputScalars, w_vec, 1, ii);
			}
			vec.Summ[sIdx][ii][osa_iter](vec.Summ[sIdx][ii][osa_iter] < inputScalars.epps) = inputScalars.epps;
			vec.Summ[sIdx][ii][osa_iter].eval();
			if (DEBUG) {
				mexPrint("Sens image steps 2 done\n");
			}
			if (DEBUG) {
				mexPrintBase("inputScalars.epps = %f\n", inputScalars.epps);
				mexPrintBase("min(Summ) = %f\n", af::min<float>(vec.Summ[sIdx][ii][osa_iter]));
				mexEval();
			}
		}
	}
	if (DEBUG && inputScalars.atomic_64bit) {
		mexPrintBase("min(rhs_os) = %d\n", af::min<int64_t>(vec.rhs_os[timestep][ii]));
		mexPrintBase("inputScalars.atomic_64bit = %d\n", inputScalars.atomic_64bit);
		mexEval();
	}
}

// Relative sensitivity threshold of the CT OSEM guard (see guardCTOSEMSensitivity): voxels whose blurred sensitivity is at most this fraction of the
// maximum of the sensitivity image are treated as voxels without sensitivity when a PSF is used. The round-off of the ArrayFire convolution with
// large kernels is about 3e-7 of the image maximum, so the value has to be clearly above that. It is also far below the sensitivity of any voxel that
// is covered by a meaningful part of the rays
#define CT_OSEM_SENS_REL 1e-6f

// Guard of the CT OSEM-family updates (OSEM, ROSEM, OSL-OSEM, ROSEM-MAP, COSEM variants) against voxels with (near) zero sensitivity when a PSF is used.
// The numerator and the sensitivity image of these updates are both backprojections and the update divides one by the other. Without a PSF a voxel
// that no ray covers has exactly zero in both, the sensitivity is then raised to epps, the update gives zero and the positivity constraint sets the
// voxel to epps. With a PSF the blurred backprojections are not exactly zero in such voxels (the convolution of larger kernels has round-off of
// about 1e-7 of the maximum, also negative values, different on each backend) and the ratio of two such values is meaningless (it can reach 1e4
// and grows with the iterations). Voxels with a sensitivity of at most max(epps, CT_OSEM_SENS_REL * max(sensitivity)) are therefore handled exactly
// like voxels without sensitivity: the sensitivity is set to epps and the numerator (backprojection) to zero. Each volume of a multi-resolution
// reconstruction uses its own maximum. Without a PSF nothing is changed, so that voxels that have no sensitivity but a nonzero numerator keep
// behaving as before. Has to be called after transferControl, i.e. when the sensitivity image and the backprojection are final
inline void guardCTOSEMSensitivity(AF_im_vectors& vec, const scalarStruct& inputScalars, const uint32_t timestep, const uint8_t compute_norm_matrix,
	const uint32_t osa_iter, const int ii = 0) {
	if (compute_norm_matrix != 1u && compute_norm_matrix != 2u)
		return;
	const uint32_t sIdx = inputScalars.sensPerTimestep ? timestep : 0u;
	af::array& Sens = compute_norm_matrix == 1u ? vec.Summ[sIdx][ii][0] : vec.Summ[sIdx][ii][osa_iter];
	// The sensitivity image is a float image only after transferControl has finalized it
	if (!inputScalars.use_psf || Sens.type() != f32)
		return;
	const float thr = std::max(inputScalars.epps, CT_OSEM_SENS_REL * af::max<float>(Sens));
	const af::array guarded = Sens <= thr;
	Sens = af::select(guarded, inputScalars.epps, Sens);
	Sens.eval();
	af::array& rhs = vec.rhs_os[timestep][ii];
	const dim_t nRekos = rhs.elements() / guarded.elements();
	if (nRekos > 1)
		rhs = af::select(af::tile(guarded, static_cast<unsigned int>(nRekos)), 0.0, rhs);
	else
		rhs = af::select(guarded, 0.0, rhs);
	rhs.eval();
}
