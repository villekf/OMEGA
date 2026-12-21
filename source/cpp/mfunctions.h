/*************************************************************************************************************************************************
* MATLAB/Octave related functions.
* This file contains functions to load data from MATLAB/Octave structs.
*
* Copyright (C) 2023-2024 Ville-Veikko Wettenhovi, Niilo Saarlemo
*
* This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
*
* This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
*************************************************************************************************************************************************/
#pragma once
#include "structs.h"
#include <cmath>

inline void loadInput(scalarStruct& inputScalars, const mxArray* options, const int type = -1) {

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

	if (type == 1)
		inputScalars.BPType = 0;
	else if (type == 2)
		inputScalars.FPType = 0;

    inputScalars.useHalf = getScalarBool(options, 0, "useHalf");
	inputScalars.det_per_ring = getScalarUInt32(options, 0, "det_per_ring");
	inputScalars.rings = getScalarUInt32(options, 0, "rings");
	inputScalars.global_factor = getScalarFloat(options, 0, "global_correction_factor");
	inputScalars.flat = getScalarFloat(options, 0, "flat");
	inputScalars.useMAD = getScalarBool(options, 0, "useMAD");
	inputScalars.useImages = getScalarBool(options, 0, "useImages");
	inputScalars.listmode = getScalarUInt8(options, 0, "listmode");
	inputScalars.indexBased = getScalarBool(options, 0, "useIndexBasedReconstruction");
	inputScalars.relaxScaling = getScalarBool(options, 0, "relaxationScaling");
	inputScalars.computeRelaxation = getScalarBool(options, 0, "computeRelaxationParameters");
	inputScalars.computeSensImag = getScalarBool(options, 0, "compute_sensitivity_image");
	const int sensitivityWeightsField = mxGetFieldNumber(options, "sensitivityViewWeights");
	if (sensitivityWeightsField >= 0) {
		const mxArray* sensitivityWeights = mxGetField(options, 0, "sensitivityViewWeights");
		if (sensitivityWeights && !mxIsEmpty(sensitivityWeights)) {
			if (!mxIsSingle(sensitivityWeights) || mxIsComplex(sensitivityWeights))
				mexErrMsgTxt("sensitivityViewWeights must be a real single-precision matrix.");
			const size_t count = mxGetNumberOfElements(sensitivityWeights);
			const float* values = getSingles(options, "sensitivityViewWeights");
			inputScalars.sensitivityViewWeights.assign(values, values + count);
		}
	}
	inputScalars.CT = getScalarBool(options, 0, "CT");
	inputScalars.atomic_32bit = getScalarBool(options, 0, "use_32bit_atomics");
#ifdef CPU
	// The CPU backend accumulates in float, integer atomics are GPU-only
	inputScalars.atomic_32bit = false;
#endif
	inputScalars.scatter = static_cast<uint32_t>(getScalarBool(options, 0, "additionalCorrection"));
	inputScalars.CTAttenuation = getScalarBool(options, 0, "CT_attenuation");
	inputScalars.largeDim = getScalarBool(options, 0, "largeDim");
	// Optional field, 0 (not set) uses 32 largeDim subvolumes, without largeDim a value above one is the number of forward projection z-slabs
	inputScalars.nChunks = 0U;
	if (mxGetFieldNumber(options, "nChunks") >= 0)
		inputScalars.nChunks = getScalarUInt32(options, 0, "nChunks");
	if (mxGetFieldNumber(options, "usingLinearizedData") >= 0)
		inputScalars.usingLinearizedData = getScalarBool(options, 0, "usingLinearizedData");
	inputScalars.loadTOF = getScalarBool(options, 0, "loadTOF");
	// TOF-resolved randoms/scatter (optional field, set by loadCorrections), the default is a non-TOF additive term
	if (mxGetFieldNumber(options, "randomsTOF") >= 0)
		inputScalars.randomsTOF = getScalarBool(options, 0, "randomsTOF");
	inputScalars.storeResidual = getScalarBool(options, 0, "storeResidual");
	// CT PWLS data term (optional fields)
	if (mxGetFieldNumber(options, "PWLS") >= 0)
		inputScalars.PWLS = getScalarBool(options, 0, "PWLS");
	if (mxGetFieldNumber(options, "PWLSElectronicNoise") >= 0)
		inputScalars.PWLSElectronicNoise = getScalarFloat(options, 0, "PWLSElectronicNoise");
	// Number of iterations at whose start the CT curvature preconditioner is refreshed (optional field)
	if (mxGetFieldNumber(options, "curvatureRefresh") >= 0)
		inputScalars.curvatureRefresh = getScalarUInt32(options, 0, "curvatureRefresh");
	inputScalars.FISTAAcceleration = getScalarBool(options, 0, "FISTA_acceleration");
	inputScalars.stochastic = getScalarBool(options, 0, "stochasticSubsetSelection");
	if (inputScalars.scatter == 1U) {
		// Non-subtracted (multiplicative) scatter/general correction data is merged into corrVector
		// on the MATLAB side (reconstructions_main.m) and passed as a plain (non-cell) single array
		// concatenated across all timesteps, exactly like Sin/SinM. ScatterC itself is NOT read here
		// (reading it as a cell here while OpenCL_matrixfree.cpp read it as a plain array was the
		// cause of the previous silent no-op/segfault).
		const int corrVectorFieldNum = mxGetFieldNumber(options, "corrVector");
		const mxArray* corrVectorArr = (corrVectorFieldNum >= 0) ? mxGetField(options, 0, "corrVector") : nullptr;
		if (corrVectorArr == nullptr || mxGetNumberOfElements(corrVectorArr) == 0 || !mxIsSingle(corrVectorArr))
			mexErrMsgTxt("additionalCorrection is enabled, but corrVector is missing, empty, or not of type single.");
		// Keep the total element count: the projector uses it to distinguish a shared one-frame
		// correction from frame-concatenated data and validates the matching pituus boundaries.
		inputScalars.size_scat = mxGetNumberOfElements(corrVectorArr);
	}
	inputScalars.PET = getScalarBool(options, 0, "PET");
	inputScalars.CT = getScalarBool(options, 0, "CT");
	inputScalars.SPECT = getScalarBool(options, 0, "SPECT");
	if (inputScalars.SPECT) {
		const int gFilterFieldNumber = mxGetFieldNumber(options, "gFilter");
		const mxArray* gFilterField = gFilterFieldNumber >= 0 ? mxGetField(options, 0, "gFilter") : nullptr;
		const bool hasProvidedFilter = gFilterField && !mxIsEmpty(gFilterField);
		const bool pureODRTProjector = inputScalars.projector_type == 2U ||
			inputScalars.projector_type == 12U || inputScalars.projector_type == 21U ||
			inputScalars.projector_type == 22U;
		// `gFilter` is the public input for either pure projector family, but
		// the stored representations differ: type 6 applies a depth-shifted
		// image-grid convolution kernel, while ODRT samples ray-local
		// (u, v, depth) values using explicit mm spacing and direct weights.
		// A hybrid needs both representations; keep its legacy type-6 filter
		// interpretation and leave the ODRT direction on its analytic path.
		if (hasProvidedFilter && !pureODRTProjector && inputScalars.projector_type != 6U &&
			inputScalars.projector_type != 16U && inputScalars.projector_type != 26U &&
			inputScalars.projector_type != 61U && inputScalars.projector_type != 62U &&
			inputScalars.projector_type != 66U)
			mexErrMsgTxt("A custom SPECT ODRT gFilter is supported only for projector types 2, 12, 21, and 22.");
	}
	inputScalars.pitch = getScalarBool(options, 0, "pitch");
	inputScalars.enforcePositivity = getScalarBool(options, 0, "enforcePositivity");
	inputScalars.multiResolution = getScalarBool(options, 0, "useMultiResolutionVolumes");
    inputScalars.storeMultiResolution = getScalarBool(options, 0, "storeMultiResolution");
	inputScalars.nMultiVolumes = getScalarUInt32(options, 0, "nMultiVolumes");
	if (inputScalars.attenuation_correction && inputScalars.multiResolution && inputScalars.nMultiVolumes > 0 &&
		inputScalars.SPECT && inputScalars.CTAttenuation) {
		if (inputScalars.projector_type != 1 && inputScalars.projector_type != 2 && inputScalars.projector_type != 6 && inputScalars.projector_type != 11 &&
			inputScalars.projector_type != 21 && inputScalars.projector_type != 22)
			mexErrMsgTxt("Multi-resolution image-domain attenuation requires SPECT Siddon, orthogonal, or rotation-based projectors (types 1, 2, 6, 11, 21, or 22).");
#if defined(CPU)
		mexErrMsgTxt("Multi-resolution image-domain attenuation is not implemented by the native C++ CPU projector.");
#endif
		// The Siddon and orthogonal paths consume a packed fine/coarse attenuation map
		// described by explicit grid metadata. Type 6 instead consumes one dense map
		// covering the union of the image volumes and resamples it per volume.
		if (inputScalars.projector_type != 6) {
		const char* metadataFields[] = {
			"imageAttenuationGridDims", "imageAttenuationGridSpacing", "imageAttenuationGridOrigin"
		};
		const int dimsField = mxGetFieldNumber(options, metadataFields[0]);
		const int spacingField = mxGetFieldNumber(options, metadataFields[1]);
		const int originField = mxGetFieldNumber(options, metadataFields[2]);
		if (dimsField < 0 || spacingField < 0 || originField < 0)
			mexErrMsgTxt("Multi-resolution image-domain attenuation requires full-FOV attenuation grid metadata.");

		const mxArray* dimsArray = mxGetField(options, 0, metadataFields[0]);
		const mxArray* spacingArray = mxGetField(options, 0, metadataFields[1]);
		const mxArray* originArray = mxGetField(options, 0, metadataFields[2]);
		if (!dimsArray || !mxIsUint32(dimsArray) || mxIsComplex(dimsArray) || mxGetM(dimsArray) != 2 || mxGetN(dimsArray) != 3 ||
			!spacingArray || !mxIsSingle(spacingArray) || mxIsComplex(spacingArray) || mxGetM(spacingArray) != 2 || mxGetN(spacingArray) != 3 ||
			!originArray || !mxIsSingle(originArray) || mxIsComplex(originArray) || mxGetM(originArray) != 2 || mxGetN(originArray) != 3)
			mexErrMsgTxt("Image attenuation grid dimensions must be 2x3 uint32 arrays; spacing and origin must be 2x3 single arrays.");

		// MATLAB stores 2x3 arrays column-major (fineX, coarseX, fineY, ...).
		// The projector ABI stores each grid as a consecutive x/y/z triplet.
		const uint32_t* dimsValues = static_cast<const uint32_t*>(mxGetData(dimsArray));
		const float* spacingValues = static_cast<const float*>(mxGetData(spacingArray));
		const float* originValues = static_cast<const float*>(mxGetData(originArray));
		for (uint32_t grid = 0; grid < 2; ++grid) {
			for (uint32_t axis = 0; axis < 3; ++axis) {
				const uint32_t sourceIndex = grid + 2U * axis;
				const uint32_t targetIndex = grid * 3U + axis;
				inputScalars.imageAttenuationGridDims[targetIndex] = dimsValues[sourceIndex];
				inputScalars.imageAttenuationGridSpacing[targetIndex] = spacingValues[sourceIndex];
				inputScalars.imageAttenuationGridOrigin[targetIndex] = originValues[sourceIndex];
				if (dimsValues[sourceIndex] == 0U || !(spacingValues[sourceIndex] > 0.f) ||
					!std::isfinite(spacingValues[sourceIndex]) || !std::isfinite(originValues[sourceIndex]))
					mexErrMsgTxt("Image attenuation grid dimensions, spacing, or origin are invalid.");
			}
		}
		const uint64_t fineSize = static_cast<uint64_t>(inputScalars.imageAttenuationGridDims[0]) *
			inputScalars.imageAttenuationGridDims[1] * inputScalars.imageAttenuationGridDims[2];
		const uint64_t coarseSize = static_cast<uint64_t>(inputScalars.imageAttenuationGridDims[3]) *
			inputScalars.imageAttenuationGridDims[4] * inputScalars.imageAttenuationGridDims[5];
		const uint64_t frameStride = fineSize + coarseSize;
		const bool staticMapSize = inputScalars.size_atten == frameStride;
		const bool dynamicMapSize = inputScalars.Nt > 1 &&
			inputScalars.size_atten == frameStride * static_cast<uint64_t>(inputScalars.Nt);
		if (!staticMapSize && !dynamicMapSize)
			mexErrMsgTxt("The packed multi-resolution attenuation data do not match the fine/coarse grids and timeframe count.");
		}
	}
	if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
		inputScalars.meanFP = getScalarBool(options, 0, "meanFP");
		inputScalars.meanBP = getScalarBool(options, 0, "meanBP");
	}
	inputScalars.maskBP = getScalarBool(options, 0, "useMaskBP");
	inputScalars.maskFP = getScalarBool(options, 0, "useMaskFP");
	if (type == 1)
		inputScalars.maskBP = false;
	else if (type == 2 && inputScalars.FPType > 3)
		inputScalars.maskFP = false;
	inputScalars.maskPriorOnly = !inputScalars.maskBP && mxGetFieldNumber(options, "usePriorMask") >= 0 && getScalarBool(options, 0, "usePriorMask");
	inputScalars.offset = getScalarBool(options, 0, "offsetCorrection");
	// Square root of the offset redundancy weights on both the forward and backward projection (decided on the MATLAB side)
	inputScalars.offsetSqrt = inputScalars.offset && mxGetFieldNumber(options, "offsetSqrt") >= 0 && getScalarBool(options, 0, "offsetSqrt");
	if (inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
		inputScalars.orthXY = getScalarBool(options, 0, "orthTransaxial");
		inputScalars.orthZ = getScalarBool(options, 0, "orthAxial");
		if (inputScalars.BPType == 3 || inputScalars.FPType == 3)
			inputScalars.cylRadiusProj3 = getScalarFloat(options, 0, "tube_radius");
	}
	if (inputScalars.offset)
		inputScalars.T = getSingles(options, "OffsetLimit");
	inputScalars.nProjections = getScalarInt64(options, 0, "nProjections");
	inputScalars.subsetType = getScalarUInt32(options, 0, "subset_type");
	inputScalars.d_Scale4.resize(inputScalars.nMultiVolumes + 1);
	inputScalars.dSize.resize(inputScalars.nMultiVolumes + 1);
	inputScalars.d_Scale.resize(inputScalars.nMultiVolumes + 1);
	if (inputScalars.FPType == 4 || inputScalars.FPType == 5 || inputScalars.BPType == 4 || inputScalars.BPType == 5) {
		inputScalars.dL = getScalarFloat(options, 0, "dL");
		
		float* dScaleX4 = getSingles(options, "dScaleX4");
		float* dScaleY4 = getSingles(options, "dScaleY4");
		float* dScaleZ4 = getSingles(options, "dScaleZ4");
		float* dSizeX = nullptr, * dSizeY = nullptr, * dScaleX = nullptr, * dScaleY = nullptr, * dScaleZ = nullptr;
		if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
			dSizeX = getSingles(options, "dSizeX");
			dSizeY = getSingles(options, "dSizeY");
			dScaleX = getSingles(options, "dScaleX");
			dScaleY = getSingles(options, "dScaleY");
			dScaleZ = getSingles(options, "dScaleZ");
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
					inputScalars.dSizeBP.x = getScalarFloat(options, 0, "dSizeXBP");
					inputScalars.dSizeBP.y = getScalarFloat(options, 0, "dSizeZBP");
				}
			}
		}
	}
	if (!inputScalars.CT && !inputScalars.SPECT)
		inputScalars.nLayers = getScalarUInt32(options, 0, "nLayers");
	inputScalars.Nf = getScalarUInt32(options, 0, "Nf");
	inputScalars.useExtendedFOV = getScalarBool(options, 0, "useEFOV");
	if (inputScalars.useExtendedFOV)
		inputScalars.eFOV = mxGetNumberOfElements(getField(options, 0, "eFOVIndices")) > 1;
	inputScalars.useParallelBeam = getScalarBool(options, 0, "useParallelBeam");
	inputScalars.useHelical = getScalarBool(options, 0, "useHelical");
	inputScalars.NxOrig = getScalarUInt32(options, 0, "NxOrig");
	inputScalars.NyOrig = getScalarUInt32(options, 0, "NyOrig");
	inputScalars.NzOrig = getScalarUInt32(options, 0, "NzOrig");
	inputScalars.NxPrior = getScalarUInt32(options, 0, "NxPrior");
	inputScalars.NyPrior = getScalarUInt32(options, 0, "NyPrior");
	inputScalars.NzPrior = getScalarUInt32(options, 0, "NzPrior");
	inputScalars.TGV2D = getScalarBool(options, 0, "use2DTGV");
	inputScalars.adaptiveType = getScalarUInt32(options, 0, "PDAdaptiveType");
	inputScalars.storeFP = getScalarBool(options, 0, "storeFP");
	inputScalars.useTotLength = getScalarBool(options, 0, "useTotLength");
    // largeDim isn't particularly recommended for PET, but this makes sure that the ray is correctly normalized
	if (inputScalars.largeDim)
		inputScalars.useTotLength = true;
	// Optional user-defined local/work-group (block) size (int32 vector of up to 3 elements). Any value
	// left negative (or the field omitted) falls back to the built-in defaults in addProjector.
	if (mxGetFieldNumber(options, "local_size") >= 0) {
		const mxArray* localSizeField = getField(options, 0, "local_size");
		const size_t nLocalSize = mxGetNumberOfElements(localSizeField);
		if (nLocalSize > 0) {
			const int32_t* localSizeIn = getInt32s(options, "local_size");
			for (size_t ls = 0; ls < nLocalSize && ls < 3; ls++)
				inputScalars.localSize[ls] = localSizeIn[ls];
		}
	}
	// Optional: compute the spatial prior only every regEveryIter-th (sub)iteration (1 = every time).
	if (mxGetFieldNumber(options, "regEveryIter") >= 0)
		inputScalars.regEveryIter = getScalarInt32(options, 0, "regEveryIter");
	// Optimize PDHG/PKMA/MBSREM/BSREM in specific cases
	// Only specific configurations are supported, see checkFastPDHG in functions.hpp
	if (mxGetFieldNumber(options, "fastPDHG") >= 0)
		inputScalars.fastPDHG = getScalarBool(options, 0, "fastPDHG");
	const uint32_t* devPointer = getUint32s(options, "use_device");
	size_t devLength = mxGetNumberOfElements(mxGetField(options, 0, "use_device"));
	inputScalars.usedDevices = std::vector<uint32_t>(devPointer, devPointer + devLength);
	inputScalars.seed = getScalarInt64(options, 0, "seed");
	if (inputScalars.CT) {
		inputScalars.nColsD = getScalarUInt32(getField(options, 0, "nColsD"), -10);
		inputScalars.nRowsD = getScalarUInt32(getField(options, 0, "nRowsD"), -10);
		if (inputScalars.useHelical)
			inputScalars.helicalRadius = getScalarFloat(options, 0, "helicalRadius");
	} else if (inputScalars.SPECT) {
		inputScalars.nColsD = getScalarUInt32(getField(options, 0, "nColsD"));
		inputScalars.nRowsD = getScalarUInt32(getField(options, 0, "nRowsD"));
		inputScalars.nHeads = getScalarUInt32(getField(options, 0, "nHeads"));
		if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.projector_type == 6U) {
            inputScalars.coneOfResponseStdCoeffA = getScalarFloat(getField(options, 0, "coneOfResponseStdCoeffA"));
            inputScalars.coneOfResponseStdCoeffB = getScalarFloat(getField(options, 0, "coneOfResponseStdCoeffB"));
            inputScalars.coneOfResponseStdCoeffC = getScalarFloat(getField(options, 0, "coneOfResponseStdCoeffC"));
            inputScalars.ellipseCenterX = getScalarFloat(getField(options, 0, "ellipseCenterX"));
            inputScalars.ellipseCenterY = getScalarFloat(getField(options, 0, "ellipseCenterY"));
            inputScalars.ellipseCenterZ = getScalarFloat(getField(options, 0, "ellipseCenterZ"));
            inputScalars.ellipseRadiusX = getScalarFloat(getField(options, 0, "ellipseRadiusX"));
            inputScalars.ellipseRadiusY = getScalarFloat(getField(options, 0, "ellipseRadiusY"));
            inputScalars.ellipseRadiusZ = getScalarFloat(getField(options, 0, "ellipseRadiusZ"));
		}
			inputScalars.ellipsePower = getScalarFloat(getField(options, 0, "ellipsePower"));
			// Kernels test for box support with a finite threshold, as isinf() is unreliable under fast-math
			if (!std::isfinite(inputScalars.ellipsePower))
				inputScalars.ellipsePower = std::numeric_limits<float>::max();
			const bool hasSPECTOrthogonalDirection =
				inputScalars.FPType == 2 || inputScalars.FPType == 3 ||
				inputScalars.BPType == 2 || inputScalars.BPType == 3;
			if (hasSPECTOrthogonalDirection) {
				// Always initialize the ODRT signature fields. The device buffer is
				// allocated with one dummy float when custom lookup is disabled.
				inputScalars.gFilterData = nullptr;
				inputScalars.size_gFilter = 1;
				inputScalars.gFilterNu = inputScalars.gFilterNv = inputScalars.gFilterNd = 0U;
				inputScalars.gFilterDu = inputScalars.gFilterDv = inputScalars.gFilterDd = 1.f;
				inputScalars.gFilterCustom = 0U;

				const bool pureODRTProjector = inputScalars.projector_type == 2U ||
					inputScalars.projector_type == 12U || inputScalars.projector_type == 21U ||
					inputScalars.projector_type == 22U;
				const int gFilterFieldNumber = mxGetFieldNumber(options, "gFilter");
				const mxArray* gFilterField = gFilterFieldNumber >= 0 ? mxGetField(options, 0, "gFilter") : nullptr;
				const bool hasProvidedFilter = gFilterField && !mxIsEmpty(gFilterField);
				if (pureODRTProjector && hasProvidedFilter) {
					if (!mxIsSingle(gFilterField) || mxIsComplex(gFilterField) || mxGetNumberOfDimensions(gFilterField) > 3)
						mexErrMsgTxt("ODRT gFilter must be a real single-precision 2-D or 3-D array with axes (u, v, depth).");
					const mwSize* filterDims = mxGetDimensions(gFilterField);
					const mwSize filterNumDims = mxGetNumberOfDimensions(gFilterField);
					const mwSize nu = filterDims[0];
					const mwSize nv = filterDims[1];
					const mwSize nd = filterNumDims >= 3 ? filterDims[2] : 1;
					const mwSize maxDim = static_cast<mwSize>(std::numeric_limits<uint32_t>::max());
					if (nu == 0 || nv == 0 || nd == 0 || nu > maxDim || nv > maxDim || nd > maxDim)
						mexErrMsgTxt("ODRT gFilter dimensions must be positive and fit in uint32.");
					const size_t filterCount = mxGetNumberOfElements(gFilterField);
					const float* filterValues = static_cast<const float*>(mxGetData(gFilterField));
					bool hasPositiveWeight = false;
					for (size_t jj = 0; jj < filterCount; ++jj) {
						if (!std::isfinite(filterValues[jj]) || filterValues[jj] < 0.f)
							mexErrMsgTxt("ODRT gFilter must contain finite, non-negative weights.");
						hasPositiveWeight = hasPositiveWeight || filterValues[jj] > 0.f;
					}
					if (!hasPositiveWeight)
						mexErrMsgTxt("ODRT gFilter must contain at least one positive weight.");

					const int spacingFieldNumber = mxGetFieldNumber(options, "gFilterSpacing");
					const mxArray* spacingField = spacingFieldNumber >= 0 ? mxGetField(options, 0, "gFilterSpacing") : nullptr;
					if (!spacingField || !mxIsSingle(spacingField) || mxIsComplex(spacingField) ||
						mxGetNumberOfElements(spacingField) != 3)
						mexErrMsgTxt("gFilterSpacing must contain three positive finite single-precision values (du, dv, dd) in mm.");
					const float* spacing = static_cast<const float*>(mxGetData(spacingField));
					if (!std::isfinite(spacing[0]) || !std::isfinite(spacing[1]) || !std::isfinite(spacing[2]) ||
						spacing[0] <= 0.f || spacing[1] <= 0.f || spacing[2] <= 0.f)
						mexErrMsgTxt("gFilterSpacing must contain three positive finite values (du, dv, dd) in mm.");

					inputScalars.gFilterData = const_cast<float*>(filterValues);
					inputScalars.size_gFilter = filterCount;
					inputScalars.gFilterNu = static_cast<uint32_t>(nu);
					inputScalars.gFilterNv = static_cast<uint32_t>(nv);
					inputScalars.gFilterNd = static_cast<uint32_t>(nd);
					inputScalars.gFilterDu = spacing[0];
					inputScalars.gFilterDv = spacing[1];
					inputScalars.gFilterDd = spacing[2];
					inputScalars.gFilterCustom = 1U;
				}
		}
        // The rotation-based projector uses a depth-dependent collimator-detector response model
        // instead of the cone-of-response coefficients above: {Az, Bz, Axy, Bxy, C}, see precomp.h
        if (inputScalars.FPType == 6 || inputScalars.BPType == 6) {
            const float* CDRFCoeffs6In = getSingles(options, "CDRFCoeffs6");
            for (int cc = 0; cc < 5; cc++)
                inputScalars.CDRFCoeffs6[cc] = CDRFCoeffs6In[cc];
		}
	} else {
		inputScalars.nColsD = getScalarUInt32(getField(options, 0, "Nang"));
		inputScalars.nRowsD = getScalarUInt32(getField(options, 0, "Ndist"));
	}
	if (inputScalars.use_psf) {
		inputScalars.g_dim_x = getScalarUInt32(getField(options, 0, "g_dim_x"), -57);
		inputScalars.g_dim_y = getScalarUInt32(getField(options, 0, "g_dim_y"), -58);
		inputScalars.g_dim_z = getScalarUInt32(getField(options, 0, "g_dim_z"), -59);
		inputScalars.deconvolution = getScalarBool(getField(options, 0, "deblurring"), -60);
	}
	if (inputScalars.use_psf && inputScalars.deconvolution) {
		inputScalars.deblur_iterations = getScalarUInt32(getField(options, 0, "deblur_iterations"));
	}

	if (type >= 0) {
		inputScalars.Nxy = inputScalars.Nx[0] * inputScalars.Ny[0];
		inputScalars.im_dim.resize(inputScalars.multiResolution ? inputScalars.nMultiVolumes + 1 : 1);
		inputScalars.im_dim[0] = static_cast<int64_t>(inputScalars.Nxy) * static_cast<int64_t>(inputScalars.Nz[0]);
		if (inputScalars.multiResolution) {
			for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++)
				inputScalars.im_dim[ii] = static_cast<int64_t>(inputScalars.Nx[ii]) * static_cast<int64_t>(inputScalars.Ny[ii]) * static_cast<int64_t>(inputScalars.Nz[ii]);
		}
	}
}

// Loads the input data and forms device data variables
inline void form_data_variables(Weighting& w_vec, const mxArray* options, scalarStruct& inputScalars, const RecMethods& MethodList) {
	// Load the number of priors, all MAP-algorithms, non-OS MAP algorithms, non-OS non-MAP algorithms, non-MAP algorithms and total number of algorithms
	uint32_t Ni = 1U;
	// Number of voxels
	if (inputScalars.saveIter)
		Ni = inputScalars.Niter + 1U;
	// Load the necessary variables if the corresponding reconstruction method is used
	int yy = 0;

	// Load spatial regularization parameter
	w_vec.beta = getScalarFloat(getField(options, 0, "beta"), -9);
	w_vec.betaReg = w_vec.beta;

    // Load temporal regularization parameter
    w_vec.beta_temporal = getScalarFloat(getField(options, 0, "beta_temporal"), -9);

	// Masks
	if (inputScalars.maskFP) {
		w_vec.maskFP = getUint8s(options, "maskFP");
		inputScalars.maskFPZ = getScalarUInt32(getField(options, 0, "maskFPZ"));
		inputScalars.size_maskFP = mxGetNumberOfElements(getField(options, 0, "maskFP"));
		if (DEBUG) {
			mexPrintBase("nMaskFP = %d\n", inputScalars.size_maskFP);
			mexEval();
		}
	}
    if (inputScalars.normalization_correction) {
        // Derive normZ from the actual element count so a per-projection normalization supplied
        // as a plain vector (normZ left at its nHeads-colliding default) is not misread as
        // detector-head indexed. size_norm/nRowsD/nColsD/SPECT are all set before this point.
        if (inputScalars.SPECT && inputScalars.size_norm > 1 && inputScalars.nRowsD * inputScalars.nColsD > 0)
            inputScalars.normZ = static_cast<uint32_t>(inputScalars.size_norm / (static_cast<size_t>(inputScalars.nRowsD) * inputScalars.nColsD));
        else if (mxGetFieldNumber(options, "normZ") >= 0)
            inputScalars.normZ = getScalarUInt32(getField(options, 0, "normZ"));
    }
	if (inputScalars.maskBP) {
		w_vec.maskBP = getUint8s(options, "maskBP");
		inputScalars.maskBPZ = getScalarUInt32(getField(options, 0, "maskBPZ"));
		inputScalars.size_maskBP = mxGetNumberOfElements(getField(options, 0, "maskBP"));
		if (DEBUG) {
			mexPrintBase(" size_maskBP = %d\n",  inputScalars.size_maskBP);
			mexEval();
		}
	}
	else if (inputScalars.maskPriorOnly) {
		inputScalars.maskBPZ = getScalarUInt32(getField(options, 0, "maskBPZ"));
		inputScalars.size_maskBP = mxGetNumberOfElements(getField(options, 0, "maskBP"));
	}
	//if (inputScalars.offset)
	//	w_vec.maskOffset = getUint8s(options, "maskOffset");
	if (inputScalars.eFOV && inputScalars.useExtendedFOV && !inputScalars.multiResolution)
		w_vec.eFOVIndices = getUint8s(options, "eFOVIndices");
	if (inputScalars.useExtendedFOV && !inputScalars.multiResolution)
		w_vec.maskPrior = getUint8s(options, "maskPrior");
	else if (inputScalars.maskBP || inputScalars.maskPriorOnly)
		w_vec.maskPrior = getUint8s(options, "maskBP");
	inputScalars.priorMask = inputScalars.maskBP || inputScalars.maskPriorOnly || (inputScalars.useExtendedFOV && !inputScalars.multiResolution);
	// CT-related variables such as number of projection images
	if (inputScalars.CT) {
		w_vec.nProjections = getScalarInt64(getField(options, 0, "nProjections"), -11);
		w_vec.dPitchX = getScalarFloat(getField(options, 0, "dPitchX"));
		w_vec.dPitchY = getScalarFloat(getField(options, 0, "dPitchY"));
	} else if (inputScalars.SPECT) {
		w_vec.nProjections = getScalarInt64(getField(options, 0, "nProjections"));
		w_vec.dPitchX = getScalarFloat(getField(options, 0, "dPitchX"));
		w_vec.dPitchY = getScalarFloat(getField(options, 0, "dPitchY"));
		if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
			w_vec.rayShiftsDetector = getSingles(options, "rayShiftsDetector");
			w_vec.rayShiftsSource = getSingles(options, "rayShiftsSource");
			w_vec.detectorVector = getUint32s(options, "DetectorVector");
			w_vec.detectorVectorSize = mxGetNumberOfElements(getField(options, 0, "DetectorVector"));
		} else if (inputScalars.FPType == 6 || inputScalars.BPType == 6) {
			// The projector type 6 applies the detector-head normalization on the host (see type6Weights)
			w_vec.detectorVector = getUint32s(options, "DetectorVector");
		}
	} else {
		w_vec.nProjections = getScalarInt64(getField(options, 0, "nProjections"));
		// Detector pitch
		w_vec.dPitchX = getScalarFloat(getField(options, 0, "cr_p"));
		w_vec.dPitchY = getScalarFloat(getField(options, 0, "cr_pz"));
	}
	if (inputScalars.FPType == 4 || inputScalars.BPType == 4)
		w_vec.kerroin4 = getSingles(options, "kerroin");

#ifdef AF
	if (inputScalars.projector_type == 6U) {
		inputScalars.CDRFOnTheFly = getScalarBool(options, 0, "CDRFOnTheFly");
		// The model of the collimator response (option CDRFModel, mapped to a number by SPECTParameters; older option structs without the field keep the Gaussian)
		if (mxGetFieldNumber(options, "cdrfModel6") >= 0 && mxGetNumberOfElements(mxGetField(options, 0, "cdrfModel6")) == 1)
			inputScalars.cdrfModel6 = getScalarUInt32(options, 0, "cdrfModel6");
		// How the backprojection rotates a view back into the image (option type6BPRotation, mapped to a number by SPECTParameters; older option structs without the field keep the exact adjoint)
		if (mxGetFieldNumber(options, "bpRot6") >= 0 && mxGetNumberOfElements(mxGetField(options, 0, "bpRot6")) == 1)
			inputScalars.bpRot6 = getScalarUInt32(options, 0, "bpRot6");
		if (mxGetFieldNumber(options, "type6Cache") >= 0 && mxGetNumberOfElements(mxGetField(options, 0, "type6Cache")) == 1)
			inputScalars.type6Cache = getScalarFloat(getField(options, 0, "type6Cache"));
		if (mxGetFieldNumber(options, "type6AttenuationMode") >= 0 && mxGetNumberOfElements(mxGetField(options, 0, "type6AttenuationMode")) == 1)
			inputScalars.type6AttenuationMode = static_cast<int>(getScalarInt32(options, 0, "type6AttenuationMode"));
		if (mxGetFieldNumber(options, "type6RotationCompensation") >= 0 && mxGetNumberOfElements(mxGetField(options, 0, "type6RotationCompensation")) == 1)
			inputScalars.type6RotationCompensation = getScalarBool(options, 0, "type6RotationCompensation");
		w_vec.angles = getSingles(options, "angles");
		w_vec.distInt = getInt32s(options, "blurPlanes");
        w_vec.distInt2 = getInt32s(options, "blurPlanes2");
        w_vec.distFloat = getSingles(options, "blurPlanesF");
        w_vec.distFloat2 = getSingles(options, "blurPlanes2F");
        w_vec.geomViews6 = static_cast<int64_t>(mxGetNumberOfElements(getField(options, 0, "blurPlanesF")));
        inputScalars.maxPanelShift6 = 0.f;
        if (w_vec.distFloat2 != nullptr) {
            for (int64_t pp = 0; pp < (w_vec.geomViews6 > 0 ? w_vec.geomViews6 : inputScalars.nProjections); pp++)
                inputScalars.maxPanelShift6 = (std::max)(inputScalars.maxPanelShift6, std::abs(w_vec.distFloat2[pp]) * inputScalars.dx[0]);
        }
        // The axial padding of the rotated grids depends on the geometry above and on the CDRF coefficients
        computePadZType6(inputScalars, w_vec.distFloat, w_vec.geomViews6);
        w_vec.swivelAngles = getSingles(options, "swivelAngles");
		w_vec.radiusPerProj = getSingles(options, "radiusPerProj");
		w_vec.CORtoDetectorSurface = getScalarFloat(options, 0, "CORtoDetectorSurface");
		// The precomputed filter bank is not used, or even computed, when the CDRF is computed on-the-fly
		if (!inputScalars.CDRFOnTheFly) {
			const mwSize* ind = mxGetDimensions(getField(options, 0, "gFilter"));
			if (DEBUG) {
				mexPrintBase("indX = %d\n", ind[0]);
				mexPrintBase("indY = %d\n", ind[1]);
				mexEval();
			}
			w_vec.gFilter = af::array(ind[0], ind[1], ind[2], getSingles(options, "gFilter"));
		}
		if (DEBUG) {
			mexPrintBase("w_vec.gFilter.dims(0) = %d\n", w_vec.gFilter.dims(0));
			mexPrintBase("w_vec.gFilter.dims(1) = %d\n", w_vec.gFilter.dims(1));
			mexPrintBase("w_vec.gFilter.dims(2) = %d\n", w_vec.gFilter.dims(2));
			//mexPrintBase("w_vec.gFilter.dims(3) = %d\n", w_vec.gFilter.dims(3));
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
	const bool* precondIm = getBools(options, "precondTypeImage");
	w_vec.precondTypeIm.assign(precondIm, precondIm + w_vec.precondTypeIm.size());
	const bool* precondMe = getBools(options, "precondTypeMeas");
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
		const float* ref = getSingles(options, "referenceImage");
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
		w_vec.gradV1 = getScalarFloat(getField(options, 0, "gradV1"));
		w_vec.gradV2 = getScalarFloat(getField(options, 0, "gradV2"));
		w_vec.gradInitIter = getScalarUInt32(getField(options, 0, "gradInitIter"));
		w_vec.gradFinalIter = getScalarUInt32(getField(options, 0, "gradLastIter"));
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
		w_vec.filterIm = af::array(inputScalars.Nf, inputScalars.Nf, getSingles(options, "filterIm"));
		w_vec.filterIter = getScalarUInt32(getField(options, 0, "filteringIterations"));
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
			w_vec.filter = af::array(inputScalars.Nf, getSingles(options, "filter"));
		else
			if (inputScalars.subsetType == 5)
				w_vec.filter = af::array(inputScalars.nColsD, getSingles(options, "filter2"));
			else
				w_vec.filter = af::array(inputScalars.nRowsD, getSingles(options, "filter2"));
		w_vec.Ffilter = af::array(inputScalars.Nf, getSingles(options, "Ffilter"));
		w_vec.filterIter = getScalarUInt32(getField(options, 0, "filteringIterations"));
		if (DEBUG) {
			mexPrint("Precond meas [1] loaded");
		}
	}

	// The complete sensitivity image is computed
	// For list-mode data the Poisson gradient is BP(1/ybar) - D, so these algorithms always need the sensitivity image D
	if (MethodList.RBI || MethodList.RBIOSL || MethodList.COSEM || MethodList.ACOSEM || MethodList.ECOSEM || MethodList.OSLCOSEM > 0 || (w_vec.precondTypeIm[0]
		|| w_vec.precondTypeIm[1] || w_vec.precondTypeIm[2])
		|| (inputScalars.listmode > 0 && (MethodList.RAMLA || MethodList.MRAMLA || MethodList.BSREM || MethodList.MBSREM || MethodList.PKMA || MethodList.SPS || MethodList.SAGA || MethodList.DRAMA))) {
		if (DEBUG) {
			mexPrintBase("w_vec.precondTypeIm[1] = %u\n", w_vec.precondTypeIm[1]);
			mexEval();
		}
		w_vec.computeD = true;
	}

	if (w_vec.precondTypeMeas[0] || MethodList.SART || MethodList.POCS)
		w_vec.computeM = true;
#endif
    if (MethodList.TemporalTV)
		w_vec.TemporalTVsmoothing = getScalarFloat(getField(options, 0, "temporalTVsmoothing"), -15);
	
    // Load TV related input data
	if (MethodList.TV && MethodList.MAP) {
		// Is anatomical reference image used
		w_vec.data.TV_use_anatomical = getScalarBool(getField(options, 0, "TV_use_anatomical"), -13);
		// Tau-value
		w_vec.data.tau = getScalarFloat(getField(options, 0, "tau"), -14);
		// "Smoothing" parameter, prevents zero values in the square root
		w_vec.data.TVsmoothing = getScalarFloat(getField(options, 0, "TVsmoothing"), -15);
		// The type of TV prior used
		w_vec.data.TVtype = getScalarUInt32(getField(options, 0, "TVtype"), -16);
		// If anatomical prior is used, load the necessary coefficients
#ifdef AF
		if (w_vec.data.TV_use_anatomical) {
			mxArray* TVdata_init = getField(options, 0, "TVdata");
			if (w_vec.data.TVtype == 1) {
				w_vec.data.refIm = af::array(inputScalars.im_dim[0] * 9, getSingles(TVdata_init, "s", 0), afHost);
			}
			else {
				w_vec.data.refIm = af::array(inputScalars.im_dim[0], getSingles(TVdata_init, "reference_image", 0), afHost);
			}
			w_vec.data.T = getScalarFloat(getField(options, 0, "T"), -17);
			w_vec.data.C = getScalarFloat(getField(options, 0, "C"), -18);
		}
#endif
		if (w_vec.data.TVtype == 4 || w_vec.data.TVtype == 6)
			w_vec.data.SATVPhi = getScalarFloat(getField(options, 0, "SATVPhi"), -23);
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
		w_vec.Ndx = getScalarUInt32(getField(options, 0, "Ndx"), -24);
		w_vec.Ndy = getScalarUInt32(getField(options, 0, "Ndy"), -25);
		w_vec.Ndz = getScalarUInt32(getField(options, 0, "Ndz"), -26);
		// Is normalization used in MRP, FMH, L, weighted mean or AD
		w_vec.med_no_norm = getScalarBool(getField(options, 0, "med_no_norm"), -27);
		w_vec.dimmu = (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1);
		if (DEBUG) {
			mexPrint("Neighborhood loaded");
		}
	}
#ifdef AF
	if ((MethodList.L || MethodList.FMH) && MethodList.MAP) {
		// Index values for the neighborhood
		w_vec.tr_offsets = af::array(inputScalars.im_dim[0], w_vec.dimmu, getUint32s(options, "tr_offsets", 0), afHost);
	}
#endif
	if (MethodList.FMH || MethodList.Quad || MethodList.Huber)
		w_vec.inffi = getScalarUInt32(getField(options, 0, "inffi"), -28);
	// Weights for the quadratic prior
#ifdef AF
	if (MethodList.Quad && MethodList.MAP) {
		w_vec.weights_quad = af::array(w_vec.dimmu - 1, getSingles(options, "weights_quad", 0), afHost);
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
		w_vec.weights = getSingles(options, "weights_quad", 0);
		w_vec.data.SATVPhi = getScalarFloat(getField(options, 0, "hyperbolicDelta"), -23);
	}
#endif
	if (MethodList.RDP && MethodList.MAP) {
		w_vec.RDP_gamma = getScalarFloat(getField(options, 0, "RDP_gamma"), -29);
		w_vec.RDPLargeNeighbor = getScalarBool(getField(options, 0, "RDPIncludeCorners"), -29);
		w_vec.RDP_anatomical = getScalarBool(getField(options, 0, "RDP_use_anatomical"), -29);
		if (w_vec.RDP_anatomical)
			w_vec.RDP_ref = getSingles(options, "RDP_ref", 0);
		if (w_vec.RDPLargeNeighbor)
			w_vec.weights = getSingles(options, "weights_quad");
		if (DEBUG) {
			mexPrint("RDP loaded");
			mexPrintBase("w_vec.RDPLargeNeighbor = %d\n", w_vec.RDPLargeNeighbor);
		}
	}
	if (MethodList.GGMRF) {
		w_vec.GGMRF_p = getScalarFloat(getField(options, 0, "GGMRF_p"), -29);
		w_vec.GGMRF_q = getScalarFloat(getField(options, 0, "GGMRF_q"), -29);
		w_vec.GGMRF_c = getScalarFloat(getField(options, 0, "GGMRF_c"), -29);
		w_vec.GGMRF_pqc = (w_vec.GGMRF_p - w_vec.GGMRF_q) / std::pow(w_vec.GGMRF_c, w_vec.GGMRF_p - w_vec.GGMRF_q);
		w_vec.weights = getSingles(options, "weights_quad");
		if (DEBUG) {
			mexPrint("GGMRF loaded");
		}
	}
#ifdef AF
	if (MethodList.Huber && MethodList.MAP) {
		w_vec.weights_huber = af::array(w_vec.dimmu - 1, getSingles(options, "weights_huber", 0), afHost);
		int pituus = (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1);
		af::array weight = w_vec.weights_huber * -1.f;
		af::array w_quad = af::constant(0.f, pituus);
		w_quad(af::seq(0, pituus / 2 - 1)) = weight(af::seq(0, pituus / 2 - 1));
		w_quad(af::seq(pituus / 2 + 1, af::end)) = weight(af::seq(pituus / 2, af::end));
		w_quad(pituus / 2) = af::abs(af::sum(weight));
		w_vec.weights_huber = af::moddims(w_quad, w_vec.Ndx * 2U + 1, w_vec.Ndy * 2U + 1, w_vec.Ndz * 2U + 1);
		w_vec.huber_delta = getScalarFloat(getField(options, 0, "huber_delta"), -29);
		if (DEBUG) {
			mexPrint("Huber loaded");
		}
	}
	if (MethodList.L && MethodList.MAP)
		w_vec.a_L = af::array(w_vec.dimmu, getSingles(options, "a_L", 0), afHost);
	if (MethodList.FMH && MethodList.MAP) {
		if (inputScalars.Nz[0] == 1 || w_vec.Ndz == 0)
			w_vec.fmh_weights = af::array(w_vec.Ndx * 2 + 1, 4, getSingles(options, "fmh_weights", 0), afHost);
		else
			w_vec.fmh_weights = af::array((std::max)(w_vec.Ndz * 2 + 1, w_vec.Ndx * 2 + 1), 13, getSingles(options, "fmh_weights", 0), afHost);
		w_vec.alku_fmh = getScalarUInt32(getField(options, 0, "inffi"), -30);
	}
	if (MethodList.WeightedMean && MethodList.MAP) {
		w_vec.weighted_weights = af::moddims(af::array(w_vec.dimmu, getSingles(options, "weighted_weights", 0), afHost), w_vec.Ndx * 2U + 1U, w_vec.Ndy * 2U + 1U, w_vec.Ndz * 2U + 1U);
		// Type of mean used (arithmetic, harmonic or geometric)
		w_vec.mean_type = getScalarInt32(getField(options, 0, "mean_type"), -31);
		// Sum of the weights
		w_vec.w_sum = getScalarFloat(getField(options, 0, "w_sum"), -31);
		if (DEBUG) {
			mexPrint("WMean loaded");
		}
	}
	if (MethodList.AD && MethodList.MAP) {
		// Time-step value
		w_vec.TimeStepAD = getScalarFloat(getField(options, 0, "TimeStepAD"), -32);
		// Conductance (edge value)
		w_vec.KAD = getScalarFloat(getField(options, 0, "KAD"), -33);
		// Number of AD iterations
		w_vec.NiterAD = getScalarUInt32(getField(options, 0, "NiterAD"), -34);
		// Flux type
		uint32_t Flux = getScalarUInt32(getField(options, 0, "FluxType"), -35);
		// Diffusion type
		uint32_t Diffusion = getScalarUInt32(getField(options, 0, "DiffusionType"), -36);
		if (Flux == 2U)
			w_vec.FluxType = AF_FLUX_QUADRATIC;
		else
			w_vec.FluxType = AF_FLUX_EXPONENTIAL;
		if (Diffusion == 2U)
			w_vec.DiffusionType = AF_DIFFUSION_MCDE;
		else
			w_vec.DiffusionType = AF_DIFFUSION_GRAD;
		if (!MethodList.L && !MethodList.FMH && !MethodList.WeightedMean && !MethodList.Quad && !MethodList.MRP)
			w_vec.med_no_norm = getScalarBool(getField(options, 0, "med_no_norm"), -37);
	}
	// Asymmetric parallel level sets
	if (MethodList.APLS && MethodList.MAP) {
		// Eta value
		w_vec.data.eta = getScalarFloat(getField(options, 0, "eta"), -38);
		// Tau-value
		if (!MethodList.TV)
			w_vec.data.tau = getScalarFloat(getField(options, 0, "tau"), -39);
		// Smoothing value
		w_vec.data.TVsmoothing = getScalarFloat(getField(options, 0, "APLSsmoothing"), -40);
		// Anatomical reference image
		w_vec.data.refIm = af::array(inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0], getSingles(options, "APLS_ref_image", 0), afHost);
		w_vec.data.TV_use_anatomical = true;
		w_vec.data.TVtype = 5;
	}
#endif
	if (MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS) {
		// Upper bound
		w_vec.U = getScalarFloat(getField(options, 0, "U"), -42);
	}

	if (w_vec.precondTypeIm[3])
		w_vec.alphaPrecond = getSingles(options, "alphaPrecond");
	// Power factor for ACOSEM
	if (MethodList.ACOSEM || MethodList.OSLCOSEM == 1) {
		w_vec.h_ACOSEM = getScalarFloat(getField(options, 0, "h"), -43);
		w_vec.h_ACOSEM_2 = 1.f / w_vec.h_ACOSEM;
	}
	if (MethodList.NLM && MethodList.MAP) {
		w_vec.NLM_anatomical = getScalarBool(getField(options, 0, "NLM_use_anatomical"), -47);
		w_vec.NLTV = getScalarBool(getField(options, 0, "NLTV"), -48);
		w_vec.NLRD = getScalarBool(getField(options, 0, "NLRD"), -48);
		w_vec.NLM_MRP = getScalarBool(getField(options, 0, "NLM_MRP"), -49);
		w_vec.NLLange = getScalarBool(getField(options, 0, "NLLange"), -49);
		w_vec.NLGGMRF = getScalarBool(getField(options, 0, "NLGGMRF"), -49);
		w_vec.NLGM = getScalarBool(getField(options, 0, "NLGM"), -49);
		w_vec.NLAdaptive = getScalarBool(getField(options, 0, "NLAdaptive"), -49);
		w_vec.NLMaxWeight = getScalarBool(getField(options, 0, "NLMaxWeight"), -49);
		if (w_vec.NLRD)
			w_vec.RDP_gamma = getScalarFloat(getField(options, 0, "RDP_gamma"), -29);
		else if (w_vec.NLLange)
			w_vec.RDP_gamma = getScalarFloat(getField(options, 0, "SATVPhi"), -23);
		else if (w_vec.NLGM)
			w_vec.RDP_gamma = getScalarFloat(getField(options, 0, "GM_delta"), -29);
		else if (w_vec.NLGGMRF) {
			w_vec.GGMRF_p = getScalarFloat(getField(options, 0, "GGMRF_p"), -29);
			w_vec.GGMRF_q = getScalarFloat(getField(options, 0, "GGMRF_q"), -29);
			w_vec.GGMRF_c = getScalarFloat(getField(options, 0, "GGMRF_c"), -29);
			w_vec.RDP_gamma = (w_vec.GGMRF_p - w_vec.GGMRF_q) / std::pow(w_vec.GGMRF_c, w_vec.GGMRF_p - w_vec.GGMRF_q);
		}
		if (w_vec.NLM_anatomical)
			w_vec.NLM_ref = getSingles(options, "NLM_ref", 0);
		if (w_vec.NLAdaptive)
			w_vec.NLAdaptiveConstant = getScalarFloat(getField(options, 0, "NLAdaptiveConstant"), -29);
		w_vec.h2 = getScalarFloat(getField(options, 0, "sigma"), -50);
		w_vec.h2 = w_vec.h2 * w_vec.h2;
		w_vec.Nlx = getScalarUInt32(getField(options, 0, "Nlx"), -51);
		w_vec.Nly = getScalarUInt32(getField(options, 0, "Nly"), -52);
		w_vec.Nlz = getScalarUInt32(getField(options, 0, "Nlz"), -53);
#ifdef AF
		w_vec.gaussianNLM = af::array((2 * w_vec.Nlx + 1) * (2 * w_vec.Nly + 1) * (2 * w_vec.Nlz + 1), getSingles(options, "gaussianNLM", 0), afHost);
#endif
		if (DEBUG) {
			mexPrint("NLM loaded");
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

        // Relaxation parameters
        if (MethodList.DRAMA) {
            w_vec.lambda[timestep].resize(inputScalars.Niter * inputScalars.subsets);
            const float *lambda = getSingles(options, "lam_drama");
            w_vec.lambda[timestep].assign(lambda, lambda + w_vec.lambda[timestep].size());
        }
        if (MethodList.PKMA || MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.RAMLA || MethodList.BSREM || MethodList.ROSEM || MethodList.ROSEMMAP || MethodList.SART || MethodList.POCS || MethodList.SAGA) {
            const float *lambda = getSingles(options, "lambda");
            w_vec.lambda[timestep].assign(lambda, lambda + w_vec.lambda[timestep].size());
        }
        if ((w_vec.precondTypeIm[5] || w_vec.precondTypeMeas[1]) && (MethodList.MRAMLA || MethodList.MBSREM || MethodList.SPS || MethodList.RAMLA || MethodList.BSREM || MethodList.ROSEM || MethodList.ROSEMMAP || MethodList.PKMA || MethodList.SAGA)) {
            w_vec.lambdaFiltered[timestep] = w_vec.lambda[timestep];
            if (mxGetNumberOfElements(getField(options, 0, "lambdaFiltered")) < w_vec.lambda[timestep].size())
                mexErrMsgTxt("The number of filtered relaxation values (options.lambdaFiltered) needs to be at least equal to the number of iterations!");
            const float *lambda = getSingles(options, "lambdaFiltered");
            w_vec.lambda[timestep].assign(lambda, lambda + w_vec.lambda[timestep].size());
        }
        if (MethodList.PKMA) {
            const float *alphaM = getSingles(options, "alpha_PKMA");
            w_vec.alphaM[timestep].assign(alphaM, alphaM + w_vec.alphaM[timestep].size());
        }

        if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1 || MethodList.ProxTGV || MethodList.ProxTV) {
            if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1) {
                const float *tauCP = getSingles(options, "tauCPFilt");
                w_vec.tauCP[timestep].assign(tauCP, tauCP + w_vec.tauCP[timestep].size());
            }

            if (w_vec.precondTypeMeas[1]) {
                const float *tauCP2 = getSingles(options, "tauCP");
                w_vec.tauCP2[timestep].assign(tauCP2, tauCP2 + w_vec.tauCP2[timestep].size());
            } else {
                const float *tauCP = getSingles(options, "tauCP");
                w_vec.tauCP[timestep].assign(tauCP, tauCP + w_vec.tauCP[timestep].size());
                // Step size after the image-based filtering (precondTypeIm[5]); replaced by the power method when tauCP is computed
                w_vec.tauCP2[timestep].assign(tauCP, tauCP + w_vec.tauCP[timestep].size());
            }

            if (inputScalars.adaptiveType == 1) {
                for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                    w_vec.alphaCP[timestep].emplace_back(1.f);
            } else if (inputScalars.adaptiveType == 2) {
                 for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++)
                    w_vec.alphaCP[timestep].emplace_back(.95f);
            }
            const float *sigmaCP = getSingles(options, "sigmaCP");
            w_vec.sigmaCP[timestep].assign(sigmaCP, sigmaCP + w_vec.sigmaCP[timestep].size());
            const float *sigma2CP = getSingles(options, "sigma2CP");
            w_vec.sigma2CP[timestep].assign(sigma2CP, sigma2CP + w_vec.sigma2CP[timestep].size());
            const float *thetaCP = getSingles(options, "thetaCP");
            w_vec.thetaCP[timestep].assign(thetaCP, thetaCP + w_vec.thetaCP[timestep].size());
        }
    }

	if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1) {
		w_vec.powerIterations = getScalarUInt32(getField(options, 0, "powerIterations"), -63);
		if (DEBUG) {
			mexPrint("PIter loaded");
		}
	}

	if (MethodList.CPType || MethodList.FISTA || MethodList.FISTAL1 || MethodList.ProxTGV || MethodList.ProxTV) {
		w_vec.betaReg = getScalarFloat(getField(options, 0, "beta"), -63);
		w_vec.alpha0CPTGV = getScalarFloat(getField(options, 0, "alpha0TGV"), -63);
		w_vec.alpha1CPTGV = getScalarFloat(getField(options, 0, "alpha1TGV"), -63);
		w_vec.UseL2Ball = getScalarBool(getField(options, 0, "useL2Ball"), -63);
		inputScalars.FISTAType = getScalarUInt32(getField(options, 0, "FISTAType"), -63);
		
		if (DEBUG) {
			mexPrint("CPType loaded");
		}
	}
	inputScalars.useFDKWeights = getScalarBool(getField(options, 0, "useFDKWeights"), -49);
	// Optional (off when the field is missing): layered 2D texture for the CT projector type 4 backprojection measurements and for the
	// integral image of the projector type 5 backprojection
	if (mxGetFieldNumber(options, "useLayeredBP") >= 0)
		inputScalars.useLayeredBP = getScalarBool(getField(options, 0, "useLayeredBP"), -49);
	// Optional (off when the field is missing): layered 2D textures for the integral images of the CT projector type 5 forward projection
	if (mxGetFieldNumber(options, "useLayeredFP") >= 0)
		inputScalars.useLayeredFP = getScalarBool(getField(options, 0, "useLayeredFP"), -49);
	// Optional (default 8 when the field is missing): number of detector columns computed by each thread in the type 5 forward projection
	if (mxGetFieldNumber(options, "NVOXELSFP") >= 0)
		inputScalars.NVOXELSFP = getScalarUInt32(options, 0, "NVOXELSFP");
	// Optional (default 8 when the field is missing): number of voxels in the axial direction computed by each thread in the type 5 backprojection
	if (mxGetFieldNumber(options, "NVOXELS5") >= 0)
		inputScalars.NVOXELS5 = getScalarUInt32(options, 0, "NVOXELS5");
	if (MethodList.FDK && inputScalars.CT && inputScalars.useFDKWeights) {
		w_vec.angles = getSingles(options, "angles");
		inputScalars.DSC = getScalarFloat(getField(options, 0, "sourceToCRot"), -63);
	}
	w_vec.derivType = getScalarUInt32(getField(options, 0, "derivativeType"), -63);
	if (MethodList.POCS) {
		w_vec.ng = getScalarUInt32(getField(options, 0, "POCS_NgradIter"), -63);
		w_vec.alphaPOCS = getScalarFloat(getField(options, 0, "POCS_alpha"), -63);
		w_vec.rMaxPOCS = getScalarFloat(getField(options, 0, "POCS_rMax"), -63);
		w_vec.POCSalphaRed = getScalarFloat(getField(options, 0, "POCS_alphaRed"), -63);
		w_vec.POCSepps = getScalarFloat(getField(options, 0, "POCSepps"), -63);
	}
}

// Obtain the reconstruction methods used
inline void get_rec_methods(const mxArray* options, RecMethods& MethodList) {
	// Non-MAP/prior or single prior algorithms
	MethodList.OSEM = getScalarBool(getField(options, 0, "OSEM"), -61);
	MethodList.RAMLA = getScalarBool(getField(options, 0, "RAMLA"), -61);
	MethodList.MRAMLA = getScalarBool(getField(options, 0, "MRAMLA"), -61);
	MethodList.ROSEM = getScalarBool(getField(options, 0, "ROSEM"), -61);
	MethodList.RBI = getScalarBool(getField(options, 0, "RBI"), -61);
	MethodList.DRAMA = getScalarBool(getField(options, 0, "DRAMA"), -61);
	MethodList.COSEM = getScalarBool(getField(options, 0, "COSEM"), -61);
	MethodList.ECOSEM = getScalarBool(getField(options, 0, "ECOSEM"), -61);
	MethodList.ACOSEM = getScalarBool(getField(options, 0, "ACOSEM"), -61);
	MethodList.LSQR = getScalarBool(getField(options, 0, "LSQR"), -61);
	MethodList.CGLS = getScalarBool(getField(options, 0, "CGLS"), -61);
	MethodList.SART = getScalarBool(getField(options, 0, "SART"), -61);
	MethodList.FISTA = getScalarBool(getField(options, 0, "FISTA"), -61);
	MethodList.FISTAL1 = getScalarBool(getField(options, 0, "FISTAL1"), -61);
	if (MethodList.LSQR || MethodList.CGLS)
		MethodList.initAlg = true;

	// Spatial priors
	MethodList.MRP = getScalarBool(getField(options, 0, "MRP"), -61);
	MethodList.Quad = getScalarBool(getField(options, 0, "quad"), -61);
	MethodList.Huber = getScalarBool(getField(options, 0, "Huber"), -61);
	MethodList.L = getScalarBool(getField(options, 0, "L"), -61);
	MethodList.FMH = getScalarBool(getField(options, 0, "FMH"), -61);
	MethodList.WeightedMean = getScalarBool(getField(options, 0, "weighted_mean"), -61);
	MethodList.TV = getScalarBool(getField(options, 0, "TV"), -61);
	MethodList.AD = getScalarBool(getField(options, 0, "AD"), -61);
	MethodList.APLS = getScalarBool(getField(options, 0, "APLS"), -61);
	MethodList.TGV = getScalarBool(getField(options, 0, "TGV"), -61);
	MethodList.NLM = getScalarBool(getField(options, 0, "NLM"), -61);
	MethodList.hyperbolic = getScalarBool(getField(options, 0, "hyperbolic"), -61);
	MethodList.RDP = getScalarBool(getField(options, 0, "RDP"), -61);
	MethodList.GGMRF = getScalarBool(getField(options, 0, "GGMRF"), -61);
	MethodList.ProxTV = getScalarBool(getField(options, 0, "ProxTV"), -61);
	MethodList.ProxTGV = getScalarBool(getField(options, 0, "TGV"), -61);

    // Temporal priors
    MethodList.TemporalSmoothness = getScalarBool(getField(options, 0, "temporal_smoothness"), -61);
    MethodList.TemporalTV = getScalarBool(getField(options, 0, "temporalTV"), -61);

	// MAP/prior-based algorithms
	MethodList.OSLOSEM = getScalarBool(getField(options, 0, "OSL_OSEM"), -61);
	MethodList.BSREM = getScalarBool(getField(options, 0, "BSREM"), -61);
	MethodList.MBSREM = getScalarBool(getField(options, 0, "MBSREM"), -61);
	MethodList.ROSEMMAP = getScalarBool(getField(options, 0, "ROSEM_MAP"), -61);
	MethodList.RBIOSL = getScalarBool(getField(options, 0, "OSL_RBI"), -61);
	MethodList.OSLCOSEM = getScalarUInt32(getField(options, 0, "OSL_COSEM"), -61);
	MethodList.PKMA = getScalarBool(getField(options, 0, "PKMA"), -61);
	MethodList.SPS = getScalarBool(getField(options, 0, "SPS"), -61);
	MethodList.PDHG = getScalarBool(getField(options, 0, "PDHG"), -61);
	MethodList.PDHGKL = getScalarBool(getField(options, 0, "PDHGKL"), -61);
	MethodList.PDHGL1 = getScalarBool(getField(options, 0, "PDHGL1"), -61);
	MethodList.PDDY = getScalarBool(getField(options, 0, "PDDY"), -61);
	MethodList.POCS = getScalarBool(getField(options, 0, "ASD_POCS"), -61);
	MethodList.SAGA = getScalarBool(getField(options, 0, "SAGA"), -61);
	MethodList.BB = getScalarBool(getField(options, 0, "BB"), -61);

	// Whether MAP/prior-based algorithms are used
	MethodList.MAP = getScalarBool(getField(options, 0, "MAP"), -61);

	// Custom prior
	MethodList.CUSTOM = getScalarBool(getField(options, 0, "custom"), -61);

	MethodList.FDK = getScalarBool(getField(options, 0, "FDK"), -61);

	// Primal-dual algorithms
	if (MethodList.PDHG || MethodList.PDHGKL || MethodList.PDHGL1 || MethodList.PDDY)
		MethodList.CPType = true;
}

#ifdef AF
// Transfers the device data to host
// First transfer the ArrayFire arrays from the device to the host pointers pointing to the mxArrays
// Transfer the mxArrays to the cell
inline void device_to_host(const RecMethods& MethodList, AF_im_vectors& vec, mxArray* cell, mxArray* FPcell, Weighting& w_vec,
	const uint32_t dim_n, const scalarStruct& inputScalars, std::vector<std::vector<std::vector<float>>>& FPEstimates
) {
    int64_t oo = 0;
    for (int timestep = 0; timestep < inputScalars.Nt; timestep++) {
        if (DEBUG) {
            mexPrintBase("vec.im_os.dims(0) = %d\n", vec.im_os[timestep][0].dims(0));
            mexPrintBase("vec.im_os.dims(1) = %d\n", vec.im_os[timestep][0].dims(1));
            mexEval();
        }
        if (inputScalars.storeFP && timestep == 0) {
            // All the frames are stored when handling the first one, the cell index is (timestep * Niter + iteration) * subsets + subset
            for (uint32_t uu = 0; uu < inputScalars.subsets * inputScalars.Niter * inputScalars.Nt; uu++) {
                const uint32_t jj = uu % inputScalars.subsets;
                const uint32_t kk = (uu / inputScalars.subsets) % inputScalars.Niter;
                const uint32_t tt = uu / (inputScalars.subsets * inputScalars.Niter);
                const mwSize dim[1] = { static_cast<mwSize>(FPEstimates[kk][jj + tt * inputScalars.subsets].size()) };
                mxArray* apu = mxCreateNumericArray(1, dim, mxSINGLE_CLASS, mxREAL);
#if defined(MX_HAS_INTERLEAVED_COMPLEX) && TARGET_API_VERSION > 700
                float* apuF = (float*)mxGetSingles(apu);
#else
                float* apuF = (float*)mxGetData(apu);
#endif
                std::copy(FPEstimates[kk][jj + tt * inputScalars.subsets].begin(), FPEstimates[kk][jj + tt * inputScalars.subsets].end(), apuF);
                mxSetCell(FPcell, static_cast<mwIndex>(uu), mxDuplicateArray(apu));
            }
        }
        // Transfer data back to host
        if (inputScalars.storeMultiResolution && inputScalars.nMultiVolumes > 0) {
            for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
                if (DEBUG) {
                    mexPrintBase("inputScalars.Nx[ii] = %d\n", inputScalars.Nx[ii]);
                    mexPrintBase("inputScalars.Ny[ii] = %d\n", inputScalars.Ny[ii]);
                    mexPrintBase("inputScalars.Nz[ii] = %d\n", inputScalars.Nz[ii]);
                    mexEval();
                }
                mxArray* apu = mxGetCell(cell, static_cast<mwIndex>(ii));
#if defined(MX_HAS_INTERLEAVED_COMPLEX) && TARGET_API_VERSION > 700
                float* apuF = (float*)mxGetSingles(apu);
#else
                float* apuF = (float*)mxGetData(apu);
#endif
                if (inputScalars.saveIter || inputScalars.saveIterationsMiddle > 0) {
                }
                else {
                    if (MethodList.FDK)
                        vec.rhs_os[timestep][ii].host(&apuF[static_cast<size_t>(timestep) * inputScalars.im_dim[ii]]);
                    else
                        vec.im_os[timestep][ii].host(&apuF[static_cast<size_t>(timestep) * inputScalars.im_dim[ii]]);
                    if (inputScalars.verbose >= 3)
                        mexPrint("Data transfered to host");
                }
            }
        }
        else {
            float* apuF = getSingles(cell, "solu");
            if (inputScalars.saveIter || inputScalars.saveIterationsMiddle > 0) {
            }
            else {
                if (MethodList.FDK && inputScalars.largeDim) {
                    //vec.rhs_os[0].host(&output[oo]);
                }
                else if (MethodList.FDK && !inputScalars.largeDim) {
                    vec.rhs_os[timestep][0].host(&apuF[oo]);
                }
                else
                    vec.im_os[timestep][0].host(&apuF[oo]);
                if (inputScalars.verbose >= 3)
                    mexPrint("Data transfered to host");
            }
        }
        if (DEBUG || inputScalars.verbose >= 3)
            mexPrintf("timestep = %u\n", timestep);
        af::sync();
        oo += inputScalars.im_dim[0];
    }
}
#endif
