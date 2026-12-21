/*************************************************************************************************************************************************
* MEX entry for the single scatter simulation (SSS) PET scatter estimation (implementation 2).
*
* Sets up the projector exactly like the reconstruction MEX (OpenCL_matrixfree.cpp) and then, instead of reconstructing, launches the SSS
* scatter projector (ProjectorClass::computeSSS -> projectorTypeSSS.cl, compiled with -DSSS). It reuses ArrayFire for the device context and
* the same Siddon ray tracer and sinogram detector coordinate functions as the reconstruction.
*
* Unlike the coarse-only stale prototype, this returns the SCALED scatter estimate (the raw estimate is fitted to the measured tails on the
* device, see ProjectorClass::scaleSSSTails), plus, optionally, the raw estimate and the tail mask. When the optional per-LOR detector
* efficiency (last input) is given, the fit is done on efficiency .* estimate and the scaled output includes the efficiency (measured units).
*
* Called from computeRawSSS.m as:
*   [scatterScaled, scatterRaw, tailMask] = SSS_matrixfree(options, image, mu, prompts, randoms, spWorld, spMu, T, Zc, ...
*                                            idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, nPairs, ...
*                                            nScatter, nT, nZ, Ndist, Nang, NSinos, coarse, ...
*                                            E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, tailMargin, scatterScale, useDSS, nDSSpairs, DSSRs, device, verbose, header_directory, eff, maskAtten, detEffExp, dssAngleStep, dssPlaneStep);
*
* NOTE: this file is built by install_mex.m alongside the other implementation-2 sources (as SSS_matrixfree / CUDA_SSS_matrixfree / HIP_SSS_matrixfree).
*
* Copyright (C) 2026 Ville-Veikko Wettenhovi
*
* This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
*
* This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
*************************************************************************************************************************************************/
#include "reconstructionAF.h"

/// SSS scatter estimation MEX entry.
/// Inputs (prhs):
///   0  options             : the OMEGA options struct, the same struct passed to the reconstruction MEX
///   1  image (single)      : current activity image, Nx*Ny*Nz
///   2  mu (single)         : attenuation image at 511 keV, Nx*Ny*Nz
///   3  prompts (single)    : measured prompt sinogram, Ndist*Nang*NSinos
///   4  randoms (single)    : randoms/delayed estimate, same size as prompts, or empty
///   5  spWorld (single)    : scatter point coordinates, 3*nScatter (x,y,z per point)
///   6  spMu (single)       : mu at each scatter point, nScatter
///   7  T (single)          : deduplicated transaxial detector positions, 2*nT
///   8  Zc (single)         : deduplicated axial detector positions, nZ
///   9  idxTA (uint32)      : transaxial detector index of the A endpoint per sampled transaxial bin
///   10 idxTB (uint32)      : ... B endpoint
///   11 idxZA (uint32)      : axial detector index of the A endpoint, one entry per RING PAIR
///   12 idxZB (uint32)      : ... B endpoint
///   13 zPairStart (uint32) : 0-based offset of each sinogram plane's first ring pair, NSinos
///   14 zPairCount (uint32) : number of ring pairs summed into each plane, NSinos
///   15 nPairs (uint32)     : total number of ring pairs (length of idxZA/idxZB)
///   16 nScatter, 17 nT, 18 nZ, 19 Ndist, 20 Nang, 21 NSinos, 22 coarse       (all uint32)
///   23 E_LLD, 24 E_UHD, 25 Delta_E, 26 detDim, 27 spVolume, 28 sigmaKN511     (all single)
///                           E_LLD/E_UHD are the lower and upper energy discriminator levels (keV)
///   29 tailMargin (int32)
///   30 scatterScale (uint32)
///   31 useDSS (uint32)      : 1 to add the double scatter term, 0 for single scatter only
///   32 nDSSpairs (uint32)   : scatter point pair multiplicity M of the double scatter sampling
///   33 DSSRs (single)       : scatter point separation threshold Rs (mm) for the analytic average
///   34 nTOF (uint32)       : number of TOF bins, <= 1 for non-TOF
///   35 nUbins (uint32)     : length of the per-ray emission profile at the uBinW step (computeSSS rescales it to its finer profile step)
///   36 uBinW (single)      : width of one TOF spatial bin (mm), c*TOF_width/2 (the profile itself is sampled at min(uBinW, sigmaTOF/4))
///   37 sigmaTOF (single)   : TOF resolution as a spatial sigma (mm), options.sigma_x
///   38 TOFCenter (single)  : nTOF bin centers along the LOR (mm), OMEGA order, or empty
///   39 device (uint32)
///   40 verbose (uint32)
///   41 header_directory (char)
///   42 eff (single)        : per-LOR detector efficiency e (the factor that multiplies the forward projection in the reconstruction
///                            model), Ndist*Nang*NSinos entries (NOT TOF dimensioned), or empty. When given, the tail fit is done on e .* s
///                            and scatterScaled = lambda * e .* s (measured units); scatterRaw is never multiplied by it.
///   43 maskAtten (single)  : optional (the call may have between 43 and 47 inputs). Attenuation image (same number of voxels as mu, input 2) used only
///                            for the scatter-tail mask, e.g. mu with the patient bed removed; empty or absent = the tail mask is built from mu.
///   44 detEffExp (scalar)  : optional (needs 45 inputs; single or double). Exponent p of the energy-dependent detection efficiency
///                            (511 / E)^p applied to every photon in the energy-window acceptance; empty, absent or 0 = off.
///   45 dssAngleStep (uint32)  : optional (needs 46 inputs; inputs 46 and 47 counting from 1). Angle step of the thinned LOR grid on which the
///   46 dssPlaneStep (uint32)    double scatter is evaluated (every dssAngleStep-th sinogram angle and every dssPlaneStep-th plane of each
///                            segment, interpolated in between; the radial dimension is never thinned). Empty or absent = 1 (every angle /
///                            plane); both must be >= 1. Only used when useDSS is 1.
/// Outputs (plhs):
///   0  scatterScaled (single) : the tail-scaled scatter estimate, Ndist*Nang*NSinos (times nTOF when TOF). Always requested/returned.
///                               Includes the detector efficiency when eff (input 42) is given.
///   1  scatterRaw (single)    : optional, the raw (unscaled) estimate, Ndist*Nang*NSinos (times nTOF when TOF)
///   2  tailMask (uint8)       : optional, 1 in the scatter-only tail, 0 elsewhere, Ndist*Nang*NSinos
void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
	if (nrhs < 43 || nrhs > 47)
		mexErrMsgTxt("SSS_matrixfree: there must be between 43 and 47 input arguments.");
	if (nlhs < 1 || nlhs > 3)
		mexErrMsgTxt("SSS_matrixfree: there must be between one and three output arguments.");

	const mxArray* options = prhs[0];
	const float* image = getSingles(prhs[1], "solu");
	const float* mu = getSingles(prhs[2], "solu");
	const float* prompts = getSingles(prhs[3], "solu");
	const float* randoms = mxIsEmpty(prhs[4]) ? nullptr : getSingles(prhs[4], "solu");
	const float* spWorld = getSingles(prhs[5], "solu");
	const float* spMu = getSingles(prhs[6], "solu");
	const float* T = getSingles(prhs[7], "solu");
	const float* Zc = getSingles(prhs[8], "solu");
	const uint32_t* idxTA = getUint32s(prhs[9], "solu");
	const uint32_t* idxTB = getUint32s(prhs[10], "solu");
	const uint32_t* idxZA = getUint32s(prhs[11], "solu");
	const uint32_t* idxZB = getUint32s(prhs[12], "solu");
	// Ring pairs summed into each sinogram plane by the span compression (see sinogramRingPairs.m):
	// idxZA/idxZB are indexed per PAIR, zPairStart/zPairCount give each plane's slice of them.
	const uint32_t* zPairStart = getUint32s(prhs[13], "solu");
	const uint32_t* zPairCount = getUint32s(prhs[14], "solu");
	const uint32_t nPairs = getScalarUInt32(prhs[15], 15);
	const uint32_t nScatter = getScalarUInt32(prhs[16], 16);
	const uint32_t nT = getScalarUInt32(prhs[17], 17);
	const uint32_t nZ = getScalarUInt32(prhs[18], 18);
	const uint32_t Ndist = getScalarUInt32(prhs[19], 19);
	const uint32_t Nang = getScalarUInt32(prhs[20], 20);
	const uint32_t NSinos = getScalarUInt32(prhs[21], 21);
	const uint32_t coarse = getScalarUInt32(prhs[22], 22);
	const float E_LLD = getScalarFloat(prhs[23], 23);
	const float E_UHD = getScalarFloat(prhs[24], 24);
	const float Delta_E = getScalarFloat(prhs[25], 25);
	const float detDim = getScalarFloat(prhs[26], 26);
	const float spVolume = getScalarFloat(prhs[27], 27);
	const float sigmaKN511 = getScalarFloat(prhs[28], 28);
	const int32_t tailMargin = getScalarInt32(prhs[29], 29);
	const uint32_t scatterScale = getScalarUInt32(prhs[30], 30);
	// Optional double scatter (Watson et al. 2020)
	const uint32_t useDSS = getScalarUInt32(prhs[31], 31);
	const uint32_t nDSSpairs = getScalarUInt32(prhs[32], 32);
	const float DSSRs = getScalarFloat(prhs[33], 33);
	// Time of flight. nTOF <= 1 means non-TOF; TOFCenter holds the bin centers as signed
	// positions along the LOR in mm, in OMEGA's bin order (center bin first, then +1, -1, ...).
	const uint32_t nTOF = getScalarUInt32(prhs[34], 34);
	const uint32_t nUbins = getScalarUInt32(prhs[35], 35);
	const float uBinW = getScalarFloat(prhs[36], 36);
	const float sigmaTOF = getScalarFloat(prhs[37], 37);
	const float* TOFCenter = mxIsEmpty(prhs[38]) ? nullptr : getSingles(prhs[38], "solu");
	const uint32_t device = getScalarUInt32(prhs[39], 39);
	// Sizes of the host arrays: computeSSS and the kernels read them without any further check, so a wrong size would be an out-of-bounds read
	// (the number of elements of the options image fields is taken the same way as computeSSS does, Nx*Ny*Nz of the first volume, below)
	if (!mxIsChar(prhs[41]))
		mexErrMsgTxt("SSS_matrixfree: header_directory (input 42) must be a char array.");
	const size_t nBinsSinoIn = static_cast<size_t>(Ndist) * static_cast<size_t>(Nang) * static_cast<size_t>(NSinos);
	const size_t nTOFIn = (nTOF > 1u) ? static_cast<size_t>(nTOF) : static_cast<size_t>(1);
	if (mxGetNumberOfElements(prhs[3]) != nBinsSinoIn * nTOFIn)
		mexErrMsgTxt("SSS_matrixfree: prompts (input 4) must have exactly Ndist*Nang*NSinos*max(nTOF,1) elements.");
	if (nTOF > 1u && (mxIsEmpty(prhs[38]) || mxGetNumberOfElements(prhs[38]) < static_cast<size_t>(nTOF)))
		mexErrMsgTxt("SSS_matrixfree: TOFCenter (input 39) must have at least nTOF elements when nTOF > 1.");
	if (mxGetNumberOfElements(prhs[5]) < 3 * static_cast<size_t>(nScatter))
		mexErrMsgTxt("SSS_matrixfree: spWorld (input 6) must have at least 3*nScatter elements.");
	if (mxGetNumberOfElements(prhs[6]) < static_cast<size_t>(nScatter))
		mexErrMsgTxt("SSS_matrixfree: spMu (input 7) must have at least nScatter elements.");
	if (mxGetNumberOfElements(prhs[7]) < 2 * static_cast<size_t>(nT))
		mexErrMsgTxt("SSS_matrixfree: T (input 8) must have at least 2*nT elements.");
	if (mxGetNumberOfElements(prhs[8]) < static_cast<size_t>(nZ))
		mexErrMsgTxt("SSS_matrixfree: Zc (input 9) must have at least nZ elements.");
	const size_t nBinsTIn = static_cast<size_t>((Ndist + coarse - 1u) / (coarse > 0u ? coarse : 1u)) * static_cast<size_t>(Nang);
	if (mxGetNumberOfElements(prhs[9]) < nBinsTIn || mxGetNumberOfElements(prhs[10]) < nBinsTIn)
		mexErrMsgTxt("SSS_matrixfree: idxTA and idxTB (inputs 10 and 11) must have at least ceil(Ndist/coarse)*Nang elements.");
	if (mxGetNumberOfElements(prhs[11]) < static_cast<size_t>(nPairs) || mxGetNumberOfElements(prhs[12]) < static_cast<size_t>(nPairs))
		mexErrMsgTxt("SSS_matrixfree: idxZA and idxZB (inputs 12 and 13) must have at least nPairs elements.");
	if (mxGetNumberOfElements(prhs[13]) < static_cast<size_t>(NSinos) || mxGetNumberOfElements(prhs[14]) < static_cast<size_t>(NSinos))
		mexErrMsgTxt("SSS_matrixfree: zPairStart and zPairCount (inputs 14 and 15) must have at least NSinos elements.");
	// computeSSS wraps the randoms as exactly as many floats as the prompts (Ndist*Nang*NSinos*nTOF). The delayed randoms are normally
	// NON-TOF, so passing them as they are with TOF data would be read nTOF times past the end of the array; computeRawSSS spreads them
	// over the TOF bins before the call, and this check refuses anything else instead of over-reading the host buffer.
	if (!mxIsEmpty(prhs[4]) && mxGetNumberOfElements(prhs[4]) != mxGetNumberOfElements(prhs[3]))
		mexErrMsgTxt("SSS_matrixfree: randoms must have exactly as many elements as prompts (a non-TOF randoms estimate has to be spread over the TOF bins first).");
	// Optional per-LOR detector efficiency: empty (no efficiency) or exactly one value per sinogram bin (not TOF dimensioned)
	const float* eff = nullptr;
	if (!mxIsEmpty(prhs[42])) {
		if (mxGetNumberOfElements(prhs[42]) != static_cast<size_t>(Ndist) * static_cast<size_t>(Nang) * static_cast<size_t>(NSinos))
			mexErrMsgTxt("SSS_matrixfree: eff must be empty or have exactly Ndist*Nang*NSinos elements.");
		eff = getSingles(prhs[42], "solu");
	}
	// Optional attenuation image for the scatter-tail mask only (input 43): empty/absent = the tail mask is built from mu
	const float* maskAtten = nullptr;
	if (nrhs > 43 && !mxIsEmpty(prhs[43])) {
		if (mxGetNumberOfElements(prhs[43]) != mxGetNumberOfElements(prhs[2]))
			mexErrMsgTxt("SSS_matrixfree: the mask attenuation image must have exactly as many elements as the attenuation image mu.");
		maskAtten = getSingles(prhs[43], "solu");
	}
	// Optional exponent of the energy-dependent detection efficiency (input 44): empty/absent = 0 = off
	float detEffExp = 0.f;
	if (nrhs > 44 && !mxIsEmpty(prhs[44]))
		detEffExp = getScalarFloat(prhs[44], 44);
	// Optional angle and plane step of the thinned double scatter row set (inputs 45 and 46): empty/absent = 1 (every angle / plane)
	uint32_t dssAngleStep = 1u, dssPlaneStep = 1u;
	if (nrhs > 45 && !mxIsEmpty(prhs[45]))
		dssAngleStep = getScalarUInt32(prhs[45], 45);
	if (nrhs > 46 && !mxIsEmpty(prhs[46]))
		dssPlaneStep = getScalarUInt32(prhs[46], 46);
	if (dssAngleStep < 1u || dssPlaneStep < 1u)
		mexErrMsgTxt("SSS_matrixfree: dssAngleStep and dssPlaneStep must be at least 1.");
	char* header_directory = mxArrayToString(prhs[41]);

	// Populate the geometry/scalars from the options struct exactly as the reconstruction MEX does, so the projector geometry
	// (image size, voxel size, FOV corners, detector layout) matches the reconstruction.
	scalarStruct inputScalars;
	loadInput(inputScalars, options);
	inputScalars.subsetsUsed = inputScalars.subsets;

	// loadInput does NOT populate the image geometry: the reconstruction MEX (OpenCL_matrixfree.cpp) receives Nx/Ny/Nz/dx/dy/dz/bx/by/bz
	// as explicit MEX arguments and fills these vectors itself. addProjector turns them into b, d and bmax, which computeSSS passes to the
	// Siddon ray tracer, so without this the FOV box collapses to a point at the origin and every ray sum comes back as zero.
	// The field types match what computeImplementation23.m hands the reconstruction MEX: Nx/Ny/Nz are uint32, dx..bz are single.
	{
		const mxArray* fld = nullptr;
		size_t sX = 0;
		fld = getField(options, 0, "Nx"); sX = mxGetNumberOfElements(fld);
		uint32_t* pNx = getUint32s(fld, "solu"); inputScalars.Nx = std::vector<uint32_t>(pNx, pNx + sX);
		fld = getField(options, 0, "Ny"); sX = mxGetNumberOfElements(fld);
		uint32_t* pNy = getUint32s(fld, "solu"); inputScalars.Ny = std::vector<uint32_t>(pNy, pNy + sX);
		fld = getField(options, 0, "Nz"); sX = mxGetNumberOfElements(fld);
		uint32_t* pNz = getUint32s(fld, "solu"); inputScalars.Nz = std::vector<uint32_t>(pNz, pNz + sX);
		fld = getField(options, 0, "dx"); sX = mxGetNumberOfElements(fld);
		float* pdx = getSingles(fld, "solu"); inputScalars.dx = std::vector<float>(pdx, pdx + sX);
		fld = getField(options, 0, "dy"); sX = mxGetNumberOfElements(fld);
		float* pdy = getSingles(fld, "solu"); inputScalars.dy = std::vector<float>(pdy, pdy + sX);
		fld = getField(options, 0, "dz"); sX = mxGetNumberOfElements(fld);
		float* pdz = getSingles(fld, "solu"); inputScalars.dz = std::vector<float>(pdz, pdz + sX);
		fld = getField(options, 0, "bx"); sX = mxGetNumberOfElements(fld);
		float* pbx = getSingles(fld, "solu"); inputScalars.bx = std::vector<float>(pbx, pbx + sX);
		fld = getField(options, 0, "by"); sX = mxGetNumberOfElements(fld);
		float* pby = getSingles(fld, "solu"); inputScalars.by = std::vector<float>(pby, pby + sX);
		fld = getField(options, 0, "bz"); sX = mxGetNumberOfElements(fld);
		float* pbz = getSingles(fld, "solu"); inputScalars.bz = std::vector<float>(pbz, pbz + sX);
	}
	// Derived image sizes, as loadInput's type >= 0 branch would have computed them (it cannot run there, since it needs Nx above).
	inputScalars.Nxy = inputScalars.Nx[0] * inputScalars.Ny[0];
	inputScalars.im_dim.resize(inputScalars.multiResolution ? inputScalars.nMultiVolumes + 1 : 1);
	inputScalars.im_dim[0] = static_cast<int64_t>(inputScalars.Nxy) * static_cast<int64_t>(inputScalars.Nz[0]);
	if (inputScalars.multiResolution)
		for (int ii = 1; ii <= inputScalars.nMultiVolumes; ii++)
			inputScalars.im_dim[ii] = static_cast<int64_t>(inputScalars.Nx[ii]) * static_cast<int64_t>(inputScalars.Ny[ii]) * static_cast<int64_t>(inputScalars.Nz[ii]);
	// The SSS prints should respect the caller's verbosity rather than whatever loadInput picked up from options.
	inputScalars.verbose = getScalarUInt32(prhs[40], 40);
	// image, mu and the optional mask attenuation image have to match the image size of the options (what computeSSS reads and uploads)
	{
		const size_t nVox = static_cast<size_t>(inputScalars.Nx[0]) * static_cast<size_t>(inputScalars.Ny[0]) * static_cast<size_t>(inputScalars.Nz[0]);
		if (mxGetNumberOfElements(prhs[1]) != nVox) {
			mxFree(header_directory);
			mexErrMsgTxt("SSS_matrixfree: image (input 2) must have exactly Nx*Ny*Nz elements.");
		}
		if (mxGetNumberOfElements(prhs[2]) != nVox) {
			mxFree(header_directory);
			mexErrMsgTxt("SSS_matrixfree: mu (input 3) must have exactly Nx*Ny*Nz elements.");
		}
		if (maskAtten && mxGetNumberOfElements(prhs[43]) != nVox) {
			mxFree(header_directory);
			mexErrMsgTxt("SSS_matrixfree: the mask attenuation image (input 44) must have exactly Nx*Ny*Nz elements.");
		}
	}

	RecMethods MethodList;
	// The SSS runs no reconstruction algorithm, so MethodList stays default-constructed (all flags false). The algorithm-specific arrays
	// of the options (lambda, alpha_PKMA, the PDHG step sizes, ...) only exist after prepass_phase, which the options given here have not
	// gone through. Reading them for PKMA and other algorithms overran the arrays.
	Weighting w_vec;
	form_data_variables(w_vec, options, inputScalars, MethodList);

	// Everything from here on uses ArrayFire and the device. Exceptions are caught (as in OpenCL_matrixfree.cpp), the ArrayFire memory pool
	// is released on the success and the failure path alike, and the error is raised only after the cleanup, outside the try block, so that
	// it is not swallowed by the handlers and header_directory is freed first.
	int st = -1;
	try {
		// Select the ArrayFire device (shares its context/queue with the projector)
		af::setDevice(device);

		// Create and initialize the projector: this sets up the OpenCL/CUDA/HIP context and the geometry (b, d, bmax) used by computeSSS
		ProjectorClass proj;
		if (proj.addProjector(inputScalars, w_vec, MethodList, header_directory) != 0) {
			mexPrint("SSS_matrixfree: failed to initialize the projector.");
		}
		else {
			// Outputs (full sinogram sized)
			const mwSize nTOFout = (nTOF > 1u) ? static_cast<mwSize>(nTOF) : 1;
			// The estimate carries a TOF dimension; the scatter-tail mask comes from the attenuation and
			// is the same in every bin, so it stays one sinogram.
			const mwSize nBinsSino = static_cast<mwSize>(Ndist) * static_cast<mwSize>(Nang) * static_cast<mwSize>(NSinos);
			const mwSize nFull = nBinsSino * nTOFout;
			plhs[0] = mxCreateNumericMatrix(nFull, 1, mxSINGLE_CLASS, mxREAL);
			float* scatterScaled = getSingles(plhs[0], "solu");
			float* scatterRaw = nullptr;
			uint8_t* tailMask = nullptr;
			if (nlhs >= 2) {
				plhs[1] = mxCreateNumericMatrix(nFull, 1, mxSINGLE_CLASS, mxREAL);
				scatterRaw = getSingles(plhs[1], "solu");
			}
			if (nlhs >= 3) {
				plhs[2] = mxCreateNumericMatrix(nBinsSino, 1, mxUINT8_CLASS, mxREAL);
				tailMask = getUint8s(plhs[2], "solu");
			}

			// Launch the SSS scatter projector (ray-sum tables + combine + interpolation/mask kernels + on-device tail scaling)
			st = proj.computeSSS(header_directory, inputScalars, mu, image, prompts, randoms, eff, spWorld, spMu,
				T, Zc, idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, nPairs, nScatter, nT, nZ,
				Ndist, Nang, NSinos, coarse, E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511,
				tailMargin, scatterScale, useDSS, nDSSpairs, DSSRs,
				nTOF, nUbins, uBinW, sigmaTOF, TOFCenter, scatterScaled, scatterRaw, tailMask, maskAtten, detEffExp, dssAngleStep, dssPlaneStep);
		}
	}
	catch (const af::exception& e) {
		mexPrintBase("SSS_matrixfree: ArrayFire exception: %s\n", e.what());
		st = -1;
	}
	catch (const std::exception& e) {
		mexPrintBase("SSS_matrixfree: exception: %s\n", e.what());
		st = -1;
	}
	catch (...) {
		mexPrint("SSS_matrixfree: unknown exception during the scatter estimation");
		st = -1;
	}
	// Release the ArrayFire memory pool on both paths (the projector and the af::arrays of computeSSS are out of scope here), so that the
	// next reconstruction does not find the device memory held by the pool. The cleanup itself must not throw out of the MEX.
	try {
		af::deviceGC();
	}
	catch (...) {
		mexPrint("SSS_matrixfree: ArrayFire cleanup failed");
	}
	mxFree(header_directory);
	if (st != 0)
		mexErrMsgTxt("SSS_matrixfree: the SSS computation failed.");
}
