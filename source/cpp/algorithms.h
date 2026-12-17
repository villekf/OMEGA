#pragma once
#include "functions.hpp"
#include "priors.h"

// Prior gradient used by the one-step-late type methods: the spatial prior gradient (dU) plus the temporal prior gradient (dUt) if one was computed
inline af::array totalPriorGradient(const AF_im_vectors& vec, const RecMethods& MethodList, const uint32_t timestep)
{
	if ((MethodList.TemporalSmoothness || MethodList.TemporalTV) && vec.dUt[timestep].elements() > 1) {
		if (vec.dU[timestep].elements() > 1)
			return vec.dU[timestep] + vec.dUt[timestep];
		else
			return vec.dUt[timestep];
	}
	return vec.dU[timestep];
}

/// <summary>
/// Computes the final MLEM/OSEM update
/// </summary>
/// <param name="im Current image estimate"></param>
/// <param name="Summ Sensitivity image for the current subset"></param>
/// <param name="rhs Backprojection"></param>
/// <returns>MLEM/OSEM image</returns>
inline af::array EM(const af::array& im, const af::array& Summ, const af::array& rhs)
{
	return (im / Summ * rhs);
}

/// <summary>
/// This function computes one-step-late phase for COSEM/OSEM/MLEM-based reconstructions
/// </summary>
/// <param name="Summ Sensitivity image for the current subset"></param>
/// <param name="dU Gradient of the selected prior"></param>
/// <param name="epps Small value used to prevent division by zero"></param>
/// <returns>OSL regularized sensitivity image</returns>
inline af::array OSL(const af::array& Summ, const af::array& dU, const float epps)
{
	return (Summ + dU + epps);
}

// Computes the final MBSREM update
// Can use image-based preconditioners which are applied before the final update
inline int MBSREM(af::array& im, af::array& rhs, const float U, const std::vector<float> lam, const uint32_t timestep, const uint32_t iter, const uint32_t osa_iter, const scalarStruct& inputScalars, Weighting& w_vec, ProjectorClass& proj, const int ii = 0) {
	int status = 0;
	const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
	af::array output;
	// applyImagePreconditioning only reads the image argument, so the selected image can always be passed
	const af::array apuIm = af::select(im >= (U / 2.f), U - im, im);
	status = applyImagePreconditioning(w_vec, inputScalars, rhs, apuIm, proj, timestep, kk, ii);
	if (status != 0)
		return -1;
#ifndef CPU
	status = poissonUpdateAF(im, rhs, inputScalars, lam[iter], inputScalars.epps, U, proj, ii);
	if (status != 0)
		return -1;
#else
	// The same computation as the GPU PoissonUpdateVoxel (MBSREM, general_opencl_functions.h): the lower bound fmax(epps, .) only with
	// enforcePositivity (fmax returns epps for a NaN, hence the select on imApu >= epps), then the upper bound U - epps if imApu >= U
	im = im + lam[iter] * rhs;
	if (inputScalars.enforcePositivity)
		im = af::select(im >= inputScalars.epps, im, inputScalars.epps);
	im = af::select(im >= U, U - inputScalars.epps, im);
#endif
	return status;
}

// BSREM subset update
inline int BSREM(af::array& im, const af::array& rhs, const std::vector<float> lam, const uint32_t iter, const scalarStruct& inputScalars, ProjectorClass& proj, const int ii = 0)
{
	int status = 0;
#ifndef CPU
	status = poissonUpdateAF(im, rhs, inputScalars, lam[iter], inputScalars.epps, 1.f, proj, ii);
	if (status != 0)
		return -1;
#else
	// The same computation as the GPU PoissonUpdateVoxel (BSREM, general_opencl_functions.h): the lower bound fmax(epps, .) only with
	// enforcePositivity (fmax returns epps for a NaN, hence the select on im >= epps), no upper bound
	im = (im + lam[iter] * rhs * im);
	if (inputScalars.enforcePositivity)
		im = af::select(im >= inputScalars.epps, im, inputScalars.epps);
#endif
	return status;
}

// Subset-based separable paraboidal surrogates
inline int SPS(af::array& im, af::array& rhs, const float U, const std::vector<float> lam, const uint32_t timestep, const uint32_t iter, const uint32_t osa_iter, const scalarStruct& inputScalars, Weighting& w_vec, ProjectorClass& proj, const int ii = 0) {
	int status = 0;
	const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
	if (DEBUG) {
		mexPrintBase("U = %f\n", U);
		mexPrintBase("iter = %d\n", iter);
		mexPrintBase("lam[iter] = %f\n", lam[iter]);
		mexPrintBase("w_vec.dP[timestep] = %f\n", af::sum<float>(w_vec.dP[timestep][ii]));
		mexEval();
	}
	status = applyImagePreconditioning(w_vec, inputScalars, rhs, im, proj, timestep, kk, ii);
	if (status != 0)
		return -1;
	// applyImagePreconditioning has already multiplied rhs with dP if the curvature preconditioner (type 6) is enabled, so dP
	// is applied here only otherwise. This way dP is applied exactly once
	if (w_vec.precondTypeIm[6])
		im += lam[iter] * rhs;
	else
		im += lam[iter] * rhs * w_vec.dP[timestep][ii];
	im = af::select(im <= 0.f, inputScalars.epps, im);
	return 0;
}

// ECOSEM update
inline af::array ECOSEM(const af::array& im, const af::array& D, const af::array& OSEM_apu, const af::array& COSEM_apu, const float epps)
{
	float alpha_eco = 1.f;
	af::array output = alpha_eco * OSEM_apu + (1.f - alpha_eco) * COSEM_apu;
	float eco_s1 = af::sum<float>(D * (-COSEM_apu * af::log(im + epps) + im));
	float eco_s2 = af::sum<float>(D * (-COSEM_apu * af::log(output + epps) + output));
	while (alpha_eco > 0.0096f && eco_s1 < eco_s2) {
		alpha_eco *= 0.9f;
		output = alpha_eco * OSEM_apu + (1.f - alpha_eco) * COSEM_apu;
		eco_s2 = af::sum<float>(D * (-COSEM_apu * af::log(output + epps) + output));
	}
	if (alpha_eco <= 0.0096f)
		output = COSEM_apu;
	return output;
}

// ROSEM update
inline af::array ROSEM(const af::array& im, const af::array& Summ, const af::array& rhs, const std::vector<float> lam, const uint32_t iter)
{
	return (im + lam[iter] * im / Summ * (rhs - Summ));
}

// RBI update
// cachedMax (optional) caches max(Summ / D) of the beta == 0 branch, 0 means not computed yet
inline af::array RBI(const af::array& im, const af::array& Summ, const af::array& rhs, const af::array& D = af::constant(0.f, 1, 1), const float beta = 0.f, const af::array& dU = af::constant(0.f, 1, 1), float* cachedMax = nullptr, const float epps = 1e-8f)
{
	af::array output = im;
	if (beta == 0.f) {
		float maxVal;
		if (cachedMax && *cachedMax > 0.f)
			maxVal = *cachedMax;
		else {
			maxVal = af::max<float>(Summ / D);
			if (cachedMax)
				*cachedMax = maxVal;
		}
		const float Summa = 1.f / maxVal;
		output += Summa * (im / D) * (rhs);
	}
	else {
		// The denominator (D + prior gradient) is limited like in OSL-OSEM: at least 10 % of D and at least epps where D is ~0
		// (outside the measured region), so that it cannot change sign or divide by zero with a strong prior.
		// The floored denominator replaces D + dU in all places, which keeps the OSL form x * BP(y / ybar) / denom (with the RBI
		// step scaling): rhs = BP(y / ybar) - D, so rhs + D - denom equals rhs - dU when the floor is not active, and
		// (Summ - D + denom) equals Summ + dU
		const af::array denom = (af::max)(D + dU, (af::max)(0.1f * D, static_cast<double>(epps)));
		const float Summa = 1.f / af::max<float>((Summ - D + denom) / denom);
		output += Summa * (im / denom) * (rhs + D - denom);
	}
	return output;
}

// DRAMA update
inline af::array DRAMA(const af::array& im, const af::array& Summ, const af::array& rhs, const std::vector<float> lam, const uint32_t iter, const uint32_t sub_iter, const uint32_t Niter)
{
	// lam_drama is an Niter x subsets matrix in column-major order, so element (iter, sub_iter) is at sub_iter * Niter + iter
	return (im + lam[sub_iter * Niter + iter] * im / Summ * rhs);
}

// MAP-phase for BSREM and ROSEM-MAP
// Iteration update
inline void MAP(af::array& im, const float lam, const af::array& dU, const float epps)
{
	im -= lam * im * dU;
	im = af::select(im < epps, epps, im);
	im.eval();
}

// C_coSum is the sum over the subsets of the complete-data matrix (maintained as a running sum by the caller)
inline af::array COSEM(const af::array& im, const af::array& C_coSum, const af::array& D, const float h, const uint32_t COSEM_TYPE)
{
	af::array output;
	if (COSEM_TYPE == 1) {
		output = af::pow(C_coSum / D, h);
	}
	else {
		output = (C_coSum / D);
	}
	return output;
}

// PKMA
// Can use image-based preconditioners which are applied before the final update
inline int PKMA(af::array& im, af::array& rhs, Weighting& w_vec, const scalarStruct& inputScalars, const uint32_t timestep, const uint32_t iter, const uint32_t osa_iter, ProjectorClass& proj, const int ii = 0) {
	int status = 0;
	const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
	status = applyImagePreconditioning(w_vec, inputScalars, rhs, im, proj, timestep, kk, ii);
	if (status != 0)
		return -1;
	if (inputScalars.computeRelaxation) {
		// With largeDim the first relaxation parameter is computed over the whole volume before the subvolumes are processed
		if (kk == 0 && ii == 0 && !inputScalars.largeDim) {
			w_vec.lambda[timestep][iter] = af::norm(im) / af::norm(rhs) * .25f;
			if (DEBUG) {
				const float kerroin = af::norm(im) / af::norm(rhs * w_vec.lambda[timestep][iter]);
				const float kerroin2 = std::fabs(af::max<float>(im) / af::max<float>(rhs));
				const float kerroin3 = af::median<float>(im) / af::median<float>(rhs);
				mexPrintBase("kerroin = %f\n", kerroin);
				mexPrintBase("kerroinMax = %f\n", kerroin2);
				mexPrintBase("kerroinMed = %f\n", kerroin3);
				mexEval();
			}
		}
		else if (iter > 0 && osa_iter == 0 && ii == 0)
			// The decay is applied to the initial lambda; multiplying the previous value would compound the decay
			w_vec.lambda[timestep][iter] = w_vec.lambda[timestep][0] / (iter / 35.f + 1.f);
		if (DEBUG) {
			const float kerroin = af::norm(im) / af::norm(rhs * w_vec.lambda[timestep][iter]);
			const float kerroin2 = std::fabs(af::max<float>(im) / af::max<float>(rhs));
			const float kerroin3 = af::median<float>(im) / af::median<float>(rhs);
			const float kerroin4 = af::norm(im) / af::norm(rhs);
			const float kerroin5 = af::norm(im / rhs);
			const float kerroin6 = af::norm(im + rhs);
			const float kerroin7 = af::mean<float>(im) / af::mean<float>(rhs);
			mexPrintBase("kerroin = %f\n", kerroin);
			mexPrintBase("kerroinMax = %f\n", kerroin2);
			mexPrintBase("kerroinMed = %f\n", kerroin3);
			mexPrintBase("kerroin4 = %f\n", kerroin4);
			mexPrintBase("kerroinJako = %f\n", kerroin5);
			mexPrintBase("kerroinSumma = %f\n", kerroin6);
			mexPrintBase("kerroinMean = %f\n", kerroin7);
			mexPrintBase("w_vec.lambda[timestep][iter] = %f\n", w_vec.lambda[timestep][iter]);
			mexEval();
		}
	}
	if (inputScalars.relaxScaling) {
		const float kerroin = af::norm(im) / af::norm(rhs * w_vec.lambda[timestep][iter]);
			if (kerroin < 1.5f && kerroin > 0.f)
				w_vec.lambda[timestep][iter] *= (kerroin / 1.5f);
		if (DEBUG) {
			const float kerroin2 = std::fabs(af::max<float>(im) / af::max<float>(rhs * w_vec.lambda[timestep][iter]));
			const float kerroin3 = af::median<float>(im) / af::median<float>(rhs * w_vec.lambda[timestep][iter]);
			mexPrintBase("kerroin = %f\n", kerroin);
			mexPrintBase("kerroinMax = %f\n", kerroin2);
			mexPrintBase("kerroinMed = %f\n", kerroin3);
			mexPrintBase("w_vec.lambda[timestep][iter] = %f\n", w_vec.lambda[timestep][iter]);
			mexEval();
		}
	}
#ifndef CPU
	status = poissonUpdateAF(im, rhs, inputScalars, w_vec.lambda[timestep][iter], inputScalars.epps, w_vec.alphaM[timestep][kk], proj, ii);
	if (status != 0)
		return -1;
#else
	af::array im_apu = im - w_vec.lambda[timestep][iter] * rhs;
	if (inputScalars.enforcePositivity)
		im_apu = af::select(im_apu < inputScalars.epps, inputScalars.epps, im_apu);
	im = (1.f - w_vec.alphaM[timestep][kk]) * im + w_vec.alphaM[timestep][kk] * im_apu;
#endif
	return status;
}

inline void LSQR(const scalarStruct& inputScalars, Weighting& w_vec, const uint32_t timestep, const uint32_t iter, AF_im_vectors& vec, const int ii = 0) {
	if (iter == 0)
		vec.wLSQR[timestep][ii] = vec.im_os[timestep][ii];
	vec.im_os[timestep][ii] = vec.rhs_os[timestep][ii] - w_vec.betaLSQR[timestep] * vec.im_os[timestep][ii];
	if (ii == inputScalars.nMultiVolumes) {
		af::array temp = vec.im_os[timestep][0];
		for (int ll = 1; ll <= inputScalars.nMultiVolumes; ll++)
			temp = af::join(0, vec.im_os[timestep][ll], temp);
		w_vec.alphaLSQR[timestep] = af::norm(temp);
		for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++)
			vec.im_os[timestep][ll] = vec.im_os[timestep][ll] / w_vec.alphaLSQR[timestep];
		const float rho_ = sqrt(w_vec.rhoLSQR[timestep] * w_vec.rhoLSQR[timestep] + w_vec.betaLSQR[timestep] * w_vec.betaLSQR[timestep]);
		const float c = w_vec.rhoLSQR[timestep] / rho_;
		const float s = w_vec.betaLSQR[timestep] / rho_;
		w_vec.thetaLSQR[timestep] = s * w_vec.alphaLSQR[timestep];
		w_vec.rhoLSQR[timestep] = -c * w_vec.alphaLSQR[timestep];
		const float phi_ = c * w_vec.phiLSQR[timestep];
		w_vec.phiLSQR[timestep] = s * w_vec.phiLSQR[timestep];
		for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++) {
			vec.fLSQR[timestep][ll] = (phi_ / rho_) * vec.wLSQR[timestep][ll] + vec.fLSQR[timestep][ll];
			vec.fLSQR[timestep][ll].eval();
			vec.wLSQR[timestep][ll] = vec.im_os[timestep][ll] - (w_vec.thetaLSQR[timestep] / rho_) * vec.wLSQR[timestep][ll];
			vec.wLSQR[timestep][ll].eval();
			if (iter == inputScalars.Niter - 1)
				vec.im_os[timestep][ll] = vec.fLSQR[timestep][ll];
		}
	}
}

inline void CGLS(const scalarStruct& inputScalars, Weighting& w_vec, const uint32_t timestep, const uint32_t iter, AF_im_vectors& vec, const int ii = 0, const bool largeDim = false) {
	if (ii == inputScalars.nMultiVolumes) {
		if (!largeDim) {
			float gamma_ = 0.f;
			for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++)
				gamma_ += af::dot<float>(vec.rhs_os[timestep][ll], vec.rhs_os[timestep][ll]);
			//gamma_ += af::sum<float>(vec.rhs_os[ll] * vec.rhs_os[ll]);
			// The forward/back projectors of types 4, 5, 6 and mixed pairs are not exact adjoints. CGLS then loses conjugacy
			// and diverges after a few tens of iterations (CT tests, 2026-11). Restarting the search direction every 20
			// iterations (beta = 0, i.e. p = s) keeps it stable. With an exact adjoint pair (types 1-3, same type for the
			// forward and back projection) CGLS is unchanged.
			const bool exactAdjoint = (inputScalars.FPType == inputScalars.BPType) && inputScalars.FPType >= 1 && inputScalars.FPType <= 3;
			const bool restart = !exactAdjoint && ((iter + 1) % 20u == 0u);
			const float beta = restart ? 0.f : gamma_ / w_vec.gammaCGLS;
			for (int ll = 0; ll <= inputScalars.nMultiVolumes; ll++) {
				vec.fCGLS[ll] = vec.fCGLS[ll] + w_vec.alphaCGLS * vec.im_os[timestep][ll];
				vec.fCGLS[ll].eval();
				if (iter == inputScalars.Niter - 1)
					vec.im_os[timestep][ll] = vec.fCGLS[ll];
				else
					vec.im_os[timestep][ll] = vec.rhs_os[timestep][ll] + beta * vec.im_os[timestep][ll];
			}
			w_vec.gammaCGLS = gamma_;
		}
		else {
			w_vec.gammaTempCGLS += af::dot<float>(vec.rhs_os[timestep][0], vec.rhs_os[timestep][0]);
			vec.fCGLS[0] = vec.fCGLS[0] + w_vec.alphaCGLS * vec.im_os[timestep][0];
			vec.fCGLS[0].eval();
			if (iter == inputScalars.Niter - 1)
				vec.im_os[timestep][0] = vec.fCGLS[0];
		}
	}
}

inline int SART(scalarStruct& inputScalars, Weighting& w_vec, const RecMethods& MethodList, AF_im_vectors& vec, ProjectorClass& proj, const af::array& mData, const af::array& g, std::vector<int64_t>& length, const int64_t* pituus, const uint32_t timestep, const uint32_t osa_iter, const uint32_t iter, const af::array& Summ, const af::array& rhs, const float lam, const int ii = 0, const std::vector<af::array>* sartFrames = nullptr) {
	af::array imOld;
	if (MethodList.prior && !MethodList.POCS)
		imOld = vec.im_os[timestep][ii].copy();
	vec.im_os[timestep][ii] += lam * (rhs / Summ);
	if (MethodList.prior && !MethodList.POCS) {
		vec.im_os[timestep][ii] = af::select(vec.im_os[timestep][ii] < 0.f, 0.f, vec.im_os[timestep][ii]);
		af::eval(vec.im_os[timestep][ii]);
		if (ii == 0) {
			int status = 0;
			const float dp = static_cast<float>(af::norm(vec.im_os[timestep][ii] - imOld));
			for (int kk = 0; kk < w_vec.ng; kk++) {
                // Spatial prior
				status = applySpatialPrior(vec, w_vec, MethodList, inputScalars, proj, w_vec.beta, timestep, osa_iter + inputScalars.subsetsUsed * iter);
				if (status != 0) return status;
				vec.dU[timestep] /= (af::norm(vec.dU[timestep]) + inputScalars.epps);
				af::eval(vec.dU[timestep]);
				vec.im_os[timestep][ii] -= dp * w_vec.beta * vec.dU[timestep];

                if (MethodList.TemporalSmoothness || MethodList.TemporalTV) { // Temporal prior
                    // Only this timestep is computed, with the neighbour frames from the start of the subiteration
                    status = applyTemporalPrior(vec, w_vec, MethodList, inputScalars, proj, false, sartFrames, static_cast<int>(timestep));
                    if (status != 0) return status;
                    vec.dUt[timestep] /= (af::norm(vec.dUt[timestep]) + inputScalars.epps);
                    af::eval(vec.dUt[timestep]);
                    vec.im_os[timestep][ii] -= dp * w_vec.beta_temporal * vec.dUt[timestep];
                }

				af::eval(vec.im_os[timestep][ii]);
			}
		}
	}
	return 0;
}

// Necessary PDHG step, when using subsets, before regularization is applied
inline void PDHG1(af::array& rhs, const scalarStruct& inputScalars, Weighting& w_vec, AF_im_vectors& vec, const uint32_t timestep, const uint32_t subIter = 0, const int ii = 0) {
	if (inputScalars.adaptiveType >= 1)
		vec.rhsCP[timestep][ii] = rhs.copy();
	if (inputScalars.subsetsUsed > 1) {
		if (DEBUG) {
			mexPrintBase("vec.uCP[ii] = %f\n", af::sum<float>(vec.uCP[timestep][ii]));
			mexPrintBase("w_vec.thetaCP[timestep][subIter] = %f\n", w_vec.thetaCP[timestep][subIter]);
			mexEval();
		}
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Using PDHG w/ subsets");
		vec.uCP[timestep][ii] += rhs;
		vec.uCP[timestep][ii].eval();
		rhs = vec.uCP[timestep][ii] + (static_cast<float>(inputScalars.subsetsUsed) * w_vec.thetaCP[timestep][subIter]) * rhs;
		if (DEBUG) {
			mexPrintBase("rhs = %f\n", af::sum<float>(rhs));
			mexEval();
		}
	}
}

// Final PDHG update step
// Different methods for subset and non-subset cases
inline int PDHG2(af::array& im, af::array& rhs, scalarStruct& inputScalars, Weighting& w_vec, AF_im_vectors& vec, ProjectorClass& proj, const uint32_t iter, const uint32_t timestep, const uint32_t subIter = 0, const int ii = 0, 
	const int64_t* pituus = nullptr, const af::array& g = af::constant(0.f, 0), const uint64_t m_size = 1, const std::vector<int64_t>& length = std::vector<int64_t>(0), const bool PDDY = false) {
	int status = 0;
	if (PDDY) {
		// PDDY (Salim, Condat, Mishchenko and Richtarik, JOTA 2022), one subset. On entry im is x = p - gamma * A^T y+ and
		// rhs = A^T y+ + grad R(x) (the prior gradient was added in computeOSEstimates). The iteration is
		//   s+ = prox_+(x - gamma * (A^T y+ + grad R(x))),  p+ = p + s+ - x,
		// and the next forward projection is taken at s+ (= p+ - gamma * A^T y+ of the next iteration). prox_+ is the positivity
		// clamp if enforcePositivity, otherwise the identity. No image preconditioning or adaptive steps (rejected for PDDY)
		af::array s = im - w_vec.tauCP[timestep][ii] * rhs;
		if (inputScalars.enforcePositivity)
			s = af::select(s < inputScalars.epps, inputScalars.epps, s);
		vec.uCP[timestep][ii] += s - im;
		vec.uCP[timestep][ii].eval();
		im = s;
		im.eval();
		return 0;
	}
	const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
	af::array im_old;
	if (inputScalars.adaptiveType >= 1)
		im_old = im.copy();
	if (ii == 0) {
		status = applyImagePreconditioning(w_vec, inputScalars, rhs, im, proj, timestep, kk, ii);
		if (status != 0)
			return -1;
	}
	if (inputScalars.subsetsUsed > 1) {
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Using PDHG w/ subsets");
#ifndef CPU
		status = PDHGUpdateAF(im, rhs, inputScalars, vec, inputScalars.epps, 1.f, w_vec.tauCP[timestep][ii], proj, timestep, ii);
		if (status != 0)
			return -1;
#else
		im -= w_vec.tauCP[timestep][ii] * rhs;
		im.eval();
		if (inputScalars.enforcePositivity)
			im = af::select(im < inputScalars.epps, inputScalars.epps, im);
#endif
	}
	else {
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Using PDHG W/O subsets");
#ifndef CPU
		status = PDHGUpdateAF(im, rhs, inputScalars, vec, inputScalars.epps, w_vec.thetaCP[timestep][kk], w_vec.tauCP[timestep][ii], proj, timestep, ii);
		if (status != 0)
			return -1;
#else
		const af::array uPrev = vec.uCP[timestep][ii].copy();
		vec.uCP[timestep][ii] -= w_vec.tauCP[timestep][ii] * rhs;
		vec.uCP[timestep][ii].eval();
		if (inputScalars.enforcePositivity)
			vec.uCP[timestep][ii] = af::select(vec.uCP[timestep][ii] < inputScalars.epps, inputScalars.epps, vec.uCP[timestep][ii]);
		im = vec.uCP[timestep][ii] + w_vec.thetaCP[timestep][kk] * (vec.uCP[timestep][ii] - uPrev);
#endif
	}
	if ((w_vec.precondTypeMeas[1] && subIter + inputScalars.subsetsUsed * iter >= w_vec.filterIter) || !w_vec.precondTypeMeas[1]) {
		if (ii == 0 && inputScalars.adaptiveType == 1) {
			const af::array q = (im_old - im) / w_vec.tauCP[timestep][ii] + inputScalars.subsetsUsed * vec.rhsCP[timestep][ii];
			const float w = af::dot<float>((im_old - im), q) / (static_cast<float>(af::norm((im_old - im)) * af::norm(q)));
			if (w < 0.f) {
				w_vec.tauCP[timestep][ii] = w_vec.tauCP[timestep][ii] / (1.f + w_vec.alphaCP[timestep][ii]);
				w_vec.sigmaCP[timestep][ii] = w_vec.sigmaCP[timestep][ii] * (1.f + w_vec.alphaCP[timestep][ii]);
				w_vec.alphaCP[timestep][ii] *= 0.99f;
			}
			else if (w >= .999f) {
				w_vec.sigmaCP[timestep][ii] = w_vec.sigmaCP[timestep][ii] / (1.f + w_vec.alphaCP[timestep][ii]);
				w_vec.tauCP[timestep][ii] = w_vec.tauCP[timestep][ii] * (1.f + w_vec.alphaCP[timestep][ii]);
				w_vec.alphaCP[timestep][ii] *= 0.99f;
			}
			w_vec.sigma2CP[timestep][ii] = w_vec.sigmaCP[timestep][ii];
			if (inputScalars.verbose >= 3) {
				mexPrintBase("w_vec.alphaCP[timestep][ii] = %f\n", w_vec.alphaCP[timestep][ii]);
				mexPrintBase("w_vec.tauCP[timestep] = %f\n", w_vec.tauCP[timestep][ii]);
				mexPrintBase("w_vec.sigmaCP[timestep] = %f\n", w_vec.sigmaCP[timestep][ii]);
				mexPrintBase("w = %f\n", w);
				mexEval();
			}
		}
		else if (ii == 0 && inputScalars.adaptiveType == 2) {
			const af::array apu = vec.im_os[timestep][ii].copy();
			vec.im_os[timestep][ii] = (im_old - im);
			const float q = af::sum<float>(af::abs((vec.im_os[timestep][ii]) / w_vec.tauCP[timestep][ii] + inputScalars.subsetsUsed * vec.rhsCP[timestep][ii]));
			af::array outputFP;
			if (inputScalars.listmode == 0)
				outputFP = af::constant(0.f, m_size * inputScalars.nBins);
			else
				outputFP = af::constant(0.f, m_size);
			status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, subIter, timestep, length, g, m_size, proj, ii, pituus);
			if (status != 0) {
				return status;
			}
			const float w = inputScalars.subsetsUsed * af::sum<float>(af::abs(-vec.adapTypeA / w_vec.sigmaCP[timestep][ii] - outputFP));
			if (q > w * 1.01f * std::sqrt(w_vec.LCP[timestep][ii])) {
				w_vec.tauCP[timestep][ii] = w_vec.tauCP[timestep][ii] / (1.f - w_vec.alphaCP[timestep][ii]);
				w_vec.sigmaCP[timestep][ii] = w_vec.sigmaCP[timestep][ii] * (1.f - w_vec.alphaCP[timestep][ii]);
				w_vec.alphaCP[timestep][ii] *= 0.99f;
			}
			else if (q < (w * std::sqrt(w_vec.LCP[timestep][ii])) / 1.01f) {
				w_vec.sigmaCP[timestep][ii] = w_vec.sigmaCP[timestep][ii] / (1.f - w_vec.alphaCP[timestep][ii]);
				w_vec.tauCP[timestep][ii] = w_vec.tauCP[timestep][ii] * (1.f - w_vec.alphaCP[timestep][ii]);
				w_vec.alphaCP[timestep][ii] *= 0.99f;
			}
			w_vec.sigma2CP[timestep][ii] = w_vec.sigmaCP[timestep][ii];
			vec.im_os[timestep][ii] = apu.copy();
		}
	}
	return status;
}

// Soft thresholding (the proximal operator of the L1 norm) with threshold a
inline void softThresholdFISTA(af::array& im, const float a) {
	im = af::select(af::abs(im) <= a, 0.f, im);
	af::array apu = -af::sign(im);
	apu = af::select(apu == 0.f, 1.f, apu);
	im = apu * (af::max)(af::abs(im) - a, 0.f);
}

// FISTA (and FISTA with L1 regularization when l1Threshold > 0):
// x_{k+1} = prox(y_k - tau * grad f(y_k)),  y_{k+1} = x_{k+1} + beta_k * (x_{k+1} - x_k)  (Beck & Teboulle 2009)
// vec.uFISTA holds the extrapolated point y, vec.xFISTA the previous iterate x
inline int FISTA(af::array& im, af::array& rhs, const scalarStruct& inputScalars, Weighting& w_vec, AF_im_vectors& vec, ProjectorClass& proj, const uint32_t timestep, const uint32_t iter = 0, const uint32_t osa_iter = 0, const int ii = 0, const float l1Threshold = 0.f) {
	int status = 0;
	const uint32_t kk = iter * inputScalars.subsetsUsed + osa_iter;
	status = applyImagePreconditioning(w_vec, inputScalars, rhs, im, proj, timestep, kk, ii);
	if (status != 0)
		return -1;
	if (inputScalars.subsetsUsed > 1 && osa_iter == inputScalars.subsets - 1) {
		im -= w_vec.tauCP[timestep][ii] * rhs;
		if (l1Threshold > 0.f)
			softThresholdFISTA(im, l1Threshold);
		if (inputScalars.enforcePositivity)
			im = (af::max)(im, inputScalars.epps);
		if (ii == 0) {
			if (inputScalars.FISTAType == 1) {
				w_vec.tFISTA[timestep] = (1.f + std::sqrt(1.f + 4.f * w_vec.tNFista[timestep] * w_vec.tNFista[timestep])) / 2.f;
				w_vec.betaFISTA[timestep] = (w_vec.tNFista[timestep] - 1.f) / w_vec.tFISTA[timestep];
				w_vec.tNFista[timestep] = w_vec.tFISTA[timestep];
			}
			else {
				const uint32_t it = iter + 1;
				w_vec.betaFISTA[timestep] = static_cast<float>(it - 1) / static_cast<float>(it + 2);
				if (w_vec.betaFISTA[timestep] <= 0.f) {
					w_vec.tFISTA[timestep] = (1.f + std::sqrt(1.f + 4.f * w_vec.tNFista[timestep] * w_vec.tNFista[timestep])) / 2.f;
					w_vec.betaFISTA[timestep] = (w_vec.tNFista[timestep] - 1.f) / w_vec.tFISTA[timestep];
					w_vec.tNFista[timestep] = w_vec.tFISTA[timestep];
				}
			}
		}
		im.eval();
		vec.uFISTA[timestep][ii] = im + w_vec.betaFISTA[timestep] * (im - vec.xFISTA[timestep][ii]);
		vec.uFISTA[timestep][ii].eval();
		vec.xFISTA[timestep][ii] = im.copy();
	}
	else if (inputScalars.subsetsUsed == 1) {
		im = vec.uFISTA[timestep][ii] - w_vec.tauCP[timestep][ii] * rhs;
		if (l1Threshold > 0.f)
			softThresholdFISTA(im, l1Threshold);
		if (inputScalars.enforcePositivity)
			im = (af::max)(im, inputScalars.epps);
		if (ii == 0) {
			if (inputScalars.FISTAType == 1) {
				w_vec.tFISTA[timestep] = (1.f + std::sqrt(1.f + 4.f * w_vec.tNFista[timestep] * w_vec.tNFista[timestep])) / 2.f;
				w_vec.betaFISTA[timestep] = (w_vec.tNFista[timestep] - 1.f) / w_vec.tFISTA[timestep];
				w_vec.tNFista[timestep] = w_vec.tFISTA[timestep];
			}
			else {
				const uint32_t it = iter + 1;
				w_vec.betaFISTA[timestep] = static_cast<float>(it - 1) / static_cast<float>(it + 2);
				if (w_vec.betaFISTA[timestep] <= 0.f) {
					w_vec.tFISTA[timestep] = (1.f + std::sqrt(1.f + 4.f * w_vec.tNFista[timestep] * w_vec.tNFista[timestep])) / 2.f;
					w_vec.betaFISTA[timestep] = (w_vec.tNFista[timestep] - 1.f) / w_vec.tFISTA[timestep];
					w_vec.tNFista[timestep] = w_vec.tFISTA[timestep];
				}
			}
		}
		vec.uFISTA[timestep][ii] = im + w_vec.betaFISTA[timestep] * (im - vec.xFISTA[timestep][ii]);
		vec.uFISTA[timestep][ii].eval();
		vec.xFISTA[timestep][ii] = im.copy();
	}
	else {
		im -= w_vec.tauCP[timestep][ii] * rhs;
		if (l1Threshold > 0.f)
			softThresholdFISTA(im, l1Threshold);
	}
	im.eval();
	rhs.eval();
	return 0;
}


// FISTA with L1 regularization
inline int FISTAL1(af::array& im, af::array& rhs, const scalarStruct& inputScalars, Weighting& w_vec, AF_im_vectors& vec, const float beta, ProjectorClass& proj, const uint32_t timestep, const uint32_t iter = 0, const uint32_t osa_iter = 0, const int ii = 0) {
	int status = 0;
	const float a = w_vec.tauCP[timestep][ii] * beta;
	if (DEBUG) {
		mexPrintBase("a = %f\n", a);
		mexEval();
	}
	// The soft thresholding is part of the FISTA step (proximal step before the momentum extrapolation)
	status = FISTA(im, rhs, inputScalars, w_vec, vec, proj, timestep, iter, osa_iter, ii, a);
	if (status != 0)
		return -1;
	return 0;
}

// ASD-POCS
inline int POCS(scalarStruct& inputScalars, Weighting& w_vec, const RecMethods& MethodList, AF_im_vectors& vec, ProjectorClass& proj, const af::array& mData, const af::array& g, std::vector<int64_t>& length, const int64_t* pituus, const uint32_t timestep, const uint32_t osa_iter, const uint32_t iter, const int ii = 0) {
	vec.im_os[timestep][ii] = af::select(vec.im_os[timestep][ii] < 0.f, 0.f, vec.im_os[timestep][ii]);
	if (DEBUG)
		mexPrint("Computing ASD-POCS");
	bool subsets = true;
	if (inputScalars.subsetsUsed > 1 && iter == inputScalars.Niter - 1)
		subsets = osa_iter < inputScalars.subsetsUsed - 1;
	else
		subsets = iter < inputScalars.Niter - 1;
	if (subsets && MethodList.prior) {
		uint64_t m_size = length[osa_iter];
		if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
			m_size = static_cast<uint64_t>(inputScalars.nRowsD) * static_cast<uint64_t>(inputScalars.nColsD) * length[osa_iter];
		af::array outputFP;
		if (inputScalars.listmode == 0)
			outputFP = af::constant(0.f, m_size * inputScalars.nBins);
		else
			outputFP = af::constant(0.f, m_size);
		int status = 0;
		status = forwardProjectionAFOpenCL(vec, inputScalars, w_vec, outputFP, osa_iter, timestep, length, g, m_size, proj, ii, pituus);
		if (status != 0) {
			return status;
		}
		const float dd = static_cast<float>(af::norm(outputFP - mData.as(f32)));
		const float dp = static_cast<float>(af::norm(vec.im_os[timestep][ii] - vec.f0POCS[timestep][ii]));
		if (DEBUG) {
			mexPrintBase("dd = %f\n", dd);
			mexEval();
		}
		if (iter == 0 && osa_iter == 0)
			w_vec.dtvg = w_vec.alphaPOCS * dp;
		vec.f0POCS[timestep][ii] = vec.im_os[timestep][ii].copy();
		if (DEBUG) {
			mexPrintBase("dp = %f\n", dp);
			mexPrintBase("w_vec.dtvg = %f\n", w_vec.dtvg);
			mexEval();
		}
		if (ii == 0) {
			for (int kk = 0; kk < w_vec.ng; kk++) {
				status = applySpatialPrior(vec, w_vec, MethodList, inputScalars, proj, w_vec.beta, timestep, osa_iter + inputScalars.subsetsUsed * iter);
				if (status != 0)
					return status;
				vec.dU[timestep] /= (af::norm(vec.dU[timestep]) + inputScalars.epps);
				vec.im_os[timestep][ii] -= w_vec.dtvg * vec.dU[timestep];
				af::eval(vec.im_os[timestep][ii]);
				af::eval(vec.dU[timestep]);
			}
			const float dg = static_cast<float>(af::norm(vec.im_os[timestep][ii] - vec.f0POCS[timestep][ii]));
			if (DEBUG) {
				mexPrintBase("dg = %f\n", dg);
				mexPrintBase("w_vec.rMaxPOCS * dp = %f\n", w_vec.rMaxPOCS * dp);
				mexEval();
			}
			if (dg > w_vec.rMaxPOCS * dp && dd > w_vec.POCSepps)
				w_vec.dtvg *= w_vec.POCSalphaRed;
		}
	}
	return 0;
}

inline int SAGA(af::array& im, scalarStruct& inputScalars, Weighting& w_vec, const RecMethods& MethodList, AF_im_vectors& vec, ProjectorClass& proj, const uint32_t timestep, const uint32_t osa_iter, const uint32_t iter, const int ii = 0) {
	const uint32_t kk = iter * inputScalars.subsets + inputScalars.currentSubset;
	af::array grad = af::constant(0.f, im.elements());
	if (DEBUG) {
		mexPrintBase("du = %d\n", vec.dU[timestep].elements());
		mexPrintBase("vec.rhs_os[timestep][ii].elements() = %d\n", vec.rhs_os[timestep][ii].elements());
		mexPrintBase("vec.stochasticHelper[ii](af::span, osa_iter).elements() = %d\n", vec.stochasticHelper[ii][osa_iter].elements());
		mexEval();
	}
	// Spatial plus temporal prior gradient
	const af::array dUtotal = totalPriorGradient(vec, MethodList, timestep);
	if (ii == 0 && dUtotal.elements() > 1) {
		vec.rhs_os[timestep][ii] -= dUtotal;
		af::eval(vec.rhs_os[timestep][ii]);
	}
	grad = (vec.rhs_os[timestep][ii] - vec.stochasticHelper[ii][osa_iter]) + vec.SAGASum[ii] / static_cast<float>(inputScalars.subsetsUsed);
	vec.SAGASum[ii] = vec.SAGASum[ii] - vec.stochasticHelper[ii][osa_iter] + vec.rhs_os[timestep][ii];
	af::eval(vec.SAGASum[ii]);
	int status = 0;
	vec.stochasticHelper[ii][osa_iter] = vec.rhs_os[timestep][ii].copy();
	status = applyImagePreconditioning(w_vec, inputScalars, grad, im, proj, timestep, kk, ii);
	if (status != 0)
		return -1;
	im += w_vec.lambda[timestep][iter] * grad;
	af::eval(im);
	//af::sync();
	if (DEBUG) {
		mexPrintBase("im.elements() = %d\n", im.elements());
		mexEval();
	}
	return status;
}

inline int BB(AF_im_vectors &vec, Weighting &w_vec, const uint32_t timestep, const int ii = 0) {
	af::array s = vec.im_os[timestep][ii] - vec.imBB[timestep][ii];
	af::array y = vec.rhs_os[timestep][ii] - vec.gradBB[timestep][ii];
	float denmo = af::dot<float>(s,y);
	float num = af::dot<float>(s,s);

	w_vec.alphaBB[timestep][ii] = (denmo != 0) ? num / denmo : 1e-4f; // Avoid division by zero
	vec.imBB[timestep][ii] = vec.im_os[timestep][ii].copy();
	// Barzilai-Borwein: x_{k+1} = x_k - alpha_k * grad f(x_k), where the gradient is the one at the current iterate
	vec.im_os[timestep][ii] = vec.imBB[timestep][ii] - w_vec.alphaBB[timestep][ii] * vec.rhs_os[timestep][ii];
	vec.gradBB[timestep][ii] = vec.rhs_os[timestep][ii];
	return 0;
}