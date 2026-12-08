
/*******************************************************************************************************************************************
* Single scatter simulation (SSS) for PET, based on Watson (2000) and Werling et al. (2002). Computes an analytical estimate of the single
* Compton scatter contribution to a PET sinogram from a coarse set of scatter points and a coarse (downsampled) sinogram grid. The estimate
* is later expanded to the full sinogram resolution and tail-scaled against the measured prompts on the host/ArrayFire side.
*
* This file contains the kernels that are run in sequence by ProjectorClass::computeSSS (the double scatter and TOF kernels are described below):
*  1) SSSRaySums    - computes, for every (scatter point, sampled detector) pair, the attenuation and emission ray sums from the scatter
*                      point to that detector.
*  2) SSSAttLOR     - computes the attenuation ray sum directly between the two detectors of every sampled (coarse) LOR.
*  3) SSSCombine    - combines the ray sums of 1) and 2) with the Klein-Nishina physics to accumulate the coarse scattered-coincidence
*                      estimate for every sampled LOR.
*  4) SSSInterpolate - expands the coarse estimate (and the coarse attenuation sinogram) to the full sinogram resolution by linear radial
*                      interpolation, and builds the "tail" mask used for the tail scaling.
*
* The optional double scatter simulation (DSS, Watson et al. 2020, see the DSS section below) adds the kernels
*  5) SSSAttTable     - attenuation ray sums from EVERY scatter point to every sampled detector (one global table d_attG, filled once).
*  6) SSSPairSums(TOF) - ray sums between the two scatter points of every pair of the GLOBAL pair set (filled once, independent of the
*                      memory chunking).
*  7) SSSNearTables   - dimensionless quadrature tables of the analytic near field of the close pairs (R12 < Rs), filled once.
*  8) SSSCombineDouble(TOF) - the sampled pair terms. Run once per chunk: R11 and R12 of the pairs whose first point is in the chunk, R22
*                      of the pairs whose second point is in the chunk. Pairs closer than Rs contribute nothing here.
* The near field of the close pairs is added analytically per scatter point inside SSSCombine(TOF) with useNear = 1 (single + near field) or
* useNear = 2 (near field only). With useNear = 0 the single scatter output is bit-identical to a build without the near field.
*  9) SSSExpandDSS   - adds the double scatter (sampled pairs + near field), which is computed on a THINNED row set (every dssAngleStep-th
*                      sinogram angle and every dssPlaneStep-th plane of each segment), to the full coarse single scatter estimate by bilinear
*                      interpolation in (angle, plane) on per-ring-pair values. The radial dimension is never thinned.
* With DSS on, each chunk runs SSSCombine(TOF) with useNear = 0 on the FULL row set (the single scatter), SSSCombine(TOF) with useNear = 2 and
* SSSCombineDouble(TOF) on the thinned row set (into a separate accumulator), and SSSExpandDSS adds the latter to the former after the chunk
* loop, before SSSInterpolate. nAngR/nPlaneR/d_angR/d_planeR = the row map of the launch (angle and plane lists).
* With the thinned set equal to the full set (dssAngleStep = dssPlaneStep = 1) the host skips the second pass: it runs SSSCombine(TOF) once with
* useNear = 1 and SSSCombineDouble(TOF) on the identity row map, both straight into d_scatter, and SSSExpandDSS is not launched.
*
* INPUTS:
* d_atten = attenuation image (mu at 511 keV) used for the ray sums,
* d_emis = current emission image estimate used for the emission ray sums,
* d_spDet = scatter point coordinates, 3 floats (x, y, z) per scatter point,
* d_spMu = attenuation coefficient at 511 keV of each scatter point,
* d_T = transaxial detector coordinates, 2 floats (x, y) per detector,
* d_Zc = axial (ring) detector z-coordinates,
* d_idxTA/d_idxTB = transaxial detector index of side A/B for every sampled radial/angular sinogram bin,
* d_idxZA/d_idxZB = axial (ring) index of side A/B for every sampled sinogram plane,
* d_attTab/d_emisTab = attenuation/emission ray-sum tables from SSSRaySums, indexed by (scatter point, detector), where the sampled-detector
*   index is det = zi * nT + t (zi = axial index, t = transaxial index, nT = nDet / nZ): z-major, so that neighboring transaxial detectors,
*   i.e. neighboring radial bins, are adjacent in memory and the table gathers of the combine kernels coalesce,
* d_attLOR = attenuation ray sum between the two detectors of every sampled LOR, from SSSAttLOR,
* d_spLamS = activity image value at the voxel containing each scatter point (near field only), d_nearTab = near-field tables (SSSNearTables),
* d_attG = attenuation ray sums of ALL scatter points (DSS only, SSSAttTable), d_pairAtt/d_pairEmis(TOF) = ray sums of the global pair set,
* useNear/Rs/nearAmax/nearXmax = near-field switch, DSS radial limit (mm), upper end of the attenuation grid and upper end of the mu * Rs grid
*   of the near-field tables,
* d_scatter = accumulated coarse scattered-coincidence estimate, one value per sampled LOR,
* bx/by/bz, dx/dy/dz, bmaxx/bmaxy/bmaxz = image origin, voxel size and FOV maximum (x/y/z),
* Nx/Ny/Nz = image size in x/y/z-dimension,
* nSP = number of scatter points in the current chunk, nDet = number of sampled detectors, nZ = number of sampled axial positions,
* nRadial/Nang/NSinos = coarse sinogram dimensions, Ndist = full sinogram radial dimension, coarse = coarseness factor (Ndist / nRadial),
* E_LLD = energy lower level discriminator (keV), Delta_E = energy resolution FWHM at 511 keV (keV),
* detDim = detector element size (the kernels use detDim * detDim as the detector face area, so the host passes sqrt(cr_p * cr_pz)), spVolume = volume represented by a single scatter point,
* sigmaKN511 = total Klein-Nishina cross section at 511 keV (same units as the dsdO/sigmaKN(E) terms),
* attThr = attenuation threshold used to classify a sinogram bin as "object" vs. "tail", tailMargin = radial tail search margin (bins).
*
* OUTPUTS:
* d_attTab/d_emisTab = ray-sum tables (SSSRaySums),
* d_attLOR = LOR attenuation ray sums (SSSAttLOR),
* d_scatter = accumulated coarse scatter estimate (SSSCombine),
* d_full = full-resolution scatter estimate (SSSInterpolate),
* d_mask = full-resolution tail mask, 1 = tail bin, 0 = object bin (SSSInterpolate)
*
* Copyright (C) 2026 Ville-Veikko Wettenhovi
*
* This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
*
* This program is distributed in the hope that it wiL be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
*******************************************************************************************************************************************/
#ifdef SSS

// Compile-time sizes of the per-work-item TOF scratch arrays and of the TOF bin-response convolution. ProjectorClass::computeSSS passes
// -DSSSTOFMAXBINS (= number of TOF bins), -DSSSTOFMAXU (= profile length nUbins, with DSS the padded pair profile length) and -DSSSTOFHALFW (= ceil((6 sigma + half a bin) / profile
// width)) for every build, so the host never exceeds them, the defaults below only matter for a build that does not pass them.
#ifndef SSSTOFMAXBINS
#define SSSTOFMAXBINS 64
#endif
#ifndef SSSTOFMAXU
#define SSSTOFMAXU 128
#endif
#ifndef SSSTOFHALFW
#define SSSTOFHALFW 4
#endif

// Standard normal CDF through the Abramowitz & Stegun 7.1.26 rational approximation of erf (|erf error| < 1.5e-7, i.e. < 7.5e-8 in the CDF).
// Implemented locally because Metal has no erf/erfc (kept portable even though SSS is currently
// only built for the OpenCL/CUDA/HIP backends). See https://personal.math.ubc.ca/~cbm/aands/abramowitz_and_stegun.pdf
DEVICE float SSSNormalCDF(const float x) {
	const float ax = FABS(x) * 0.7071067811865475f; // |x| / sqrt(2)
	const float t = 1.f / (1.f + 0.3275911f * ax);
	const float y = 1.f - (((((1.061405429f * t - 1.453152027f) * t) + 1.421413741f) * t
		- 0.284496736f) * t + 0.254829592f) * t * EXP(-ax * ax);
	return (x >= 0.f) ? 0.5f * (1.f + y) : 0.5f * (1.f - y);
}

// Probability that a photon of energy E (keV) is accepted by the energy window. Gaussian detector
// response whose FWHM is Delta_E at 511 keV and scales as sqrt(E), as scintillator resolution does.
// BOTH discriminator levels are modeled (GATE thresholder and upholder): for 511 keV and a typical
// 350-650 keV window the upper level removes under a percent, but it costs nothing to be correct.
// With -DSSSDETEXP=p (options.sssDetEffExponent, 0 = off and the define is then absent) the acceptance is also multiplied by the
// energy-dependent detection efficiency (511 / E)^p relative to 511 keV: the photopeak efficiency of the crystal rises at lower photon
// energy (Ollinger 1996 and the TOF-SSS of Watson use energy-dependent detection probabilities). E <= 0 is rejected as before.
DEVICE float SSSEnergyEff(const float E, const float E_LLD, const float E_UHD, const float Delta_E) {
	const float sig = (Delta_E / 2.354820045f) * SQRT(E / 511.f);
#ifdef SSSDETEXP
	const float detEff = (E > 0.f) ? POWR(511.f / E, (float)(SSSDETEXP)) : 0.f;
#endif
	if (!(sig > 0.f)) {
#ifdef SSSDETEXP
		return ((E >= E_LLD && E <= E_UHD) ? 1.f : 0.f) * detEff;
#else
		return (E >= E_LLD && E <= E_UHD) ? 1.f : 0.f;
#endif
	}
	const float invS = 1.f / sig;
#ifdef SSSDETEXP
	return (SSSNormalCDF((E - E_LLD) * invS) - SSSNormalCDF((E - E_UHD) * invS)) * detEff;
#else
	return SSSNormalCDF((E - E_LLD) * invS) - SSSNormalCDF((E - E_UHD) * invS);
#endif
}

// Photon energy (keV) below which the energy window acceptance of SSSEnergyEff is numerically zero. The lower-level term of the acceptance
// is CDF((E - E_LLD) / sigma(E)) with sigma(E) = s0 sqrt(E), s0 = Delta_E / (2.3548 sqrt(511)). CDF(-6) is 1e-9, and the float32 formula of
// SSSNormalCDF returns exactly 0 below about -5.6. The cut is the root of E + 6 s0 sqrt(E) - E_LLD = 0. Without energy blurring
// (Delta_E <= 0) the window is sharp and the cut is E_LLD itself. The relative margin of 1e-4 keeps the terms at the edge. The combine
// kernels of the double scatter use it to skip a pair before any table is read (the terms that are skipped are zero, or below 1e-9 of the
// acceptance where relaxed math keeps the tail of the CDF).
DEVICE float SSSEnergyCut(const float E_LLD, const float Delta_E) {
	const float s0 = (Delta_E > 0.f) ? (Delta_E / 2.354820045f) / SQRT(511.f) : 0.f;
	const float k = 6.f * s0;
	const float sq = 0.5f * (-k + SQRT(k * k + 4.f * FMAX(E_LLD, 0.f)));
	return sq * sq * 0.9999f;
}

// Total Klein-Nishina cross section (2*pi*r_e^2 units), g = E / 511.
DEVICE float SSSKleinNishinaSigma(const float g) {
	const float onePlus2g = 1.f + 2.f * g;
	const float logTerm = LOG(onePlus2g);
	return 2.f * M_PI_F * (((1.f + g) / (g * g)) * (2.f * (1.f + g) / onePlus2g - logTerm / g)
		+ logTerm / (2.f * g) - (1.f + 3.f * g) / (onePlus2g * onePlus2g));
}

// A frozen axis: the voxel index of the coordinate c along the axis, with the tie rule of the other projectors (tieFloor: a coordinate on
// a boundary between voxels k - 1 and k is in the voxel k). Returns true (skip the ray) when c is outside [b, bmax).
// tieFloor puts a coordinate within BOUNDARY_TOL below bmax into the voxel N, which does not exist. Such a coordinate is still inside the
// box, so it is in the last voxel N - 1. (perpendicular_start is not used here: it replaces the out-of-range index N with 0, i.e. the ray
// would be traced through the voxels at the opposite end of the image.)
DEVICE bool SSSFrozenAxis(const float c, const float b, const float bmax, const float dd, const uint N, PTR_THR int* idx) {
	if (c < b || c >= bmax)
		return true;
	*idx = MIN(tieFloor((c - b) / dd), (int)N - 1);
	return false;
}

// 1D traversal along the live axis (the ray is parallel to the other two). sa, da: start and end coordinate of the live axis, ba, bmaxa,
// dda, Na: its grid. Gives the same outputs as the pre-loops: the start voxel, the direction, the crossing step, the first crossing time
// (end of the start voxel), the entry time tc and the exit time tMax of the infinite line (the segment itself is clipped to t = [0, 1]
// by compute_element), and the number of voxels. Returns true when the segment [0, 1] is outside the FOV.
DEVICE bool SSSSetupRay1D(const float sa, const float da, const float ba, const float bmaxa, const float dda, const uint Na,
	PTR_THR int* tempa, PTR_THR int* ua, PTR_THR float* tau, PTR_THR float* ta0,
	PTR_THR float* tc, PTR_THR uint* Np, PTR_THR float* tMax) {
	const float diffa = da - sa;
	const float tb = (ba - sa) / diffa;
	const float te = (bmaxa - sa) / diffa;
	const float tmin = FMIN(tb, te);
	const float tmax = FMAX(tb, te);
	if (tmin >= 1.f || tmax <= 0.f)
		return true;
	*tc = tmin;
	*tMax = tmax;
	*Np = Na;
	*tau = dda / FABS(diffa);
	if (diffa > 0.f) {
		*ua = 1;
		*tempa = 0;
		*ta0 = (ba + dda - sa) / diffa;
	}
	else {
		*ua = -1;
		*tempa = (int)Na - 1;
		*ta0 = (bmaxa - dda - sa) / diffa;
	}
	return false;
}

// Ray setup shared by the line-integral helpers and SSSEmisProfile. Handles the rays that run (near) parallel to a coordinate axis,
// which the 3D pre-loop of projectorType123.cl cannot do (it divides by a vanishing difference). As in projectorType123.cl, a
// transaxial (x or y) component counts as near zero below parTol = max(1e-6, 4e-7 * L), relative to the ray length L: with a fixed
// 1e-6 the near-axis rays would take the general path, where the almost coincident grid-line crossings are ordered by rounding noise.
// The axial (z) component uses the fixed 1e-6, as in projectorType123.cl:
//   * one near-zero component  : the 2D pre-loop is used for the remaining plane and the degenerate axis is frozen at its voxel
//                                (the idiom of projectorType123.cl),
//   * two near-zero components  : the ray is parallel to a coordinate axis (a direct-plane LOR between mirror-image crystals, a pair of
//                                lattice scatter points). The 2D pre-loop would divide by zero as well, so a 1D traversal along the live
//                                axis is set up (SSSSetupRay1D), the other two axes are frozen,
//   * three near-zero components: a point, skipped.
// Returns true when the ray should be skipped.
DEVICE bool SSSSetupRay(const float3 s, const float3 d, const float3 b, const float3 dd, const float3 bmax,
	const uint3 N, PTR_THR int* tempi, PTR_THR int* tempj, PTR_THR int* tempk,
	PTR_THR int* ux, PTR_THR int* uy, PTR_THR int* uz,
	PTR_THR float* txu, PTR_THR float* tyu, PTR_THR float* tzu,
	PTR_THR float* tx0, PTR_THR float* ty0, PTR_THR float* tz0,
	PTR_THR float* tc, PTR_THR uint* Np, PTR_THR float* tMax) {
	const float3 diff = d - s;
	bool XY = false;
	const float BIG = 1e8f;
	*tempi = 0; *tempj = 0; *tempk = 0;
	*ux = 0; *uy = 0; *uz = 0;
	*txu = BIG; *tyu = BIG; *tzu = BIG;
	*tx0 = BIG; *ty0 = BIG; *tz0 = BIG;
	*tc = 0.f; *Np = 0u; *tMax = 0.f;
	const float parTol = FMAX(1e-6f, 4e-7f * LENGTH(diff));
	const bool degX = FABS(diff.x) < parTol, degY = FABS(diff.y) < parTol, degZ = FABS(diff.z) < 1e-6f;
	const int nDeg = (degX ? 1 : 0) + (degY ? 1 : 0) + (degZ ? 1 : 0);
	if (nDeg == 3)
		return true;
	if (nDeg == 2) {
		if (!degX) {
			if (SSSFrozenAxis(s.y, b.y, bmax.y, dd.y, N.y, tempj) || SSSFrozenAxis(s.z, b.z, bmax.z, dd.z, N.z, tempk))
				return true;
			return SSSSetupRay1D(s.x, d.x, b.x, bmax.x, dd.x, N.x, tempi, ux, txu, tx0, tc, Np, tMax);
		}
		else if (!degY) {
			if (SSSFrozenAxis(s.x, b.x, bmax.x, dd.x, N.x, tempi) || SSSFrozenAxis(s.z, b.z, bmax.z, dd.z, N.z, tempk))
				return true;
			return SSSSetupRay1D(s.y, d.y, b.y, bmax.y, dd.y, N.y, tempj, uy, tyu, ty0, tc, Np, tMax);
		}
		else {
			if (SSSFrozenAxis(s.x, b.x, bmax.x, dd.x, N.x, tempi) || SSSFrozenAxis(s.y, b.y, bmax.y, dd.y, N.y, tempj))
				return true;
			return SSSSetupRay1D(s.z, d.z, b.z, bmax.z, dd.z, N.z, tempk, uz, tzu, tz0, tc, Np, tMax);
		}
	}
	if (degZ) {
		if (SSSFrozenAxis(s.z, b.z, bmax.z, dd.z, N.z, tempk))
			return true;
		return siddon_pre_loop_2D(b.x, b.y, diff.x, diff.y, bmax.x, bmax.y, dd.x, dd.y, N.x, N.y,
			tempi, tempj, txu, tyu, Np, 1, s.y, s.x, d.y, d.x, tc, ux, uy, tx0, ty0, &XY, tMax);
	}
	else if (degY) {
		if (SSSFrozenAxis(d.y, b.y, bmax.y, dd.y, N.y, tempj))
			return true;
		return siddon_pre_loop_2D(b.x, b.z, diff.x, diff.z, bmax.x, bmax.z, dd.x, dd.z, N.x, N.z,
			tempi, tempk, txu, tzu, Np, 1, s.z, s.x, d.z, d.x, tc, ux, uz, tx0, tz0, &XY, tMax);
	}
	else if (degX) {
		if (SSSFrozenAxis(d.x, b.x, bmax.x, dd.x, N.x, tempi))
			return true;
		return siddon_pre_loop_2D(b.y, b.z, diff.y, diff.z, bmax.y, bmax.z, dd.y, dd.z, N.y, N.z,
			tempj, tempk, tyu, tzu, Np, 1, s.z, s.y, d.z, d.y, tc, uy, uz, ty0, tz0, &XY, tMax);
	}
	return siddon_pre_loop_3D(b, diff, bmax, dd, N, tempi, tempj, tempk, txu, tyu, tzu, Np, 1,
		s, d, tc, ux, uy, uz, tx0, ty0, tz0, &XY, CMINT3(0, 0, 0), tMax);
}

// Linear voxel index of the start voxel and its change for one step along each axis (u = -1, 0 or 1; a frozen axis has u = 0 and never
// steps), so that the traversal loops update the index incrementally instead of recomputing it for every voxel (as projectorType123.cl)
DEVICE LONG SSSIndexSteps(const int tempi, const int tempj, const int tempk, const int ux, const int uy, const int uz, const uint3 N,
	PTR_THR LONG* stepX, PTR_THR LONG* stepY, PTR_THR LONG* stepZ) {
	// Plain integer casts: CLONG_rtz converts through float in CUDA (__float2ll_rz)
	const LONG Nxy = (LONG)N.x * (LONG)N.y;
	*stepX = (LONG)ux;
	*stepY = (LONG)uy * (LONG)N.x;
	*stepZ = (LONG)uz * Nxy;
	return (LONG)tempj * (LONG)N.x + (LONG)tempi + (LONG)tempk * Nxy;
}

// Line integral of f along the segment s -> d, clipped to the FOV. Returns int f dl in [f]*mm, or
// 0.f if the segment misses the FOV. Idiom copied from projectorType123.cl (siddon_pre_loop_3D /
// compute_element traversal).
DEVICE float SSSLineIntegral(const CLGLOBAL float* CLRESTRICT f, const float3 s, const float3 d,
	const float3 b, const float3 dd, const float3 bmax, const uint3 N) {
	int tempi, tempj, tempk, ux, uy, uz;
	float txu, tyu, tzu, tc, tx0, ty0, tz0, tMax;
	uint Np;
	const float L = LENGTH(d - s);
	if (L <= 0.f)
		return 0.f;
	if (SSSSetupRay(s, d, b, dd, bmax, N, &tempi, &tempj, &tempk, &ux, &uy, &uz,
			&txu, &tyu, &tzu, &tx0, &ty0, &tz0, &tc, &Np, &tMax))
		return 0.f;
	LONG stepX, stepY, stepZ;
	LONG ind = SSSIndexSteps(tempi, tempj, tempk, ux, uy, uz, N, &stepX, &stepY, &stepZ);
	float sum = 0.f;
	for (uint ii = 0u; ii < Np; ii++) {
		float local_ele = 0.f;
		bool pass = false;
		LONG indStep = stepX;
		if (tz0 < ty0 && tz0 < tx0) {
			local_ele = compute_element(&tz0, &tc, L, tzu, uz, &tempk, &pass);
			indStep = stepZ;
		}
		else if (ty0 < tx0) {
			local_ele = compute_element(&ty0, &tc, L, tyu, uy, &tempj, &pass);
			indStep = stepY;
		}
		else
			local_ele = compute_element(&tx0, &tc, L, txu, ux, &tempi, &pass);
		if (pass)
			sum += local_ele * f[ind];
		ind += indStep;
		// Three unsigned comparisons (a negative index is a large unsigned number)
		if ((uint)tempi >= N.x || (uint)tempj >= N.y || (uint)tempk >= N.z)
			break;
	}
	return sum;
}

// Same traversal as SSSLineIntegral, but accumulates two arrays (f1, f2) in a single pass. Used by
// SSSRaySums to get both the attenuation and emission ray sums without tracing the ray twice.
DEVICE void SSSLineIntegral2(const CLGLOBAL float* CLRESTRICT f1, const CLGLOBAL float* CLRESTRICT f2,
	const float3 s, const float3 d, const float3 b, const float3 dd, const float3 bmax,
	const uint3 N, PTR_THR float* out1, PTR_THR float* out2) {
	int tempi, tempj, tempk, ux, uy, uz;
	float txu, tyu, tzu, tc, tx0, ty0, tz0, tMax;
	uint Np;
	*out1 = 0.f;
	*out2 = 0.f;
	const float L = LENGTH(d - s);
	if (L <= 0.f)
		return;
	if (SSSSetupRay(s, d, b, dd, bmax, N, &tempi, &tempj, &tempk, &ux, &uy, &uz,
			&txu, &tyu, &tzu, &tx0, &ty0, &tz0, &tc, &Np, &tMax))
		return;
	LONG stepX, stepY, stepZ;
	LONG ind = SSSIndexSteps(tempi, tempj, tempk, ux, uy, uz, N, &stepX, &stepY, &stepZ);
	float sum1 = 0.f, sum2 = 0.f;
	for (uint ii = 0u; ii < Np; ii++) {
		float local_ele = 0.f;
		bool pass = false;
		LONG indStep = stepX;
		if (tz0 < ty0 && tz0 < tx0) {
			local_ele = compute_element(&tz0, &tc, L, tzu, uz, &tempk, &pass);
			indStep = stepZ;
		}
		else if (ty0 < tx0) {
			local_ele = compute_element(&ty0, &tc, L, tyu, uy, &tempj, &pass);
			indStep = stepY;
		}
		else
			local_ele = compute_element(&tx0, &tc, L, txu, ux, &tempi, &pass);
		if (pass) {
			sum1 += local_ele * f1[ind];
			sum2 += local_ele * f2[ind];
		}
		ind += indStep;
		if ((uint)tempi >= N.x || (uint)tempj >= N.y || (uint)tempk >= N.z)
			break;
	}
	*out1 = sum1;
	*out2 = sum2;
}

// Attenuation at a given full-resolution radial bin r, linearly interpolated from the coarse
// attenuation ray-sum sinogram d_attLOR (angular index a, plane index "plane"). Factored out so
// both the "current bin" and the tail-margin neighbors in SSSInterpolate share the same code.
DEVICE float SSSAttAt(const CLGLOBAL float* CLRESTRICT d_attLOR, const uint r, const uint a,
	const uint nRadial, const uint Ndist, const uint Nang, const uint plane, const uint coarse) {
	// Endpoint-inclusive mapping: coarse sample 0 is radial bin 0 and sample nRadial-1 is bin
	// Ndist-1, matching the linspace sampling in computeRawSSS.m. A plain r/coarse mapping would
	// leave the trailing bins past the last sample with nothing to interpolate towards.
	const float fr = (nRadial > 1u && Ndist > 1u)
		? (float)r * (float)(nRadial - 1u) / (float)(Ndist - 1u) : 0.f;
	uint rc0 = (uint)fr;
	if (rc0 > nRadial - 1u)
		rc0 = nRadial - 1u;
	uint rc1 = rc0 + 1u;
	if (rc1 > nRadial - 1u)
		rc1 = nRadial - 1u;
	const float w = fr - (float)rc0;
	const ULONG cBase = (ULONG)a * (ULONG)nRadial + (ULONG)plane * (ULONG)nRadial * (ULONG)Nang;
	return (1.f - w) * d_attLOR[cBase + rc0] + w * d_attLOR[cBase + rc1];
}

// One work item per (scatter point, sampled detector) pair. Computes the attenuation and emission
// ray sums from the scatter point to that detector.
KERNEL2 void SSSRaySums(const CLGLOBAL float* CLRESTRICT d_atten, const CLGLOBAL float* CLRESTRICT d_emis,
	const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_T,
	const CLGLOBAL float* CLRESTRICT d_Zc,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint nSP, const uint nDet, const uint nZ,
	CLGLOBAL float* CLRESTRICT d_attTab, CLGLOBAL float* CLRESTRICT d_emisTab) {
	const ULONG gid = GID0;
	if (gid >= (ULONG)nSP * (ULONG)nDet)
		return;
	const uint sp = (uint)(gid / (ULONG)nDet);
	const uint det = (uint)(gid - (ULONG)sp * (ULONG)nDet);
	const uint nT = nDet / nZ;
	const uint zi = det / nT;
	const uint t = det - zi * nT;
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const float3 S = CMFLOAT3(d_spDet[3u * sp], d_spDet[3u * sp + 1u], d_spDet[3u * sp + 2u]);
	const float3 D = CMFLOAT3(d_T[2u * t], d_T[2u * t + 1u], d_Zc[zi]);
	float attOut = 0.f, emisOut = 0.f;
	SSSLineIntegral2(d_atten, d_emis, S, D, b, dd, bmax, N, &attOut, &emisOut);
	d_attTab[gid] = attOut;
	d_emisTab[gid] = emisOut;
}

// DSS only. One work item per (scatter point, sampled detector) pair over ALL scatter points (or the batch of nSP points starting at point
// spOff, so that the host can keep a single launch short): the attenuation ray sum from the scatter point to the detector, the same
// traversal as the attenuation half of SSSRaySums. The result is the GLOBAL table d_attG, index (ULONG)point * nDet + det, where the
// sampled-detector index is det = zi * nT + t (nT = nDet / nZ, z-major, so that neighboring transaxial detectors, i.e. neighboring radial
// bins, are adjacent in memory and the table gathers coalesce), which the double scatter combine needs for the partner point of a pair 
// (the partner is in a different memory chunk in general).
KERNEL2 void SSSAttTable(const CLGLOBAL float* CLRESTRICT d_atten,
	const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_T,
	const CLGLOBAL float* CLRESTRICT d_Zc,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint spOff, const uint nSP, const uint nDet, const uint nZ,
	CLGLOBAL float* CLRESTRICT d_attG) {
	const ULONG gid = GID0;
	if (gid >= (ULONG)nSP * (ULONG)nDet)
		return;
	const uint spLoc = (uint)(gid / (ULONG)nDet);
	const uint det = (uint)(gid - (ULONG)spLoc * (ULONG)nDet);
	const uint sp = spOff + spLoc;
	const uint nT = nDet / nZ;
	const uint zi = det / nT;
	const uint t = det - zi * nT;
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const float3 S = CMFLOAT3(d_spDet[3u * sp], d_spDet[3u * sp + 1u], d_spDet[3u * sp + 2u]);
	const float3 D = CMFLOAT3(d_T[2u * t], d_T[2u * t + 1u], d_Zc[zi]);
	d_attG[(ULONG)sp * (ULONG)nDet + (ULONG)det] = SSSLineIntegral(d_atten, S, D, b, dd, bmax, N);
}

// One work item per sampled (coarse) LOR. Computes the attenuation ray sum directly between the
// two detectors of that LOR. Launched once. Every element is written, so no pre-zeroing is needed.
KERNEL2 void SSSAttLOR(const CLGLOBAL float* CLRESTRICT d_atten,
	const CLGLOBAL float* CLRESTRICT d_T, const CLGLOBAL float* CLRESTRICT d_Zc,
	const CLGLOBAL uint* CLRESTRICT d_idxTA, const CLGLOBAL uint* CLRESTRICT d_idxTB,
	const CLGLOBAL uint* CLRESTRICT d_idxZA, const CLGLOBAL uint* CLRESTRICT d_idxZB,
	const CLGLOBAL uint* CLRESTRICT d_zPairStart, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint nRadial, const uint Nang, const uint NSinos,
	CLGLOBAL float* CLRESTRICT d_attLOR) {
	const uint nBins = nRadial * Nang;
	const ULONG nCoarse = (ULONG)nBins * (ULONG)NSinos;
	const ULONG gid = GID0;
	if (gid >= nCoarse)
		return;
	const uint sBin = (uint)(gid % (ULONG)nBins);
	const uint plane = (uint)(gid / (ULONG)nBins);
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const uint idxA = d_idxTA[sBin];
	const uint idxB = d_idxTB[sBin];
	// A span-compressed plane is the sum of several ring pairs. For the tail mask what matters is
	// whether ANY of them crosses the object, so take the largest attenuation over the pairs.
	const uint pStart = d_zPairStart[plane];
	const uint pCount = d_zPairCount[plane];
	float attMaxLOR = 0.f;
	for (uint q = 0u; q < pCount; q++) {
		const float3 A = CMFLOAT3(d_T[2u * idxA], d_T[2u * idxA + 1u], d_Zc[d_idxZA[pStart + q]]);
		const float3 B = CMFLOAT3(d_T[2u * idxB], d_T[2u * idxB + 1u], d_Zc[d_idxZB[pStart + q]]);
		const float a = SSSLineIntegral(d_atten, A, B, b, dd, bmax, N);
		attMaxLOR = FMAX(attMaxLOR, a);
	}
	d_attLOR[gid] = attMaxLOR;
}

// =========================== DSS NEAR FIELD (pairs closer than Rs), ANALYTIC ===========================
// The sampled double scatter sum cannot represent the pairs whose two scatter points are closer than Rs: their weights go as 1/R^2 (R11, R22)
// and 1/R (R12), so they are hit by chance only and carry a large share of the double scatter (about 23 % in the validation) with a huge
// variance. They are therefore removed from the sampled sum (SSSCombineDouble skips them) and added here, per scatter point S, as a
// deterministic integral over the ball |S2 - S| < Rs around S.
//
// Inside the ball every smooth factor is evaluated at S2 = S, except the attenuation along the short S1 -> S2 segment, which is kept exactly
// with the uniform coefficient muS = mu(S) (x = muS Rs is typically 0.2 - 0.4, so exp(-mu r) ~ 1 would be a 10 - 20 % error at the edge of the
// ball). The direction u = (S2 - S) / r of the intermediate photon is integrated over the FULL sphere, and the radial part is done
// analytically. With dV2 = r^2 dr dOmega:
//   R11, R22 : sampled term ~ (...) * geoPair * (...) with geoPair -> exp(-rho(P1) muS r) / r^2, where rho(P1) muS is the attenuation of the
//              intermediate photon of energy E1 = 511 P1, P1 = 1 / (2 - c1), so int r^2 dr geoPair = int_0^Rs exp(-rho muS r) dr = Rs g(rho(P1) x)
//              with g(y) = (1 - e^-y) / y. Because rho depends on the direction u, g sits INSIDE the angular quadrature of T11. The remaining
//              angular factor is the integral over dOmega of ds(P1, c1) ds(P2r, c2) / sigma0^2 g(rho(P1) x) exp(-rho(P12) a) eps(511 P12),
//              called T11 (table below); it depends on x = muS Rs as a third table axis.
//   R12      : both photons on the S1 -> S2 segment are 511 keV, the emission integral along the segment is lambda * r and the geometry is
//              exp(-muS r) / r^2 (direction independent), so int r^2 dr lambda r exp(-muS r) / r^2 = lambda Rs^2 / 2 h(x) with
//              h(x) = 2 (1 - e^-x (1 + x)) / x^2 (h(0) = 1), times the angular integral T12. h is applied in SSSNearCoefs, not in T12.
//   Both g and h are evaluated with a series for small arguments (SSSNearG, SSSNearH) to avoid float cancellation.
// The sampled sum visits every UNORDERED pair once, in one orientation, with the prefactor 1 / (2 pi). The near field of S therefore has
// HALF of the ordered integral over S2, hence the factor 0.5 below. For scatter point S with detector sides A and B (uA = A - S,
// uB = B - S, RA, RB, cosTheta = dot(-uB, uA) / (RA RB), attA/attB the 511 keV ray sums S -> A, S -> B, emiA/emiB the emission ray sums,
// omegaA/omegaB the detector solid angles, muS, V_S = spVolume, sigma0 = sigmaKN511, lamS = activity at S):
//   R11n = 0.5 V_S muS^2 Rs (omegaA / 2pi) omegaB eff511 emiA exp(-attA) T11(cosTheta, attB)     a1 = (S - A) / RA, e2 = uB / RB
//   R22n = 0.5 V_S muS^2 Rs (omegaB / 2pi) omegaA eff511 emiB exp(-attB) T11(cosTheta, attA)     a2 = (S - B) / RB, e1 = uA / RA
//   R12n = 0.5 V_S muS^2 (lamS Rs^2 / 2) h(x) (1 / 2pi) omegaA omegaB T12(-cosTheta, attA, attB)     e1 = uA / RA, e2 = uB / RB (e1.e2 = -cosTheta)
// with x = muS Rs, T11 above is T11(cosTheta, att, x).
// where a1.e2 = cosTheta (R11n), a2.e1 = cosTheta (R22n) and e1.e2 = -cosTheta (R12n).
// Derivation check (the sampled R11 term, see SSSCombineDouble): emi * e^{-att1D1} * (omg1 / 2pi) * mu1 * (ds1 / s0) * geoPair * mu2 * (ds2 / s0)
// * omg2 * e^{-rho(E12) att2D2} * eff511 * effE12 * V_pair, integrating S2 over the ball gives Rs * int dOmega g(rho(E1) x) (...).
//
// Tables (dimensionless angular quadratures over the unit sphere, weight 4 pi / nDir per direction, ds(P, c) = 0.5 P^2 (P + 1/P - 1 + c^2)):
//   T11(c, a, x): directions a1 (incoming) and e2 (outgoing) with a1.e2 = c, c1 = a1.u, c2 = u.e2
//     P1 = 1 / (2 - c1), P12 = 1 / (3 - c1 - c2), P2r = P12 / P1
//     T11 = sum_u w ds(P1, c1) ds(P2r, c2) / sigma0^2 g(rho(P1) x) exp(-rho(P12) a) eps(511 P12)
//   T12(c, a1, a2): directions e1, e2 with e1.e2 = c, c1 = (-u).e1, c2 = u.e2
//     P1 = 1 / (2 - c1), P2 = 1 / (2 - c2)
//     T12 = sum_u w ds(P1, c1) ds(P2, c2) / sigma0^2 exp(-rho(P1) a1 - rho(P2) a2) eps(511 P1) eps(511 P2)
// with rho(P) = SSSKleinNishinaSigma(P) / sigma0 and eps(E) = SSSEnergyEff(E, ...), the same functions as the combine kernels. The grids are
// uniform: c in [-1, 1] (SSSNEARNC points), a in [0, aMax] (T11: SSSNEARNA1 points, T12: SSSNEARNA2 points per attenuation axis), x in
// [0, xMax] (T11 only: SSSNEARNX points).
// Layout: T11[ic + NC * (ia + NA1 * ix)], T12[n11 + ic + NC * (ia1 + NA2 * ia2)] with n11 = NC * NA1 * NX. The lookups are trilinear, clamped at
// the ends. The host passes the same values as build options (-DSSSNEARNC etc.).
#ifndef SSSNEARNC
#define SSSNEARNC 129
#endif
#ifndef SSSNEARNA1
#define SSSNEARNA1 128
#endif
#ifndef SSSNEARNA2
#define SSSNEARNA2 48
#endif
#ifndef SSSNEARNX
#define SSSNEARNX 24
#endif
#ifndef SSSNEARNDIR
#define SSSNEARNDIR 2048
#endif

// Differential Klein-Nishina factor, the same expression the combine kernels use.
DEVICE float SSSNearDs(const float P, const float c) {
	return 0.5f * P * P * (P + 1.f / P - 1.f + c * c);
}

// g(y) = (1 - e^-y) / y, g(0) = 1: radial attenuation average of the intermediate photon. A Maclaurin series (sum (-y)^n / (n + 1)!, through y^7)
// below y = 0.5 avoids the float cancellation of 1 - e^-y; above it the closed form has relative error below 2e-7.
DEVICE float SSSNearG(const float y) {
	if (y < 0.5f)
		return 1.f + y * (-0.5f + y * (1.f / 6.f + y * (-1.f / 24.f + y * (1.f / 120.f + y * (-1.f / 720.f + y * (1.f / 5040.f + y * (-1.f / 40320.f)))))));
	return (1.f - EXP(-y)) / y;
}

// h(x) = 2 (1 - e^-x (1 + x)) / x^2, h(0) = 1: radial attenuation average of the S1 -> S2 emission integral. Series
// 2 sum_{n >= 2} (-1)^n (n - 1) x^(n - 2) / n! = 1 - 2x/3 + x^2/4 - x^3/15 + x^4/72 - x^5/420 + x^6/2880 - x^7/22680 + x^8/201600 below x = 0.5
// (truncation error below 1e-9); above it the closed form has relative error below 2e-6 (it is 1e-4 near x = 0.05, hence the high switch point).
DEVICE float SSSNearH(const float x) {
	if (x < 0.5f)
		return 1.f + x * (-2.f / 3.f + x * (0.25f + x * (-1.f / 15.f + x * (1.f / 72.f + x * (-1.f / 420.f + x * (1.f / 2880.f
			+ x * (-1.f / 22680.f + x * (1.f / 201600.f))))))));
	return 2.f * (1.f - EXP(-x) * (1.f + x)) / (x * x);
}

// One work item per table entry: first the SSSNEARNC * SSSNEARNA1 * SSSNEARNX entries of T11, then the SSSNEARNC * SSSNEARNA2^2 entries of T12.
// Each loops over SSSNEARNDIR Fibonacci-sphere directions u_k (z_k = 1 - (2k + 1) / nDir, phi_k = k pi (3 - sqrt 5)). The fixed frame is
// a1 = e1 = (0, 0, 1) and e2 = (sqrt(1 - c^2), 0, c). xMax is the upper end of the x = muS Rs axis of T11.
KERNEL2 void SSSNearTables(const float E_LLD, const float E_UHD, const float Delta_E, const float sigmaKN511, const float aMax, const float xMax,
	CLGLOBAL float* CLRESTRICT d_nearTab) {
	const ULONG n11 = (ULONG)SSSNEARNC * (ULONG)SSSNEARNA1 * (ULONG)SSSNEARNX;
	const ULONG n12 = (ULONG)SSSNEARNC * (ULONG)SSSNEARNA2 * (ULONG)SSSNEARNA2;
	const ULONG gid = GID0;
	if (gid >= n11 + n12)
		return;
	const bool is11 = (gid < n11);
	const ULONG idx = is11 ? gid : (gid - n11);
	const uint ic = (uint)(idx % (ULONG)SSSNEARNC);
	const uint rest = (uint)(idx / (ULONG)SSSNEARNC);
	const float c = -1.f + 2.f * (float)ic / (float)(SSSNEARNC - 1);
	const float sn = SQRT(FMAX(0.f, 1.f - c * c));
	float a1 = 0.f, a2 = 0.f, xx = 0.f;
	if (is11) {
		a1 = aMax * (float)(rest % (uint)SSSNEARNA1) / (float)(SSSNEARNA1 - 1);
		xx = xMax * (float)(rest / (uint)SSSNEARNA1) / (float)(SSSNEARNX - 1);
	}
	else {
		a1 = aMax * (float)(rest % (uint)SSSNEARNA2) / (float)(SSSNEARNA2 - 1);
		a2 = aMax * (float)(rest / (uint)SSSNEARNA2) / (float)(SSSNEARNA2 - 1);
	}
	const float invSig0 = 1.f / sigmaKN511;
	float sum = 0.f;
	for (uint k = 0u; k < (uint)SSSNEARNDIR; k++) {
		const float z = 1.f - (2.f * (float)k + 1.f) / (float)SSSNEARNDIR;
		const float rr = SQRT(FMAX(0.f, 1.f - z * z));
		// golden angle pi (3 - sqrt 5) = 2.3999632297, the angle is reduced to [-pi, pi) before the (possibly low accuracy) sin/cos
		float phi = (float)k * 2.3999632297f;
		phi -= 2.f * M_PI_F * FLOOR(phi / (2.f * M_PI_F) + 0.5f);
		const float ux = rr * COSF(phi);
		const float c2 = ux * sn + z * c;                              // u . e2, e2 = (sn, 0, c)
		if (is11) {
			const float c1 = z;                                        // a1 . u, a1 = (0, 0, 1)
			const float P1 = 1.f / (2.f - c1);
			const float P12 = 1.f / (3.f - c1 - c2);
			const float P2r = P12 / P1;                                // E12 / E1
			sum += SSSNearDs(P1, c1) * SSSNearDs(P2r, c2) * invSig0 * invSig0
				* SSSNearG(SSSKleinNishinaSigma(P1) * invSig0 * xx)
				* EXP(-SSSKleinNishinaSigma(P12) * invSig0 * a1)
				* SSSEnergyEff(511.f * P12, E_LLD, E_UHD, Delta_E);
		}
		else {
			const float c1 = -z;                                       // (-u) . e1, e1 = (0, 0, 1)
			const float P1 = 1.f / (2.f - c1);
			const float P2 = 1.f / (2.f - c2);
			sum += SSSNearDs(P1, c1) * SSSNearDs(P2, c2) * invSig0 * invSig0
				* EXP(-SSSKleinNishinaSigma(P1) * invSig0 * a1 - SSSKleinNishinaSigma(P2) * invSig0 * a2)
				* SSSEnergyEff(511.f * P1, E_LLD, E_UHD, Delta_E) * SSSEnergyEff(511.f * P2, E_LLD, E_UHD, Delta_E);
		}
	}
	d_nearTab[gid] = sum * (4.f * M_PI_F / (float)SSSNEARNDIR);
}

// Trilinear lookup of T11(c, a, x), clamped to the grid ends. invAmax = 1 / aMax, invXmax = 1 / xMax.
DEVICE float SSSNearLookup11(const CLGLOBAL float* CLRESTRICT tab, const float c, const float a, const float x, const float invAmax,
	const float invXmax) {
	float fc = 0.5f * (c + 1.f) * (float)(SSSNEARNC - 1);
	fc = FMIN(FMAX(fc, 0.f), (float)(SSSNEARNC - 1));
	int ic = (int)fc;
	if (ic > SSSNEARNC - 2)
		ic = SSSNEARNC - 2;
	const float wc = fc - (float)ic;
	float fa = a * invAmax * (float)(SSSNEARNA1 - 1);
	fa = FMIN(FMAX(fa, 0.f), (float)(SSSNEARNA1 - 1));
	int ia = (int)fa;
	if (ia > SSSNEARNA1 - 2)
		ia = SSSNEARNA1 - 2;
	const float wa = fa - (float)ia;
	float fx = x * invXmax * (float)(SSSNEARNX - 1);
	fx = FMIN(FMAX(fx, 0.f), (float)(SSSNEARNX - 1));
	int ix = (int)fx;
	if (ix > SSSNEARNX - 2)
		ix = SSSNEARNX - 2;
	const float wx = fx - (float)ix;
	const ULONG base = (ULONG)ic + (ULONG)SSSNEARNC * ((ULONG)ia + (ULONG)SSSNEARNA1 * (ULONG)ix);
	const ULONG s1 = (ULONG)SSSNEARNC;
	const ULONG s2 = (ULONG)SSSNEARNC * (ULONG)SSSNEARNA1;
	const float v00 = (1.f - wc) * tab[base] + wc * tab[base + 1u];
	const float v10 = (1.f - wc) * tab[base + s1] + wc * tab[base + s1 + 1u];
	const float v01 = (1.f - wc) * tab[base + s2] + wc * tab[base + s2 + 1u];
	const float v11 = (1.f - wc) * tab[base + s2 + s1] + wc * tab[base + s2 + s1 + 1u];
	return (1.f - wx) * ((1.f - wa) * v00 + wa * v10) + wx * ((1.f - wa) * v01 + wa * v11);
}

// Trilinear lookup of T12(c, a1, a2), clamped to the grid ends. tab12 points at the start of the T12 block (d_nearTab + n11).
DEVICE float SSSNearLookup12(const CLGLOBAL float* CLRESTRICT tab12, const float c, const float a1, const float a2, const float invAmax) {
	float fc = 0.5f * (c + 1.f) * (float)(SSSNEARNC - 1);
	fc = FMIN(FMAX(fc, 0.f), (float)(SSSNEARNC - 1));
	int ic = (int)fc;
	if (ic > SSSNEARNC - 2)
		ic = SSSNEARNC - 2;
	const float wc = fc - (float)ic;
	float fa1 = a1 * invAmax * (float)(SSSNEARNA2 - 1);
	fa1 = FMIN(FMAX(fa1, 0.f), (float)(SSSNEARNA2 - 1));
	int ia1 = (int)fa1;
	if (ia1 > SSSNEARNA2 - 2)
		ia1 = SSSNEARNA2 - 2;
	const float w1 = fa1 - (float)ia1;
	float fa2 = a2 * invAmax * (float)(SSSNEARNA2 - 1);
	fa2 = FMIN(FMAX(fa2, 0.f), (float)(SSSNEARNA2 - 1));
	int ia2 = (int)fa2;
	if (ia2 > SSSNEARNA2 - 2)
		ia2 = SSSNEARNA2 - 2;
	const float w2 = fa2 - (float)ia2;
	const ULONG base = (ULONG)ic + (ULONG)SSSNEARNC * ((ULONG)ia1 + (ULONG)SSSNEARNA2 * (ULONG)ia2);
	const ULONG s1 = (ULONG)SSSNEARNC;
	const ULONG s2 = (ULONG)SSSNEARNC * (ULONG)SSSNEARNA2;
	const float v00 = (1.f - wc) * tab12[base] + wc * tab12[base + 1u];
	const float v10 = (1.f - wc) * tab12[base + s1] + wc * tab12[base + s1 + 1u];
	const float v01 = (1.f - wc) * tab12[base + s2] + wc * tab12[base + s2 + 1u];
	const float v11 = (1.f - wc) * tab12[base + s2 + s1] + wc * tab12[base + s2 + s1 + 1u];
	return (1.f - w2) * ((1.f - w1) * v00 + w1 * v10) + w2 * ((1.f - w1) * v01 + w1 * v11);
}

// Near-field coefficients of one scatter point for one LOR (see the derivation above). coef11 and coef22 are R11n and R22n WITHOUT the
// emission ray sum of their own side (emiA, emiB, or the TOF emission profile), which the caller multiplies in. coef12 is R12n complete
// (a point emission at S, only its TOF bin response is missing in the TOF kernel). The radial attenuation factor g of R11n/R22n is inside
// T11(c, att, x), the factor h(x) of R12n is applied here. x = muS Rs.
DEVICE void SSSNearCoefs(const CLGLOBAL float* CLRESTRICT d_nearTab, const float cosTheta, const float attA, const float attB,
	const float omegaA, const float omegaB, const float muS, const float lamS, const float spVolume, const float Rs,
	const float eff511, const float invAmax, const float invXmax, PTR_THR float* coef11, PTR_THR float* coef22, PTR_THR float* coef12) {
	const ULONG n11 = (ULONG)SSSNEARNC * (ULONG)SSSNEARNA1 * (ULONG)SSSNEARNX;
	const float pre = 0.5f * spVolume * muS * muS;
	const float xS = muS * Rs;
	const float T11a = SSSNearLookup11(d_nearTab, cosTheta, attB, xS, invAmax, invXmax);
	const float T11b = SSSNearLookup11(d_nearTab, cosTheta, attA, xS, invAmax, invXmax);
	const float T12 = SSSNearLookup12(d_nearTab + n11, -cosTheta, attA, attB, invAmax);
	*coef11 = pre * Rs * (omegaA / (2.f * M_PI_F)) * omegaB * eff511 * EXP(-attA) * T11a;
	*coef22 = pre * Rs * (omegaB / (2.f * M_PI_F)) * omegaA * eff511 * EXP(-attB) * T11b;
	*coef12 = pre * (lamS * Rs * Rs * 0.5f * SSSNearH(xS)) * (1.f / (2.f * M_PI_F)) * omegaA * omegaB * T12;
}

// One work item per sampled (coarse) LOR. Accumulates the single-scatter estimate over the nSP
// scatter points of the current chunk (Watson 2000 / Werling et al. 2002, see the header comment).
// With useNear != 0 (DSS on) the analytic near field of the double scatter is added per scatter point (see above). With useNear = 0 the
// near-field buffers are never read and the result is unchanged. useNear = 2 adds ONLY the near field (the single scatter of the point is
// not added), which is what the thinned DSS pass uses (the single scatter is computed on the full row set with useNear = 0).
// d_spLamS is the activity at each scatter point (near field only).
// ROW MAP (all four combine kernels): one work item per row of the row set (radial bin x angle list x plane list), nRows = nRadial * nAngR *
// nPlaneR, row gid = r + nRadial * (ia + nAngR * ip) with sinogram angle d_angR[ia] and plane d_planeR[ip]; the output index is the dense row
// gid (TOF: tt * nRows + gid). The identity map (nAngR = Nang, nPlaneR = NSinos, d_angR = 0..Nang-1, d_planeR = 0..NSinos-1) is the full coarse
// sinogram, with exactly the old indexing. See SSSExpandDSS for the thinned row set of the double scatter.
KERNEL2 void SSSCombine(const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_spMu,
	const CLGLOBAL float* CLRESTRICT d_spLamS,
	const CLGLOBAL float* CLRESTRICT d_attTab, const CLGLOBAL float* CLRESTRICT d_emisTab,
	const CLGLOBAL float* CLRESTRICT d_nearTab,
	const CLGLOBAL float* CLRESTRICT d_T, const CLGLOBAL float* CLRESTRICT d_Zc,
	const CLGLOBAL uint* CLRESTRICT d_idxTA, const CLGLOBAL uint* CLRESTRICT d_idxTB,
	const CLGLOBAL uint* CLRESTRICT d_idxZA, const CLGLOBAL uint* CLRESTRICT d_idxZB,
	const CLGLOBAL uint* CLRESTRICT d_zPairStart, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const uint nRadial, const uint Nang, const uint NSinos, const uint nZ, const uint nDet,
	const uint nAngR, const uint nPlaneR, const CLGLOBAL uint* CLRESTRICT d_angR, const CLGLOBAL uint* CLRESTRICT d_planeR,
	const uint nSP,
	const float E_LLD, const float E_UHD, const float Delta_E, const float detDim, const float spVolume,
	const float sigmaKN511, const uint useNear, const float Rs, const float nearAmax, const float nearXmax,
	CLGLOBAL float* CLRESTRICT d_scatter) {
	const uint nT = nDet / nZ;
	const ULONG nRows = (ULONG)nRadial * (ULONG)nAngR * (ULONG)nPlaneR;
	const ULONG gid = GID0;
	if (gid >= nRows)
		return;
	// Row map: the dense row gid is (radial bin, angle index, plane index), d_angR/d_planeR give the sinogram angle and plane of the
	// angle/plane index (identity maps = every bin of the coarse sinogram, then sBin and plane are exactly gid % (nRadial*Nang) and
	// gid / (nRadial*Nang)). The output index is the dense row, not the sinogram bin.
	const uint rowRad = (uint)(gid % (ULONG)nRadial);
	const ULONG rowT = gid / (ULONG)nRadial;
	const uint sBin = rowRad + d_angR[(uint)(rowT % (ULONG)nAngR)] * nRadial;
	const uint plane = d_planeR[(uint)(rowT / (ULONG)nAngR)];
	const uint idxTA = d_idxTA[sBin];
	const uint idxTB = d_idxTB[sBin];
	// The transaxial position, and therefore the detector normal, is the same for every ring pair
	// of this plane, so the geometric terms that depend only on x and y are hoisted out.
	const float Ax = d_T[2u * idxTA], Ay = d_T[2u * idxTA + 1u];
	const float Bx = d_T[2u * idxTB], By = d_T[2u * idxTB + 1u];
	// Detector geometric efficiency: the detector normal is the inward radial direction (PET ring
	// centered on x = y = 0).
	const float rA = SQRT(Ax * Ax + Ay * Ay);
	const float rB = SQRT(Bx * Bx + By * By);
	const float3 nA = (rA > 0.f) ? CMFLOAT3(-Ax / rA, -Ay / rA, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float3 nB = (rB > 0.f) ? CMFLOAT3(-Bx / rB, -By / rB, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	// eff511 depends only on scalars: hoisted out of the loops.
	const float eff511 = SSSEnergyEff(511.f, E_LLD, E_UHD, Delta_E);
	// With span > 1 a sinogram plane is the SUM of the LORs of several ring pairs, so the scatter
	// has to be summed over them too. Using a single mean axial coordinate instead loses the
	// plane-to-plane multiplicity structure entirely (see sinogramRingPairs.m).
	const uint pStart = d_zPairStart[plane];
	const uint pCount = d_zPairCount[plane];
	float acc = 0.f;
	for (uint q = 0u; q < pCount; q++) {
	const uint idxZA = d_idxZA[pStart + q];
	const uint idxZB = d_idxZB[pStart + q];
	const float3 A = CMFLOAT3(Ax, Ay, d_Zc[idxZA]);
	const float3 B = CMFLOAT3(Bx, By, d_Zc[idxZB]);
	const uint detA = idxZA * nT + idxTA;
	const uint detB = idxZB * nT + idxTB;
	for (uint sp = 0u; sp < nSP; sp++) {
		const float3 S = CMFLOAT3(d_spDet[3u * sp], d_spDet[3u * sp + 1u], d_spDet[3u * sp + 2u]);
		const float muS = d_spMu[sp];
		const float3 uA = A - S;
		const float3 uB = B - S;
		const float RA = LENGTH(uA);
		const float RB = LENGTH(uB);
		if (RA <= 0.f || RB <= 0.f)
			continue;
		const float cosTheta = dot(-uB, uA) / (RA * RB);
		if (cosTheta <= -1.f)
			continue;
		const float P = 1.f / (2.f - cosTheta);
		const float Eprime = 511.f * P;
		const float dsdO = 0.5f * P * P * (P + 1.f / P - 1.f + cosTheta * cosTheta);
		const float muRatio = SSSKleinNishinaSigma(P) / sigmaKN511;
		const ULONG tabBase = (ULONG)sp * (ULONG)nDet;
		const float attA = d_attTab[tabBase + detA];
		const float emiA = d_emisTab[tabBase + detA];
		const float attB = d_attTab[tabBase + detB];
		const float emiB = d_emisTab[tabBase + detB];
		const float term = emiA * EXP(-attA - muRatio * attB) + emiB * EXP(-attB - muRatio * attA);
		// With the near field on, the point can still contribute when both emission ray sums vanish (the R12 near field needs only
		// the activity at the point itself), so the early exit is kept for the plain single scatter only.
		if (term <= 0.f && useNear == 0u)
			continue;
		const float cosA = FABS(dot(uA / RA, nA));
		const float cosB = FABS(dot(uB / RB, nB));
		const float omegaA = detDim * detDim * cosA / (RA * RA);
		const float omegaB = detDim * detDim * cosB / (RB * RB);
		const float effE = SSSEnergyEff(Eprime, E_LLD, E_UHD, Delta_E);
		// useNear = 2 (near field only): the single scatter of the point is not added, only its near field below
		if (useNear != 2u)
			acc += (omegaA * omegaB / (4.f * M_PI_F)) * muS * spVolume * (dsdO / sigmaKN511) * eff511 * effE * term;
		if (useNear != 0u) {
			// Analytic double scatter near field of this point (pairs closer than Rs), see the near field section above
			float coef11 = 0.f, coef22 = 0.f, coef12 = 0.f;
			SSSNearCoefs(d_nearTab, cosTheta, attA, attB, omegaA, omegaB, muS, d_spLamS[sp], spVolume, Rs, eff511,
				1.f / nearAmax, 1.f / nearXmax, &coef11, &coef22, &coef12);
			acc += coef11 * emiA + coef22 * emiB + coef12;
		}
	}
	}
	d_scatter[gid] += acc;
}

// One work item per FULL-resolution sinogram bin. Expands the coarse scatter estimate and the
// coarse attenuation ray sums to full resolution by linear radial interpolation, and classifies
// each bin as "tail" (usable for tail scaling) or "object" (attenuating tissue nearby).
KERNEL2 void SSSInterpolate(const CLGLOBAL float* CLRESTRICT d_scatter,
	const CLGLOBAL float* CLRESTRICT d_attLOR,
	const uint nRadial, const uint Ndist, const uint Nang, const uint NSinos, const uint coarse,
	const float attThr, const int tailMargin,
	CLGLOBAL float* CLRESTRICT d_full, CLGLOBAL uchar* CLRESTRICT d_mask) {
	const ULONG nFull = (ULONG)Ndist * (ULONG)Nang * (ULONG)NSinos;
	const ULONG gid = GID0;
	if (gid >= nFull)
		return;
	const uint r = (uint)(gid % (ULONG)Ndist);
	const uint a = (uint)((gid / (ULONG)Ndist) % (ULONG)Nang);
	const uint plane = (uint)(gid / ((ULONG)Ndist * (ULONG)Nang));
	const float fr = (nRadial > 1u && Ndist > 1u)
		? (float)r * (float)(nRadial - 1u) / (float)(Ndist - 1u) : 0.f;
	uint rc0 = (uint)fr;
	if (rc0 > nRadial - 1u)
		rc0 = nRadial - 1u;
	uint rc1 = rc0 + 1u;
	if (rc1 > nRadial - 1u)
		rc1 = nRadial - 1u;
	const float w = fr - (float)rc0;
	const ULONG cBase = (ULONG)a * (ULONG)nRadial + (ULONG)plane * (ULONG)nRadial * (ULONG)Nang;
	d_full[gid] = (1.f - w) * d_scatter[cBase + rc0] + w * d_scatter[cBase + rc1];
	const float attHere = (1.f - w) * d_attLOR[cBase + rc0] + w * d_attLOR[cBase + rc1];
	uchar tail = (attHere > attThr) ? 0u : 1u;
	for (int m = -tailMargin; m <= tailMargin && tail; m++) {
		const int rr = (int)r + m;
		if (rr < 0 || rr >= (int)Ndist)
			continue;
		const float attNb = SSSAttAt(d_attLOR, (uint)rr, a, nRadial, Ndist, Nang, plane, coarse);
		if (attNb > attThr)
			tail = 0u;
	}
	d_mask[gid] = tail;
}


// =============================== DOUBLE SCATTER SIMULATION ===============================
// Optional second-order term, following Watson, Hu and Zhou, "Double Scatter Simulation for More
// Accurate Image Reconstruction in Positron Emission Tomography", IEEE TRPMS 4(5):570-584, 2020.
// Non-TOF form, so the TOF indicator h_tau[dt(s)] of their eqs (1), (8) and (9) is identically 1.
//
// For a pair of scatter points (S1, S2) and a detector pair (D1, D2) there are three contributions,
// distinguished by where the annihilation occurred:
//   R11 : emission on the D1-S1 ray. One photon reaches D1 unscattered, the other scatters at S1,
//         travels to S2, scatters again and reaches D2 with energy E12 ("single double" scatter).
//   R22 : the mirror image of R11, emission on the D2-S2 ray.
//   R12 : emission on the S1-S2 ray. Each photon scatters exactly once, at S1 towards D1 and at S2
//         towards D2 ("double single" scatter).
// Energies: E1 = E0/(2 - cos th1), E2 = E0/(2 - cos th2), E12 = E0/(3 - cos th1 - cos th2),
// the last being independent of the order of the two scatters.
//
// Everything that depends on a (scatter point, detector) pair is already in the SSS ray-sum tables.
// The only genuinely new quantities are the attenuation and emission line integrals BETWEEN the two
// scatter points, which SSSPairSums tabulates. As in the single scatter, the attenuation at a
// scattered energy is obtained by scaling the 511 keV ray sum with the ratio of total Klein-Nishina
// cross sections, so no extra traversals are needed.
//
// GLOBAL PAIR SET. The pairs are formed over ALL N scatter points (the host shuffles them), independently of how the scatter points are
// split into memory chunks: with M = nDSSpairs and strideG = max(1, floor(N / (M + 1))), pair pIdx = i * M + (k - 1), k = 1..M, joins point i and
// point j = i + k * strideG and is valid if and only if j < N. Their ray sums (d_pairAtt, d_pairEmis(TOF)) and the attenuation of every point to every
// detector (d_attG) are tabulated ONCE before the chunk loop. The pair weight is pairVolume = V_S^2 * (N (N - 1) / 2) / nValidPairs, so the
// sampled sum estimates the integral over all pairs of points. Pairs closer than Rs are counted in nValidPairs but contribute zero here:
// their integral is added analytically per scatter point by the near field of SSSCombine (see above), so the sampled sum estimates the
// integral over R12 >= Rs only and has no heavy-tailed 1/R^2 weights.
//
// TODO: the modeled double scatter is about 3-4 % below the GATE truth on a heterogeneous phantom (O-15 XCAT, Biograph Vision, R12 about 5 % low and
// about 15 % low at radial offsets above 200 mm), although it agrees with a Monte Carlo of a uniform water cylinder to about 1 %, so this is not a kernel error.
// Two causes are suspected, neither confirmed. The near field assumes a uniform mu_S and activity inside the ball of radius Rs, which is probably too high near
// the skin and lungs (the level rises with Rs: 0.947 at Rs = 10 mm, 0.988 at 60 mm, where a consistent split would be flat). The energy dependence of the crystal
// detection efficiency is not modeled by default (sssDetEffExponent of about 0.4-0.7 closes the overall level, but not at large radial offsets). Possible follow-up:
// an Rs scan on uniform and lung-insert cylinders, and a measured efficiency against energy.
//
// SSSCombineDouble(TOF) is run once per chunk c = [c0, c1) of scatter points, with the chunk's ray-sum tables (d_attTab, d_emisTab or
// profiles): loop A over the pairs whose FIRST point is in the chunk adds R11 and R12, loop B over the pairs whose SECOND point is in the chunk
// (a host-built list of pair indices) adds R22, so every term of every valid pair is added exactly once over all chunks.

// Pair index -> the two scatter points of that pair. Pairs are generated on the fly rather than
// from a host list: partner k of point i is i + k*stride, which for shuffled scatter points spreads
// the partners quasi-uniformly through the volume, in the spirit of the super-cell sampling of the
// paper (their Fig. 2). Only forward partners are generated, so each unordered pair appears once -
// R11 and R22 already cover both orderings of a pair. nSP is the TOTAL number of scatter points here.
DEVICE bool SSSPairIndex(const ULONG pairIdx, const uint nSP, const uint mult, const uint stride,
	PTR_THR uint* i1, PTR_THR uint* i2) {
	const uint i = (uint)(pairIdx / (ULONG)mult);
	const uint k = (uint)(pairIdx - (ULONG)i * (ULONG)mult) + 1u;
	const uint j = i + k * stride;
	*i1 = i;
	*i2 = j;
	return (i < nSP && j < nSP);
}

// Attenuation (at 511 keV) and emission line integrals between the two scatter points of each pair of the GLOBAL pair set. d_spDet holds ALL
// scatter points, nSP = N, mult = M, stride = strideG. The kernel is launched once over [0, N * M).
KERNEL2 void SSSPairSums(const CLGLOBAL float* CLRESTRICT d_atten, const CLGLOBAL float* CLRESTRICT d_emis,
	const CLGLOBAL float* CLRESTRICT d_spDet,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint nSP, const uint mult, const uint stride,
	CLGLOBAL float* CLRESTRICT d_pairAtt, CLGLOBAL float* CLRESTRICT d_pairEmis) {
	const ULONG gid = GID0;
	if (gid >= (ULONG)nSP * (ULONG)mult)
		return;
	uint i1 = 0u, i2 = 0u;
	const bool ok = SSSPairIndex(gid, nSP, mult, stride, &i1, &i2);
	if (!ok) {
		d_pairAtt[gid] = 0.f;
		d_pairEmis[gid] = 0.f;
		return;
	}
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
	const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
	float a = 0.f, e = 0.f;
	SSSLineIntegral2(d_atten, d_emis, S1, S2, b, dd, bmax, N, &a, &e);
	d_pairAtt[gid] = a;
	d_pairEmis[gid] = e;
}

// One work item per sampled (coarse) LOR, accumulates the sampled double scatter terms of the current chunk c = [c0, c1) of scatter points into
// the same sinogram the single scatter uses, so the two simply add. d_spDet/d_spMu are the GLOBAL scatter point arrays (nSP = N), d_attG the
// global attenuation table (index (ULONG)point * nDet + det, with the sampled-detector index det = zi * nT + t, nT = nDet / nZ: z-major, so
// that neighboring transaxial detectors, i.e. neighboring radial bins, are adjacent in memory and the table gathers coalesce),
// d_attTab/d_emisTab the chunk's ray-sum tables (row = point - c0),
// d_pairAtt/d_pairEmis the global pair tables, d_pairListB the host-built list of the pair indices of ALL chunks sorted by the chunk of the
// second point (this chunk's entries are listCnt values starting at listOff).
//   Loop A, pairs pIdx in [c0 * mult, c1 * mult) (first point in the chunk): R11 and R12.
//   Loop B, the listed pairs (second point in the chunk): R22.
// Invalid pairs and pairs closer than Rs are skipped (the latter are covered analytically by the near field of SSSCombine).
KERNEL2 void SSSCombineDouble(const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_spMu,
	const CLGLOBAL float* CLRESTRICT d_attG,
	const CLGLOBAL float* CLRESTRICT d_attTab, const CLGLOBAL float* CLRESTRICT d_emisTab,
	const CLGLOBAL float* CLRESTRICT d_pairAtt, const CLGLOBAL float* CLRESTRICT d_pairEmis,
	const CLGLOBAL uint* CLRESTRICT d_pairListB,
	const CLGLOBAL float* CLRESTRICT d_T, const CLGLOBAL float* CLRESTRICT d_Zc,
	const CLGLOBAL uint* CLRESTRICT d_idxTA, const CLGLOBAL uint* CLRESTRICT d_idxTB,
	const CLGLOBAL uint* CLRESTRICT d_idxZA, const CLGLOBAL uint* CLRESTRICT d_idxZB,
	const CLGLOBAL uint* CLRESTRICT d_zPairStart, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const uint nRadial, const uint Nang, const uint NSinos, const uint nZ, const uint nDet,
	const uint nAngR, const uint nPlaneR, const CLGLOBAL uint* CLRESTRICT d_angR, const CLGLOBAL uint* CLRESTRICT d_planeR,
	const uint nSP, const uint mult, const uint stride, const uint c0, const uint c1,
	const ULONG listOff, const ULONG listCnt,
	const float E_LLD, const float E_UHD, const float Delta_E, const float detDim, const float pairVolume,
	const float sigmaKN511, const float Rs, CLGLOBAL float* CLRESTRICT d_scatter) {
	const uint nT = nDet / nZ;
	const ULONG nRows = (ULONG)nRadial * (ULONG)nAngR * (ULONG)nPlaneR;
	const ULONG gid = GID0;
	if (gid >= nRows)
		return;
	// Row map: the dense row gid is (radial bin, angle index, plane index), d_angR/d_planeR give the sinogram angle and plane of the
	// angle/plane index (identity maps = every bin of the coarse sinogram, then sBin and plane are exactly gid % (nRadial*Nang) and
	// gid / (nRadial*Nang)). The output index is the dense row, not the sinogram bin.
	const uint rowRad = (uint)(gid % (ULONG)nRadial);
	const ULONG rowT = gid / (ULONG)nRadial;
	const uint sBin = rowRad + d_angR[(uint)(rowT % (ULONG)nAngR)] * nRadial;
	const uint plane = d_planeR[(uint)(rowT / (ULONG)nAngR)];
	const uint idxTA = d_idxTA[sBin];
	const uint idxTB = d_idxTB[sBin];
	const float Ax = d_T[2u * idxTA], Ay = d_T[2u * idxTA + 1u];
	const float Bx = d_T[2u * idxTB], By = d_T[2u * idxTB + 1u];
	const float rA = SQRT(Ax * Ax + Ay * Ay);
	const float rB = SQRT(Bx * Bx + By * By);
	const float3 nA = (rA > 0.f) ? CMFLOAT3(-Ax / rA, -Ay / rA, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float3 nB = (rB > 0.f) ? CMFLOAT3(-Bx / rB, -By / rB, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float eff511 = SSSEnergyEff(511.f, E_LLD, E_UHD, Delta_E);
	const float invSig0 = 1.f / sigmaKN511;
	const float detA2 = detDim * detDim;
	// Energy window cut (SSSEnergyCut): a single scatter of cosine c leaves 511 / (2 - c) keV, two scatters leave 511 / (3 - c1 - c2) keV.
	// Below the cut energy the acceptance is zero, so c < cCut (one scatter) or c1 + c2 < sCut (two scatters) contribute nothing.
	const float eCut = SSSEnergyCut(E_LLD, Delta_E);
	const float invPcut = (eCut > 0.f) ? (511.f / eCut) : 1e30f;
	const float cCut = 2.f - invPcut;
	const float sCut = 3.f - invPcut;
	const uint pStart = d_zPairStart[plane];
	const uint pCount = d_zPairCount[plane];
	float acc = 0.f;
	for (uint q = 0u; q < pCount; q++) {
		const uint idxZA = d_idxZA[pStart + q];
		const uint idxZB = d_idxZB[pStart + q];
		const float3 D1 = CMFLOAT3(Ax, Ay, d_Zc[idxZA]);
		const float3 D2 = CMFLOAT3(Bx, By, d_Zc[idxZB]);
		const uint detA = idxZA * nT + idxTA;
		const uint detB = idxZB * nT + idxTB;
		// ---------------- Loop A: pairs whose first point S1 is in this chunk -> R11 and R12 ----------------
		for (ULONG pIdx = (ULONG)c0 * (ULONG)mult; pIdx < (ULONG)c1 * (ULONG)mult; pIdx++) {
			uint i1 = 0u, i2 = 0u;
			if (!SSSPairIndex(pIdx, nSP, mult, stride, &i1, &i2))
				continue;
			const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
			const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
			const float3 v12 = S2 - S1;
			const float R12d = LENGTH(v12);
			// Pairs closer than Rs are covered analytically by the near field of SSSCombine, not sampled here
			if (R12d <= 0.f || R12d < Rs)
				continue;
			const float3 u12 = v12 / R12d;                       // S1 -> S2
			const float3 w1 = D1 - S1;
			const float3 w2 = D2 - S2;
			const float R1D = LENGTH(w1);
			const float R2D = LENGTH(w2);
			if (R1D <= 0.f || R2D <= 0.f)
				continue;
			const float3 e1 = w1 / R1D;                          // S1 -> D1
			const float3 e2 = w2 / R2D;                          // S2 -> D2
			// Scattering cosines at S1 and S2 (the same for R11, R12 and R22). R12 needs both single-scatter energies above the cut, R11 needs
			// the double-scatter energy above the cut, which implies both (a cosine is at most 1): the pair is skipped before any table is read
			const float cS1 = -dot(e1, u12);
			const float cS2 = dot(u12, e2);
			if (cS1 < cCut || cS2 < cCut)
				continue;
			const bool do11 = (cS1 + cS2 >= sCut);
			// Detector solid angles, with the obliquity of the arriving ray
			const float omg1 = detA2 * FABS(dot(e1, nA)) / (R1D * R1D);
			const float omg2 = detA2 * FABS(dot(e2, nB)) / (R2D * R2D);
			const float muS1 = d_spMu[i1];
			const float muS2 = d_spMu[i2];
			const ULONG t1 = (ULONG)(i1 - c0) * (ULONG)nDet;     // chunk table row of S1
			const ULONG t2g = (ULONG)i2 * (ULONG)nDet;           // global table row of S2
			const float att1D1 = d_attTab[t1 + detA];            // S1 <-> D1, 511 keV
			const float emi1D1 = d_emisTab[t1 + detA];
			const float att2D2 = d_attG[t2g + detB];             // S2 <-> D2, 511 keV
			const float attP = d_pairAtt[pIdx];                  // S1 <-> S2, 511 keV
			const float emiP = d_pairEmis[pIdx];
			// R12 uses [int n_e][1/R^2][exp(-int mu)]
			const float f12 = emiP * EXP(-attP) / (R12d * R12d);

			// ---------------- R11 : emission on D1-S1, double scatter S1 -> S2 -> D2 -------------
			if (do11) {
				const float3 a1 = (S1 - D1) / R1D;                       // incoming at S1
				const float cth1 = dot(a1, u12);                         // scatter S1: -> S2
				const float cth2 = dot(u12, e2);                         // scatter S2: -> D2
				const float P1 = 1.f / (2.f - cth1);
				const float P12 = 1.f / (3.f - cth1 - cth2);
				const float E1 = 511.f * P1;
				const float E12 = 511.f * P12;
				const float ds1 = 0.5f * P1 * P1 * (P1 + 1.f / P1 - 1.f + cth1 * cth1);
				const float P2r = P12 / P1;                              // E12 / E1
				const float ds2 = 0.5f * P2r * P2r * (P2r + 1.f / P2r - 1.f + cth2 * cth2);
				const float rE1 = SSSKleinNishinaSigma(P1) * invSig0;
				const float rE12 = SSSKleinNishinaSigma(P12) * invSig0;
				const float effE12 = SSSEnergyEff(E12, E_LLD, E_UHD, Delta_E);
				const float geoPair = EXP(-rE1 * attP) / (R12d * R12d);
				// The second scatter's coefficient is n_e * dsigma/dOmega(E1) with the electron density n_e = mu511 / sigma511, which does not
				// depend on the photon energy: normalize by sigmaKN511 (invSig0), not by sigma_KN(E1) (that would lower R11 by sigma_KN(E1)/sigma_KN(511))
				acc += emi1D1 * EXP(-att1D1) * (omg1 / (2.f * M_PI_F)) * muS1
					* (ds1 * invSig0) * geoPair * muS2 * (ds2 * invSig0)
					* omg2 * EXP(-rE12 * att2D2) * eff511 * effE12;
				(void)E1;
			}
			// ---------------- R12 : emission on S1-S2, each photon scatters once -----------------
			{
				const float3 u21 = -u12;                                 // photon arriving at S1
				const float cth1 = dot(u21, e1);                         // scatter S1: -> D1
				const float cth2 = dot(u12, e2);                         // scatter S2: -> D2
				const float P1 = 1.f / (2.f - cth1);
				const float P2 = 1.f / (2.f - cth2);
				const float E1 = 511.f * P1;
				const float E2 = 511.f * P2;
				const float ds1 = 0.5f * P1 * P1 * (P1 + 1.f / P1 - 1.f + cth1 * cth1);
				const float ds2 = 0.5f * P2 * P2 * (P2 + 1.f / P2 - 1.f + cth2 * cth2);
				const float rE1 = SSSKleinNishinaSigma(P1) * invSig0;
				const float rE2 = SSSKleinNishinaSigma(P2) * invSig0;
				const float effE1 = SSSEnergyEff(E1, E_LLD, E_UHD, Delta_E);
				const float effE2 = SSSEnergyEff(E2, E_LLD, E_UHD, Delta_E);
				acc += (f12 / (2.f * M_PI_F)) * muS1 * (ds1 * invSig0) * omg1 * EXP(-rE1 * att1D1)
					* muS2 * (ds2 * invSig0) * omg2 * EXP(-rE2 * att2D2) * effE1 * effE2;
			}
		}
		// ---------------- Loop B: pairs whose second point S2 is in this chunk -> R22 ----------------
		for (ULONG l = 0; l < listCnt; l++) {
			const ULONG pIdx = (ULONG)d_pairListB[listOff + l];
			uint i1 = 0u, i2 = 0u;
			if (!SSSPairIndex(pIdx, nSP, mult, stride, &i1, &i2))
				continue;
			const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
			const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
			const float3 v12 = S2 - S1;
			const float R12d = LENGTH(v12);
			if (R12d <= 0.f || R12d < Rs)
				continue;
			const float3 u12 = v12 / R12d;                       // S1 -> S2
			const float3 w1 = D1 - S1;
			const float3 w2 = D2 - S2;
			const float R1D = LENGTH(w1);
			const float R2D = LENGTH(w2);
			if (R1D <= 0.f || R2D <= 0.f)
				continue;
			const float3 e1 = w1 / R1D;                          // S1 -> D1
			const float3 e2 = w2 / R2D;                          // S2 -> D2
			// R22 needs the double-scatter energy above the cut (see loop A). Skipped before any table is read
			if (-dot(e1, u12) + dot(u12, e2) < sCut)
				continue;
			const float omg1 = detA2 * FABS(dot(e1, nA)) / (R1D * R1D);
			const float omg2 = detA2 * FABS(dot(e2, nB)) / (R2D * R2D);
			const float muS1 = d_spMu[i1];
			const float muS2 = d_spMu[i2];
			const ULONG t1g = (ULONG)i1 * (ULONG)nDet;           // global table row of S1
			const ULONG t2 = (ULONG)(i2 - c0) * (ULONG)nDet;     // chunk table row of S2
			const float att1D1 = d_attG[t1g + detA];             // S1 <-> D1, 511 keV
			const float att2D2 = d_attTab[t2 + detB];            // S2 <-> D2, 511 keV
			const float emi2D2 = d_emisTab[t2 + detB];
			const float attP = d_pairAtt[pIdx];                  // S1 <-> S2, 511 keV
			// ---------------- R22 : emission on D2-S2, double scatter S2 -> S1 -> D1 -------------
			{
				const float3 a2 = (S2 - D2) / R2D;                       // incoming at S2
				const float3 u21 = -u12;                                 // S2 -> S1
				const float cth2 = dot(a2, u21);                         // scatter S2: -> S1
				const float cth1 = dot(u21, e1);                         // scatter S1: -> D1
				const float P2 = 1.f / (2.f - cth2);
				const float P12 = 1.f / (3.f - cth1 - cth2);
				const float E12 = 511.f * P12;
				const float ds2 = 0.5f * P2 * P2 * (P2 + 1.f / P2 - 1.f + cth2 * cth2);
				const float P1r = P12 / P2;
				const float ds1 = 0.5f * P1r * P1r * (P1r + 1.f / P1r - 1.f + cth1 * cth1);
				const float rE2 = SSSKleinNishinaSigma(P2) * invSig0;
				const float rE12 = SSSKleinNishinaSigma(P12) * invSig0;
				const float effE12 = SSSEnergyEff(E12, E_LLD, E_UHD, Delta_E);
				const float geoPair = EXP(-rE2 * attP) / (R12d * R12d);
				// Same electron-density normalization as R11 above: n_e = mu511 / sigma511, independent of the photon energy
				acc += emi2D2 * EXP(-att2D2) * (omg2 / (2.f * M_PI_F)) * muS2
					* (ds2 * invSig0) * geoPair * muS1 * (ds1 * invSig0)
					* omg1 * EXP(-rE12 * att1D1) * eff511 * effE12;
			}
		}
	}
	d_scatter[gid] += acc * pairVolume;
}


// ==================================== TIME OF FLIGHT ====================================
// TOF-aware single scatter, following Watson, "Extension of single scatter simulation to scatter
// correction of time-of-flight PET", IEEE TNS 54(5):1679-1686, 2007, 10.1109/NSSMIC.2005.1596846.
//
// For an annihilation at s the coincidence time difference is dt = (l_A - l_B)/c, where l_A and
// l_B are the ACTUAL path lengths the two photons travel. OMEGA expresses that as a signed
// position along the LOR, D = (l_A - l_B)/2, positive towards the second detector (see TOFDis in
// general_opencl_functions.h, D = L*t - L/2). For an emission at distance u from A on the A->S ray
// of a singly scattered event, l_A = u and l_B = (R_AS - u) + R_SB, so
//
//     D = u - P/2,       P = R_AS + R_SB  (the total scattered path length)
//
// and symmetrically D = P/2 - v for the B side. Because P exceeds the chord A-B, the scatter is
// mispositioned in TOF exactly as it is in reality - which is the whole point of TOF SSS.
//
// Rather than splitting the emission into TOF bins inside the combine step (which would need the
// emission profile and a Gaussian evaluation per LOR, per scatter point and per bin), the profile
// is tabulated ONCE per (scatter point, detector) as a function of u, at a profile step uStep, and
// PRE-CONVOLVED with the TOF bin response. The combine then only has to read that
// smoothed profile at the position implied by P, which is a single linear interpolation per TOF
// bin. This is what makes TOF SSS affordable.
// The per-pair profile of the double scatter (SSSPairSumsTOF, used for R12) is indexed by the distance w from S1 and, unlike the
// detector-referenced profiles, extends to NEGATIVE w: the emission on S1-S2 near S1 is smeared by the TOF bin response to w < 0 as well, and
// the combine queries those positions (w = C + Q/2 is negative for the TOF bins on the S1 side of the emission). The pair profile is therefore
// PADDED on the S1 side by SSSTOFHALFW samples (the half width of the convolution, i.e. the largest distance the response reaches), so
// that sample j sits at (j - SSSTOFHALFW + 0.5) * uStep and nothing is dropped. Without the padding every query with w < 0 returned zero and
// the tail of the TOF response of the emission next to S1 was lost. The detector-referenced profiles are not padded (uPad = 0).
// The profile step uStep is NOT the TOF bin width: the host sets uStep = min(bin width, sigmaTOF / 4). Sampling the profile at the bin width
// and interpolating linearly over-broadened the TOF scatter (+2.7 % RMS width at 200 ps bins, +10.7 % at 500 ps, for a CTR of 311 ps), because
// a profile that is coarse compared with the TOF resolution is smeared twice (once by the nearest-bin histogram, once by the interpolation).
// The bin-response half width stays half the TOF bin width (tofBinW), whatever uStep is.

// Response of one TOF bin, of half width h and resolution sigma, to an emission offset by dD.
DEVICE float SSSTOFBinResponse(const float dD, const float h, const float invSigma) {
	return SSSNormalCDF((dD + h) * invSigma) - SSSNormalCDF((dD - h) * invSigma);
}

// Walks the ray s -> d, returning the 511 keV attenuation line integral and tabulating the emission
// into `prof` at the step uStep (sample j sits at (j - uPad + 0.5) * uStep), already convolved with the response of a TOF bin of width tofBinW.
// uPad is the number of samples the profile is padded with on the side of u = 0: the single scatter passes 0, the pair profile of the
// double scatter (fromStart = true) passes SSSTOFHALFW so that the response tail at negative u is kept (see the TOF section header).
// `fromStart` selects
// what the profile is indexed by: the distance from `s` (true, used for the scatter-point pair of
// the double scatter) or the distance from `d` (false, the detector-referenced form the single
// scatter uses). `prof` is zeroed here, so the caller need not.
DEVICE float SSSEmisProfile(const CLGLOBAL float* CLRESTRICT d_atten, const CLGLOBAL float* CLRESTRICT d_emis,
	const float3 s, const float3 d, const float3 b, const float3 dd, const float3 bmax, const uint3 N,
	const uint nUbins, const uint uPad, const float uStep, const float tofBinW, const float sigmaTOF, const bool fromStart,
	CLGLOBAL float* CLRESTRICT prof) {
	for (uint j = 0u; j < nUbins; j++)
		prof[j] = 0.f;

	int tempi, tempj, tempk, ux, uy, uz;
	float txu, tyu, tzu, tc, tx0, ty0, tz0, tMax;
	uint Np;
	const float L = LENGTH(d - s);
	if (L <= 0.f)
		return 0.f;
	if (SSSSetupRay(s, d, b, dd, bmax, N, &tempi, &tempj, &tempk, &ux, &uy, &uz,
			&txu, &tyu, &tzu, &tx0, &ty0, &tz0, &tc, &Np, &tMax))
		return 0.f;
	// tc is where the INFINITE line enters the FOV box, which is negative when the start point is
	// already inside it - as a scatter point always is. compute_element clamps the first element to
	// t = 0, so the offset has to be clamped the same way, otherwise the whole emission profile is
	// shifted along the ray and the scatter lands in the wrong TOF bins.
	const float startFromS = FMAX(tc, 0.f) * L;
	float travelled = 0.f;
	float attSum = 0.f;
	LONG stepX, stepY, stepZ;
	LONG ind = SSSIndexSteps(tempi, tempj, tempk, ux, uy, uz, N, &stepX, &stepY, &stepZ);
	for (uint ii = 0u; ii < Np; ii++) {
		float local_ele = 0.f;
		bool pass = false;
		LONG indStep = stepX;
		if (tz0 < ty0 && tz0 < tx0) {
			local_ele = compute_element(&tz0, &tc, L, tzu, uz, &tempk, &pass);
			indStep = stepZ;
		}
		else if (ty0 < tx0) {
			local_ele = compute_element(&ty0, &tc, L, tyu, uy, &tempj, &pass);
			indStep = stepY;
		}
		else
			local_ele = compute_element(&tx0, &tc, L, txu, ux, &tempi, &pass);
		if (pass) {
			attSum += local_ele * d_atten[ind];
			// Distance of the middle of this element from the start point s, then turned into the
			// quantity the profile is indexed by
			const float midFromS = startFromS + travelled + 0.5f * local_ele;
			travelled += local_ele;
			const float u = fromStart ? midFromS : (L - midFromS);
			// Linear (cloud-in-cell) deposit between the two nearest profile samples, centered at (j - uPad + 0.5) * uStep. A nearest-bin
			// histogram put the whole element in one bin, a step-sized rounding error in u that broadened the TOF scatter once the bins
			// were coarse compared with sigma. CIC keeps the emission's first moment (position) and its total. Samples outside
			// nUbins drop out at the upper end (nUbinsEff covers the longest ray). With uPad >= 1 the lower neighbor of an element at
			// u >= 0 is always inside the profile (the padding replaces the old fold of the sample below sample 0 into sample 0).
			const float x = u / uStep - 0.5f + (float)uPad;
			const int j0 = (int)FLOOR(x);
			const float wj = x - (float)j0;
			const float val = local_ele * d_emis[ind];
			if (j0 >= 0 && j0 < (int)nUbins)
				prof[j0] += (1.f - wj) * val;
			if (j0 + 1 >= 0 && j0 + 1 < (int)nUbins)
				prof[j0 + 1] += wj * val;
		}
		ind += indStep;
		if ((uint)tempi >= N.x || (uint)tempj >= N.y || (uint)tempk >= N.z)
			break;
	}

	// Convolve the profile with the TOF bin response, in place via a small local window. The
	// response has to be followed out to 6 sigma plus half a bin (where OMEGA's TOF projector cuts its Gaussian). The host
	// sizes SSSTOFHALFW (the half width in profile samples, i.e. in uStep units) accordingly. The bin-response half width h is the TOF
	// bin half width, NOT uStep / 2: uStep only sets how finely the profile is sampled.
	const float h = 0.5f * tofBinW;
	const float invSigma = (sigmaTOF > 0.f) ? (1.f / sigmaTOF) : 1e6f;
	float acc[SSSTOFMAXU];
	const uint nU = (nUbins < (uint)SSSTOFMAXU) ? nUbins : (uint)SSSTOFMAXU;
	for (uint j = 0u; j < nU; j++)
		acc[j] = 0.f;
	for (uint k = 0u; k < nU; k++) {
		const float hk = prof[k];
		if (hk == 0.f)
			continue;
		const int lo = (int)k - SSSTOFHALFW, hi = (int)k + SSSTOFHALFW;
		for (int j = lo; j <= hi; j++) {
			if (j < 0 || j >= (int)nU)
				continue;
			acc[j] += hk * SSSTOFBinResponse(((float)j - (float)k) * uStep, h, invSigma);
		}
	}
	for (uint j = 0u; j < nU; j++)
		prof[j] = acc[j];

	return attSum;
}

// Ray sums for TOF: the attenuation is still a single number, but the emission is returned as a
// profile in u (distance from the DETECTOR), already convolved with the TOF bin response.
KERNEL2 void SSSRaySumsTOF(const CLGLOBAL float* CLRESTRICT d_atten, const CLGLOBAL float* CLRESTRICT d_emis,
	const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_T,
	const CLGLOBAL float* CLRESTRICT d_Zc,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint nSP, const uint nDet, const uint nZ,
	const uint nUbins, const float uStep, const float tofBinW, const float sigmaTOF,
	CLGLOBAL float* CLRESTRICT d_attTab, CLGLOBAL float* CLRESTRICT d_emisTOF) {
	const ULONG gid = GID0;
	if (gid >= (ULONG)nSP * (ULONG)nDet)
		return;
	const uint sp = (uint)(gid / (ULONG)nDet);
	const uint det = (uint)(gid - (ULONG)sp * (ULONG)nDet);
	const uint nT = nDet / nZ;
	const uint zi = det / nT;
	const uint t = det - zi * nT;
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const float3 S = CMFLOAT3(d_spDet[3u * sp], d_spDet[3u * sp + 1u], d_spDet[3u * sp + 2u]);
	const float3 D = CMFLOAT3(d_T[2u * t], d_T[2u * t + 1u], d_Zc[zi]);
	CLGLOBAL float* prof = d_emisTOF + gid * (ULONG)nUbins;
	d_attTab[gid] = SSSEmisProfile(d_atten, d_emis, S, D, b, dd, bmax, N, nUbins, 0u, uStep, tofBinW, sigmaTOF, false, prof);
}

// TOF counterpart of SSSPairSums: the attenuation between the two scatter points is still a single
// number, but the emission along S1 -> S2 is tabulated as a profile in the distance from S1, since
// the R12 contribution of the double scatter has its emission on that segment. The profile is padded on the S1 side by SSSTOFHALFW
// samples (sample j at (j - SSSTOFHALFW + 0.5) * uStep, see the TOF section header), and nUbins is the PADDED length.
KERNEL2 void SSSPairSumsTOF(const CLGLOBAL float* CLRESTRICT d_atten, const CLGLOBAL float* CLRESTRICT d_emis,
	const CLGLOBAL float* CLRESTRICT d_spDet,
	const float bx, const float by, const float bz,
	const float dx, const float dy, const float dz,
	const float bmaxx, const float bmaxy, const float bmaxz,
	const uint Nx, const uint Ny, const uint Nz,
	const uint nSP, const uint mult, const uint stride,
	const uint nUbins, const float uStep, const float tofBinW, const float sigmaTOF,
	CLGLOBAL float* CLRESTRICT d_pairAtt, CLGLOBAL float* CLRESTRICT d_pairEmisTOF) {
	const ULONG gid = GID0;
	if (gid >= (ULONG)nSP * (ULONG)mult)
		return;
	uint i1 = 0u, i2 = 0u;
	const bool ok = SSSPairIndex(gid, nSP, mult, stride, &i1, &i2);
	CLGLOBAL float* prof = d_pairEmisTOF + gid * (ULONG)nUbins;
	if (!ok) {
		d_pairAtt[gid] = 0.f;
		for (uint j = 0u; j < nUbins; j++)
			prof[j] = 0.f;
		return;
	}
	const float3 b = MFLOAT3(bx, by, bz);
	const float3 dd = MFLOAT3(dx, dy, dz);
	const float3 bmax = MFLOAT3(bmaxx, bmaxy, bmaxz);
	const uint3 N = MUINT3(Nx, Ny, Nz);
	const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
	const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
	d_pairAtt[gid] = SSSEmisProfile(d_atten, d_emis, S1, S2, b, dd, bmax, N, nUbins, (uint)SSSTOFHALFW, uStep, tofBinW, sigmaTOF, true, prof);
}

// TOF single scatter combine. One work item per sampled LOR. The output sinogram has the TOF bin as its slowest dimension, matching OMEGA's 
// [Ndist, Nang, NSinos, Nt, TOF] sinogram layout. With useNear != 0 (DSS on) the analytic near field of the double scatter is added per 
// scatter point (see the near field section): R11n and R22n share the single scatter's detector-referenced profiles (the TOF position uses 
// Ptot = RA + RB since R12 ~ 0, so coef11 and coef22 are simply added to prefA and prefB), R12n is a point emission at S with 
// D = (RA - RB) / 2 and gets the TOF bin response of that offset per bin (tofBinW, sigmaTOF). With useNear = 0 the buffers are never read 
// and the result is unchanged, useNear = 2 adds only the near field (prefA = prefB = 0 before coef11/coef22 are added). The row map 
// (nAngR, nPlaneR, d_angR, d_planeR) is described at SSSCombine.
KERNEL2 void SSSCombineTOF(const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_spMu,
	const CLGLOBAL float* CLRESTRICT d_spLamS,
	const CLGLOBAL float* CLRESTRICT d_attTab, const CLGLOBAL float* CLRESTRICT d_emisTOF,
	const CLGLOBAL float* CLRESTRICT d_nearTab,
	const CLGLOBAL float* CLRESTRICT d_T, const CLGLOBAL float* CLRESTRICT d_Zc,
	const CLGLOBAL uint* CLRESTRICT d_idxTA, const CLGLOBAL uint* CLRESTRICT d_idxTB,
	const CLGLOBAL uint* CLRESTRICT d_idxZA, const CLGLOBAL uint* CLRESTRICT d_idxZB,
	const CLGLOBAL uint* CLRESTRICT d_zPairStart, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const CLGLOBAL float* CLRESTRICT d_TOFCenter,
	const uint nRadial, const uint Nang, const uint NSinos, const uint nZ, const uint nDet,
	const uint nAngR, const uint nPlaneR, const CLGLOBAL uint* CLRESTRICT d_angR, const CLGLOBAL uint* CLRESTRICT d_planeR,
	const uint nSP, const uint nTOF, const uint nUbins, const float uStep,
	const float E_LLD, const float E_UHD, const float Delta_E, const float detDim, const float spVolume,
	const float sigmaKN511, const uint useNear, const float Rs, const float nearAmax, const float nearXmax,
	const float tofBinW, const float sigmaTOF, CLGLOBAL float* CLRESTRICT d_scatter) {
	const uint nT = nDet / nZ;
	const ULONG nRows = (ULONG)nRadial * (ULONG)nAngR * (ULONG)nPlaneR;
	const ULONG gid = GID0;
	if (gid >= nRows)
		return;
	// Row map: the dense row gid is (radial bin, angle index, plane index), d_angR/d_planeR give the sinogram angle and plane of the
	// angle/plane index (identity maps = every bin of the coarse sinogram, then sBin and plane are exactly gid % (nRadial*Nang) and
	// gid / (nRadial*Nang)). The output index is the dense row, not the sinogram bin.
	const uint rowRad = (uint)(gid % (ULONG)nRadial);
	const ULONG rowT = gid / (ULONG)nRadial;
	const uint sBin = rowRad + d_angR[(uint)(rowT % (ULONG)nAngR)] * nRadial;
	const uint plane = d_planeR[(uint)(rowT / (ULONG)nAngR)];
	const uint idxTA = d_idxTA[sBin];
	const uint idxTB = d_idxTB[sBin];
	const float Ax = d_T[2u * idxTA], Ay = d_T[2u * idxTA + 1u];
	const float Bx = d_T[2u * idxTB], By = d_T[2u * idxTB + 1u];
	const float rA = SQRT(Ax * Ax + Ay * Ay);
	const float rB = SQRT(Bx * Bx + By * By);
	const float3 nA = (rA > 0.f) ? CMFLOAT3(-Ax / rA, -Ay / rA, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float3 nB = (rB > 0.f) ? CMFLOAT3(-Bx / rB, -By / rB, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float eff511 = SSSEnergyEff(511.f, E_LLD, E_UHD, Delta_E);
	const uint pStart = d_zPairStart[plane];
	const uint pCount = d_zPairCount[plane];
	float acc[SSSTOFMAXBINS];
	const uint nT2 = (nTOF < (uint)SSSTOFMAXBINS) ? nTOF : (uint)SSSTOFMAXBINS;
	for (uint tt = 0u; tt < nT2; tt++)
		acc[tt] = 0.f;
	for (uint q = 0u; q < pCount; q++) {
		const uint idxZA = d_idxZA[pStart + q];
		const uint idxZB = d_idxZB[pStart + q];
		const float3 A = CMFLOAT3(Ax, Ay, d_Zc[idxZA]);
		const float3 B = CMFLOAT3(Bx, By, d_Zc[idxZB]);
		const uint detA = idxZA * nT + idxTA;
		const uint detB = idxZB * nT + idxTB;
		for (uint sp = 0u; sp < nSP; sp++) {
			const float3 S = CMFLOAT3(d_spDet[3u * sp], d_spDet[3u * sp + 1u], d_spDet[3u * sp + 2u]);
			const float muS = d_spMu[sp];
			const float3 uA = A - S;
			const float3 uB = B - S;
			const float RA = LENGTH(uA);
			const float RB = LENGTH(uB);
			if (RA <= 0.f || RB <= 0.f)
				continue;
			const float cosTheta = dot(-uB, uA) / (RA * RB);
			if (cosTheta <= -1.f)
				continue;
			const float P = 1.f / (2.f - cosTheta);
			const float Eprime = 511.f * P;
			const float dsdO = 0.5f * P * P * (P + 1.f / P - 1.f + cosTheta * cosTheta);
			const float muRatio = SSSKleinNishinaSigma(P) / sigmaKN511;
			const ULONG tabBase = (ULONG)sp * (ULONG)nDet;
			const float attA = d_attTab[tabBase + detA];
			const float attB = d_attTab[tabBase + detB];
			const float cosA = FABS(dot(uA / RA, nA));
			const float cosB = FABS(dot(uB / RB, nB));
			const float omegaA = detDim * detDim * cosA / (RA * RA);
			const float omegaB = detDim * detDim * cosB / (RB * RB);
			const float effE = SSSEnergyEff(Eprime, E_LLD, E_UHD, Delta_E);
			const float common = (omegaA * omegaB / (4.f * M_PI_F)) * muS * spVolume
				* (dsdO / sigmaKN511) * eff511 * effE;
			// With the near field on (useNear != 0) the point must not be dropped when common is zero: common contains the energy acceptance of
			// the single scatter (effE), which is exactly 0 in float32 for scattering angles above about 55 degrees, but the near-field
			// coefficients (coef11, coef22, coef12) do not depend on effE (SSSCombine, non-TOF, has no such exit either).
			if (common <= 0.f && useNear == 0u)
				continue;
			// Total scattered path length. The TOF position of the emission is measured against it
			const float Ptot = RA + RB;
			float prefA = common * EXP(-attA - muRatio * attB);
			float prefB = common * EXP(-attB - muRatio * attA);
			// Near field (DSS only): coef11/coef22 multiply the same detector-referenced emission profiles as prefA/prefB, coef12
			// is a point emission at S whose TOF offset is D = (RA - RB) / 2
			float coef12 = 0.f, Dpt = 0.f, invSigmaN = 1e6f;
			if (useNear != 0u) {
				float coef11 = 0.f, coef22 = 0.f;
				SSSNearCoefs(d_nearTab, cosTheta, attA, attB, omegaA, omegaB, muS, d_spLamS[sp], spVolume, Rs, eff511,
					1.f / nearAmax, 1.f / nearXmax, &coef11, &coef22, &coef12);
				if (useNear == 2u) {
					// near field only: drop the single scatter prefactors, keep coef11/coef22/coef12
					prefA = 0.f;
					prefB = 0.f;
				}
				prefA += coef11;
				prefB += coef22;
				Dpt = 0.5f * (RA - RB);
				if (sigmaTOF > 0.f)
					invSigmaN = 1.f / sigmaTOF;
			}
			const CLGLOBAL float* profA = d_emisTOF + (tabBase + detA) * (ULONG)nUbins;
			const CLGLOBAL float* profB = d_emisTOF + (tabBase + detB) * (ULONG)nUbins;
			for (uint tt = 0u; tt < nT2; tt++) {
				const float C = d_TOFCenter[tt];
				// A side: D = u - Ptot/2 = C  ->  u = C + Ptot/2
				const float fa = (C + 0.5f * Ptot) / uStep - 0.5f;
				// B side: D = Ptot/2 - v = C  ->  v = Ptot/2 - C
				const float fb = (0.5f * Ptot - C) / uStep - 0.5f;
				float ea = 0.f, eb = 0.f;
				const int ja = (int)FLOOR(fa);
				if (ja >= 0 && ja + 1 < (int)nUbins) {
					const float w = fa - (float)ja;
					ea = (1.f - w) * profA[ja] + w * profA[ja + 1];
				}
				const int jb = (int)FLOOR(fb);
				if (jb >= 0 && jb + 1 < (int)nUbins) {
					const float w = fb - (float)jb;
					eb = (1.f - w) * profB[jb] + w * profB[jb + 1];
				}
				acc[tt] += prefA * ea + prefB * eb;
				if (useNear != 0u)
					acc[tt] += coef12 * SSSTOFBinResponse(Dpt - C, 0.5f * tofBinW, invSigmaN);
			}
		}
	}
	for (uint tt = 0u; tt < nT2; tt++)
		d_scatter[(ULONG)tt * nRows + gid] += acc[tt];
}

// TOF expansion to the full sinogram. The tail mask is built from the attenuation and is therefore
// the same for every TOF bin, only the scatter estimate is expanded per bin.
KERNEL2 void SSSInterpolateTOF(const CLGLOBAL float* CLRESTRICT d_scatter,
	const CLGLOBAL float* CLRESTRICT d_attLOR,
	const uint nRadial, const uint Ndist, const uint Nang, const uint NSinos, const uint coarse,
	const float attThr, const int tailMargin, const uint nTOF,
	CLGLOBAL float* CLRESTRICT d_full, CLGLOBAL uchar* CLRESTRICT d_mask) {
	const ULONG nFull = (ULONG)Ndist * (ULONG)Nang * (ULONG)NSinos;
	const ULONG nCoarse = (ULONG)nRadial * (ULONG)Nang * (ULONG)NSinos;
	const ULONG gid = GID0;
	if (gid >= nFull)
		return;
	const uint r = (uint)(gid % (ULONG)Ndist);
	const uint a = (uint)((gid / (ULONG)Ndist) % (ULONG)Nang);
	const uint plane = (uint)(gid / ((ULONG)Ndist * (ULONG)Nang));
	const float fr = (nRadial > 1u && Ndist > 1u)
		? (float)r * (float)(nRadial - 1u) / (float)(Ndist - 1u) : 0.f;
	uint rc0 = (uint)fr;
	if (rc0 > nRadial - 1u)
		rc0 = nRadial - 1u;
	uint rc1 = rc0 + 1u;
	if (rc1 > nRadial - 1u)
		rc1 = nRadial - 1u;
	const float w = fr - (float)rc0;
	const ULONG cBase = (ULONG)a * (ULONG)nRadial + (ULONG)plane * (ULONG)nRadial * (ULONG)Nang;
	for (uint tt = 0u; tt < nTOF; tt++) {
		const ULONG tOff = (ULONG)tt * nCoarse;
		d_full[(ULONG)tt * nFull + gid] =
			(1.f - w) * d_scatter[tOff + cBase + rc0] + w * d_scatter[tOff + cBase + rc1];
	}
	const float attHere = (1.f - w) * d_attLOR[cBase + rc0] + w * d_attLOR[cBase + rc1];
	uchar tail = (attHere > attThr) ? 0u : 1u;
	for (int m = -tailMargin; m <= tailMargin && tail; m++) {
		const int rr = (int)r + m;
		if (rr < 0 || rr >= (int)Ndist)
			continue;
		const float attNb = SSSAttAt(d_attLOR, (uint)rr, a, nRadial, Ndist, Nang, plane, coarse);
		if (attNb > attThr)
			tail = 0u;
	}
	d_mask[gid] = tail;
}

// TOF double scatter. Each of the three contributions puts the emission on a different segment, so
// each carries its own total path length P and therefore its own TOF offset D = (l_A - l_B)/2:
//   R11 : emission at u from D1 on D1-S1, the partner photon going S1 -> S2 -> D2.
//         l_A = u, l_B = (R1D - u) + R12 + R2D  ->  D = u - P/2,  P = R1D + R12 + R2D.
//   R22 : emission at v from D2 on D2-S2, mirror image  ->  D = P/2 - v with the same P.
//   R12 : emission at w from S1 on S1-S2, each photon scattering once.
//         l_A = w + R1D, l_B = (R12 - w) + R2D  ->  D = w - Q/2,  Q = R12 + R2D - R1D.
// Q may be negative when D1 is the far detector, the interpolation guards handle that on their own.
// Every other factor - Klein-Nishina, solid angles, energy efficiencies - is independent of the TOF bin, so it is hoisted out of the bin loop
// and only the emission is read per bin. R11 and R22 reuse the single scatter's per-(point, detector) profiles of the chunk tables, only R12
// needs the per-pair profile of SSSPairSumsTOF (global pair table). As in SSSCombineDouble, loop A (pairs whose first point is in the chunk
// [c0, c1)) adds R11 and R12, loop B (the listed pairs whose second point is in the chunk) adds R22, and pairs closer than Rs are skipped
// (their near field is added analytically in SSSCombineTOF).
// The R11/R22 profiles have nUbins samples, the R12 pair profile is padded by SSSTOFHALFW samples on the S1 side (SSSPairSumsTOF) and has
// nUbinsP = nUbins + SSSTOFHALFW samples, so its sample j sits at w = (j - SSSTOFHALFW + 0.5) * uStep.
KERNEL2 void SSSCombineDoubleTOF(const CLGLOBAL float* CLRESTRICT d_spDet, const CLGLOBAL float* CLRESTRICT d_spMu,
	const CLGLOBAL float* CLRESTRICT d_attG,
	const CLGLOBAL float* CLRESTRICT d_attTab, const CLGLOBAL float* CLRESTRICT d_emisTOF,
	const CLGLOBAL float* CLRESTRICT d_pairAtt, const CLGLOBAL float* CLRESTRICT d_pairEmisTOF,
	const CLGLOBAL uint* CLRESTRICT d_pairListB,
	const CLGLOBAL float* CLRESTRICT d_T, const CLGLOBAL float* CLRESTRICT d_Zc,
	const CLGLOBAL uint* CLRESTRICT d_idxTA, const CLGLOBAL uint* CLRESTRICT d_idxTB,
	const CLGLOBAL uint* CLRESTRICT d_idxZA, const CLGLOBAL uint* CLRESTRICT d_idxZB,
	const CLGLOBAL uint* CLRESTRICT d_zPairStart, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const CLGLOBAL float* CLRESTRICT d_TOFCenter,
	const uint nRadial, const uint Nang, const uint NSinos, const uint nZ, const uint nDet,
	const uint nAngR, const uint nPlaneR, const CLGLOBAL uint* CLRESTRICT d_angR, const CLGLOBAL uint* CLRESTRICT d_planeR,
	const uint nSP, const uint mult, const uint stride, const uint c0, const uint c1,
	const ULONG listOff, const ULONG listCnt,
	const uint nTOF, const uint nUbins, const uint nUbinsP, const float uStep,
	const float E_LLD, const float E_UHD, const float Delta_E, const float detDim, const float pairVolume,
	const float sigmaKN511, const float Rs, CLGLOBAL float* CLRESTRICT d_scatter) {
	const uint nT = nDet / nZ;
	const ULONG nRows = (ULONG)nRadial * (ULONG)nAngR * (ULONG)nPlaneR;
	const ULONG gid = GID0;
	if (gid >= nRows)
		return;
	// Row map: the dense row gid is (radial bin, angle index, plane index), d_angR/d_planeR give the sinogram angle and plane of the
	// angle/plane index (identity maps = every bin of the coarse sinogram, then sBin and plane are exactly gid % (nRadial*Nang) and
	// gid / (nRadial*Nang)). The output index is the dense row, not the sinogram bin.
	const uint rowRad = (uint)(gid % (ULONG)nRadial);
	const ULONG rowT = gid / (ULONG)nRadial;
	const uint sBin = rowRad + d_angR[(uint)(rowT % (ULONG)nAngR)] * nRadial;
	const uint plane = d_planeR[(uint)(rowT / (ULONG)nAngR)];
	const uint idxTA = d_idxTA[sBin];
	const uint idxTB = d_idxTB[sBin];
	const float Ax = d_T[2u * idxTA], Ay = d_T[2u * idxTA + 1u];
	const float Bx = d_T[2u * idxTB], By = d_T[2u * idxTB + 1u];
	const float rA = SQRT(Ax * Ax + Ay * Ay);
	const float rB = SQRT(Bx * Bx + By * By);
	const float3 nA = (rA > 0.f) ? CMFLOAT3(-Ax / rA, -Ay / rA, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float3 nB = (rB > 0.f) ? CMFLOAT3(-Bx / rB, -By / rB, 0.f) : CMFLOAT3(0.f, 0.f, 0.f);
	const float eff511 = SSSEnergyEff(511.f, E_LLD, E_UHD, Delta_E);
	const float invSig0 = 1.f / sigmaKN511;
	const float detA2 = detDim * detDim;
	// Energy window cut (SSSEnergyCut): a single scatter of cosine c leaves 511 / (2 - c) keV, two scatters leave 511 / (3 - c1 - c2) keV.
	// Below the cut energy the acceptance is zero, so c < cCut (one scatter) or c1 + c2 < sCut (two scatters) contribute nothing.
	const float eCut = SSSEnergyCut(E_LLD, Delta_E);
	const float invPcut = (eCut > 0.f) ? (511.f / eCut) : 1e30f;
	const float cCut = 2.f - invPcut;
	const float sCut = 3.f - invPcut;
	const uint pStart = d_zPairStart[plane];
	const uint pCount = d_zPairCount[plane];
	float acc[SSSTOFMAXBINS];
	const uint nT2 = (nTOF < (uint)SSSTOFMAXBINS) ? nTOF : (uint)SSSTOFMAXBINS;
	for (uint tt = 0u; tt < nT2; tt++)
		acc[tt] = 0.f;
	for (uint q = 0u; q < pCount; q++) {
		const uint idxZA = d_idxZA[pStart + q];
		const uint idxZB = d_idxZB[pStart + q];
		const float3 D1 = CMFLOAT3(Ax, Ay, d_Zc[idxZA]);
		const float3 D2 = CMFLOAT3(Bx, By, d_Zc[idxZB]);
		const uint detA = idxZA * nT + idxTA;
		const uint detB = idxZB * nT + idxTB;
		// ---------------- Loop A: pairs whose first point S1 is in this chunk -> R11 and R12 ----------------
		for (ULONG pIdx = (ULONG)c0 * (ULONG)mult; pIdx < (ULONG)c1 * (ULONG)mult; pIdx++) {
			uint i1 = 0u, i2 = 0u;
			if (!SSSPairIndex(pIdx, nSP, mult, stride, &i1, &i2))
				continue;
			const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
			const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
			const float3 v12 = S2 - S1;
			const float R12d = LENGTH(v12);
			// Pairs closer than Rs are covered analytically by the near field of SSSCombineTOF, not sampled here
			if (R12d <= 0.f || R12d < Rs)
				continue;
			const float3 u12 = v12 / R12d;                       // S1 -> S2
			const float3 w1 = D1 - S1;
			const float3 w2 = D2 - S2;
			const float R1D = LENGTH(w1);
			const float R2D = LENGTH(w2);
			if (R1D <= 0.f || R2D <= 0.f)
				continue;
			const float3 e1 = w1 / R1D;                          // S1 -> D1
			const float3 e2 = w2 / R2D;                          // S2 -> D2
			// Scattering cosines at S1 and S2 (the same for R11, R12 and R22). R12 needs both single-scatter energies above the cut, R11 needs
			// the double-scatter energy above the cut, which implies both (a cosine is at most 1): the pair is skipped before any table is read
			const float cS1 = -dot(e1, u12);
			const float cS2 = dot(u12, e2);
			if (cS1 < cCut || cS2 < cCut)
				continue;
			const bool do11 = (cS1 + cS2 >= sCut);
			// Detector solid angles, with the obliquity of the arriving ray
			const float omg1 = detA2 * FABS(dot(e1, nA)) / (R1D * R1D);
			const float omg2 = detA2 * FABS(dot(e2, nB)) / (R2D * R2D);
			const float muS1 = d_spMu[i1];
			const float muS2 = d_spMu[i2];
			const ULONG t1 = (ULONG)(i1 - c0) * (ULONG)nDet;     // chunk table row of S1
			const ULONG t2g = (ULONG)i2 * (ULONG)nDet;           // global table row of S2
			const float att1D1 = d_attTab[t1 + detA];            // S1 <-> D1, 511 keV
			const float att2D2 = d_attG[t2g + detB];             // S2 <-> D2, 511 keV
			const float attP = d_pairAtt[pIdx];                  // S1 <-> S2, 511 keV
			const CLGLOBAL float* prof11 = d_emisTOF + (t1 + detA) * (ULONG)nUbins;
			const CLGLOBAL float* prof12 = d_pairEmisTOF + pIdx * (ULONG)nUbinsP;   // padded pair profile, nUbinsP samples
			const float Ptot = R1D + R12d + R2D;     // R11 and R22 share the same total path
			const float Qtot = R12d + R2D - R1D;     // R12 measures its offset from S1
			// R12 uses [int n_e][1/R^2][exp(-int mu)]. With TOF the emission integral is replaced per bin, so
			// only the geometric half is hoisted here.
			const float g12 = EXP(-attP) / (R12d * R12d);

			float pref11 = 0.f, pref12 = 0.f;
			// ---------------- R11 : emission on D1-S1, double scatter S1 -> S2 -> D2 -------------
			if (do11) {
				const float3 a1 = (S1 - D1) / R1D;                       // incoming at S1
				const float cth1 = dot(a1, u12);                         // scatter S1: -> S2
				const float cth2 = dot(u12, e2);                         // scatter S2: -> D2
				const float P1 = 1.f / (2.f - cth1);
				const float P12 = 1.f / (3.f - cth1 - cth2);
				const float E1 = 511.f * P1;
				const float E12 = 511.f * P12;
				const float ds1 = 0.5f * P1 * P1 * (P1 + 1.f / P1 - 1.f + cth1 * cth1);
				const float P2r = P12 / P1;                              // E12 / E1
				const float ds2 = 0.5f * P2r * P2r * (P2r + 1.f / P2r - 1.f + cth2 * cth2);
				const float rE1 = SSSKleinNishinaSigma(P1) * invSig0;
				const float rE12 = SSSKleinNishinaSigma(P12) * invSig0;
				const float effE12 = SSSEnergyEff(E12, E_LLD, E_UHD, Delta_E);
				const float geoPair = EXP(-rE1 * attP) / (R12d * R12d);
				// The second scatter's coefficient is n_e * dsigma/dOmega(E1) with the electron density n_e = mu511 / sigma511, which does not
				// depend on the photon energy: normalize by sigmaKN511 (invSig0), not by sigma_KN(E1) (that would lower R11 by sigma_KN(E1)/sigma_KN(511))
				pref11 = EXP(-att1D1) * (omg1 / (2.f * M_PI_F)) * muS1
					* (ds1 * invSig0) * geoPair * muS2 * (ds2 * invSig0)
					* omg2 * EXP(-rE12 * att2D2) * eff511 * effE12;
				(void)E1;
			}
			// ---------------- R12 : emission on S1-S2, each photon scatters once -----------------
			{
				const float3 u21 = -u12;                                 // photon arriving at S1
				const float cth1 = dot(u21, e1);                         // scatter S1: -> D1
				const float cth2 = dot(u12, e2);                         // scatter S2: -> D2
				const float P1 = 1.f / (2.f - cth1);
				const float P2 = 1.f / (2.f - cth2);
				const float E1 = 511.f * P1;
				const float E2 = 511.f * P2;
				const float ds1 = 0.5f * P1 * P1 * (P1 + 1.f / P1 - 1.f + cth1 * cth1);
				const float ds2 = 0.5f * P2 * P2 * (P2 + 1.f / P2 - 1.f + cth2 * cth2);
				const float rE1 = SSSKleinNishinaSigma(P1) * invSig0;
				const float rE2 = SSSKleinNishinaSigma(P2) * invSig0;
				const float effE1 = SSSEnergyEff(E1, E_LLD, E_UHD, Delta_E);
				const float effE2 = SSSEnergyEff(E2, E_LLD, E_UHD, Delta_E);
				pref12 = (g12 / (2.f * M_PI_F)) * muS1 * (ds1 * invSig0) * omg1 * EXP(-rE1 * att1D1)
					* muS2 * (ds2 * invSig0) * omg2 * EXP(-rE2 * att2D2) * effE1 * effE2;
			}
			// Only the emission depends on the TOF bin: one interpolation per contribution per bin.
			for (uint tt = 0u; tt < nT2; tt++) {
				const float C = d_TOFCenter[tt];
				const float fa = (C + 0.5f * Ptot) / uStep - 0.5f;       // R11: u = C + P/2
				const float fw = (C + 0.5f * Qtot) / uStep - 0.5f + (float)SSSTOFHALFW;   // R12: w = C + Q/2, the pair profile is padded by SSSTOFHALFW samples
				float ea = 0.f, ew = 0.f;
				const int ja = (int)FLOOR(fa);
				if (ja >= 0 && ja + 1 < (int)nUbins) {
					const float w = fa - (float)ja;
					ea = (1.f - w) * prof11[ja] + w * prof11[ja + 1];
				}
				const int jw = (int)FLOOR(fw);
				if (jw >= 0 && jw + 1 < (int)nUbinsP) {
					const float w = fw - (float)jw;
					ew = (1.f - w) * prof12[jw] + w * prof12[jw + 1];
				}
				acc[tt] += pref11 * ea + pref12 * ew;
			}
		}
		// ---------------- Loop B: pairs whose second point S2 is in this chunk -> R22 ----------------
		for (ULONG l = 0; l < listCnt; l++) {
			const ULONG pIdx = (ULONG)d_pairListB[listOff + l];
			uint i1 = 0u, i2 = 0u;
			if (!SSSPairIndex(pIdx, nSP, mult, stride, &i1, &i2))
				continue;
			const float3 S1 = CMFLOAT3(d_spDet[3u * i1], d_spDet[3u * i1 + 1u], d_spDet[3u * i1 + 2u]);
			const float3 S2 = CMFLOAT3(d_spDet[3u * i2], d_spDet[3u * i2 + 1u], d_spDet[3u * i2 + 2u]);
			const float3 v12 = S2 - S1;
			const float R12d = LENGTH(v12);
			if (R12d <= 0.f || R12d < Rs)
				continue;
			const float3 u12 = v12 / R12d;                       // S1 -> S2
			const float3 w1 = D1 - S1;
			const float3 w2 = D2 - S2;
			const float R1D = LENGTH(w1);
			const float R2D = LENGTH(w2);
			if (R1D <= 0.f || R2D <= 0.f)
				continue;
			const float3 e1 = w1 / R1D;                          // S1 -> D1
			const float3 e2 = w2 / R2D;                          // S2 -> D2
			// R22 needs the double-scatter energy above the cut (see loop A), skipped before any table is read
			if (-dot(e1, u12) + dot(u12, e2) < sCut)
				continue;
			const float omg1 = detA2 * FABS(dot(e1, nA)) / (R1D * R1D);
			const float omg2 = detA2 * FABS(dot(e2, nB)) / (R2D * R2D);
			const float muS1 = d_spMu[i1];
			const float muS2 = d_spMu[i2];
			const ULONG t1g = (ULONG)i1 * (ULONG)nDet;           // global table row of S1
			const ULONG t2 = (ULONG)(i2 - c0) * (ULONG)nDet;     // chunk table row of S2
			const float att1D1 = d_attG[t1g + detA];             // S1 <-> D1, 511 keV
			const float att2D2 = d_attTab[t2 + detB];            // S2 <-> D2, 511 keV
			const float attP = d_pairAtt[pIdx];                  // S1 <-> S2, 511 keV
			const CLGLOBAL float* prof22 = d_emisTOF + (t2 + detB) * (ULONG)nUbins;
			const float Ptot = R1D + R12d + R2D;     // R11 and R22 share the same total path
			float pref22 = 0.f;
			// ---------------- R22 : emission on D2-S2, double scatter S2 -> S1 -> D1 -------------
			{
				const float3 a2 = (S2 - D2) / R2D;                       // incoming at S2
				const float3 u21 = -u12;                                 // S2 -> S1
				const float cth2 = dot(a2, u21);                         // scatter S2: -> S1
				const float cth1 = dot(u21, e1);                         // scatter S1: -> D1
				const float P2 = 1.f / (2.f - cth2);
				const float P12 = 1.f / (3.f - cth1 - cth2);
				const float E12 = 511.f * P12;
				const float ds2 = 0.5f * P2 * P2 * (P2 + 1.f / P2 - 1.f + cth2 * cth2);
				const float P1r = P12 / P2;
				const float ds1 = 0.5f * P1r * P1r * (P1r + 1.f / P1r - 1.f + cth1 * cth1);
				const float rE2 = SSSKleinNishinaSigma(P2) * invSig0;
				const float rE12 = SSSKleinNishinaSigma(P12) * invSig0;
				const float effE12 = SSSEnergyEff(E12, E_LLD, E_UHD, Delta_E);
				const float geoPair = EXP(-rE2 * attP) / (R12d * R12d);
				// Same electron-density normalization as R11 above: n_e = mu511 / sigma511, independent of the photon energy
				pref22 = EXP(-att2D2) * (omg2 / (2.f * M_PI_F)) * muS2
					* (ds2 * invSig0) * geoPair * muS1 * (ds1 * invSig0)
					* omg1 * EXP(-rE12 * att1D1) * eff511 * effE12;
			}
			for (uint tt = 0u; tt < nT2; tt++) {
				const float C = d_TOFCenter[tt];
				const float fb = (0.5f * Ptot - C) / uStep - 0.5f;       // R22: v = P/2 - C
				float eb = 0.f;
				const int jb = (int)FLOOR(fb);
				if (jb >= 0 && jb + 1 < (int)nUbins) {
					const float w = fb - (float)jb;
					eb = (1.f - w) * prof22[jb] + w * prof22[jb + 1];
				}
				acc[tt] += pref22 * eb;
			}
		}
	}
	for (uint tt = 0u; tt < nT2; tt++)
		d_scatter[(ULONG)tt * nRows + gid] += acc[tt] * pairVolume;
}

// ============================ DSS ON A THINNED ROW SET: EXPANSION ============================
// The double scatter (sampled pairs + analytic near field) is smooth in the sinogram angle and across the planes of a segment, but sharp in the
// radial direction, and it costs (valid pairs) x (rows). The host therefore evaluates it on a thinned row set: every dssAngleStep-th angle (plus
// the last) and, inside every segment (a block of consecutive planes), every dssPlaneStep-th plane (plus the block's last plane), all radial
// bins. The thinned result d_dss (nRows = nRadial * nAngR * nPlaneR rows, row = r + nRadial * (ia + nAngR * ip), TOF stride nRows) is expanded
// here to every coarse row (r, ang, plane) and ADDED to d_scatter (the full coarse single scatter, TOF stride nRadial * Nang * NSinos).
// The host precomputes, per sinogram angle, the two bracketing angle indices ia0 <= ia1 and the weight of the upper one, and, per plane, the two
// bracketing plane-list indices ip0 <= ip1 (the SAME segment) and weight. An exact hit has ia0 == ia1 (ip0 == ip1) and no interpolation.
// Interpolation in the plane direction is done on per-ring-pair values, because with span > 1 a plane is the sum of d_zPairCount[plane] ring
// pairs: v = (1 - w) D[p0] / count[p0] + w D[p1] / count[p1], times count[plane]. The angle direction is plain linear, the result is bilinear.
DEVICE float SSSDSSPlane(const CLGLOBAL float* CLRESTRICT d_dss, const ULONG rowA, const ULONG strideP, const uint ip0, const uint ip1,
	const float wP, const float invC0, const float invC1, const float cPlane) {
	if (ip0 == ip1)
		return d_dss[rowA + strideP * (ULONG)ip0];
	return ((1.f - wP) * d_dss[rowA + strideP * (ULONG)ip0] * invC0 + wP * d_dss[rowA + strideP * (ULONG)ip1] * invC1) * cPlane;
}

// One work item per coarse row (r, ang, plane); loops over the TOF bins (nTOF = 1 without TOF).
KERNEL2 void SSSExpandDSS(const CLGLOBAL float* CLRESTRICT d_dss,
	const CLGLOBAL uint* CLRESTRICT d_ia0, const CLGLOBAL uint* CLRESTRICT d_ia1, const CLGLOBAL float* CLRESTRICT d_wA,
	const CLGLOBAL uint* CLRESTRICT d_ip0, const CLGLOBAL uint* CLRESTRICT d_ip1, const CLGLOBAL float* CLRESTRICT d_wP,
	const CLGLOBAL uint* CLRESTRICT d_planeR, const CLGLOBAL uint* CLRESTRICT d_zPairCount,
	const uint nRadial, const uint Nang, const uint NSinos, const uint nAngR, const uint nPlaneR, const uint nTOF,
	CLGLOBAL float* CLRESTRICT d_scatter) {
	const ULONG nCoarse = (ULONG)nRadial * (ULONG)Nang * (ULONG)NSinos;
	const ULONG nRows = (ULONG)nRadial * (ULONG)nAngR * (ULONG)nPlaneR;
	const ULONG gid = GID0;
	if (gid >= nCoarse)
		return;
	const uint r = (uint)(gid % (ULONG)nRadial);
	const uint ang = (uint)((gid / (ULONG)nRadial) % (ULONG)Nang);
	const uint plane = (uint)(gid / ((ULONG)nRadial * (ULONG)Nang));
	const uint ia0 = d_ia0[ang];
	const uint ia1 = d_ia1[ang];
	const float wA = d_wA[ang];
	const uint ip0 = d_ip0[plane];
	const uint ip1 = d_ip1[plane];
	const float wP = d_wP[plane];
	const uint cnt0 = d_zPairCount[d_planeR[ip0]];
	const uint cnt1 = d_zPairCount[d_planeR[ip1]];
	const float invC0 = 1.f / (float)((cnt0 > 0u) ? cnt0 : 1u);
	const float invC1 = 1.f / (float)((cnt1 > 0u) ? cnt1 : 1u);
	const uint cntP = d_zPairCount[plane];
	const float cPlane = (float)((cntP > 0u) ? cntP : 1u);
	const ULONG strideP = (ULONG)nRadial * (ULONG)nAngR;
	for (uint tt = 0u; tt < nTOF; tt++) {
		const ULONG tOff = (ULONG)tt * nRows + (ULONG)r;
		float v = SSSDSSPlane(d_dss, tOff + (ULONG)nRadial * (ULONG)ia0, strideP, ip0, ip1, wP, invC0, invC1, cPlane);
		if (ia1 != ia0)
			v = (1.f - wA) * v + wA * SSSDSSPlane(d_dss, tOff + (ULONG)nRadial * (ULONG)ia1, strideP, ip0, ip1, wP, invC0, invC1, cPlane);
		d_scatter[(ULONG)tt * nCoarse + gid] += v;
	}
}

#endif // SSS
