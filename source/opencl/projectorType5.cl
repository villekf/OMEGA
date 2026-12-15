
/******************************************************************************
 * Matrix free projectors for forward and backward projections. This is the
 * branchless distance-driven projector. Based on:
 * https://doi.org/10.1109/TCI.2017.2675705
 *
 * Used by implementations 2, 3 and 5.
 *
 * The forward and backward projections are separate kernels.
 *
 *
 * INPUTS:
 * d_nRows = the number of detector elements (rows),
 * d_nCols = the number of detector elements (columns),
 * d_dPitch = Either a vector of float2 or two floats if PYTHON is defined, the
 * detector size/pitch in both "row" and "column" directions maskFP = 2D/3D
 * Forward projection mask, i.e. LORs/measurements with 0 will be skipped d_N =
 * image size in x/y/z- dimension, float3 or three floats (if PYTHON is defined),
 * d_b = distance from the pixel space to origin (z/x/y-dimension), float3 or
 * three floats (if PYTHON is defined), d_Size = precomputed scaling value,
 * float2 or two floats (if PYTHON is defined), see
 * computeProjectorScalingValues.m d_d = distance between adjecent voxels in
 * z/x/y-dimension, float3 or three floats (if PYTHON is defined), d_scale =
 * precomputed scaling value, float3 or three floats (if PYTHON is defined), see
 * computeProjectorScalingValues.m d_xy/z = detector x/y/z-coordinates, d_uv =
 * Direction coordinates for the detector panel, d_IImageY = Integral image of
 * the image volume for XZ-plane, d_IImageX = Integral image of the image volume
 * for YZ-plane, d_forw = forward projection, d_meanV = mean values for each
 * integral image slice, first for d_IImageY d_nProjections = Number of
 * projections/sinograms,
 *
 * OUTPUTS:
 * d_forw = forward projection,
 *
 * Copyright (C) 2022-2026 Ville-Veikko Wettenhovi
 *
 * This program is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * This program is distributed in the hope that it wiL be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along with
 * this program. If not, see <https://www.gnu.org/licenses/>.
 ******************************************************************************/
#ifdef OPENCL
CONSTANT sampler_t sampler2 =
    CLK_NORMALIZED_COORDS_TRUE | CLK_FILTER_LINEAR | CLK_ADDRESS_CLAMP_TO_EDGE;
#endif

// The integral images can be held in 2D layered textures (CUDA/HIP cudaArrayLayered, OpenCL image2d_array_t) instead of 3D textures.
// The third coordinate of every fetch is the centre of one slice, so the slice index is used directly as the layer index (no interpolation
// between slices). LAYEREDFP5: d_IImageY (layer = y slice) and d_IImageX (layer = x slice). LAYEREDBP5: d_IImage (layer = projection).
#if (defined(LAYEREDFP5) || defined(LAYEREDBP5)) && defined(METAL)
#error LAYEREDFP5 and LAYEREDBP5 do not support METAL
#endif
#if defined(LAYEREDBP5) && defined(HELICAL)
#error LAYEREDBP5 does not support HELICAL
#endif
#if defined(CUDA) || defined(HIP)
#ifdef LAYEREDFP5
#define FP5IMG IMAGE3D
#define FP5FETCH(img, a, b, dl, l) tex2DLayered<float>(img, a, b, CINT(l))
#else
#define FP5IMG IMAGE3D
#define FP5FETCH(img, a, b, dl, l) tex3D<float>(img, a, b, dl)
#endif
#ifdef LAYEREDBP5
#define BP5IMG IMAGE3D
#define BP5FETCH(img, c, l) tex2DLayered<float>(img, (c).x, (c).y, CINT(l))
#else
#define BP5IMG IMAGE3D
#define BP5FETCH(img, c, l) tex3D<float>(img, (c).x, (c).y, (c).z)
#endif
#elif defined(OPENCL)
#ifdef LAYEREDFP5
#define FP5IMG __read_only image2d_array_t
#define FP5FETCH(img, a, b, dl, l) read_imagef(img, sampler2, (float4)(a, b, CFLOAT(l), 0.f)).w
#else
#define FP5IMG IMAGE3D
#define FP5FETCH(img, a, b, dl, l) read_imagef(img, sampler2, (float4)(a, b, dl, 0.f)).w
#endif
#ifdef LAYEREDBP5
#define BP5IMG __read_only image2d_array_t
#define BP5FETCH(img, c, l) read_imagef(img, sampler2, (float4)((c).x, (c).y, CFLOAT(l), 0.f)).w
#else
#define BP5IMG IMAGE3D
#define BP5FETCH(img, c, l) read_imagef(img, sampler2, (float4)(c, 0.f)).w
#endif
#else
#define FP5IMG IMAGE3D
#define BP5IMG IMAGE3D
#endif

// Forward projection for the branchless distance-driven ray tracer
#ifdef FP
#ifdef SLABFP5
// True if the footprints of all the voxels of the thread miss the z-slab [zMin, zMax], in the coordinates of zUD (before the scaling).
// vA and vB are the positions of the first and last voxel centers along the slice. The footprints of the next zExt columns of the thread
// continue upwards or downwards by one footprint height per column
DEVICE bool slabRayOutside(const float vA, const float vB, const float2 Z, const float apuZ, const float zExt, const float zMin, const float zMax) {
  const float2 zA = vA * Z - apuZ;
  const float2 zB = vB * Z - apuZ;
  const float loA = FMIN(zA.x, zA.y);
  const float hiA = FMAX(zA.x, zA.y);
  const float loB = FMIN(zB.x, zB.y);
  const float hiB = FMAX(zB.x, zB.y);
  return FMAX(hiA + zExt * (hiA - loA), hiB + zExt * (hiB - loB)) <= zMin || FMIN(loA - zExt * (hiA - loA), loB - zExt * (hiB - loB)) >= zMax;
}

// True if the footprint zUD and those of the next zExt columns of the thread (upwards if stepUp, downwards otherwise) miss the z-slab [zMin, zMax]
DEVICE bool slabColumnOutside(const float2 zUD, const bool stepUp, const float zExt, const float zMin, const float zMax) {
  return (stepUp ? zUD.y + zExt * (zUD.y - zUD.x) : zUD.y) <= zMin || (stepUp ? zUD.x : zUD.x - zExt * (zUD.y - zUD.x)) >= zMax;
}
#endif
#ifdef OPENCL
__kernel
    __attribute__((vec_type_hint(float)))
    __attribute__((reqd_work_group_size(LOCAL_SIZE, LOCAL_SIZE2, 1)))
#else
KERNEL
#endif
void projectorType5Forward(
#if defined(METAL)
    SCALAR_PARAMS(scalarParams) BUF0
#else
    const uint d_nRows, const uint d_nCols
#ifdef PYTHON
    , const float d_dPitchX, const float d_dPitchY
#else
    , const float2 d_dPitch
#endif
#ifdef HELICAL
    , const float r
#endif
#ifdef PYTHON
    , const uint d_Nx, const uint d_Ny, const uint d_Nz
    , const float bx, const float by, const float bz
    , const float d_SizeX, const float d_SizeY
    , const float d_dx, const float d_dy, const float d_dz
    , const float d_scalex, const float d_scaley, const float d_scalez
#else
    , const uint3 d_N
    , const float3 b
    , const float2 d_Size
    , const float3 d_d
    , const float3 d_scale
#endif
#endif
#if defined(USEGLOBAL)
    , const CLGLOBAL float *CLRESTRICT d_xyz BUF1
    , const CLGLOBAL float *CLRESTRICT d_uv BUF2
#else
    , CONSTANT float *d_xyz BUF1
    , CONSTANT float *d_uv BUF2
#endif
    , FP5IMG d_IImageY TEX3
    , FP5IMG d_IImageX TEX4
    , CLGLOBAL float *d_forw BUF5
#ifdef MEANDISTANCEFP
    , CONSTANT float *d_meanV BUF6
#endif
#ifdef MASKFP
#ifdef MASKFP3D
    , IMAGE3D maskFP TEX7
#else
    , IMAGE2D maskFP TEX7 
#endif
#endif
#ifdef NORM
    , const CLGLOBAL float *CLRESTRICT d_norm BUF8
#endif
#if !defined(METAL)
    , const LONG d_nProjections
#else
    , uint3 temp_i [[thread_position_in_grid]] // global id
#endif
) {
#if defined(METAL)
    UNPACK_SCALAR_PARAMS_5_FP(scalarParams);
    int GID0 = temp_i.x;
    int GID1 = temp_i.y;
    int GID2 = temp_i.z;
#endif
  const int3 i = MINT3(GID0, GID1 * NVOXELSFP, GID2);

  if (i.x >= d_nRows || i.y >= d_nCols || i.z >= d_nProjections)
    return;
  size_t idx = GID0 + GID1 * NVOXELSFP * d_nRows + GID2 * d_nCols * d_nRows;

  // Number of valid columns for this thread
  const int maxZZ = MIN(NVOXELSFP, CINT(d_nCols) - i.y);
#ifdef MASKFP
  // The mask is read for every pixel of the column group of this thread. The thread is skipped only if all of them are masked
  bool maskOn[NVOXELSFP];
  bool anyMaskOn = false;
  for (int zz = 0; zz < maxZZ; zz++) {
#if defined(METAL)
#ifdef MASKFP3D
    const int maskVal = static_cast<int>(metal::round(maskFP.read(uint3(i.x, i.y + zz, i.z)).r));
#else
    const int maskVal = static_cast<int>(metal::round(maskFP.read(uint2(i.x, i.y + zz)).r));
#endif
#elif defined(CUDA) || defined(HIP)
#ifdef MASKFP3D
    const int maskVal = tex3D<unsigned char>(maskFP, i.x, i.y + zz, i.z);
#else
    const int maskVal = tex2D<unsigned char>(maskFP, i.x, i.y + zz);
#endif
#else
#ifdef MASKFP3D
    const int maskVal =
        read_imageui(maskFP, sampler_MASK, (int4)(i.x, i.y + zz, i.z, 0)).w;
#else
    const int maskVal = read_imageui(maskFP, sampler_MASK, (int2)(i.x, i.y + zz)).w;
#endif
#endif
    maskOn[zz] = maskVal != 0;
    anyMaskOn = anyMaskOn || maskOn[zz];
  }
  if (!anyMaskOn)
    return;
#endif
#ifdef PYTHON
  const uint3 d_N = make_uint3(d_Nx, d_Ny, d_Nz);
  const float2 d_dPitch = make_float2(d_dPitchX, d_dPitchY);
  const float3 d_d = make_float3(d_dx, d_dy, d_dz);
  const float3 b = make_float3(bx, by, bz);
  const float3 d_scale = make_float3(d_scalex, d_scaley, d_scalez);
  const float2 d_Size = make_float2(d_SizeX, d_SizeY);
#endif
  float3 s, d, dL, dR, dU, dD;
  float temp[NVOXELSFP];
  for (int zz = 0; zz < NVOXELSFP; zz++)
    temp[zz] = 0.f;
#ifdef CT
  // Get source and detector coordinates
  getDetectorCoordinatesCT(d_xyz,
#ifdef HELICAL
                           r,
#endif
                           d_uv, &s, &d, i, d_nRows, d_nCols, d_dPitch,
                           &dL, &dR, &dU, &dD);
  // Weight values, the division by the ray direction component is done per pixel when the results are written
  const float kerroin = d_d.x * d_d.y * d_d.z;
  const float apuZ = (b.z - s.z - d_d.z / 2.f);
  if (FABS(s.x) <= FABS(s.y)) {
    // Coordinates of the corners
    const float2 X =
        MFLOAT2((dL.x - s.x) / (dL.y - s.y), (dR.x - s.x) / (dR.y - s.y));
    const float2 Z =
        MFLOAT2((dU.z - s.z) / (dU.y - s.y), (dD.z - s.z) / (dD.y - s.y));
    const float apuX = (b.x - s.x - d_d.x / 2.f);
    const float apuV = b.y - s.y;
#ifdef MEANDISTANCEFP
#if defined(OPENCL)
    const float texWidthX = CFLOAT(get_image_width(d_IImageY));
    const float texWidthZ = CFLOAT(get_image_height(d_IImageY));
#else
    const float texWidthX = CFLOAT(d_N.x + 1);
    const float texWidthZ = CFLOAT(d_N.z + 1);
#endif
#endif
#ifdef SLABFP5
    // The image is a z-slab: the footprints are in the slab if and only if their z-extent overlaps [zValidMin, zValidMax]. Outside of it
    // the integral image differences are zero, so the ray or the slice is skipped
    const float zValidMin = d_d.z * 0.5f;
    const float zValidMax = (CFLOAT(d_N.z) + 0.5f) * d_d.z;
    const float zExt = CFLOAT(maxZZ - 1);
    if (slabRayOutside(d_d.y * 0.5f + apuV, d_d.y * (CFLOAT(d_N.y) - 0.5f) + apuV, Z, apuZ, zExt, zValidMin, zValidMax))
      return;
#endif
    for (uint jj = 0; jj < d_N.y; jj++) {
      // Compute the slice position directly: a running sum accumulates rounding error over the slices
      // and moves the texture coordinate off the texel centre
      const float dyDiv2 = CFLOAT(jj) * d_d.y + d_d.y / 2.f;
      const float v = dyDiv2 + apuV;
#ifndef LAYEREDFP5
      const float dy = dyDiv2 * d_Size.y;
#endif
      // Shift the origin to the corner of the slice
      const float2 xLR0 = v * X - apuX;
      const float2 zUD0 = v * Z - apuZ;
      float2 xLR = MFLOAT2(FMIN(xLR0.x, xLR0.y), FMAX(xLR0.x, xLR0.y));
      // zUD0.x is the footprint edge of the +column-vector side of the pixel. The next column lies on that side, so the
      // footprint of the next column continues upwards from the high edge when that edge is the higher one and downwards
      // from the low edge otherwise
      const bool stepUp = zUD0.x > zUD0.y;
      float2 zUD = MFLOAT2(FMIN(zUD0.x, zUD0.y), FMAX(zUD0.x, zUD0.y));
#ifdef SLABFP5
      // The footprints of the next columns continue upwards (stepUp) or downwards from this one
      if (slabColumnOutside(zUD, stepUp, zExt, zValidMin, zValidMax))
        continue;
#endif
      const float area = FABS((xLR.x - xLR.y) * (zUD.x - zUD.y));
      const float invArea = FLOAT_ONE / area;
      // Scale between 0 and 1
      xLR *= d_scale.x;
      zUD *= d_scale.z;
#if defined(CUDA) || defined(HIP)
      float A = FP5FETCH(d_IImageY, xLR.y, zUD.x, dy, jj);
      float B = FP5FETCH(d_IImageY, xLR.x, zUD.y, dy, jj);
      float C = FP5FETCH(d_IImageY, xLR.y, zUD.y, dy, jj);
      float D = FP5FETCH(d_IImageY, xLR.x, zUD.x, dy, jj);
#elif defined(OPENCL)
      float A =
          FP5FETCH(d_IImageY, xLR.y, zUD.x, dy, jj);
      float B =
          FP5FETCH(d_IImageY, xLR.x, zUD.y, dy, jj);
      float C =
          FP5FETCH(d_IImageY, xLR.y, zUD.y, dy, jj);
      float D =
          FP5FETCH(d_IImageY, xLR.x, zUD.x, dy, jj);
#elif defined(METAL)
      float A = d_IImageY.sample(sampler2, float3(xLR.y, zUD.x, dy)).r;
      float B = d_IImageY.sample(sampler2, float3(xLR.x, zUD.y, dy)).r;
      float C = d_IImageY.sample(sampler2, float3(xLR.y, zUD.y, dy)).r;
      float D = d_IImageY.sample(sampler2, float3(xLR.x, zUD.x, dy)).r;
#endif
      // Differences along z at the same in-plane coordinate are formed first. When the
      // footprint lies outside the volume the two fetches of each pair are equal, so
      // the result is exactly zero. The pairwise differences also reduce the rounding
      // error of the float32 integral image.
      float apu = (C - A) - (B - D);
#ifdef MEANDISTANCEFP
      // Add back mean * (footprint area in texel units), clipped to the
      // valid SAT range [0, N] per axis so that footprints extending past
      // the volume do not pick up spurious out-of-range area.
      const float xLenClip =
          FMIN(FMAX(xLR.y * texWidthX - 0.5f, 0.f), CFLOAT(d_N.x)) -
          FMIN(FMAX(xLR.x * texWidthX - 0.5f, 0.f), CFLOAT(d_N.x));
      float zLenClip =
          FMIN(FMAX(zUD.y * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
          FMIN(FMAX(zUD.x * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
      float area2 = d_meanV[jj + d_N.x] * xLenClip * zLenClip;
      apu += area2;
#endif
      temp[0] += apu * invArea;
      const float xInterval = FABS(zUD.x - zUD.y);
      for (int zz = 1; zz < maxZZ; zz++) {
#ifdef MEANDISTANCEFP
        float zEdgePrev;
#endif
        if (stepUp) {
          // The footprint moves up, the two fetches at the old upper edge become the lower ones
          D = B;
          A = C;
#ifdef MEANDISTANCEFP
          zEdgePrev = zUD.y;
#endif
          zUD.y += xInterval;
#if defined(CUDA) || defined(HIP)
          B = FP5FETCH(d_IImageY, xLR.x, zUD.y, dy, jj);
          C = FP5FETCH(d_IImageY, xLR.y, zUD.y, dy, jj);
#elif defined(OPENCL)
          B = FP5FETCH(d_IImageY, xLR.x, zUD.y, dy, jj);
          C = FP5FETCH(d_IImageY, xLR.y, zUD.y, dy, jj);
#elif defined(METAL)
          B = d_IImageY.sample(sampler2, float3(xLR.x, zUD.y, dy)).r;
          C = d_IImageY.sample(sampler2, float3(xLR.y, zUD.y, dy)).r;
#endif
        }
        else {
          // The footprint moves down, the two fetches at the old lower edge become the upper ones
          B = D;
          C = A;
#ifdef MEANDISTANCEFP
          zEdgePrev = zUD.x;
#endif
          zUD.x -= xInterval;
#if defined(CUDA) || defined(HIP)
          D = FP5FETCH(d_IImageY, xLR.x, zUD.x, dy, jj);
          A = FP5FETCH(d_IImageY, xLR.y, zUD.x, dy, jj);
#elif defined(OPENCL)
          D = FP5FETCH(d_IImageY, xLR.x, zUD.x, dy, jj);
          A = FP5FETCH(d_IImageY, xLR.y, zUD.x, dy, jj);
#elif defined(METAL)
          D = d_IImageY.sample(sampler2, float3(xLR.x, zUD.x, dy)).r;
          A = d_IImageY.sample(sampler2, float3(xLR.y, zUD.x, dy)).r;
#endif
        }
        // Differences along z at the same in-plane coordinate are formed first. When the
        // footprint lies outside the volume the two fetches of each pair are equal, so
        // the result is exactly zero. The pairwise differences also reduce the rounding
        // error of the float32 integral image.
        apu = (C - A) - (B - D);
#ifdef MEANDISTANCEFP
        // The z-window moves by xInterval each step, so its clipped length (and hence the
        // add-back area) must be recomputed here rather than reusing the zz=0 value. The
        // new window is [zEdgePrev, zUD.y] when stepping up and [zUD.x, zEdgePrev] when stepping down.
        if (stepUp)
          zLenClip =
              FMIN(FMAX(zUD.y * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
              FMIN(FMAX(zEdgePrev * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
        else
          zLenClip =
              FMIN(FMAX(zEdgePrev * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
              FMIN(FMAX(zUD.x * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
        area2 = d_meanV[jj + d_N.x] * xLenClip * zLenClip;
        apu += area2;
#endif
        temp[zz] += apu * invArea;
      }
    }
  } else {
    const float2 Y =
        MFLOAT2((dL.y - s.y) / (dL.x - s.x), (dR.y - s.y) / (dR.x - s.x));
    const float2 Z =
        MFLOAT2((dU.z - s.z) / (dU.x - s.x), (dD.z - s.z) / (dD.x - s.x));
    const float apuY = (b.y - s.y - d_d.y / 2.f);
    const float apuV = b.x - s.x;
#ifdef MEANDISTANCEFP
#if defined(OPENCL)
    const float texWidthY = CFLOAT(get_image_width(d_IImageX));
    const float texWidthZ = CFLOAT(get_image_height(d_IImageX));
#else
    const float texWidthY = CFLOAT(d_N.y + 1);
    const float texWidthZ = CFLOAT(d_N.z + 1);
#endif
#endif
#ifdef SLABFP5
    // The image is a z-slab: the footprints are in the slab if and only if their z-extent overlaps [zValidMin, zValidMax]. Outside of it
    // the integral image differences are zero, so the ray or the slice is skipped
    const float zValidMin = d_d.z * 0.5f;
    const float zValidMax = (CFLOAT(d_N.z) + 0.5f) * d_d.z;
    const float zExt = CFLOAT(maxZZ - 1);
    if (slabRayOutside(d_d.x * 0.5f + apuV, d_d.x * (CFLOAT(d_N.x) - 0.5f) + apuV, Z, apuZ, zExt, zValidMin, zValidMax))
      return;
#endif
    for (uint ii = 0; ii < d_N.x; ii++) {
      const float dxBase = CFLOAT(ii) * d_d.x + d_d.x / 2.f;
      const float v = dxBase + apuV;
#ifndef LAYEREDFP5
      const float dx = dxBase * d_Size.x;
#endif
      const float2 yLR0 = v * Y - apuY;
      const float2 zUD0 = v * Z - apuZ;
      float2 yLR = MFLOAT2(FMIN(yLR0.x, yLR0.y), FMAX(yLR0.x, yLR0.y));
      // zUD0.x is the footprint edge of the +column-vector side of the pixel. The next column lies on that side, so the
      // footprint of the next column continues upwards from the high edge when that edge is the higher one and downwards
      // from the low edge otherwise
      const bool stepUp = zUD0.x > zUD0.y;
      float2 zUD = MFLOAT2(FMIN(zUD0.x, zUD0.y), FMAX(zUD0.x, zUD0.y));
#ifdef SLABFP5
      // The footprints of the next columns continue upwards (stepUp) or downwards from this one
      if (slabColumnOutside(zUD, stepUp, zExt, zValidMin, zValidMax))
        continue;
#endif
      const float area = FABS((yLR.x - yLR.y) * (zUD.x - zUD.y));
      const float invArea = 1.f / area;
      yLR *= d_scale.y;
      zUD *= d_scale.z;
#if defined(CUDA) || defined(HIP)
      float A = FP5FETCH(d_IImageX, yLR.y, zUD.x, dx, ii);
      float B = FP5FETCH(d_IImageX, yLR.x, zUD.y, dx, ii);
      float C = FP5FETCH(d_IImageX, yLR.y, zUD.y, dx, ii);
      float D = FP5FETCH(d_IImageX, yLR.x, zUD.x, dx, ii);
#elif defined(OPENCL)
      float A =
          FP5FETCH(d_IImageX, yLR.y, zUD.x, dx, ii);
      float B =
          FP5FETCH(d_IImageX, yLR.x, zUD.y, dx, ii);
      float C =
          FP5FETCH(d_IImageX, yLR.y, zUD.y, dx, ii);
      float D =
          FP5FETCH(d_IImageX, yLR.x, zUD.x, dx, ii);
#elif defined(METAL)
      float A = d_IImageX.sample(sampler2, float3(yLR.y, zUD.x, dx)).r;
      float B = d_IImageX.sample(sampler2, float3(yLR.x, zUD.y, dx)).r;
      float C = d_IImageX.sample(sampler2, float3(yLR.y, zUD.y, dx)).r;
      float D = d_IImageX.sample(sampler2, float3(yLR.x, zUD.x, dx)).r;
#endif
      // Differences along z at the same in-plane coordinate are formed first. When the
      // footprint lies outside the volume the two fetches of each pair are equal, so
      // the result is exactly zero. The pairwise differences also reduce the rounding
      // error of the float32 integral image.
      float apu = (C - A) - (B - D);
#ifdef MEANDISTANCEFP
      // Add back mean * (footprint area in texel units), clipped to the
      // valid SAT range [0, N] per axis so that footprints extending past
      // the volume do not pick up spurious out-of-range area.
      const float yLenClip =
          FMIN(FMAX(yLR.y * texWidthY - 0.5f, 0.f), CFLOAT(d_N.y)) -
          FMIN(FMAX(yLR.x * texWidthY - 0.5f, 0.f), CFLOAT(d_N.y));
      float zLenClip =
          FMIN(FMAX(zUD.y * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
          FMIN(FMAX(zUD.x * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
      float area2 = d_meanV[ii] * yLenClip * zLenClip;
      apu += (area2);
#endif
      temp[0] += apu * invArea;
      const float yInterval = FABS(zUD.x - zUD.y);
      for (int zz = 1; zz < maxZZ; zz++) {
#ifdef MEANDISTANCEFP
        float zEdgePrev;
#endif
        if (stepUp) {
          // The footprint moves up, the two fetches at the old upper edge become the lower ones
          D = B;
          A = C;
#ifdef MEANDISTANCEFP
          zEdgePrev = zUD.y;
#endif
          zUD.y += yInterval;
#if defined(CUDA) || defined(HIP)
          B = FP5FETCH(d_IImageX, yLR.x, zUD.y, dx, ii);
          C = FP5FETCH(d_IImageX, yLR.y, zUD.y, dx, ii);
#elif defined(OPENCL)
          B = FP5FETCH(d_IImageX, yLR.x, zUD.y, dx, ii);
          C = FP5FETCH(d_IImageX, yLR.y, zUD.y, dx, ii);
#elif defined(METAL)
          B = d_IImageX.sample(sampler2, float3(yLR.x, zUD.y, dx)).r;
          C = d_IImageX.sample(sampler2, float3(yLR.y, zUD.y, dx)).r;
#endif
        }
        else {
          // The footprint moves down, the two fetches at the old lower edge become the upper ones
          B = D;
          C = A;
#ifdef MEANDISTANCEFP
          zEdgePrev = zUD.x;
#endif
          zUD.x -= yInterval;
#if defined(CUDA) || defined(HIP)
          D = FP5FETCH(d_IImageX, yLR.x, zUD.x, dx, ii);
          A = FP5FETCH(d_IImageX, yLR.y, zUD.x, dx, ii);
#elif defined(OPENCL)
          D = FP5FETCH(d_IImageX, yLR.x, zUD.x, dx, ii);
          A = FP5FETCH(d_IImageX, yLR.y, zUD.x, dx, ii);
#elif defined(METAL)
          D = d_IImageX.sample(sampler2, float3(yLR.x, zUD.x, dx)).r;
          A = d_IImageX.sample(sampler2, float3(yLR.y, zUD.x, dx)).r;
#endif
        }
        // Differences along z at the same in-plane coordinate are formed first. When the
        // footprint lies outside the volume the two fetches of each pair are equal, so
        // the result is exactly zero. The pairwise differences also reduce the rounding
        // error of the float32 integral image.
        apu = (C - A) - (B - D);
#ifdef MEANDISTANCEFP
        // The z-window moves by yInterval each step, so its clipped length (and hence the
        // add-back area) must be recomputed here rather than reusing the zz=0 value. The
        // new window is [zEdgePrev, zUD.y] when stepping up and [zUD.x, zEdgePrev] when stepping down.
        if (stepUp)
          zLenClip =
              FMIN(FMAX(zUD.y * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
              FMIN(FMAX(zEdgePrev * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
        else
          zLenClip =
              FMIN(FMAX(zEdgePrev * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z)) -
              FMIN(FMAX(zUD.x * texWidthZ - 0.5f, 0.f), CFLOAT(d_N.z));
        area2 = d_meanV[ii] * yLenClip * zLenClip;
        apu += area2;
#endif
        temp[zz] += apu * invArea;
      }
    }
  }
  for (int zz = 0; zz < maxZZ; zz++) {
#ifdef MASKFP
    if (!maskOn[zz]) {
      idx += d_nRows;
      continue;
    }
#endif
    // The ray direction is different for every pixel. Pixels one column apart are separated by (dU - dD)
    const float3 uVector =
        FABS(NORMALIZE(d + (dU - dD) * CFLOAT(zz) - s));
    float kerroinZ = kerroin;
    if (FABS(s.x) <= FABS(s.y))
      kerroinZ /= uVector.y;
    else
      kerroinZ /= uVector.x;
#if defined(NORM)
    temp[zz] *= d_norm[idx];
#endif
    d_forw[idx] += temp[zz] * kerroinZ;
    idx += d_nRows;
  }
#else

#endif
}
#endif

#ifdef BP
// Number of voxels in the axial (z) direction computed by each thread in the backprojection of projector type 5. The value is set
// with the build option -DNVOXELS5 (the user option NVOXELS5). The voxels of a thread share the fetches of the integral image: two of
// the four values of the previous voxel are reused, so every further voxel needs two new fetches per projection instead of four
#ifndef NVOXELS5
#define NVOXELS5 1
#endif

// The z-loop of the curved detector of helical CT has not been validated with several voxels per thread, the hosts always use a
// single voxel per thread in that case
#if defined(HELICAL) && NVOXELS5 != 1
#error "NVOXELS5 must be 1 when HELICAL is used with projector type 5"
#endif

// A detector with an arbitrary orientation (PITCH) can be rotated in its plane, so the footprint of a voxel is a parallelogram
// instead of an axis-aligned rectangle. The footprint is then built from the projections of four edge midpoints of the voxel.
// With several axial voxels per thread the row range, the offset weight and the area factor are those of the middle of the voxel
// group of the thread, while the column edges are exact for every voxel. This is exact if the detector panel is not tilted or
// rotated in its plane and approximate otherwise
#if defined(PITCH) && defined(CT) && !defined(HELICAL)
#define PITCHFOOTPRINT
// Projects a point to the detector plane along the ray from the source and returns the point relative to the detector corner d3
DEVICE float3 projectToDetectorPlane(const float3 m, const float3 s,
                                     const float3 d3, const float3 crossP,
                                     const float upperPart) {
  const float3 v = m - s;
  const float t = upperPart / dot(-v, crossP);
  return v * t + s - d3;
}
#endif

// With the standard detector (no PITCH, no HELICAL) the column extent of the footprint is taken with the projection parameter of the
// transaxial position of the voxel centre. The column edges of the voxels of a thread are then linear in z and consecutive axial
// voxels share an edge exactly, so the fetches of the shared edge are reused without any error. The per-voxel 3D mask is
// applied to every voxel of the thread
#if defined(CT) && !defined(PITCHFOOTPRINT) && !defined(HELICAL)
#define CENTERFOOTPRINT
#endif

/******************************************************************************
 * BDD backprojection.
 *
 * INPUTS:
 * d_nRows = the number of detector elements (rows),
 * d_nCols = the number of detector elements (columns),
 * d_dPitch = Either a vector of float2 or two floats if PYTHON is defined, the
 *detector size/pitch in both "row" and "column" directions maskBP = 2D/3D
 *backward projection mask, i.e. voxels with 0 will be skipped T = redundancy
 *weights for offset imaging, d_N = image size in x/y/z- dimension, float3 or
 *three floats (if PYTHON is defined), d_b = distance from the pixel space to
 *origin (z/x/y-dimension), float3 or three floats (if PYTHON is defined), d_d =
 *distance between adjecent voxels in z/x/y-dimension, float3 or three floats
 *(if PYTHON is defined), d_scale = precomputed scaling value, float3 or three
 *floats (if PYTHON is defined), see computeProjectorScalingValues.m d_Size =
 *precomputed scaling value, float2 or two floats (if PYTHON is defined), see
 *computeProjectorScalingValues.m d_xy/z = detector x/y/z-coordinates, d_uv =
 *Direction coordinates for the detector panel, d_IImage = Integral image of the
 *forward projections, d_forw = backward projection, d_Summ = buffer for d_Summ
 *(sensitivity image), d_meanV = mean values for each integral image slice,
 * d_nProjections = Number of projections/sinograms,
 * ii = The current volume, for multi-resolution reconstruction, 0 can be used
 *when not using multi-resolution
 *
 * OUTPUTS:
 * d_forw = backprojection,
 *
 * Each thread computes NVOXELS5 voxels in the axial (z) direction. See the definition of NVOXELS5 above.
 ******************************************************************************/

#if defined(METAL)
KERNEL
#elif defined(OPENCL)
__kernel
    __attribute__((vec_type_hint(float)))
    __attribute__((reqd_work_group_size(LOCAL_SIZE, LOCAL_SIZE2, 1)))
#else
extern "C" __global__
#endif
    void
#if defined(METAL)
    projectorType5Backward(
        SCALAR_PARAMS(scalarParams) BUF0
#ifdef OFFSET
        , CONSTANT float* T BUF1
#endif
        , const CLGLOBAL float* d_xyz BUF5
        , const CLGLOBAL float* d_uv BUF6
        , BP5IMG d_IImage TEX2
        , CLGLOBAL float* d_forw BUF4
        , CLGLOBAL float* d_Summ BUF7
#ifdef MEANDISTANCEBP
        , CONSTANT float* d_meanV BUF8
#endif
#ifdef MASKBP
#ifdef MASKBP3D
        , IMAGE3D maskBP TEX10
#else
        , IMAGE2D maskBP TEX10
#endif
#endif
        , uint3 temp_i [[thread_position_in_grid]])
#else
    projectorType5Backward(const uint d_nRows, const uint d_nCols,
#ifdef PYTHON
                           const float d_dPitchX, const float d_dPitchY,
#else
                           const float2 d_dPitch,
#endif
#ifdef HELICAL
                           const float r,
#endif
#ifdef OFFSET
                           CONSTANT float *T,
#endif
#ifdef PYTHON
                           const uint d_Nx, const uint d_Ny, const uint d_Nz,
                           const float bx, const float by, const float bz,
                           const float d_dx, const float d_dy, const float d_dz,
                           const float d_scalex, const float d_scaley,
                           const float d_scalez, const float d_SizeX,
                           const float d_SizeY,
#else
                           const uint3 d_N, const float3 b, const float3 d_d,
                           const float3 d_scale, const float2 d_Size,
#endif
#if defined(USEGLOBAL)
                           const CLGLOBAL float *CLRESTRICT d_xyz,
                           const CLGLOBAL float *CLRESTRICT d_uv,
#else
                           CONSTANT float *d_xyz,
                           CONSTANT float *d_uv,
#endif
#ifdef GEOM5
                           const CLGLOBAL float *CLRESTRICT d_geom5,
#endif
#ifdef PROJWINDOW
                           const CLGLOBAL int *CLRESTRICT d_projWindow,
#endif
                           BP5IMG d_IImage,
                           CLGLOBAL float *d_forw, CLGLOBAL float *d_Summ,
#ifdef MEANDISTANCEBP
                           CONSTANT float *d_meanV,
#endif
                           const uchar no_norm,
#ifdef MASKBP
#ifdef MASKBP3D
                           IMAGE3D maskBP,
#else
                           IMAGE2D maskBP,
#endif
#endif
                           const LONG d_nProjections, const int ii
#ifdef FASTPDHG // START FASTPDHG
#if FASTALG == 0
    , CLGLOBAL float* CLRESTRICT d_U
#endif
#if FASTPRECOND > 0
    , const CLGLOBAL float* CLRESTRICT d_precond
#endif
#ifdef FASTNLM
    , IMAGE3D d_imNLM
    , CONSTANT float* d_gaussian
#ifdef NLMREF
    , IMAGE3D d_urefNLM
#endif
    // The NLM parameters are always passed as a fixed block (h, gamma, p, q, c, adaptive constant) so that the host
    // side does not have to mirror the NLTYPE conditionals
    , const float fastNLMh, const float fastNLMgamma, const float fastNLMp, const float fastNLMq, const float fastNLMc, const float fastNLMs
#endif
#ifdef FASTRDP
    , IMAGE3D d_imNLM
#ifdef FASTRDPCORNERS
    , CONSTANT float* d_swWeight
#endif
    , const float fastRDPgamma
#ifdef PRIORREF
    , IMAGE3D d_urefNLM
#endif
#endif // FASTRDP
#ifdef FASTGGMRF
    , IMAGE3D d_imNLM
    , CONSTANT float* d_swWeight
    , const float fastGGMRFp, const float fastGGMRFq, const float fastGGMRFc, const float fastGGMRFpqc
#endif // FASTGGMRF
#ifdef FASTHYPER
    , IMAGE3D d_imNLM
    , CONSTANT float* d_swWeight
    , const float fastHYPERsigma
#endif // FASTHYPER
#ifdef FASTTV
    , IMAGE3D d_imNLM
    , const float fastTVsigma
    , const float fastTVsmooth
#endif // FASTTV
#if FASTALG == 0
    , const float fastTheta
    , const float fastTau
#else
    , const float fastLambda
    , const float fastAlpha
#endif
    , const float fastBeta
    , const float fastEpps
    , const uchar fastPositivity
    // largeDim offsets
    , const LONG fastImOffset
    , const int fastPriorZOffset
    , const uchar fastStep
#ifdef FASTREGREUSE
    , CLGLOBAL float* CLRESTRICT d_priorGradStore
    , const uchar fastRegReuse
#endif
#endif // END FASTPDHG
)
#endif
{
#if defined(METAL)
  UNPACK_SCALAR_PARAMS_5_BP(scalarParams);
  int GID0 = temp_i.x;
  int GID1 = temp_i.y;
  int GID2 = temp_i.z;
#endif
  const int3 i = MINT3(GID0, GID1, GID2 * NVOXELS5);
#ifdef PYTHON
  const uint3 d_N = make_uint3(d_Nx, d_Ny, d_Nz);
#endif
#if defined(FASTPDHG) && defined(FASTNLM) && defined(FASTNLMLOCAL) // START FASTNLMLOCAL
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
            CINT(i.z), fastPriorZOffset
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
        fastFillSWCache(lCacheSW, d_imNLM, CINT(i.z), fastPriorZOffset);
    BARRIER
#endif // END FASTSWLOCAL
  if (i.x >= d_N.x || i.y >= d_N.y || i.z >= d_N.z)
    return;
  size_t idx = GID0 + GID1 * d_N.x + GID2 * NVOXELS5 * d_N.y * d_N.x;
#ifdef MASKBP
#ifdef MASKBP3D
  // 3D mask: each axial voxel of the thread has its own mask value, the thread returns only if all of them are masked
  bool maskOn5[NVOXELS5];
  {
    bool anyOn = (ii != 0);
    for (int zz = 0; zz < NVOXELS5; zz++) {
      maskOn5[zz] = true;
      if (ii == 0) {
        if (i.z + zz < CINT(d_N.z)) {
#if defined(METAL)
          const int maskVal = static_cast<int>(metal::round(maskBP.read(uint3(i.x, i.y, i.z + zz)).r));
#elif defined(CUDA) || defined(HIP)
          const int maskVal = tex3D<unsigned char>(maskBP, i.x, i.y, i.z + zz);
#else
          const int maskVal =
              read_imageui(maskBP, sampler_MASK, (int4)(i.x, i.y, i.z + zz, 0)).w;
#endif
          maskOn5[zz] = maskVal != 0;
        } else {
          maskOn5[zz] = false;
        }
        anyOn = anyOn || maskOn5[zz];
      }
    }
    if (!anyOn)
      return;
  }
#else
  if (ii == 0) {
#if defined(METAL)
    const int maskVal = static_cast<int>(metal::round(maskBP.read(uint2(i.x, i.y)).r));
#elif defined(CUDA) || defined(HIP)
    const int maskVal = tex2D<unsigned char>(maskBP, i.x, i.y);
#else
    const int maskVal = read_imageui(maskBP, sampler_MASK, (int2)(i.x, i.y)).w;
#endif
    if (maskVal == 0)
      return;
  }
#endif
#endif
#ifdef PYTHON
  const float2 d_dPitch = make_float2(d_dPitchX, d_dPitchY);
  const float3 d_d = make_float3(d_dx, d_dy, d_dz);
  const float3 b = make_float3(bx, by, bz);
  const float3 d_scale = make_float3(d_scalex, d_scaley, d_scalez);
  const float2 d_Size = make_float2(d_SizeX, d_SizeY);
#endif
  float temp[NVOXELS5];
  float wSum[NVOXELS5];
  for (int zz = 0; zz < NVOXELS5; zz++) {
    temp[zz] = 0.f;
    if (no_norm == 0u)
      wSum[zz] = 0.f;
  }
#ifdef USEMAD
  const float3 dV = FMAD3(CFLOAT3(i), d_d, d_d / 2.f + b);
#else
  const float3 dV = CFLOAT3(i) * d_d + d_d / 2.f + b;
#endif
  const float2 koko = MFLOAT2(CFLOAT(d_nRows + 1) * d_dPitch.x,
                              CFLOAT(d_nCols + 1) * d_dPitch.y);
#ifdef CT
  float3 dV2 = dV;
  const float2 invKoko = MFLOAT2(1.f / koko.x, 1.f / koko.y);
  const float invNProj = 1.f / CFLOAT(d_nProjections);
  // Number of valid axial voxels for this thread
  const int maxZZ5 = MIN(NVOXELS5, CINT(d_N.z) - i.z);
#ifndef GEOM5
  const float2 indeksi = MFLOAT2(CFLOAT(d_nRows) / 2.f, CFLOAT(d_nCols) / 2.f);
#endif
  // Size of the integral image of the projections. Needed for the clipped footprint area, i.e. the add-back of the mean
  // value and the sensitivity image
  const float texWidthRow = CFLOAT(d_nRows + 1);
  const float texWidthCol = CFLOAT(d_nCols + 1);
#ifdef HELICAL
  const float arcOffset = (CFLOAT(d_nRows) + 1.f) * d_dPitch.x / 2.f;
  const float zLow = dV.z - d_d.z / 2.f;
  const float zHigh = dV.z + (CFLOAT(maxZZ5) - .5f) * d_d.z;
#endif
#ifdef PROJWINDOW
  // Only the projections in this range can reach the detector from this axial block
  const int kkEnd = d_projWindow[GID2 * 2 + 1];
  for (int kk = d_projWindow[GID2 * 2]; kk < kkEnd; kk++) {
#else
  for (int kk = 0; kk < d_nProjections; kk++) {
#endif
#ifndef PITCHFOOTPRINT
    float3 vLU, vRD;
#endif
#ifdef GEOM5
    // Per-projection geometry precomputed on the host
    const int id = kk * 16;
    const float3 s = CMFLOAT3(d_geom5[id], d_geom5[id + 1], d_geom5[id + 2]);
    const float3 d3 =
        CMFLOAT3(d_geom5[id + 3], d_geom5[id + 4], d_geom5[id + 5]);
    const float3 normX =
        CMFLOAT3(d_geom5[id + 6], d_geom5[id + 7], d_geom5[id + 8]);
    const float3 normY =
        CMFLOAT3(d_geom5[id + 9], d_geom5[id + 10], d_geom5[id + 11]);
    const float3 crossP =
        CMFLOAT3(d_geom5[id + 12], d_geom5[id + 13], d_geom5[id + 14]);
    const float upperPart = d_geom5[id + 15];
#else
    // Compute the per-projection geometry in-kernel, this is the original behavior
    const int id = kk * 6;
    const float3 s = CMFLOAT3(d_xyz[id], d_xyz[id + 1], d_xyz[id + 2]);
    const float3 d = CMFLOAT3(d_xyz[id + 3], d_xyz[id + 4], d_xyz[id + 5]);
#ifdef HELICAL
    // Curved detector, the arc centre and the axial extent of the detector
    const float cosA = COSF(d_uv[kk]);
    const float sinA = SINF(d_uv[kk]);
    const float xc = d.x - r * cosA;
    const float yc = d.y + r * sinA;
    const float zMin = d.z - indeksi.y * d_dPitch.y;
    const float zMax = d.z + indeksi.y * d_dPitch.y;
    const float arcC = (s.x - xc) * (s.x - xc) + (s.y - yc) * (s.y - yc) - r * r;
#else
#if defined(PITCH)
    const float3 apuX =
        CMFLOAT3(d_uv[kk * NA], d_uv[kk * NA + 1], d_uv[kk * NA + 2]) *
        indeksi.x;
    const float3 apuY =
        CMFLOAT3(d_uv[kk * NA + 3], d_uv[kk * NA + 4], d_uv[kk * NA + 5]) *
        indeksi.y;
#else
    const float3 apuX =
        CMFLOAT3(indeksi.x * d_uv[kk * NA], indeksi.x * d_uv[kk * NA + 1], 0.f);
    const float3 apuY = CMFLOAT3(0.f, 0.f, indeksi.y * d_dPitch.y);
#endif
    const float3 d2 = apuX - apuY;
    const float3 d3 = d - apuX - apuY;
    const float3 normX = NORMALIZE(apuX);
    const float3 normY = NORMALIZE(apuY);
    const float3 crossP = CROSS(d2, d3 - d);
    const float upperPart = dot(crossP, s - d);
#endif
#endif
#ifdef HELICAL
    // A ray hits the cylinder beyond the voxel, i.e. further away from the source height. A voxel above (below) both the
    // source and the detector can thus be skipped without computing the hit point
    if ((zLow > zMax && s.z <= zMax) || (zHigh < zMin && s.z >= zMin))
      continue;
#endif
    const bool sxDim = FABS(s.x) <= FABS(s.y);
#ifndef PITCHFOOTPRINT
    if (sxDim) {
      if (s.y > 0.f) {
        vLU = CMFLOAT3(dV.x - d_d.x / 2.f, dV.y, dV.z - d_d.z / 2.f) - s; // A
        vRD = CMFLOAT3(dV.x + d_d.x / 2.f, dV.y, dV.z + d_d.z / 2.f) - s; // D
      } else {
        vLU = CMFLOAT3(dV.x + d_d.x / 2.f, dV.y, dV.z - d_d.z / 2.f) - s;
        vRD = CMFLOAT3(dV.x - d_d.x / 2.f, dV.y, dV.z + d_d.z / 2.f) - s;
      }
    } else {
      if (s.x > 0.f) {
        vLU = CMFLOAT3(dV.x, dV.y + d_d.y / 2.f, dV.z - d_d.z / 2.f) - s; // A
        vRD = CMFLOAT3(dV.x, dV.y - d_d.y / 2.f, dV.z + d_d.z / 2.f) - s; // D
      } else {
        vLU = CMFLOAT3(dV.x, dV.y - d_d.y / 2.f, dV.z - d_d.z / 2.f) - s;
        vRD = CMFLOAT3(dV.x, dV.y + d_d.y / 2.f, dV.z + d_d.z / 2.f) - s;
      }
    }
#endif
#ifdef HELICAL
    // Hit points on the cylinder. Height and arc length are converted to the same detector coordinates as with the flat panel
    float tLU = rayArcDistance(s, vLU, xc, yc, arcC);
    float tRD = rayArcDistance(s, vRD, xc, yc, arcC);
    const float zOffset = s.z - zMin + d_dPitch.y / 2.f;
    float Ay = tLU * vLU.z + zOffset;
    float Dy = tRD * vRD.z + zOffset;
    // Skip the projection if all the voxels of this thread are outside the detector in the axial direction
    const float zSpan = CFLOAT(maxZZ5 - 1) * d_d.z;
    if (FMAX(Ay + tLU * zSpan, Dy + tRD * zSpan) < d_dPitch.y / 2.f ||
        FMIN(Ay, Dy) > CFLOAT(d_nCols) * d_dPitch.y + d_dPitch.y / 2.f)
      continue;
    float Ax = rayArcAngle(s, vLU, tLU, xc, yc, cosA, sinA) * r + arcOffset;
    float Dx = rayArcAngle(s, vRD, tRD, xc, yc, cosA, sinA) * r + arcOffset;
#elif defined(PITCHFOOTPRINT)
    // Midpoints of the edges of the central plane of the voxel, in the transaxial direction (T0, T1) and in the axial direction
    // (Z0, Z1), projected to the detector. The row range of the footprint is given by the transaxial and the column range by the
    // axial midpoints. The area of the parallelogram spanned by the two projected edge vectors is the true footprint area, the
    // box sum of the enclosing rectangle is scaled with the ratio of the two
    // The row range and the area factor are those of the middle of the axial voxel group of this thread, which is the voxel itself
    // if the thread has a single voxel
    const float zRef5 = dV.z + .5f * CFLOAT(maxZZ5 - 1) * d_d.z;
    float3 mT0, mT1;
    if (sxDim) {
      mT0 = CMFLOAT3(dV.x - d_d.x / 2.f, dV.y, zRef5);
      mT1 = CMFLOAT3(dV.x + d_d.x / 2.f, dV.y, zRef5);
    } else {
      mT0 = CMFLOAT3(dV.x, dV.y - d_d.y / 2.f, zRef5);
      mT1 = CMFLOAT3(dV.x, dV.y + d_d.y / 2.f, zRef5);
    }
    const float3 mZ0 = CMFLOAT3(dV.x, dV.y, zRef5 - d_d.z / 2.f);
    const float3 mZ1 = CMFLOAT3(dV.x, dV.y, zRef5 + d_d.z / 2.f);
    const float3 pT0 = projectToDetectorPlane(mT0, s, d3, crossP, upperPart);
    const float3 pT1 = projectToDetectorPlane(mT1, s, d3, crossP, upperPart);
    const float3 pZ0 = projectToDetectorPlane(mZ0, s, d3, crossP, upperPart);
    const float3 pZ1 = projectToDetectorPlane(mZ1, s, d3, crossP, upperPart);
    const float rowT0 = dot(pT0, normX);
    const float colT0 = dot(pT0, normY);
    const float rowT1 = dot(pT1, normX);
    const float colT1 = dot(pT1, normY);
    const float rowZ0 = dot(pZ0, normX);
    const float colZ0 = dot(pZ0, normY);
    const float rowZ1 = dot(pZ1, normX);
    const float colZ1 = dot(pZ1, normY);
    float Ax = rowT0 + d_dPitch.x / 2.f;
    float Dx = rowT1 + d_dPitch.x / 2.f;
    // The column edges are those of the first voxel of the group, whose axial midpoints are not the reference ones
    const float3 pF0 = projectToDetectorPlane(CMFLOAT3(dV.x, dV.y, dV.z - d_d.z / 2.f), s, d3, crossP, upperPart);
    const float3 pF1 = projectToDetectorPlane(CMFLOAT3(dV.x, dV.y, dV.z + d_d.z / 2.f), s, d3, crossP, upperPart);
    float Ay = dot(pF0, normY) + d_dPitch.y / 2.f;
    float Dy = dot(pF1, normY) + d_dPitch.y / 2.f;
    const float footBox = FABS(rowT1 - rowT0) * FABS(colZ1 - colZ0);
    const float footCross = FABS((rowT1 - rowT0) * (colZ1 - colZ0) -
                                 (colT1 - colT0) * (rowZ1 - rowZ0));
    const float areaFactor = footBox > 0.f ? footCross / footBox : 1.f;
    // Whether the upper axial edge of the first voxel is the larger column coordinate (before the sorting below)
    const bool yFlip = Dy > Ay;
#elif defined(CENTERFOOTPRINT)
    // The row extent is given by the two transaxial corners of the voxel
    const float tLU = upperPart / (dot(-vLU, crossP));
    const float tRD = upperPart / (dot(-vRD, crossP));
#ifdef USEMAD
    float3 pLU = FMAD3(vLU, tLU, s);
    float3 pRD = FMAD3(vRD, tRD, s);
#else
    float3 pLU = vLU * tLU + s;
    float3 pRD = vRD * tRD + s;
#endif
    pLU -= d3;
    pRD -= d3;
    float Ax = dot(pLU, normX) + d_dPitch.x / 2.f;
    float Dx = dot(pRD, normX) + d_dPitch.x / 2.f;
    // The column extent is given by the lower and upper axial edge of the voxel, both projected with the projection parameter of the
    // voxel centre. The projection parameter does not depend on z for this detector, so the edges of the axial voxels are linear in z
    const float tC = upperPart / (dot(-(dV - s), crossP));
    const float3 vZ0 = CMFLOAT3(dV.x, dV.y, dV.z - d_d.z / 2.f) - s;
    const float3 vZ1 = CMFLOAT3(dV.x, dV.y, dV.z + d_d.z / 2.f) - s;
#ifdef USEMAD
    float3 pZ0 = FMAD3(vZ0, tC, s);
    float3 pZ1 = FMAD3(vZ1, tC, s);
#else
    float3 pZ0 = vZ0 * tC + s;
    float3 pZ1 = vZ1 * tC + s;
#endif
    pZ0 -= d3;
    pZ1 -= d3;
    float Ay = dot(pZ0, normY) + d_dPitch.y / 2.f;
    float Dy = dot(pZ1, normY) + d_dPitch.y / 2.f;
    // Change of the column edges when moving one voxel up in z
    const float yStep = tC * d_d.z * dot(CMFLOAT3(0.f, 0.f, 1.f), normY);
    // The edge on the side of increasing z of the first voxel. The edge of voxel zz is yHi0 + zz * yStep
    const float yHi0 = Dy;
    // Whether the upper edge in z is the larger column coordinate
    const bool yFlip = Dy > Ay;
#else
    float tLU = upperPart / (dot(-vLU, crossP));
    float tRD = upperPart / (dot(-vRD, crossP));
#ifdef USEMAD
    float3 pLU = FMAD3(vLU, tLU, s);
    float3 pRD = FMAD3(vRD, tRD, s);
#else
    float3 pLU = vLU * tLU + s;
    float3 pRD = vRD * tRD + s;
#endif
    pLU -= d3;
    pRD -= d3;
    float Ax = dot(pLU, normX) + d_dPitch.x / 2.f;
    float Ay = dot(pLU, normY) + d_dPitch.y / 2.f;
    float Dx = dot(pRD, normX) + d_dPitch.x / 2.f;
    float Dy = dot(pRD, normY) + d_dPitch.y / 2.f;
#endif
    if (Dx > Ax) {
      const float xA = Ax;
      Ax = Dx;
      Dx = xA;
    }
    if (Dy > Ay) {
      const float yA = Ay;
      Ay = Dy;
      Dy = yA;
    }
#ifdef FDK
    // The box sum is the integral of the filtered projection over the voxel footprint, so it is divided by the
    // full footprint area (in detector pixels) to get the mean value
    // Parts of the footprint outside the detector count as zero, consistent with the border sampling of 
    // projector type 4 and with the offset redundancy weighting
    // The mean is then weighted with the same weight as in projector type 4, i.e.
    // (DSC^2 / U^2) * pi / (nProjections * dPitch.x), where
    // U = DSC + x cos - y sin is computed here from the source position: with DSC^2 = s.x^2 + s.y^2,
    // DSC^2 / U^2 = (DSC^2 / (DSC^2 - dV.x * s.x - dV.y * s.y))^2
    // U only depends on the transaxial position, so it is shared by all the axial voxels of this thread
    const float fdkDSC2 = s.x * s.x + s.y * s.y;
    const float fdkU = fdkDSC2 / (fdkDSC2 - dV.x * s.x - dV.y * s.y);
    // Magnification SDD_k / SAD_k of this projection: SDD_k = (d1 - s) . (-s) / SAD_k (d1 = detector centre, read from d_xyz
    // as d3 of the GEOM5 geometry is the detector corner)
    const float fdkMag = -((d_xyz[kk * 6 + 3] - s.x) * s.x + (d_xyz[kk * 6 + 4] - s.y) * s.y) / fdkDSC2;
    // The ramp filter of rampFilt() is 2|f| (f in cycles per detector sample, i.e. normalized to 1 at the Nyquist frequency). The
    // FDK needs |nu| in cycles per mm in the plane of the axis of rotation, |nu| = |f| * magnification / dPitch. Together with the
    // factor pi / N of the 360 degree angular integration (Parker weights include the actual angular step) this gives the
    // constant pi / (N * dPitch) * magnification / 2
    const float fdkW = fdkU * fdkU * M_PI_F * invNProj / d_dPitch.x * (0.5f * fdkMag);
    // Footprint length in the row direction in detector pixels
    const float fdkLenX = (Ax - Dx) / d_dPitch.x;
    // Footprint length in the column direction in detector pixels
    const float fdkLenY = (Ay - Dy) / d_dPitch.y;
	// Footprint area
#ifdef PITCHFOOTPRINT
    const float fdkArea = fdkLenX * fdkLenY * areaFactor;
#else
    const float fdkArea = fdkLenX * fdkLenY;
#endif
#endif
    const float dz = (CFLOAT(kk) + 0.5f) * invNProj;
    const float AxN = Ax * invKoko.x;
    const float DxN = Dx * invKoko.x;
    const float AyN = Ay * invKoko.y;
    const float DyN = Dy * invKoko.y;
    float3 coordA = MFLOAT3(AxN, AyN, dz);
    float3 coordB = MFLOAT3(AxN, DyN, dz);
    float3 coordC = MFLOAT3(DxN, AyN, dz);
    float3 coordD = MFLOAT3(DxN, DyN, dz);
#if defined(METAL)
    float A = d_IImage.sample(sampler2, coordA).r;
    float B = d_IImage.sample(sampler2, coordB).r;
    float C = d_IImage.sample(sampler2, coordC).r;
    float D = d_IImage.sample(sampler2, coordD).r;
#elif defined(CUDA) || defined(HIP)
    float A = BP5FETCH(d_IImage, coordA, kk);
    float B = BP5FETCH(d_IImage, coordB, kk);
    float C = BP5FETCH(d_IImage, coordC, kk);
    float D = BP5FETCH(d_IImage, coordD, kk);
#else
    float A = BP5FETCH(d_IImage, coordA, kk);
    float B = BP5FETCH(d_IImage, coordB, kk);
    float C = BP5FETCH(d_IImage, coordC, kk);
    float D = BP5FETCH(d_IImage, coordD, kk);
#endif
    // With normalization the host multiplies the projections by the normalization coefficients before the integral image is
    // formed, so the box sum is already the backprojection of the normalized projections
    float kerroin;
#ifdef FDK
    // Avoid the rare zero-case
    kerroin = fdkArea > 0.f ? fdkW / fdkArea : 0.f;
#else
    const float3 vd = dV - s;
    if (sxDim)
      kerroin = d_d.y * LENGTH(vd) / FABS(vd.y);
    else
      kerroin = d_d.x * LENGTH(vd) / FABS(vd.x);
#endif
#ifdef OFFSET
    // The offset weight is a function of the physical position along the row direction, measured from the detector edge
    // (the same convention as in projector type 4). The texture coordinates used for the fetches are not modified.
    // Ax and Dx are shifted by half a pixel in the texture coordinates
    const float offWidth = CFLOAT(d_nRows) * d_dPitch.x;
    float OffTT;
    const float OffT = T[kk];
    float posA = Ax - d_dPitch.x / 2.f;
    float posD = Dx - d_dPitch.x / 2.f;
    if (OffT > offWidth / 2.f) {
      posA = offWidth - posA;
      posD = offWidth - posD;
      OffTT = offWidth - OffT;
    } else
      OffTT = OffT;
    posA -= OffTT;
    posD -= OffTT;
    const float invOffTT = 1.f / (2.f * OffTT);
    // The box sum has two corners at Ax and two at Dx, so the weight is the average of the two
    float wA = 1.f, wD = 1.f;
    if (posA <= OffTT && posA >= -OffTT)
      wA = .5f * (1.f + SINF(M_PI_F * posA * invOffTT));
    else if (posA < -OffTT)
      wA = 0.f;
    if (posD <= OffTT && posD >= -OffTT)
      wD = .5f * (1.f + SINF(M_PI_F * posD * invOffTT));
    else if (posD < -OffTT)
      wD = 0.f;
    const float w = (wA + wD) / 2.f;
    // Differences along the column direction at the same row coordinate are formed
    // first. When the footprint lies outside the detector the two fetches of each
    // pair are equal, so the result is exactly zero. The pairwise differences also
    // reduce the rounding error of the float32 integral image.
    float apu = ((A - B) - (C - D)) * w;
#else
    // Differences along the column direction at the same row coordinate are formed
    // first. When the footprint lies outside the detector the two fetches of each
    // pair are equal, so the result is exactly zero. The pairwise differences also
    // reduce the rounding error of the float32 integral image.
    float apu = ((A - B) - (C - D));
#endif
#ifdef PITCHFOOTPRINT
    apu *= areaFactor;
#endif
#if defined(MEANDISTANCEBP) || defined(HELICAL)
    // Add-back area clipped to the valid SAT range [0, N] per axis, so
    // that footprints extending past the detector (including rays that
    // miss the detector entirely) do not pick up spurious out-of-range
    // area. Ax >= Dx and Ay >= Dy are guaranteed by the swaps above.
    const float rowLenClip =
        FMIN(FMAX(AxN * texWidthRow - 0.5f, 0.f), CFLOAT(d_nRows)) -
        FMIN(FMAX(DxN * texWidthRow - 0.5f, 0.f), CFLOAT(d_nRows));
    const float colLenClip =
        FMIN(FMAX(AyN * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols)) -
        FMIN(FMAX(DyN * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols));
#endif
#ifdef MEANDISTANCEBP
#ifdef PITCHFOOTPRINT
    const float clippedArea = FABS(rowLenClip) * FABS(colLenClip) * areaFactor;
#else
    const float clippedArea = FABS(rowLenClip) * FABS(colLenClip);
#endif
    if (clippedArea > 0.f) {
#ifdef OFFSET
      // w is the average of the offset weights wA and wD at the two row
      // coordinates of the footprint. It already multiplies the box sum
      // above, so the add-back uses the same weight. w does not depend on
      // z, so it is also valid for the zz-loop's add-back below.
      apu += d_meanV[kk] * clippedArea * w;
#else
      apu += d_meanV[kk] * clippedArea;
#endif
    }
#endif
    if (apu != 0.f) {
      temp[0] += apu * kerroin;
    }
#if !defined(MEANDISTANCEBP) && !defined(HELICAL)
    // Clipped footprint lengths, computed below only if the sensitivity image is needed
    float rowLenClip = 0.f;
    float colLenClip = 0.f;
#endif
    if (no_norm == 0u) {
      // The sensitivity is the backprojection of ones, i.e. the footprint area clipped to the detector (many projections see only
      // a part of the voxel or none of it), with the same offset weight and footprint scaling as the backprojected values
#if !defined(MEANDISTANCEBP) && !defined(HELICAL)
      rowLenClip =
          FMIN(FMAX(AxN * texWidthRow - 0.5f, 0.f), CFLOAT(d_nRows)) -
          FMIN(FMAX(DxN * texWidthRow - 0.5f, 0.f), CFLOAT(d_nRows));
      colLenClip =
          FMIN(FMAX(AyN * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols)) -
          FMIN(FMAX(DyN * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols));
#endif
      float wS = kerroin * FABS(rowLenClip) * FABS(colLenClip);
#ifdef OFFSET
      wS *= w;
#endif
#ifdef PITCHFOOTPRINT
      wS *= areaFactor;
#endif
      wSum[0] += wS;
    }
    dV2.z = dV.z;
    for (int zz = 1; zz < maxZZ5; zz++) {
#if !defined(CENTERFOOTPRINT) && !defined(PITCHFOOTPRINT)
      vRD.z += d_d.z;
      vLU.z += d_d.z;
#endif
      dV2.z += d_d.z;
#ifndef FDK
      const float3 vd2 = dV2 - s;
      if (sxDim)
        kerroin = d_d.y * LENGTH(vd2) / FABS(vd2.y);
      else
        kerroin = d_d.x * LENGTH(vd2) / FABS(vd2.x);
#endif
#if defined(CENTERFOOTPRINT) || defined(PITCHFOOTPRINT)
      // One of the column edges of this voxel is the edge of the previous voxel, so its coordinate and the fetched values are carried
      // over. The other edge is a constant step further in z and needs a new fetch of the two rows
#ifdef PITCHFOOTPRINT
      // The new outer edge is the projection of the axial midpoint of the upper face of this voxel. The row coordinates of the
      // fetches stay those of the reference voxel
      const float3 pNew = projectToDetectorPlane(CMFLOAT3(dV.x, dV.y, dV.z + (CFLOAT(zz) + .5f) * d_d.z), s, d3, crossP, upperPart);
      const float yNew = dot(pNew, normY) + d_dPitch.y / 2.f;
#else
      const float yNew = yHi0 + CFLOAT(zz) * yStep;
#endif
      if (yFlip) {
        Dy = Ay;
        Ay = yNew;
        B = A;
        D = C;
        coordA = CMFLOAT3(AxN, Ay * invKoko.y, dz);
        coordC = CMFLOAT3(DxN, Ay * invKoko.y, dz);
#if defined(METAL)
        A = d_IImage.sample(sampler2, coordA).r;
        C = d_IImage.sample(sampler2, coordC).r;
#elif defined(CUDA) || defined(HIP)
        A = BP5FETCH(d_IImage, coordA, kk);
        C = BP5FETCH(d_IImage, coordC, kk);
#else
        A = BP5FETCH(d_IImage, coordA, kk);
        C = BP5FETCH(d_IImage, coordC, kk);
#endif
      } else {
        Ay = Dy;
        Dy = yNew;
        A = B;
        C = D;
        coordB = CMFLOAT3(AxN, Dy * invKoko.y, dz);
        coordD = CMFLOAT3(DxN, Dy * invKoko.y, dz);
#if defined(METAL)
        B = d_IImage.sample(sampler2, coordB).r;
        D = d_IImage.sample(sampler2, coordD).r;
#elif defined(CUDA) || defined(HIP)
        B = BP5FETCH(d_IImage, coordB, kk);
        D = BP5FETCH(d_IImage, coordD, kk);
#else
        B = BP5FETCH(d_IImage, coordB, kk);
        D = BP5FETCH(d_IImage, coordD, kk);
#endif
      }
#else
#ifdef HELICAL
      // Only the height changes in the axial direction
      Ay = tLU * vLU.z + zOffset;
      Dy = tRD * vRD.z + zOffset;
#else
      tLU = upperPart / (dot(-vLU, crossP));
      tRD = upperPart / (dot(-vRD, crossP));
#ifdef USEMAD
      pLU = FMAD3(vLU, tLU, s);
      pRD = FMAD3(vRD, tRD, s);
#else
      pLU = vLU * tLU + s;
      pRD = vRD * tRD + s;
#endif
      pRD -= d3;
      pLU -= d3;
      Ay = dot(pLU, normY) + d_dPitch.y / 2.f;
      Dy = dot(pRD, normY) + d_dPitch.y / 2.f;
#endif
      if (Dy > Ay) {
        const float yA = Ay;
        Ay = Dy;
        Dy = yA;
        B = A;
        D = C;
        coordA = CMFLOAT3(AxN, Ay * invKoko.y, dz);
        coordC = CMFLOAT3(DxN, Ay * invKoko.y, dz);
#if defined(METAL)
        A = d_IImage.sample(sampler2, coordA).r;
        C = d_IImage.sample(sampler2, coordC).r;
#elif defined(CUDA) || defined(HIP)
        A = BP5FETCH(d_IImage, coordA, kk);
        C = BP5FETCH(d_IImage, coordC, kk);
#else
        A = BP5FETCH(d_IImage, coordA, kk);
        C = BP5FETCH(d_IImage, coordC, kk);
#endif
      } else {
        A = B;
        C = D;
        coordB = CMFLOAT3(AxN, Dy * invKoko.y, dz);
        coordD = CMFLOAT3(DxN, Dy * invKoko.y, dz);
#if defined(METAL)
        B = d_IImage.sample(sampler2, coordB).r;
        D = d_IImage.sample(sampler2, coordD).r;
#elif defined(CUDA) || defined(HIP)
        B = BP5FETCH(d_IImage, coordB, kk);
        D = BP5FETCH(d_IImage, coordD, kk);
#else
        B = BP5FETCH(d_IImage, coordB, kk);
        D = BP5FETCH(d_IImage, coordD, kk);
#endif
      }
#endif
#if defined(FDK) && !defined(CENTERFOOTPRINT)
      const float fdkLenY = (Ay - Dy) / d_dPitch.y;
#ifdef PITCHFOOTPRINT
      const float fdkArea = fdkLenX * fdkLenY * areaFactor;
#else
      const float fdkArea = fdkLenX * fdkLenY;
#endif
      kerroin = fdkArea > 0.f ? fdkW / fdkArea : 0.f;
#endif
      const float AyN2 = Ay * invKoko.y;
      const float DyN2 = Dy * invKoko.y;
#ifdef OFFSET
      // Differences along the column direction at the same row coordinate are formed
      // first. When the footprint lies outside the detector the two fetches of each
      // pair are equal, so the result is exactly zero. The pairwise differences also
      // reduce the rounding error of the float32 integral image.
      apu = ((A - B) - (C - D)) * w;
#else
      // Differences along the column direction at the same row coordinate are formed
      // first. When the footprint lies outside the detector the two fetches of each
      // pair are equal, so the result is exactly zero. The pairwise differences also
      // reduce the rounding error of the float32 integral image.
      apu = ((A - B) - (C - D));
#endif
#ifdef PITCHFOOTPRINT
      apu *= areaFactor;
#endif
#if defined(MEANDISTANCEBP) || defined(HELICAL)
      // AxN/DxN (row axis) are unchanged within this zz loop -- only the
      // column-axis (y) bounds move per z-step -- so rowLenClip (computed
      // above) is reused and only the column length is recomputed here.
      const float colLenClip2 =
          FMIN(FMAX(AyN2 * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols)) -
          FMIN(FMAX(DyN2 * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols));
#endif
#ifdef MEANDISTANCEBP
#ifdef PITCHFOOTPRINT
      const float clippedArea2 = FABS(rowLenClip) * FABS(colLenClip2) * areaFactor;
#else
      const float clippedArea2 = FABS(rowLenClip) * FABS(colLenClip2);
#endif
      if (clippedArea2 > 0.f) {
#ifdef OFFSET
        apu += d_meanV[kk] * clippedArea2 * w;
#else
        apu += d_meanV[kk] * clippedArea2;
#endif
      }
#endif
      if (apu != 0.f) {
        temp[zz] += apu * kerroin;
      }
      if (no_norm == 0u) {
#if !defined(MEANDISTANCEBP) && !defined(HELICAL)
        const float colLenClip2 =
            FMIN(FMAX(AyN2 * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols)) -
            FMIN(FMAX(DyN2 * texWidthCol - 0.5f, 0.f), CFLOAT(d_nCols));
#endif
        float wS = kerroin * FABS(rowLenClip) * FABS(colLenClip2);
#ifdef OFFSET
        wS *= w;
#endif
#ifdef PITCHFOOTPRINT
        wS *= areaFactor;
#endif
        wSum[zz] += wS;
      }
    }
  }
  // Start fastPDHG computations
#ifdef FASTPDHG // START FASTPDHG
    if (fastStep != 0u) {
#if defined(MASKBP) && defined(MASKBP3D) && NVOXELS5 > 1
        // The fused update has no mask, so the values of the masked voxels of this thread are stored here and restored after the update
        float keepOSEM[NVOXELS5];
#if FASTALG == 0
        float keepU[NVOXELS5];
#endif
        float keepSumm[NVOXELS5];
        {
            size_t idxK = idx;
            for (int zz = 0; zz < maxZZ5; zz++) {
                if (!maskOn5[zz]) {
                    keepOSEM[zz] = d_forw[idxK + fastImOffset];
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
        fastPDHGUpdate(temp, wSum, i, idx, d_N, NVOXELS5, no_norm, ii,
            fastImOffset, fastPriorZOffset,
#if FASTALG == 0
            d_U,
#endif
            d_forw, d_Summ,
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
#if defined(MASKBP) && defined(MASKBP3D) && NVOXELS5 > 1
        {
            size_t idxK = idx;
            for (int zz = 0; zz < maxZZ5; zz++) {
                if (!maskOn5[zz]) {
                    d_forw[idxK + fastImOffset] = keepOSEM[zz];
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
  for (int zz = 0; zz < maxZZ5; zz++) {
#if defined(MASKBP) && defined(MASKBP3D)
    // Masked voxels are left as they are
    if (maskOn5[zz]) {
#endif
    d_forw[idx] = temp[zz];
    if (no_norm == 0u)
      d_Summ[idx] = wSum[zz];
#if defined(MASKBP) && defined(MASKBP3D)
    }
#endif
    idx += d_N.y * d_N.x;
  }
#endif
}
#endif
