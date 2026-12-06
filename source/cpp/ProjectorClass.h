/******************************************************************************************************************************************
* Class object for forward and backward projections. Combined OpenCL, CUDA/HIP, and Metal version.
*
* Select the backend with the CUDA, HIP, METAL, or OPENCL preprocessor definition.
*
* Copyright (C) 2022-2026 Ville-Veikko Wettenhovi, Niilo Saarlemo
*
* This program is free software: you can redistribute it and/or modify  it under the terms of the GNU General Public License as published 
* by the Free Software Foundation, either version 3 of the License, or  (at your option) any later version.
*
* This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the  GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License  along with this program. If not, see <https://www.gnu.org/licenses/>.
******************************************************************************************************************************************/
#pragma once
#if !defined(CUDA) && !defined(HIP) && !defined(METAL) && !defined(OPENCL)
#define OPENCL
#endif
#include "structs.h"
#if defined(OPENCL) && !defined(CL_DEVICE_GFXIP_MAJOR_AMD)
#define CL_DEVICE_GFXIP_MAJOR_AMD 0x404A
#endif
#include <array>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <fstream>

#include <memory>
#include <cstdio>
#include <cstdint>
#include <sys/stat.h>
#if defined(CUDA) || defined(HIP)
#if defined(_WIN32)
#include <direct.h>
#include <process.h>
#else
#include <unistd.h>
#include <sys/types.h>
#endif
#endif


#include <string>


// ======== OpenCL / CUDA / Metal compatibility aliases and macros ========
struct EmptyTextureArray {};
#if defined(CUDA) || defined(HIP)
using STATUS_t = CUresult;
using KERNELHANDLE_t = CUfunction;
using PROGRAMHANDLE_t = CUmodule;
using INT32_t = int;
using UINT32_t = unsigned int;
using WORKRANGE_t = std::array<UINT32_t, 3>;
using INT64_t = int64_t;
using UINT64_t = uint64_t;
using FLOAT2_t = float2;
using FLOAT3_t = float3;
using INT3_t = int3;
using UINT2_t = uint2;
using UCHAR_t = unsigned char;
using DEVBUFF_t = CUdeviceptr;
using AFDEVBUFF_t = CUdeviceptr*;
using TEX2D_t = CUtexObject;
using TEX3D_t = CUtexObject;
using TEXARRAY_t = CUarray;
#define SUCCESS_VALUE CUDA_SUCCESS
#elif defined(METAL)
using STATUS_t = int;
using KERNELHANDLE_t = NS::SharedPtr<MTL::ComputePipelineState>;
using PROGRAMHANDLE_t = NS::SharedPtr<MTL::Library>;
using INT32_t = int;
using UINT32_t = unsigned int;
using WORKRANGE_t = std::array<UINT32_t, 3>;
using INT64_t = int64_t;
using UINT64_t = uint64_t;
using FLOAT2_t = simd::float2;
using FLOAT3_t = simd::float3;
using INT3_t = simd::int3;
using UINT2_t = simd::uint2;
using UCHAR_t = unsigned char;
using DEVBUFF_t = NS::SharedPtr<MTL::Buffer>;
using AFDEVBUFF_t = NS::SharedPtr<MTL::Buffer>;
using TEX2D_t = NS::SharedPtr<MTL::Texture>;
using TEX3D_t = NS::SharedPtr<MTL::Texture>;
using TEXARRAY_t = EmptyTextureArray;
#define SUCCESS_VALUE 0
#elif defined(OPENCL)
using STATUS_t = cl_int;
using KERNELHANDLE_t = cl::Kernel;
using PROGRAMHANDLE_t = cl::Program;
using INT32_t = cl_int;
using UINT32_t = cl_uint;
using WORKRANGE_t = cl::NDRange;
using INT64_t = cl_long;
using UINT64_t = cl_ulong;
using FLOAT2_t = cl_float2;
using FLOAT3_t = cl_float3;
using INT3_t = cl_int3;
using UINT2_t = cl_uint2;
using UCHAR_t = cl_uchar;
using DEVBUFF_t = cl::Buffer;
using AFDEVBUFF_t = cl::Buffer;
using TEX2D_t = cl::Image2D;
using TEX3D_t = cl::Image3D;
using TEXARRAY_t = EmptyTextureArray;
#define SUCCESS_VALUE CL_SUCCESS
#endif
// Define one vector load format
#if defined(CUDA) || defined(HIP) || defined(METAL)
#define VEC_X(VEC) ((VEC).x)
#define VEC_Y(VEC) ((VEC).y)
#define VEC_Z(VEC) ((VEC).z)
#elif defined(OPENCL)
#define VEC_X(VEC) ((VEC).s[0])
#define VEC_Y(VEC) ((VEC).s[1])
#define VEC_Z(VEC) ((VEC).s[2])
#endif
// Kernel workgroup ranges, both 2D and 3D
#if defined(CUDA) || defined(HIP) || defined(METAL)
#define SET_RANGE2(RANGE, X, Y) do { \
	(RANGE)[0] = static_cast<UINT32_t>(X); \
	(RANGE)[1] = static_cast<UINT32_t>(Y); \
	(RANGE)[2] = 1U; \
} while(0)
#define SET_RANGE3(RANGE, X, Y, Z) do { \
	(RANGE)[0] = static_cast<UINT32_t>(X); \
	(RANGE)[1] = static_cast<UINT32_t>(Y); \
	(RANGE)[2] = static_cast<UINT32_t>(Z); \
} while(0)
#elif defined(OPENCL)
#define SET_RANGE2(RANGE, X, Y) do { \
	(RANGE) = cl::NDRange(static_cast<size_t>(X), static_cast<size_t>(Y)); \
} while(0)
#define SET_RANGE3(RANGE, X, Y, Z) do { \
	(RANGE) = cl::NDRange(static_cast<size_t>(X), static_cast<size_t>(Y), static_cast<size_t>(Z)); \
} while(0)
#endif
#if defined(CUDA) || defined(HIP)
#define SET_LAUNCH_RANGE3(RANGE, X, Y, Z, LOCAL_RANGE) \
	SET_RANGE3((RANGE), ((X) / (LOCAL_RANGE)[0]), ((Y) / (LOCAL_RANGE)[1]), ((Z) / (LOCAL_RANGE)[2]))
#elif defined(OPENCL) || defined(METAL)
#define SET_LAUNCH_RANGE3(RANGE, X, Y, Z, LOCAL_RANGE) SET_RANGE3((RANGE), (X), (Y), (Z))
#endif
#define SET_RANGE_Z(RANGE, Z) SET_RANGE3((RANGE), (RANGE)[0], (RANGE)[1], (Z))
// Get kernels
#if defined(CUDA) || defined(HIP)
#define GET_KERNEL(KVAR, PROG, NAME) status = cuModuleGetFunction(&KVAR, PROG, NAME)
#define KCHECK(MSG) CUDA_CHECK(status, MSG, status)
#elif defined(METAL)
#define GET_KERNEL(KVAR, PROG, NAME) do { \
	NS::Error* metalKernelError = nullptr; \
	NS::SharedPtr<MTL::Function> metalFunction; \
	if (!(PROG)) { \
		status = -1; \
		mexPrintBase("Metal library for function '%s' is empty\n", (NAME)); \
	} else { \
		metalFunction = NS::TransferPtr((PROG)->newFunction(NS::String::string((NAME), NS::ASCIIStringEncoding))); \
	} \
	if (!metalFunction) { \
		status = -1; \
		if (PROG) { \
			mexPrintBase("Metal function '%s' was not found in the compiled library\n", (NAME)); \
		} \
	} else { \
		(KVAR) = NS::TransferPtr(mtlDevice->newComputePipelineState(metalFunction.get(), &metalKernelError)); \
		status = (KVAR).get() ? SUCCESS_VALUE : -1; \
	} \
	if (status != SUCCESS_VALUE && metalFunction) { \
		const char* metalMsg = (metalKernelError && metalKernelError->localizedDescription()) \
			? metalKernelError->localizedDescription()->utf8String() : "unknown Metal pipeline error"; \
		mexPrintBase("Metal pipeline creation failed: %s\n", metalMsg); \
	} \
} while(0)
#define KCHECK(MSG) CHECK(status, MSG, status)
#elif defined(OPENCL)
#define GET_KERNEL(KVAR, PROG, NAME) KVAR = cl::Kernel(PROG, NAME, &status)
#define KCHECK(MSG) OCL_CHECK(status, MSG, -1)
#endif
// Get the kernel and check that it loaded
#define CREATE_KERNEL(KVAR, PROG, NAME, MSG) GET_KERNEL(KVAR, PROG, NAME); KCHECK(MSG)
// Unified status check (uses the backend success code); replaces paired CUDA_CHECK / OCL_CHECK
#define CHECK(STATUS, MSG, RETURN) do { if ((STATUS) != SUCCESS_VALUE) { getErrorString(STATUS); mexPrint(MSG); return RETURN; } } while(0)
// Allocate a device buffer. FLAGS is the OpenCL cl_mem_flags (ignored by CUDA, which has no
// context/flags). Host pointer is always NULL here (data is written separately)
// SIZE is the number of bytes to allocate in BUF
#if defined(CUDA) || defined(HIP)
#define ALLOC_BUFFER(BUF, FLAGS, SIZE) status = cuMemAlloc(&BUF, SIZE)
#elif defined(METAL)
#define ALLOC_BUFFER(BUF, FLAGS, SIZE) do { \
	(BUF) = NS::TransferPtr(mtlDevice->newBuffer(static_cast<NS::UInteger>(SIZE), (MTL::ResourceOptions)MTL::ResourceStorageModeShared)); \
	status = (BUF).get() ? SUCCESS_VALUE : -1; \
} while(0)
#elif defined(OPENCL)
#define ALLOC_BUFFER(BUF, FLAGS, SIZE) BUF = cl::Buffer(CLContext, FLAGS, SIZE, NULL, &status)
#endif
// Upload SIZE bytes from host SRC into device buffer BUF (non-blocking/asynchronous on OpenCL)
#if defined(CUDA) || defined(HIP)
#define WRITE_BUFFER(BUF, SIZE, SRC) status = cuMemcpyHtoD(BUF, SRC, SIZE)
#elif defined(METAL)
#define WRITE_BUFFER(BUF, SIZE, SRC) status = writeDeviceBuffer(BUF, SRC, SIZE)
#elif defined(OPENCL)
#define WRITE_BUFFER(BUF, SIZE, SRC) status = CLCommandQueue[0].enqueueWriteBuffer(BUF, CL_FALSE, 0, SIZE, SRC)
#endif
// Queue/stream synchronization
#if defined(CUDA) || defined(HIP)
#define FINISH_QUEUE(STATUS, MSG, RETURN) do { (STATUS) = cuCtxSynchronize(); CHECK((STATUS), MSG, RETURN); } while(0)
#elif defined(METAL)
#define FINISH_QUEUE(STATUS, MSG, RETURN) do { (STATUS) = SUCCESS_VALUE; } while(0)
#elif defined(OPENCL)
#define FINISH_QUEUE(STATUS, MSG, RETURN) do { (STATUS) = CLCommandQueue[0].finish(); CHECK((STATUS), MSG, RETURN); } while(0)
#endif
#if defined(CUDA) || defined(HIP)
using TimerPoint = CUevent;
#define INIT_TIMER(START, END) do { cuEventCreate(&(START), CU_EVENT_DEFAULT); cuEventCreate(&(END), CU_EVENT_DEFAULT); } while(0)
#define START_TIMER(START) cuEventRecord((START), CLCommandQueue[0])
#define STOP_TIMER(END) cuEventRecord((END), CLCommandQueue[0])
#define PRINT_TIMER(START, END, MSG) do { \
	cuEventSynchronize((END)); \
	float seconds = 0.f; \
	cuEventElapsedTime(&seconds, (START), (END)); \
	seconds /= 1000.f; \
	mexPrintBase(MSG, seconds); \
} while(0)
#elif defined(OPENCL) || defined(METAL)
using TimerPoint = std::chrono::steady_clock::time_point;
#define INIT_TIMER(START, END) do {} while(0)
#define START_TIMER(START) do { (START) = std::chrono::steady_clock::now(); } while(0)
#define STOP_TIMER(END) do { (END) = std::chrono::steady_clock::now(); } while(0)
#define PRINT_TIMER(START, END, MSG) do { \
	const std::chrono::duration<double> seconds = (END) - (START); \
	mexPrintBase(MSG, seconds.count()); \
} while(0)
#endif
#if defined(CUDA) || defined(HIP)
#define BACKEND_TEXTURE_POINT CUfilter_mode::CU_TR_FILTER_MODE_POINT
#define BACKEND_TEXTURE_LINEAR CUfilter_mode::CU_TR_FILTER_MODE_LINEAR
#define BACKEND_TEXTURE_DEFAULT_FLAGS 0
#define BACKEND_TEXTURE_READ_AS_INTEGER CU_TRSF_READ_AS_INTEGER
#define BACKEND_TEXTURE_NORMALIZED CU_TRSF_NORMALIZED_COORDINATES
#elif defined(METAL) ||  defined(OPENCL)
#define BACKEND_TEXTURE_POINT 0
#define BACKEND_TEXTURE_LINEAR 0
#define BACKEND_TEXTURE_DEFAULT_FLAGS 0
#define BACKEND_TEXTURE_READ_AS_INTEGER 0
#define BACKEND_TEXTURE_NORMALIZED 0
#endif
#if defined(CUDA) || defined(HIP)
#define RESIZE_TEXTURE_VECTOR(TEXTURES, ARRAYS, SIZE) do { (TEXTURES).resize(SIZE); (ARRAYS).resize(SIZE); } while(0)
#define RESIZE_TEXTURE_ARRAY(ARRAYS, SIZE) do { (ARRAYS).resize(SIZE); } while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
	const auto textureSpec = cudaFloatTextureSpec((Y_DIM), (X_DIM), (DEPTH), (FILTER), (FLAGS)); \
	status = createCudaTexture3DFromHost((TEX), (ARRAY), (SRC), textureSpec); \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
	const auto textureSpec = cudaFloatTextureSpec((Y_DIM), (X_DIM), (DEPTH), (FILTER), (FLAGS)); \
	status = createCudaTexture3DFromDevice((TEX), (ARRAY), reinterpret_cast<CUdeviceptr>(SRC), textureSpec); \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_EMPTY(TEX, ARRAY, WIDTH, HEIGHT, DEPTH) do { \
	status = SUCCESS_VALUE; \
} while(0)
// Mask call sites pass x/Nx first and y/Ny second; CUDA texture specs take height before width.
#define CREATE_MASK_TEXTURE2D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, FLAGS) do { \
	const auto textureSpec = cudaMaskTextureSpec((Y_DIM), (X_DIM), 1, (FLAGS)); \
	status = createCudaTexture2DFromHost((TEX), (ARRAY), (SRC), textureSpec); \
} while(0)
#define CREATE_MASK_TEXTURE3D_FROM_HOST(TEX, TEX3D, ARRAY, SRC, X_DIM, Y_DIM, VIEW_DEPTH, COPY_DEPTH, ARRAY_DEPTH, FLAGS) do { \
	auto textureSpec = cudaMaskTextureSpec((Y_DIM), (X_DIM), (VIEW_DEPTH), (FLAGS)); \
	textureSpec.copyDepth = (COPY_DEPTH); \
	textureSpec.arrayDepth = (ARRAY_DEPTH); \
	status = createCudaTexture3DFromHost((TEX), (ARRAY), (SRC), textureSpec); \
} while(0)
#elif defined(METAL)
#define RESIZE_TEXTURE_VECTOR(TEXTURES, ARRAYS, SIZE) do { (TEXTURES).resize(SIZE); } while(0)
#define RESIZE_TEXTURE_ARRAY(ARRAYS, SIZE) do { } while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
	(TEX) = createMetalFloatTextureFromHost((SRC), metalTextureSpec((X_DIM), (Y_DIM), (DEPTH), true)); \
	status = (TEX).get() ? SUCCESS_VALUE : -1; \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
    const auto textureSpec = metalTextureSpec((X_DIM), (Y_DIM), (DEPTH), true); \
    if (!(TEX) || (TEX)->width() != textureSpec.width || (TEX)->height() != textureSpec.height || (TEX)->depth() != textureSpec.depth) \
        (TEX) = createMetalFloatTextureEmpty(textureSpec); \
    status = copyMetalBufferToTexture((SRC), (TEX), textureSpec); \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_EMPTY(TEX, ARRAY, WIDTH, HEIGHT, DEPTH) do { \
	(TEX) = createMetalFloatTextureEmpty(metalTextureSpec((WIDTH), (HEIGHT), (DEPTH), true)); \
	status = (TEX).get() ? SUCCESS_VALUE : -1; \
} while(0)
#define CREATE_MASK_TEXTURE2D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, FLAGS) do { \
	(TEX) = createMetalMaskTextureFromHost((SRC), metalTextureSpec((X_DIM), (Y_DIM), 1, false)); \
	status = (TEX).get() ? SUCCESS_VALUE : -1; \
} while(0)
#define CREATE_MASK_TEXTURE3D_FROM_HOST(TEX, TEX3D, ARRAY, SRC, X_DIM, Y_DIM, VIEW_DEPTH, COPY_DEPTH, ARRAY_DEPTH, FLAGS) do { \
	(TEX) = createMetalMaskTextureFromHost((SRC), metalTextureSpec((X_DIM), (Y_DIM), (VIEW_DEPTH), true)); \
	status = (TEX).get() ? SUCCESS_VALUE : -1; \
} while(0)
#elif defined(OPENCL)
#define RESIZE_TEXTURE_VECTOR(TEXTURES, ARRAYS, SIZE) do { (TEXTURES).resize(SIZE); } while(0)
#define RESIZE_TEXTURE_ARRAY(ARRAYS, SIZE) do { } while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
	(TEX) = TEX3D_t(CLContext, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, format, (X_DIM), (Y_DIM), (DEPTH), 0, 0, const_cast<void*>(static_cast<const void*>(SRC)), &status); \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(TEX, ARRAY, SRC, X_DIM, Y_DIM, DEPTH, FILTER, FLAGS) do { \
	cl::detail::size_t_array textureRegion = { (X_DIM), (Y_DIM), (DEPTH) }; \
	(TEX) = TEX3D_t(CLContext, CL_MEM_READ_ONLY, format, (X_DIM), (Y_DIM), (DEPTH), 0, 0, NULL, &status); \
	OCL_CHECK(status, "Image creation failed\n", -1); \
	status = CLCommandQueue[0].enqueueCopyBufferToImage((SRC), (TEX), 0, origin, textureRegion); \
	OCL_CHECK(status, "Image copy failed\n", -1); \
} while(0)
#define CREATE_FLOAT_TEXTURE3D_EMPTY(TEX, ARRAY, WIDTH, HEIGHT, DEPTH) do { \
	(TEX) = TEX3D_t(CLContext, CL_MEM_READ_ONLY, format, (WIDTH), (HEIGHT), (DEPTH), 0, 0, NULL, &status); \
} while(0)
#define CREATE_MASK_TEXTURE2D_FROM_HOST(TEX, ARRAY, SRC, X_DIM, Y_DIM, FLAGS) do { \
	(TEX) = TEX2D_t(CLContext, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, formatMask, (X_DIM), (Y_DIM), 0, const_cast<void*>(static_cast<const void*>(SRC)), &status); \
} while(0)
#define CREATE_MASK_TEXTURE3D_FROM_HOST(TEX, TEX3D, ARRAY, SRC, X_DIM, Y_DIM, VIEW_DEPTH, COPY_DEPTH, ARRAY_DEPTH, FLAGS) do { \
	(TEX3D) = TEX3D_t(CLContext, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, formatMask, (X_DIM), (Y_DIM), (VIEW_DEPTH), 0, 0, const_cast<void*>(static_cast<const void*>(SRC)), &status); \
} while(0)
#endif
// Append one kernel argument VAR. CUDA pushes its address into the argument vector VEC; OpenCL
// sets it on KERNEL at the running index IDX, reporting any error inline via getErrorString.
#if defined(CUDA) || defined(HIP)
#define KARG(VEC, KERNEL, IDX, VAR) VEC.emplace_back(const_cast<void*>(static_cast<const void*>(&(VAR))))
#define KARG_SCALAR(VEC, KERNEL, IDX, VAR) KARG(VEC, KERNEL, IDX, VAR)
#define KARG_METAL_SLOT(IDX, SLOT) do {} while(0)
#elif defined(METAL)
#define KARG(VEC, KERNEL, IDX, VAR) metalSetKernelArg(encoder, (IDX), (VAR))
#define KARG_SCALAR(VEC, KERNEL, IDX, VAR) do {} while(0)
#define KARG_METAL_SLOT(IDX, SLOT) do { (IDX) = static_cast<UINT32_t>(SLOT); } while(0)
#elif defined(OPENCL)
#define KARG(VEC, KERNEL, IDX, VAR) getErrorString(KERNEL.setArg(IDX++, VAR))
#define KARG_SCALAR(VEC, KERNEL, IDX, VAR) KARG(VEC, KERNEL, IDX, VAR)
#define KARG_METAL_SLOT(IDX, SLOT) do {} while(0)
#endif
#if defined(CUDA) || defined(HIP) || defined(METAL)
#define ADD_OPT(OPTS, FLAG) OPTS.push_back(FLAG)
#elif defined(OPENCL)
#define ADD_OPT(OPTS, FLAG) OPTS += " " FLAG
#endif
// Build option selecting the forward projection. hipRTC force-includes hiprtc_runtime.h, which
// uses FP as a type name, so a command-line -DFP breaks that header. HIP passes -DOMEGA_FP
// instead; general_opencl_functions.h maps it back to FP after the hipRTC prelude.
#if defined(HIP)
#define FP_FLAG "-DOMEGA_FP"
#else
#define FP_FLAG "-DFP"
#endif
// Append an integer-valued build option "FLAG=VALUE". CUDA stores the formatted std::string
// directly in the (std::string) options vector; OpenCL appends it to the options string.
#if defined(CUDA) || defined(HIP) || defined(METAL)
#define ADD_OPT_INT(OPTS, FLAG, VALUE) OPTS.push_back(FLAG "=" + std::to_string(VALUE))
#elif defined(OPENCL)
#define ADD_OPT_INT(OPTS, FLAG, VALUE) OPTS += (" " FLAG "=" + std::to_string(VALUE))
#endif
#if defined(CUDA) || defined(HIP)
#define BACKEND_STR "CUDA"
#define BUILD_SUCCESS_VALUE NVRTC_SUCCESS
#elif defined(METAL)
#define BACKEND_STR "Metal"
#define BUILD_SUCCESS_VALUE SUCCESS_VALUE
#elif defined(OPENCL)
#define BACKEND_STR "OpenCL"
#define BUILD_SUCCESS_VALUE SUCCESS_VALUE
#endif
// ================================================================

#if defined(METAL)
#define SET_KERNEL_ARG_BYTES(kernel, bytes, size, index) (kernel)->setBytes((const void*)&(bytes), (NS::UInteger)(size), (index))

inline void metalSetKernelArg(const NS::SharedPtr<MTL::ComputeCommandEncoder>& encoder, UINT32_t& index, const DEVBUFF_t& buffer) {
	encoder->setBuffer(buffer.get(), 0, static_cast<NS::UInteger>(index++));
}

inline void metalSetKernelArg(const NS::SharedPtr<MTL::ComputeCommandEncoder>& encoder, UINT32_t& index, const TEX3D_t& texture) {
	encoder->setTexture(texture.get(), static_cast<NS::UInteger>(index++));
}

template <typename T>
inline void metalSetKernelArg(const NS::SharedPtr<MTL::ComputeCommandEncoder>& encoder, UINT32_t& index, const T& value) {
	encoder->setBytes(&value, static_cast<NS::UInteger>(sizeof(T)), static_cast<NS::UInteger>(index++));
}

inline NS::SharedPtr<NS::Dictionary> makeMetalPreprocessorMacros(const std::vector<std::string>& options) {
	std::vector<NS::Object*> keys;
	std::vector<NS::Object*> values;
	keys.reserve(options.size());
	values.reserve(options.size());
	for (const std::string& option : options) {
		if (option.rfind("-D", 0) != 0)
			continue;
		const std::string body = option.substr(2);
		const size_t equals = body.find('=');
		const std::string key = equals == std::string::npos ? body : body.substr(0, equals);
		if (key.empty())
			continue;
		keys.push_back(NS::String::string(key.c_str(), NS::UTF8StringEncoding));
		if (equals == std::string::npos)
			values.push_back(NS::Number::number(1));
		else {
			const std::string value = body.substr(equals + 1);
			char* endPtr = nullptr;
			const unsigned long long numericValue = std::strtoull(value.c_str(), &endPtr, 10);
			if (endPtr && *endPtr == '\0')
				values.push_back(NS::Number::number(numericValue));
			else
				values.push_back(NS::String::string(value.c_str(), NS::UTF8StringEncoding));
		}
	}
	return NS::RetainPtr(NS::Dictionary::dictionary(
		const_cast<NS::Object* const*>(values.data()),
		const_cast<NS::Object* const*>(keys.data()),
		static_cast<NS::UInteger>(keys.size())));
}

#endif

// Default work-group size of the list-mode (and index-based) projectors. The events are unsorted, so 128 is a poor size. 32 is the best on
// wave32 devices (NVIDIA, Intel, RDNA, Apple). The wave64 AMD GPUs (GCN/CDNA) are fastest with 512 for projector type 1 (FPType and BPType 1),
// the other projector types keep the defaults they had before: 128 for types 2 and 3 (BPType 1-3) and 64 for type 4.
// A user-supplied local_size always wins. Same rule as in the Python operator (_listmodeLocalSize in init.py)
// HIP: gcnArchName without the feature suffixes (e.g. gfx90a:sramecc+:xnack-): gfx + 3 characters (gfx803, gfx90a, gfx942) is wave64,
// gfx + 4 characters (gfx1030, gfx1100) is wave32. Anything unparsable is wave32
inline bool isWave64HipArch(const char* archName) {
	if (archName == nullptr)
		return false;
	std::string arch(archName);
	arch = arch.substr(0, arch.find(':'));
	if (arch.size() < 3 || arch.compare(0, 3, "gfx") != 0)
		return false;
	const std::string code = arch.substr(3);
	for (size_t ii = 0; ii < code.size(); ii++)
		if (!std::isxdigit(static_cast<unsigned char>(code[ii])))
			return false;
	return code.size() == 3;
}

// OpenCL: AMD with CL_DEVICE_GFXIP_MAJOR_AMD (cl_amd_device_attribute_query) below 10 is wave64. 0 means that the query failed
inline bool isWave64OpenCL(const std::string& vendor, const std::string& extensions, const unsigned int gfxipMajor) {
	return vendor == "Advanced Micro Devices, Inc." && extensions.find("cl_amd_device_attribute_query") != std::string::npos
		&& gfxipMajor > 0U && gfxipMajor < 10U;
}

// The device limit (maximum work-group size, 0 if unknown) caps the size, the OpenCL kernels have a fixed reqd_work_group_size
inline size_t listmodeLocalSize(const bool wave64, const size_t deviceLimit, const int FPType, const int BPType) {
	size_t localSize = 32ULL;
	if (wave64) {
		if (FPType == 1 && BPType == 1)
			localSize = 512ULL;
		else
			localSize = (BPType >= 1 && BPType <= 3) ? 128ULL : 64ULL;
	}
	if (deviceLimit > 0ULL && localSize > deviceLimit)
		localSize = deviceLimit;
	return localSize;
}

/// <summary>
/// Class object for forward and backward projections. Combined OpenCL, CUDA/HIP, and Metal version
/// </summary>
class ProjectorClass {
	//private:
#if defined(METAL)
	// Keep Metal C++ autoreleased objects alive until the projector releases its SharedPtr members.
	NS::SharedPtr<NS::AutoreleasePool> autoreleasePool;
#endif
		// Local size
	size_t local_size[3];
	size_t local_sizePrior[3];
#if defined(CUDA) || defined(HIP)
	// Contents of general_opencl_functions.h. For CUDA/HIP this is handed to NVRTC/HIPRTC as an actual
	// header, so the kernel sources #include it rather than having it concatenated in front of them (as is
	// still done for OpenCL).
	std::string nvrtcKernelHeader;
	// Contents of opencl_functions_orth3D.h, supplied as a distinct header. Non-empty (and passed to
	// NVRTC/HIPRTC) only for the forward/backward projector programs that use it; empty for the auxiliary
	// kernels so it is not included in that build.
	std::string nvrtcOrthHeader;
#endif // END CUDA
	// Kernel input indices
	UINT32_t kernelInd_MRAMLA = 0;
	UINT32_t kernelIndFP = 0;
	UINT32_t kernelIndBP = 0;
	UINT32_t kernelIndFPSubIter = 0;
	UINT32_t kernelIndBPSubIter = 0;
	UINT32_t kernelIndSens = 0;
	FLOAT3_t ellipseCenter, ellipseRadii;
	// Crystal pitch
	FLOAT2_t dPitch;
	// Image dimensions
	INT3_t d_NOrig, d_NPrior;
	// Values to add to the global size to make it divisible by local size
	size_t erotus[3];
	size_t erotusPrior[3];
	size_t erotusPriorEFOV[3];
	size_t erotusSens[3];
	// Local and global sizes
	WORKRANGE_t local, global, localPrior, globalPrior, globalPriorEFOV;
	struct ResourceState {
		bool useBuffers = true;
		bool xC = false;
		bool yC = false;
		bool zC = false;
		bool V = false;
		bool TOF = false;
		bool eFOV = false;
		bool GGMRF = false;
		bool maskFP = false;
		bool maskBP = false;
		bool atten = false;
		bool attenM = false;
		bool norm = false;
		bool extra = false;
		bool raw = false;
		bool subInd = false;
		bool priorMask = false;
		// The prior kernels are built from useImages alone, while the ray-based projector kernels are forced to textures
		// (useBuffers is false there even with useImages = false), so the prior mask has its own flag
		bool priorMaskBuffer = false;
		int NLMRef = 0;
		bool BPIm = false;
		bool proj5Im = false;
		bool auxMod = false;
		bool FPMod = false;
		bool BPMod = false;
		bool SensMod = false;
		bool xFull = false;
		bool zFull = false;
		bool normSens = false;
		bool normSensLookup = false;
		bool offsetT = false;
		bool geom5 = false;
		bool projWindow = false;
		bool indexBased = false;
		bool TOFIndex = false;
		bool angle = false;
		bool rayShifts = false;
		bool odrtPSF = false;
		bool odrtPSFImage = false;
		int zType = -1;
		int xSteps = -1;
		int zSteps = -1;
		int nSteps = 0;
		int eSteps = 0;
		int lSteps = 0;
		int iSteps = 0;
		int TOFSteps = 0;
		int aSteps = 0;
		int oSteps = 0;
		int pwSteps = 0;
		int tSteps = 1;
		int attenSize = 0;
	};
	ResourceState memAlloc;

	template <typename K, typename T>
	inline K make_vec3(T a, T b, T c) {
		K apu;
		VEC_X(apu) = a;
		VEC_Y(apu) = b;
		VEC_Z(apu) = c;
		return apu;
	}

#if defined(OPENCL)
	bool constantBuffer = false;

	// Get the OpenCL context for the current platform
	STATUS_t clGetPlatformsContext(const uint32_t platform, cl::Context & context, std::vector<cl::CommandQueue>&commandQueues, 
		const std::vector<uint32_t>&usedDevices, std::vector<cl::Device>&devices) {
		STATUS_t status = SUCCESS_VALUE;

		// Get the number of platforms 
		std::vector<cl::Platform> platforms;
		status = cl::Platform::get(&platforms);
		OCL_CHECK(status, "\n", status);
		if (DEBUG) {
			mexPrintBase("platforms.size() = %u\n", platforms.size());
			mexEval();
		}

		if (platforms.size() == 0) {
			std::cerr << "No platforms available!" << std::endl;
			status = -1;
			return status;
		}
		if (platform >= platforms.size()) {
			std::cerr << "The specified platform number is greater than the available platform numbers!" << std::endl;
			status = -1;
			return status;
		}
		if (DEBUG) {
			mexPrintBase("platform = %u\n", platform);
			mexEval();
		}

		// Get context properties from the chosen platform
		cl_context_properties properties[] = { CL_CONTEXT_PLATFORM, reinterpret_cast <cl_context_properties>(platforms[platform]()), 0 };

		// Create context from the chosen platform
		// If a single device was selected (options.cpu_to_gpu_factor = 0), use GPU if possible
		context = cl::Context(CL_DEVICE_TYPE_ALL, properties, NULL, NULL, &status);
		OCL_CHECK(status, "\n", status);
		// Get device IDs
		std::vector<cl::Device> devices2;
		status = context.getInfo(CL_CONTEXT_DEVICES, &devices2);
		OCL_CHECK(status, "\n", status);
		devices.push_back(devices2[usedDevices[0]]);
		if (DEBUG) {
			mexPrintBase("devices.size() = %u\n", devices.size());
			mexPrintBase("devices[0] = %p\n", static_cast<void*>(devices[0]()));
			mexEval();
		}

		// Create the command queues
		// Enable out of order execution (devices can compute kernels at the same time)
		for (size_t i = 0; i < devices.size(); i++) {
			//commandQueues.push_back(cl::CommandQueue(context, devices[i], CL_QUEUE_OUT_OF_ORDER_EXEC_MODE_ENABLE, &status));
			commandQueues.push_back(cl::CommandQueue(context, devices[i], 0, &status));
			OCL_CHECK(status, "\n", status);
		}
		if (DEBUG) {
			mexPrintBase("commandQueues.size() = %u\n", commandQueues.size());
			mexEval();
		}

		for (UINT32_t i = 0; i < commandQueues.size(); i++) {
			commandQueues[i].finish();
		}

		return status;
	}
#endif // END CUDA

#if defined(CUDA) || defined(HIP)
	struct CudaTextureSpec {
		size_t height = 0;
		size_t width = 0;
		size_t arrayDepth = 1;
		size_t copyDepth = 1;
		size_t viewDepth = 1;
		size_t elementSize = sizeof(float);
		CUarray_format arrayFormat = CUarray_format::CU_AD_FORMAT_FLOAT;
		unsigned int channels = 1;
		CUresourceViewFormat viewFormat = CUresourceViewFormat::CU_RES_VIEW_FORMAT_FLOAT_1X32;
		CUfilter_mode filterMode = CUfilter_mode::CU_TR_FILTER_MODE_POINT;
		CUaddress_mode addressMode = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
		unsigned int flags = 0;
	};

	inline CudaTextureSpec cudaFloatTextureSpec(const size_t height, const size_t width, const size_t depth,
		const CUfilter_mode filterMode = CUfilter_mode::CU_TR_FILTER_MODE_POINT, const unsigned int flags = 0) const {
		CudaTextureSpec spec;
		spec.height = height;
		spec.width = width;
		spec.arrayDepth = depth;
		spec.copyDepth = depth;
		spec.viewDepth = depth;
		spec.filterMode = filterMode;
		spec.flags = flags;
		return spec;
	}

	inline CudaTextureSpec cudaMaskTextureSpec(const size_t height, const size_t width, const size_t depth,
		const unsigned int flags = CU_TRSF_READ_AS_INTEGER) const {
		CudaTextureSpec spec;
		spec.height = height;
		spec.width = width;
		spec.arrayDepth = depth;
		spec.copyDepth = depth;
		spec.viewDepth = depth;
		spec.elementSize = sizeof(uint8_t);
		spec.arrayFormat = CUarray_format::CU_AD_FORMAT_UNSIGNED_INT8;
		spec.viewFormat = CUresourceViewFormat::CU_RES_VIEW_FORMAT_UINT_1X8;
		spec.flags = flags;
		return spec;
	}

	inline STATUS_t createCudaTextureFromArray(TEX3D_t& texture, const TEXARRAY_t array, const CudaTextureSpec& spec, const bool is3D) const {
		CUDA_RESOURCE_DESC resDescLocal;
		CUDA_TEXTURE_DESC texDescLocal;
		CUDA_RESOURCE_VIEW_DESC viewDescLocal;
		std::memset(&resDescLocal, 0, sizeof(resDescLocal));
		std::memset(&texDescLocal, 0, sizeof(texDescLocal));
		std::memset(&viewDescLocal, 0, sizeof(viewDescLocal));

		resDescLocal.resType = CUresourcetype::CU_RESOURCE_TYPE_ARRAY;
		resDescLocal.res.array.hArray = array;
		texDescLocal.addressMode[0] = spec.addressMode;
		texDescLocal.addressMode[1] = spec.addressMode;
		if (is3D)
			texDescLocal.addressMode[2] = spec.addressMode;
		texDescLocal.filterMode = spec.filterMode;
		texDescLocal.flags = spec.flags;
		viewDescLocal.height = spec.height;
		viewDescLocal.width = spec.width;
		if (is3D)
			viewDescLocal.depth = spec.viewDepth;
		viewDescLocal.format = spec.viewFormat;
		return cuTexObjectCreate(&texture, &resDescLocal, &texDescLocal, &viewDescLocal);
	}

	inline STATUS_t createCudaTexture2DFromHost(TEX2D_t& texture, TEXARRAY_t& array, const void* source, const CudaTextureSpec& spec) const {
		CUDA_ARRAY_DESCRIPTOR arrDesc;
		std::memset(&arrDesc, 0, sizeof(arrDesc));
		arrDesc.Format = spec.arrayFormat;
		arrDesc.NumChannels = spec.channels;
		arrDesc.Height = spec.height;
		arrDesc.Width = spec.width;
		STATUS_t status = cuArrayCreate(&array, &arrDesc);
		if (status != CUDA_SUCCESS)
			return status;

		CUDA_MEMCPY2D copy;
		std::memset(&copy, 0, sizeof(copy));
		copy.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_HOST;
		copy.srcHost = source;
		copy.srcPitch = spec.width * spec.elementSize;
		copy.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
		copy.dstArray = array;
		copy.WidthInBytes = spec.width * spec.elementSize;
		copy.Height = spec.height;
		status = cuMemcpy2D(&copy);
		if (status != CUDA_SUCCESS)
			return status;
		return createCudaTextureFromArray(texture, array, spec, false);
	}

	inline STATUS_t createCudaTexture3DFromHost(TEX3D_t& texture, TEXARRAY_t& array, const void* source, const CudaTextureSpec& spec) const {
		CUDA_ARRAY3D_DESCRIPTOR_st arrDesc;
		std::memset(&arrDesc, 0, sizeof(arrDesc));
		arrDesc.Format = spec.arrayFormat;
		arrDesc.NumChannels = spec.channels;
		arrDesc.Height = spec.height;
		arrDesc.Width = spec.width;
		arrDesc.Depth = spec.arrayDepth;
		STATUS_t status = cuArray3DCreate(&array, &arrDesc);
		if (status != CUDA_SUCCESS)
			return status;

		CUDA_MEMCPY3D copy;
		std::memset(&copy, 0, sizeof(copy));
		copy.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_HOST;
		copy.srcHost = source;
		copy.srcPitch = spec.width * spec.elementSize;
		copy.srcHeight = spec.height;
		copy.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
		copy.dstArray = array;
		copy.WidthInBytes = spec.width * spec.elementSize;
		copy.Height = spec.height;
		copy.Depth = spec.copyDepth;
		status = cuMemcpy3D(&copy);
		if (status != CUDA_SUCCESS)
			return status;
		return createCudaTextureFromArray(texture, array, spec, true);
	}

	inline STATUS_t createCudaTexture3DFromDevice(TEX3D_t& texture, TEXARRAY_t& array, const CUdeviceptr source, const CudaTextureSpec& spec) const {
		CUDA_ARRAY3D_DESCRIPTOR_st arrDesc;
		std::memset(&arrDesc, 0, sizeof(arrDesc));
		arrDesc.Format = spec.arrayFormat;
		arrDesc.NumChannels = spec.channels;
		arrDesc.Height = spec.height;
		arrDesc.Width = spec.width;
		arrDesc.Depth = spec.arrayDepth;
		STATUS_t status = cuArray3DCreate(&array, &arrDesc);
		if (status != CUDA_SUCCESS)
			return status;

		// Enqueue on the projector stream so the copy is ordered with the producer of source and the kernels sampling the texture
		status = copyCudaArray3DFromDevice(array, source, spec, 0, 0, 0, 0, CLCommandQueue[0]);
		if (status != CUDA_SUCCESS)
			return status;
		return createCudaTextureFromArray(texture, array, spec, true);
	}

	// Creates a CUDA array and its texture without filling it
	inline STATUS_t createCudaTexture3DEmpty(TEX3D_t& texture, TEXARRAY_t& array, const CudaTextureSpec& spec) const {
		CUDA_ARRAY3D_DESCRIPTOR_st arrDesc;
		std::memset(&arrDesc, 0, sizeof(arrDesc));
		arrDesc.Format = spec.arrayFormat;
		arrDesc.NumChannels = spec.channels;
		arrDesc.Height = spec.height;
		arrDesc.Width = spec.width;
		arrDesc.Depth = spec.arrayDepth;
		STATUS_t status = cuArray3DCreate(&array, &arrDesc);
		if (status != CUDA_SUCCESS)
			return status;
		status = createCudaTextureFromArray(texture, array, spec, true);
		// Nothing is left behind when the texture cannot be made
		if (status != CUDA_SUCCESS) {
			cuArrayDestroy(array);
			array = nullptr;
		}
		return status;
	}

	// Whether the rotation image of the type-6 projector can be made on this device: a 3D float array with a linearly filtered texture
	// (unnormalized coordinates, clamped), as transferRotTex makes it. HIP refuses the linear filter of a 3D texture on gfx90a (MI200 series)
	// with hipErrorNotSupported (see the note of hipCreateTextureObject in the HIP texture management reference), while the point filtered
	// textures of the other projectors work there. The format and the filter decide it, not the size, so a small image is enough. errCode
	// gets the error of the failed creation
	inline bool rotTextureSupported(STATUS_t& errCode) const {
		TEX3D_t tex{};
		TEXARRAY_t arr{};
		const auto spec = cudaFloatTextureSpec(8, 8, 8, BACKEND_TEXTURE_LINEAR, BACKEND_TEXTURE_DEFAULT_FLAGS);
		errCode = createCudaTexture3DEmpty(tex, arr, spec);
		if (errCode != CUDA_SUCCESS) {
#if defined(HIP)
			// Every failed HIP call is also kept as the last error of the thread, which the next check of it (e.g. after a kernel launch) would
			// report instead
			(void)hipGetLastError();
#endif
			return false;
		}
		cuTexObjectDestroy(tex);
		cuArrayDestroy(arr);
		return true;
	}

	// Copies device memory into an already created CUDA array. srcHeight/srcDepth give the size of the
	// source, which may be only a band of the array, and dstX/dstY/dstZ where that band belongs (dstX in
	// elements, the width of the band is that of spec). When a
	// stream is given the copy is issued asynchronously on it (cuMemcpy3DAsync), otherwise it uses the
	// synchronous, legacy-stream cuMemcpy3D
	inline STATUS_t copyCudaArray3DFromDevice(TEXARRAY_t& array, const CUdeviceptr source, const CudaTextureSpec& spec,
		const size_t height = 0, const size_t depth = 0, const size_t dstY = 0, const size_t dstZ = 0, CUstream stream = nullptr, const size_t dstX = 0) const {
		const size_t h = height == 0 ? spec.height : height;
		const size_t d = depth == 0 ? spec.copyDepth : depth;
		CUDA_MEMCPY3D copy;
		std::memset(&copy, 0, sizeof(copy));
		copy.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
		copy.srcDevice = source;
		copy.srcPitch = spec.width * spec.elementSize;
		copy.srcHeight = h;
		copy.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
		copy.dstArray = array;
		copy.dstXInBytes = dstX * spec.elementSize;
		copy.dstY = dstY;
		copy.dstZ = dstZ;
		copy.WidthInBytes = spec.width * spec.elementSize;
		copy.Height = h;
		copy.Depth = d;
		if (stream != nullptr)
			return cuMemcpy3DAsync(&copy, stream);
		return cuMemcpy3D(&copy);
	}
#elif defined(METAL)
	struct MetalTextureSpec {
		NS::UInteger width = 0;
		NS::UInteger height = 0;
		NS::UInteger depth = 1;
		NS::UInteger elementSize = sizeof(float);
		MTL::PixelFormat pixelFormat = MTL::PixelFormat::PixelFormatR32Float;
		bool force3D = false;
		bool layered = false;

		// Keep a 2D array allocation when the shader will sample only layer zero.
		NS::UInteger arrayLength() const {
			return (std::max)(depth, NS::UInteger{2});
		}
	};

	inline MetalTextureSpec metalTextureSpec(const size_t width, const size_t height, const size_t depth, const bool force3D,
		const bool layered = false) const {
		MetalTextureSpec spec;
		spec.width = static_cast<NS::UInteger>(width);
		spec.height = static_cast<NS::UInteger>(height);
		spec.depth = static_cast<NS::UInteger>(depth);
		spec.force3D = force3D;
		spec.layered = layered;
		return spec;
	}

	inline TEX3D_t createMetalTexture(const MetalTextureSpec& spec) const {
		if (!mtlDevice || spec.width == 0 || spec.height == 0 || spec.depth == 0)
			return nullptr;

		const bool is3D = !spec.layered && (spec.force3D || spec.depth > 1);
		// Reject unsupported dimensions before calling Metal. Without this check MATLAB would crash instead of returning cleanly.
		constexpr NS::UInteger max2DDimension = 16384;
		constexpr NS::UInteger max3DDimension = 2048;
		const bool invalidDimensions = is3D
			? (spec.width > max3DDimension || spec.height > max3DDimension || spec.depth > max3DDimension)
			: (spec.width > max2DDimension || spec.height > max2DDimension ||
				(spec.layered && spec.depth > max3DDimension));
		if (invalidDimensions) {
			mexPrintBase("Requested Metal texture dimensions: %llu x %llu x %llu\n", static_cast<unsigned long long>(spec.width), static_cast<unsigned long long>(spec.height), static_cast<unsigned long long>(is3D || spec.layered ? spec.depth : 1));
			mexWarning("Metal 2D textures have a maximum dimension of 16384, 2D texture arrays have at most 2048 layers, and 3D textures have a maximum dimension of 2048. Reconstruction was stopped. Use buffers or reduce the size of the requested texture.");
			return nullptr;
		}
		NS::SharedPtr<MTL::TextureDescriptor> desc = NS::TransferPtr(MTL::TextureDescriptor::alloc()->init());
		if (spec.layered) {
			desc->setTextureType(MTL::TextureType2DArray);
			desc->setArrayLength(spec.arrayLength());
		}
		else
			desc->setTextureType(is3D ? MTL::TextureType3D : MTL::TextureType2D);
		desc->setPixelFormat(spec.pixelFormat);
		desc->setWidth(spec.width);
		desc->setHeight(spec.height);
		desc->setDepth(is3D ? spec.depth : 1);

		TEX3D_t texture =
			NS::TransferPtr(mtlDevice->newTexture(desc.get()));
		return texture;
	}

	inline TEX3D_t createMetalTextureFromHost(const void* source, const MetalTextureSpec& spec) const {
		if (!source)
			return nullptr;

		TEX3D_t texture = createMetalTexture(spec);
		if (!texture)
			return nullptr;

		const bool is3D = spec.force3D || spec.depth > 1;
		MTL::Region textureRegion(0, 0, 0, spec.width, spec.height, is3D ? spec.depth : 1);
		const NS::UInteger bytesPerRow = spec.width * spec.elementSize;
		const NS::UInteger bytesPerImage = bytesPerRow * spec.height;
		if (is3D)
			texture->replaceRegion(textureRegion, 0, 0, source, bytesPerRow, bytesPerImage);
		else
			texture->replaceRegion(textureRegion, 0, source, bytesPerRow);
		return texture;
	}

	inline TEX3D_t createMetalFloatTextureFromHost(const float* source, const MetalTextureSpec& spec) const {
		return createMetalTextureFromHost(source, spec);
	}

	inline TEX3D_t createMetalFloatTextureEmpty(const MetalTextureSpec& spec) const {
		return createMetalTexture(spec);
	}

	inline void submitMetalCommandBuffer(MTL::CommandBuffer* commandBuffer) const {
#ifdef AF
		if (commandBuffer->commandQueue() == afmtl::getQueue()) {
			afmtl::submit(commandBuffer);
			return;
		}
#endif
		commandBuffer->commit();
	}

	inline STATUS_t copyMetalBufferToTexture(const DEVBUFF_t& source, const TEX3D_t& texture, const MetalTextureSpec& spec) const {
		const NS::UInteger bytesPerRow = spec.width * spec.elementSize;
		const NS::UInteger bytesPerImage = bytesPerRow * spec.height;
		if (!source || !texture || source->length() < bytesPerImage * spec.depth)
			return -1;
#ifdef AF
		auto commandBuffer = NS::RetainPtr(afmtl::getQueue()->commandBuffer());
#else
		if (!queueFP)
			return -1;
		auto commandBuffer = NS::RetainPtr(queueFP->commandBuffer());
#endif
		if (!commandBuffer)
			return -1;
		auto encoder = NS::RetainPtr(commandBuffer->blitCommandEncoder());
		if (!encoder)
			return -1;
		const auto origin = MTL::Origin::Make(0, 0, 0);
		if (spec.layered) {
			const auto sliceSize = MTL::Size::Make(spec.width, spec.height, 1);
			for (NS::UInteger slice = 0; slice < spec.depth; ++slice) {
				encoder->copyFromBuffer(source.get(), slice * bytesPerImage, bytesPerRow, 0,
					sliceSize, texture.get(), slice, 0, origin);
			}
		}
		else {
			encoder->copyFromBuffer(source.get(), 0, bytesPerRow,
				texture->textureType() == MTL::TextureType3D ? bytesPerImage : 0,
				MTL::Size::Make(spec.width, spec.height, spec.depth), texture.get(), 0, 0, origin);
		}
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#ifndef AF
		commandBuffer->waitUntilCompleted();
		if (commandBuffer->status() == MTL::CommandBufferStatusError)
			return -1;
#endif
		return SUCCESS_VALUE;
	}

	inline STATUS_t copyMetalBufferRegionToTexture(const DEVBUFF_t& source, const TEX3D_t& texture,
		const RotWindow& win) const {
		const size_t width = static_cast<size_t>(win.srcNxB > 0 ? win.srcNxB : win.srcNx);
		const size_t height = static_cast<size_t>(win.srcNy > 0 ? win.srcNy : win.srcNyFull);
		const size_t depth = static_cast<size_t>(win.srcNz > 0 ? win.srcNz : win.srcNzFull);
		const size_t bytesPerRow = width * sizeof(float);
		const size_t bytesPerImage = bytesPerRow * height;
		if (!source || !texture || width == 0 || height == 0 || depth == 0 || source->length() < bytesPerImage * depth
			|| static_cast<size_t>(win.srcX) + width > texture->width()
			|| static_cast<size_t>(win.srcY) + height > texture->height()
			|| static_cast<size_t>(win.srcZ) + depth > texture->depth())
			return -1;
#ifdef AF
		auto commandBuffer = NS::RetainPtr(afmtl::getQueue()->commandBuffer());
#else
		if (!queueFP)
			return -1;
		auto commandBuffer = NS::RetainPtr(queueFP->commandBuffer());
#endif
		if (!commandBuffer)
			return -1;
		auto encoder = NS::RetainPtr(commandBuffer->blitCommandEncoder());
		if (!encoder)
			return -1;
		encoder->copyFromBuffer(source.get(), 0, bytesPerRow, bytesPerImage,
			MTL::Size::Make(width, height, depth), texture.get(), 0, 0,
			MTL::Origin::Make(static_cast<NS::UInteger>(win.srcX), static_cast<NS::UInteger>(win.srcY), static_cast<NS::UInteger>(win.srcZ)));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#ifndef AF
		commandBuffer->waitUntilCompleted();
		if (commandBuffer->status() == MTL::CommandBufferStatusError)
			return -1;
#endif
		return SUCCESS_VALUE;
	}

	inline TEX3D_t createMetalFloatTextureFromBuffer(const DEVBUFF_t& source, const MetalTextureSpec& spec) const {
		TEX3D_t texture = createMetalTexture(spec);
		if (copyMetalBufferToTexture(source, texture, spec) != SUCCESS_VALUE)
			return nullptr;
		return texture;
	}

	inline TEX3D_t createMetalMaskTextureFromHost(const uint8_t* source, const MetalTextureSpec& spec) const {
		if (!source || spec.width == 0 || spec.height == 0 || spec.depth == 0)
			return nullptr;
		std::vector<float> mask(static_cast<size_t>(spec.width) * static_cast<size_t>(spec.height) * static_cast<size_t>(spec.depth));
		for (size_t ii = 0; ii < mask.size(); ++ii)
			mask[ii] = static_cast<float>(source[ii]);
		MetalTextureSpec floatSpec = spec;
		floatSpec.pixelFormat = MTL::PixelFormat::PixelFormatR32Float;
		floatSpec.elementSize = sizeof(float);
		return createMetalTextureFromHost(mask.data(), floatSpec);
	}

	inline int updateMetalImageTextureFromBuffer(const scalarStruct& inputScalars, const int ii) {
		if (!vec_opencl.d_im) {
			// Standalone projector calls upload image-mode input directly into
			// d_image_os. ArrayFire calls instead provide d_im and require the
			// cached texture to be refreshed below after every subset/volume.
			if (vec_opencl.d_image_os)
				return 0;
			mexPrint("Unable to create Metal image texture: missing input buffer and texture");
			return -1;
		}
		const MetalTextureSpec spec = metalTextureSpec(
			inputScalars.Nx[ii], inputScalars.Ny[ii], inputScalars.Nz[ii], true);
		const size_t volume = static_cast<size_t>(ii);
		if (FPTexCache.size() <= volume) {
			FPTexCache.resize(volume + 1);
			imageCacheDims.resize((volume + 1) * 3, 0);
		}
		if (!FPTexCache[volume] ||
			imageCacheDims[volume * 3] != spec.width ||
			imageCacheDims[volume * 3 + 1] != spec.height ||
			imageCacheDims[volume * 3 + 2] != spec.depth) {
			FPTexCache[volume] = createMetalTexture(spec);
			imageCacheDims[volume * 3] = spec.width;
			imageCacheDims[volume * 3 + 1] = spec.height;
			imageCacheDims[volume * 3 + 2] = spec.depth;
		}
		if (!FPTexCache[volume]) {
			mexPrint("Unable to create Metal image texture");
			return -1;
		}
		if (copyMetalBufferToTexture(vec_opencl.d_im, FPTexCache[volume], spec) != SUCCESS_VALUE)
			return -1;
		vec_opencl.d_image_os = FPTexCache[volume];
		return 0;
	}
#endif // END CUDA/METAL texture helpers

	/// <summary>
	/// This function creates the backend programs for projection and auxiliary reconstruction kernels
	/// </summary>
#if defined(OPENCL)
	/// <param name="CLContext OpenCL context"></param>
	/// <param name="CLDeviceID OpenCL device ID"></param>
#endif // END CUDA
	/// <param name="programFP the program to store forward projection program"></param>
	/// <param name="programBP the program to store backprojection program"></param>
	/// <param name="programAux the program to store auxliary (such as priors) programs"></param>
	/// <param name="header_directory the location of the kernel and header files"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters"></param>
	/// <param name="MethodList specifies the algorithms and priors used"></param>
	/// <param name="w_vec specifies some of the special options used"></param>
	/// <param name="local_size the local size"></param>
	/// <returns></returns>
#if defined(CUDA) || defined(HIP)
	inline nvrtcResult createProgram(PROGRAMHANDLE_t & programFP, PROGRAMHANDLE_t & programBP,
		PROGRAMHANDLE_t & programAux,
#elif defined(METAL)
	inline STATUS_t createProgram(PROGRAMHANDLE_t & programFP, PROGRAMHANDLE_t & programBP,
		PROGRAMHANDLE_t & programAux, PROGRAMHANDLE_t & programSens,
#elif defined(OPENCL)
	inline STATUS_t createProgram(cl::Context & CLContext, cl::Device & CLDeviceID, cl::Program & programFP, cl::Program & programBP,
		cl::Program & programAux, cl::Program & programSens,
#endif // END CUDA
		const char* header_directory, scalarStruct & inputScalars, const RecMethods MethodList,
		const Weighting & w_vec, const size_t local_size[], const int type = -1) {

#if defined(CUDA) || defined(HIP)
		int compMajor = 0, compMinor = 0;
		cuDeviceGetAttribute(&compMajor, CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR, CUDeviceID[0]);
		cuDeviceGetAttribute(&compMinor, CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR, CUDeviceID[0]);
		nvrtcResult status = NVRTC_SUCCESS;
#elif defined(METAL)
		STATUS_t status = SUCCESS_VALUE;
#ifdef AF
		mtlDevice = NS::RetainPtr(afmtl::getDevice());
#else
		mtlDevice = NS::TransferPtr(MTL::CreateSystemDefaultDevice());
#endif
		if (!mtlDevice) {
			mexPrint("No Metal device available");
			return -1;
		}
#elif defined(OPENCL)
		STATUS_t status = SUCCESS_VALUE;
		std::string deviceName = CLDeviceID.getInfo<CL_DEVICE_VENDOR>(&status);
		std::string NV("NVIDIA Corporation");
		std::string AMD("Advanced Micro Devices, Inc.");
#endif // END CUDA
		std::string kernelFile = header_directory;
		std::string kernel_path, kernel_pathBP;
		std::string contentFP, contentBP;
		std::string contentAux;
#if defined(CUDA) || defined(HIP)
		std::vector<std::string> options;

#if defined(CUDA)
		std::string buffer0 = "--gpu-architecture=compute_" + std::to_string(compMajor) + std::to_string(compMinor);
		options.push_back(buffer0);
		options.push_back("-DCUDA");
#elif defined(HIP)
		// Compile the HIP kernels for the architecture of the current GPU (e.g. gfx90a).
		hipDeviceProp_t hipProp;
		hipGetDeviceProperties(&hipProp, CUDeviceID[0]);
		std::string buffer0 = std::string("--gpu-architecture=") + hipProp.gcnArchName;
		options.push_back(buffer0);
		options.push_back("-DHIP");
#endif
#elif defined(METAL)
		std::vector<std::string> options;
		ADD_OPT(options, "-DMETAL");
		if (inputScalars.atomic_32bit)
			ADD_OPT(options, "-DATOMIC32");
#elif defined(OPENCL)
		std::string options = "-cl-single-precision-constant";
		cl::string apu = CLDeviceID.getInfo<CL_DEVICE_EXTENSIONS>();
		cl::string apu2 = "cl_ext_float_atomics";
		ADD_OPT(options, "-DOPENCL");
#endif // END CUDA
		// Fast math and the projector type 2/3 discontinuities: see the note at DIVIDE in general_opencl_functions.h
		if (inputScalars.useMAD) {
#if defined(CUDA)
			options.push_back("--use_fast_math");
#elif defined(HIP)
			// HIPRTC is Clang-based and does not accept NVRTC's --use_fast_math; use the Clang flag instead.
			options.push_back("-ffast-math");
#elif defined(OPENCL)
			ADD_OPT(options, "-cl-fast-relaxed-math");
#endif // END CUDA
			ADD_OPT(options, "-DUSEMAD");
		}
		if ((inputScalars.useImages && inputScalars.FPType != 4 && inputScalars.FPType != 5 && inputScalars.BPType != 5) || 
			(inputScalars.FPType == 4 || inputScalars.FPType == 5 || inputScalars.BPType == 5)) {
			ADD_OPT(options, "-DUSEIMAGES");
			inputScalars.useImages = true;
			inputScalars.useBuffers = false;
			memAlloc.useBuffers = false;
		}
		// Largest number of layers of a 2D layered texture: 2048 or the device limit, if lower
		auto layeredTextureLimit = [&]() -> int64_t {
			int64_t layerLimit = 2048;
#if defined(CUDA)
			int maxLayers = 0;
			if (cuDeviceGetAttribute(&maxLayers, CU_DEVICE_ATTRIBUTE_MAXIMUM_TEXTURE2D_LAYERED_LAYERS, CUDeviceID[0]) == CUDA_SUCCESS && maxLayers > 0)
				layerLimit = (std::min)(layerLimit, static_cast<int64_t>(maxLayers));
#elif defined(OPENCL)
			cl_int statusLayer = CL_SUCCESS;
			const size_t maxLayers = CLDeviceID.getInfo<CL_DEVICE_IMAGE_MAX_ARRAY_SIZE>(&statusLayer);
			if (statusLayer == CL_SUCCESS && maxLayers > 0)
				layerLimit = (std::min)(layerLimit, static_cast<int64_t>(maxLayers));
#endif
			return layerLimit;
		};
		// CT backprojection type 4: read the measurements from a 2D layered texture (one layer per projection) instead of a 3D texture.
		// Only possible when the projections of every subset fit into the layers of the texture (at most 2048 and the device limit)
		inputScalars.layeredBP = false;
		if (inputScalars.useLayeredBP && inputScalars.CT && inputScalars.BPType == 4 && inputScalars.listmode == 0 && !inputScalars.useBuffers &&
			!inputScalars.useHelical && !inputScalars.largeDim) {
			const int64_t layerLimit = layeredTextureLimit();
			if (inputScalars.maxProjPerCall > 0 && inputScalars.maxProjPerCall <= layerLimit)
				inputScalars.layeredBP = true;
			else if (inputScalars.verbose >= 1)
				mexPrintBase("useLayeredBP was switched off: %lld projections in a subset exceeds the layered texture limit of %lld\n",
					static_cast<long long>(inputScalars.maxProjPerCall), static_cast<long long>(layerLimit));
		}
		if (inputScalars.verbose >= 2 && inputScalars.CT && inputScalars.BPType == 4)
			mexPrint(inputScalars.layeredBP ? "Using a layered 2D texture for the CT backprojection measurements\n" :
				"Using a 3D texture for the CT backprojection measurements\n");
		// CT projector type 5: the integral images of the forward projection (one layer per x or y slice of the volume) and the integral
		// image of the projections in the backprojection (one layer per projection) are read from 2D layered textures instead of 3D
		// textures. The curved helical geometry does not use it in the backprojection
		inputScalars.layeredFP5 = false;
		inputScalars.layeredBP5 = false;
		if (inputScalars.CT && inputScalars.listmode == 0) {
			if (inputScalars.useLayeredFP && inputScalars.FPType == 5) {
				const int64_t layerLimit = layeredTextureLimit();
				int64_t maxSlices = 0;
				for (int kk = 0; kk <= inputScalars.nMultiVolumes; kk++)
					maxSlices = (std::max)(maxSlices, static_cast<int64_t>((std::max)(inputScalars.Nx[kk], inputScalars.Ny[kk])));
				if (inputScalars.useBuffers) {
					if (inputScalars.verbose >= 1)
						mexPrint("useLayeredFP was switched off: buffers are used instead of textures\n");
				}
				else if (inputScalars.largeDim) {
					if (inputScalars.verbose >= 1)
						mexPrint("useLayeredFP was switched off: largeDim is used\n");
				}
				else if (maxSlices > layerLimit) {
					if (inputScalars.verbose >= 1)
						mexPrintBase("useLayeredFP was switched off: %lld voxels in the x- or y-direction exceeds the layered texture limit of %lld\n",
							static_cast<long long>(maxSlices), static_cast<long long>(layerLimit));
				}
				else
					inputScalars.layeredFP5 = true;
				if (inputScalars.verbose >= 2)
					mexPrint(inputScalars.layeredFP5 ? "Using layered 2D textures for the integral images of the type 5 forward projection\n" :
						"Using 3D textures for the integral images of the type 5 forward projection\n");
			}
			if (inputScalars.useLayeredBP && inputScalars.BPType == 5) {
				const int64_t layerLimit = layeredTextureLimit();
				if (inputScalars.useBuffers) {
					if (inputScalars.verbose >= 1)
						mexPrint("useLayeredBP was switched off for projector type 5: buffers are used instead of textures\n");
				}
				else if (inputScalars.largeDim) {
					if (inputScalars.verbose >= 1)
						mexPrint("useLayeredBP was switched off for projector type 5: largeDim is used\n");
				}
				else if (inputScalars.useHelical) {
					if (inputScalars.verbose >= 1)
						mexPrint("useLayeredBP was switched off for projector type 5: the curved helical geometry does not support it\n");
				}
				else if (inputScalars.maxProjPerCall <= 0 || inputScalars.maxProjPerCall > layerLimit) {
					if (inputScalars.verbose >= 1)
						mexPrintBase("useLayeredBP was switched off for projector type 5: %lld projections in a subset exceeds the layered texture limit of %lld\n",
							static_cast<long long>(inputScalars.maxProjPerCall), static_cast<long long>(layerLimit));
				}
				else
					inputScalars.layeredBP5 = true;
				if (inputScalars.verbose >= 2)
					mexPrint(inputScalars.layeredBP5 ? "Using a layered 2D texture for the integral image of the type 5 backprojection\n" :
						"Using a 3D texture for the integral image of the type 5 backprojection\n");
			}
		}
		if (inputScalars.useHalf)
			ADD_OPT(options, "-DHALF");
		std::ifstream sourceHeader(kernelFile + "general_opencl_functions.h");
		// Load the header text file
		std::string contentHeader((std::istreambuf_iterator<char>(sourceHeader)), std::istreambuf_iterator<char>());
#if defined(METAL)
		{
			const std::string kernelParamsFile = kernelFile.substr(0, kernelFile.size() - 7) + "cpp/kernelParams.hpp";
			std::ifstream sourceKernelParams(kernelParamsFile);
			std::string contentKernelParams((std::istreambuf_iterator<char>(sourceKernelParams)), std::istreambuf_iterator<char>());
			contentHeader = contentKernelParams + contentHeader;
		}
#endif // END METAL
		// Orthogonal/volume of intersection header, kept as a distinct header (see below). It is only used
		// by the forward/backward projector programs (projectorType123), never by the auxiliary kernels.
		std::string contentOrth;
		bool useOrth = false;
		// Load orthogonal/volume of intersection headers if applicable
		if (inputScalars.FPType == 2 || inputScalars.BPType == 2 || inputScalars.FPType == 3 || inputScalars.BPType == 3) {
			if (inputScalars.orthXY)
				ADD_OPT(options, "-DCRYSTXY");
			if (inputScalars.orthZ)
				ADD_OPT(options, "-DCRYSTZ");
			std::ifstream sourceHeader3(kernelFile + "opencl_functions_orth3D.h");
			std::string contentHeader3((std::istreambuf_iterator<char>(sourceHeader3)), std::istreambuf_iterator<char>());
			contentOrth = contentHeader3;
			useOrth = true;
#if defined(OPENCL)
		}
		if (NV.compare(deviceName) == 0)
			ADD_OPT(options, "-DNVIDIA");
		else if (AMD.compare(deviceName) == 0) {
			cl_bool is_integrated = CLDeviceID.getInfo<CL_DEVICE_HOST_UNIFIED_MEMORY>(&status);
			if (status == CL_SUCCESS && !is_integrated)
				ADD_OPT(options, "-DAMD");
		}
		else if (apu.find(apu2) != std::string::npos) {
			ADD_OPT(options, "-DINTEL");
#endif // END CUDA
		}

#if defined(CUDA) || defined(HIP)
		// Hand the headers to NVRTC/HIPRTC as actual header files; the kernel sources only #include them.
		nvrtcKernelHeader = contentHeader;
		nvrtcOrthHeader = useOrth ? contentOrth : std::string();
		std::string headerPrefix = "#include \"general_opencl_functions.h\"\n";
		if (useOrth)
			headerPrefix += "#include \"opencl_functions_orth3D.h\"\n";
		// The auxiliary kernels never use the orthogonal/volume header, so they only include the general one.
		const std::string headerPrefixAux = "#include \"general_opencl_functions.h\"\n";
#elif defined(OPENCL) || defined(METAL)
		const std::string headerPrefix = useOrth ? (contentHeader + contentOrth) : contentHeader;
		const std::string& headerPrefixAux = contentHeader;
#endif // END CUDA

		kernel_path = kernelFile;
		kernel_pathBP = kernelFile;
		if (inputScalars.FPType > 0 && inputScalars.FPType != 6) {
			if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				kernel_path += "projectorType123.cl";
			}
			else if (inputScalars.FPType == 4)
				kernel_path += "projectorType4.cl";
			else if (inputScalars.FPType == 5)
				kernel_path += "projectorType5.cl";
			std::ifstream sourceFile(kernel_path.c_str());
			std::string contentFFP((std::istreambuf_iterator<char>(sourceFile)), std::istreambuf_iterator<char>());
			contentFP = headerPrefix + contentFFP;
		}
		if (inputScalars.BPType > 0 && inputScalars.BPType != 6) {
			if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				kernel_pathBP += "projectorType123.cl";
			}
			else if (inputScalars.BPType == 4)
				kernel_pathBP += "projectorType4.cl";
			else if (inputScalars.BPType == 5)
				kernel_pathBP += "projectorType5.cl";
			std::ifstream sourceFileBP(kernel_pathBP.c_str());
			std::string contentFBP((std::istreambuf_iterator<char>(sourceFileBP)), std::istreambuf_iterator<char>());
			contentBP = headerPrefix + contentFBP;
		}
		if (inputScalars.useParallelBeam)
			ADD_OPT(options, "-DPARALLEL");
		else if (inputScalars.useHelical)
			ADD_OPT(options, "-DHELICAL");

		// Load the source text file
		// Set all preprocessor definitions
		const bool siddonVal = (inputScalars.FPType == 1 || inputScalars.BPType == 1 || inputScalars.FPType == 4 || inputScalars.BPType == 4) 
			? true : false;
#if defined(OPENCL)
		if (constantBuffer || (inputScalars.listmode > 0 && !inputScalars.indexBased))
			ADD_OPT(options, "-DUSEGLOBAL");
#elif defined(METAL)
		if (inputScalars.listmode > 0 && !inputScalars.indexBased)
			ADD_OPT(options, "-DUSEGLOBAL");
#endif // END CUDA
		if (inputScalars.raw == 1)
			ADD_OPT(options, "-DRAW");
		if (inputScalars.maskFP) {
			ADD_OPT(options, "-DMASKFP");
			if (inputScalars.maskFPZ > 1)
				ADD_OPT(options, "-DMASKFP3D");
		}
		if (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads &&
			(inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 ||
			 inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3)) {
			ADD_OPT(options, "-DMASKFPBYDETECTOR");
		}
		if (inputScalars.normalization_correction && inputScalars.SPECT && inputScalars.normZ == inputScalars.nHeads &&
			(inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 ||
			 inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3)) {
			ADD_OPT(options, "-DNORMBYDETECTOR");
		}
		if (inputScalars.maskBP) {
			ADD_OPT(options, "-DMASKBP");
			if (inputScalars.maskBPZ > 1)
				ADD_OPT(options, "-DMASKBP3D");
		}
		if (inputScalars.useTotLength)// && !inputScalars.SPECT)
			ADD_OPT(options, "-DTOTLENGTH");
		// For largeDim, projector type 4 needs the entire volume sizes/locations to correctly interpolate the ray
		if (inputScalars.largeDim)
			ADD_OPT(options, "-DLARGEDIM");
		if (inputScalars.CT && MethodList.FDK && inputScalars.useFDKWeights)
			ADD_OPT(options, "-DFDK");
		if (inputScalars.offset) {
			ADD_OPT(options, "-DOFFSET");
			// The square root of the offset redundancy weight is applied in the backprojection (the forward projection is weighted on the host)
			if (inputScalars.offsetSqrt)
				ADD_OPT(options, "-DOFFSETSQRT");
		}
		if (inputScalars.attenuation_correction == 1u && inputScalars.CTAttenuation)
			ADD_OPT(options, "-DATN");
		else if (inputScalars.attenuation_correction == 1u && !inputScalars.CTAttenuation)
			ADD_OPT(options, "-DATNM");
		if (inputScalars.normalization_correction == 1u)
			ADD_OPT(options, "-DNORM");
		if (inputScalars.scatter == 1u)
			ADD_OPT(options, "-DSCATTER");
		if (inputScalars.randoms_correction == 1u)
			ADD_OPT(options, "-DRANDOMS");
		// The number of layers. For sinograms the layer combination of each sinogram is stored in z
		if (inputScalars.nLayers > 1U)
			ADD_OPT_INT(options, "-DNLAYERS", inputScalars.nLayers);
		if (inputScalars.TOF) {
			ADD_OPT(options, "-DTOF");
		}
		if (inputScalars.CT)
			ADD_OPT(options, "-DCT");
		else if (inputScalars.PET && inputScalars.listmode == 0)
			ADD_OPT(options, "-DPET");
		else if (inputScalars.SPECT) {
			ADD_OPT(options, "-DSPECT");
		}

		ADD_OPT_INT(options, "-DNBINS", inputScalars.nBins);
		if (inputScalars.listmode == 1)
			ADD_OPT(options, "-DLISTMODE");
		else if (inputScalars.listmode == 2)
			ADD_OPT(options, "-DLISTMODE2");
		if (inputScalars.listmode > 0 && inputScalars.indexBased)
			ADD_OPT(options, "-DINDEXBASED");
		if ((siddonVal && ((inputScalars.n_rays * inputScalars.n_rays3D) > 1)) || inputScalars.SPECT) {
			ADD_OPT_INT(options, "-DN_RAYS", inputScalars.n_rays * inputScalars.n_rays3D);
			ADD_OPT_INT(options, "-DN_RAYS2D", inputScalars.n_rays);
			ADD_OPT_INT(options, "-DN_RAYS3D", inputScalars.n_rays3D);
		}
		if (inputScalars.pitch)
			ADD_OPT(options, "-DPITCH");
		if (((inputScalars.subsets > 1 && (inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7))) 
			&& !inputScalars.CT && !inputScalars.SPECT && !inputScalars.PET && inputScalars.listmode == 0)
			ADD_OPT(options, "-DSUBSETS");
		if (local_size[1] > 0ULL) {
			ADD_OPT_INT(options, "-DLOCAL_SIZE", local_size[0]);
			ADD_OPT_INT(options, "-DLOCAL_SIZE2", local_size[1]);
		}
		else {
			ADD_OPT_INT(options, "-DLOCAL_SIZE", local_size[0]);
		}
		if (inputScalars.subsets > 1 && inputScalars.listmode == 0) {
			ADD_OPT_INT(options, "-DSTYPE", inputScalars.subsetType);
			ADD_OPT_INT(options, "-DNSUBSETS", inputScalars.subsets);
		}
		if (DEBUG) {
			mexPrintBase("path = %s\n", kernel_path.c_str());
			mexPrintBase("pathBP = %s\n", kernel_pathBP.c_str());
			mexPrintBase("file = %s\n", kernelFile.c_str());
			mexPrintBase("inputScalars.BPType = %u\n", inputScalars.BPType);
			mexPrintBase("inputScalars.FPType = %u\n", inputScalars.FPType);
			mexEval();
		}
		auto buildBackendProgram = [&](std::string& content, PROGRAMHANDLE_t& program, auto& buildOptions) {
#if defined(OPENCL)
			return buildProgram(inputScalars.verbose, content, CLContext, CLDeviceID, program, inputScalars.atomic_64bit, 
				inputScalars.atomic_32bit, buildOptions);
#else
			return buildProgram(inputScalars.verbose, content, program, buildOptions);
#endif // END CUDA
		};
		// Build projector program
		if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 1 || 
			inputScalars.FPType == 2 || inputScalars.FPType == 3) {
			const bool multiResolutionImageAttenuation = inputScalars.attenuation_correction && inputScalars.CTAttenuation &&
				inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0;
#if defined(CUDA) || defined(HIP) || defined(METAL)
			std::vector<std::string> os_options = options;
#elif defined(OPENCL)
			std::string os_options = options;
#endif // END CUDA
			ADD_OPT(os_options, "-DSIDDON");
			ADD_OPT(os_options, "-DATOMICF");
#if defined(CUDA) || defined(HIP) || defined(METAL)
			std::vector<std::string> os_optionsFP = os_options;
#elif defined(OPENCL)
			std::string os_optionsFP = os_options;
#endif // END CUDA
			ADD_OPT(os_optionsFP, FP_FLAG);
			if (multiResolutionImageAttenuation)
				ADD_OPT(os_optionsFP, "-DMRATN");
			if (inputScalars.FPType == 3)
				ADD_OPT(os_optionsFP, "-DVOL");
			if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				ADD_OPT(os_optionsFP, "-DORTH");
				// End point check of the tube, only needed when a detector is inside the image (see orthClipNeeded)
				if (inputScalars.orthClip)
					ADD_OPT(os_optionsFP, "-DORTHCLIP");
			}
			if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				if (DEBUG) {
					mexPrint("Trying to build FP 1-3 program\n");
				}
				status = buildBackendProgram(contentFP, programFP, os_optionsFP);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("FP 1-3 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.FPMod = true;
				}
			if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				if (DEBUG) {
					mexPrint("Trying to build BP 1-3 program\n");
				}
				ADD_OPT(os_options, "-DBP");
				if (multiResolutionImageAttenuation)
					ADD_OPT(os_options, "-DMRATN");
				if (inputScalars.BPType == 3)
					ADD_OPT(os_options, "-DVOL");
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					ADD_OPT(os_options, "-DORTH");
					if (inputScalars.orthClip)
						ADD_OPT(os_options, "-DORTHCLIP");
				}
				status = buildBackendProgram(contentBP, programBP, os_options);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("BP 1-3 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.BPMod = true;
				}
			}
		if (inputScalars.FPType == 4 || inputScalars.BPType == 4) {
#if defined(CUDA) || defined(HIP) || defined(METAL)
			std::vector<std::string> os_options = options;
#elif defined(OPENCL)
			std::string os_options = options;
#endif // END CUDA
			if (inputScalars.FPType == 4)
				ADD_OPT(os_options, FP_FLAG);
			ADD_OPT(os_options, "-DPTYPE4");
			// Non-positive interpolation length selects the Joseph-type projector, where the ray is sampled once per voxel plane along
			// its dominant axis (the input dL is then unused)
			if (inputScalars.dL <= 0.f)
				ADD_OPT(os_options, "-DJOSEPH");
			if (!inputScalars.largeDim) {
				ADD_OPT_INT(os_options, "-DNVOXELS", NVOXELS);
				if (inputScalars.useHelical) {
					ADD_OPT_INT(os_options, "-DNVOXELSHELICAL", NVOXELSHELICAL);
				}
			}
			if (inputScalars.FPType == 4) {
				status = buildBackendProgram(contentFP, programFP, os_options);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("FP 4 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.FPMod = true;
			}
			if (inputScalars.BPType == 4) {
				os_options = options;
				if (inputScalars.CT) {
					ADD_OPT(os_options, "-DBP4");
					ADD_OPT_INT(os_options, "-DNVOXELS", NVOXELS);
					if (inputScalars.useHelical)
						ADD_OPT_INT(os_options, "-DNVOXELSHELICAL", NVOXELSHELICAL);
					if (inputScalars.layeredBP)
						ADD_OPT(os_options, "-DLAYEREDBP");
					// The helical backprojection only visits the projections in the window of its axial block
					if (useProjWindow)
						ADD_OPT(os_options, "-DPROJWINDOW");
					// fastPDHG build options
					if (inputScalars.fastPDHG) {
						fastPDHGBuilt = addFastPDHGOptions(os_options, inputScalars, w_vec, MethodList,
							inputScalars.useHelical ? NVOXELSHELICAL : NVOXELS);
					}
				}
				else {
					ADD_OPT(os_options, "-DPTYPE4");
					ADD_OPT(os_options, "-DATOMICF");
					if (inputScalars.dL <= 0.f)
						ADD_OPT(os_options, "-DJOSEPH");
				}
				ADD_OPT(os_options, "-DBP");
				status = buildBackendProgram(contentBP, programBP, os_options);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("BP 4 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.BPMod = true;
			}
		}
		if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
#if defined(CUDA) || defined(HIP) || defined(METAL)
			std::vector<std::string> os_options = options;
#elif defined(OPENCL)
			std::string os_options = options;
#endif // END CUDA
			ADD_OPT(os_options, "-DPROJ5");
			if (inputScalars.meanFP)
				ADD_OPT(os_options, "-DMEANDISTANCEFP");
			if (inputScalars.meanBP)
				ADD_OPT(os_options, "-DMEANDISTANCEBP");
			if (inputScalars.FPType == 5)
				ADD_OPT(os_options, FP_FLAG);
			if (inputScalars.BPType == 5)
				ADD_OPT(os_options, "-DBP");
			// Integral images read from 2D layered textures instead of 3D textures
			if (inputScalars.FPType == 5 && inputScalars.layeredFP5)
				ADD_OPT(os_options, "-DLAYEREDFP5");
			if (inputScalars.BPType == 5 && inputScalars.layeredBP5)
				ADD_OPT(os_options, "-DLAYEREDBP5");
			// BDD uses precomputed values, but you can also use it with the original on the fly calculations
			// If GEOM5 is not defined, the kernel uses the old format, otherwise it assumes precomputed values
			// The helical geometry has no detector plane, so it is always computed in the kernel
			if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.listmode == 0 && !inputScalars.useHelical)
				ADD_OPT(os_options, "-DGEOM5");
			// The helical backprojection only visits the projections in the window of its axial block
			if (useProjWindow && inputScalars.BPType == 5)
				ADD_OPT(os_options, "-DPROJWINDOW");
			// fastPDHG build options
			if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.fastPDHG)
				fastPDHGBuilt = addFastPDHGOptions(os_options, inputScalars, w_vec, MethodList,
					backprojectionVoxelsType5(inputScalars));
			ADD_OPT_INT(os_options, "-DNVOXELS5", static_cast<int>(backprojectionVoxelsType5(inputScalars)));
			if (inputScalars.BPType == 5 && (DEBUG || inputScalars.verbose >= 3)) {
				mexPrintBase("Type 5 backprojection: %u voxels per thread\n", static_cast<uint32_t>(backprojectionVoxelsType5(inputScalars)));
			}
			ADD_OPT_INT(os_options, "-DNVOXELSFP", forwardProjectionColumns(inputScalars));
			if (inputScalars.FPType == 5 && (DEBUG || inputScalars.verbose >= 3)) {
				mexPrintBase("Type 5 forward projection: %u detector columns per thread\n", forwardProjectionColumns(inputScalars));
			}
			if (inputScalars.FPType == 5) {
				status = buildBackendProgram(contentFP, programFP, os_options);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("FP 5 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.FPMod = true;
			}
			else {
				status = buildBackendProgram(contentBP, programBP, os_options);
				if (status == BUILD_SUCCESS_VALUE && DEBUG) {
					mexPrint("BP 5 program built\n");
				}
				else if (status != BUILD_SUCCESS_VALUE)
					return status;
				if (status == BUILD_SUCCESS_VALUE)
					memAlloc.BPMod = true;
			}
		}
		if (inputScalars.computeSensImag && inputScalars.listmode > 0) {
#if defined(CUDA) || defined(HIP) || defined(METAL)
			std::vector<std::string> os_options = options;
#elif defined(OPENCL)
			std::string os_options = options;
#endif // END CUDA
			// SPECT sensitivity uses full-view detector geometry, so compile it as a
			// projection-domain kernel even though the main projector is listmode.
			if (inputScalars.SPECT) {
#if defined(OPENCL)
				const std::string listmodeFlag = "-DLISTMODE";
				const size_t listmodeFlagPos = os_options.find(listmodeFlag);
				if (listmodeFlagPos != std::string::npos)
					os_options.erase(listmodeFlagPos, listmodeFlag.size());
#else
				std::vector<std::string> projectionOptions;
				projectionOptions.reserve(os_options.size());
				for (const auto& option : os_options) {
					if (option != "-DLISTMODE")
						projectionOptions.push_back(option);
				}
				os_options.swap(projectionOptions);
#endif
			}
			ADD_OPT(os_options, "-DBP");
			ADD_OPT(os_options, "-DATOMICF");
			ADD_OPT(os_options, "-DSENS");

			if (inputScalars.attenuation_correction && inputScalars.CTAttenuation &&
				inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0 &&
				inputScalars.BPType >= 1 && inputScalars.BPType <= 3) {
#if defined(CUDA) || defined(HIP) || defined(OPENCL)
				ADD_OPT(os_options, "-DMRATN");
#endif
			}
			if (inputScalars.normSensLookup) {
				ADD_OPT(os_options, "-DNORMSENS");
				ADD_OPT_INT(os_options, "-DSENSBINS", inputScalars.sensBins);

			}
			if (inputScalars.BPType == 3)
				ADD_OPT(os_options, "-DVOL");
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				ADD_OPT(os_options, "-DORTH");
				if (inputScalars.orthClip)
					ADD_OPT(os_options, "-DORTHCLIP");
			}
			if (inputScalars.BPType == 4) {
				ADD_OPT(os_options, "-DPTYPE4");
				ADD_OPT_INT(os_options, "-DNVOXELS", NVOXELS);
				if (inputScalars.dL <= 0.f)
					ADD_OPT(os_options, "-DJOSEPH");
			}
			else
				ADD_OPT(os_options, "-DSIDDON");
			status = buildBackendProgram(contentBP, programSens, os_options);
			if (status != BUILD_SUCCESS_VALUE)
				return status;
			if (status == BUILD_SUCCESS_VALUE)
				memAlloc.SensMod = true;
		}
		// Build prior programs
		if (inputScalars.largeDim && MethodList.MRP &&
			(inputScalars.nMultiVolumes != 0 || (inputScalars.priorMask && inputScalars.maskBPZ > 1))) {
			mexPrint("LargeDim median root prior currently requires a single volume and at most a 2D prior mask\n");
			return static_cast<decltype(status)>(-1);
		}
		#if defined(CUDA) || defined(HIP) || defined(OPENCL) || defined(METAL)
		// These chunked prior combinations use full-volume anatomical/mask indices in the shared
		// kernels. Reject them consistently until those inputs are chunked with matching offsets.
		const bool chunkedLocalPrior = MethodList.NLM || MethodList.RDP || MethodList.GGMRF ||
			MethodList.hyperbolic || MethodList.TV || MethodList.APLS;
		const bool chunkedAnatomicalPrior =
			(MethodList.NLM && w_vec.NLM_anatomical) || (MethodList.RDP && w_vec.RDP_anatomical) ||
			(MethodList.TV && w_vec.data.TV_use_anatomical) || MethodList.APLS;
		if (inputScalars.largeDim && chunkedLocalPrior &&
			(chunkedAnatomicalPrior || (inputScalars.priorMask && inputScalars.maskBPZ > 1))) {
			mexPrint("LargeDim local priors require non-anatomical data and at most a 2D prior mask\n");
			return static_cast<decltype(status)>(-1);
		}

		// CUDA, OpenCL and Metal all index proximal arrays by the original FOV dimensions.
		const bool proximalPrior = MethodList.ProxTV || MethodList.ProxTGV || MethodList.TGV;
		if (proximalPrior) {
			const bool extendedPriorFOV = inputScalars.eFOV && !inputScalars.multiResolution;
			const bool dimensionsMatch = inputScalars.NxPrior == inputScalars.Nx[0] &&
				inputScalars.NyPrior == inputScalars.Ny[0] && inputScalars.NzPrior == inputScalars.Nz[0];
			const bool originalFOVMatches = inputScalars.NxPrior == inputScalars.NxOrig &&
				inputScalars.NyPrior == inputScalars.NyOrig && inputScalars.NzPrior == inputScalars.NzOrig;
			if ((!extendedPriorFOV && !dimensionsMatch) || (extendedPriorFOV && !originalFOVMatches) ||
				inputScalars.NxPrior == 0 || inputScalars.NxPrior > inputScalars.Nx[0] ||
				inputScalars.NyPrior == 0 || inputScalars.NyPrior > inputScalars.Ny[0] ||
				inputScalars.NzPrior == 0 || inputScalars.NzPrior > inputScalars.Nz[0]) {
				mexPrint("Proximal TV and TGV require a valid prior volume within the image FOV\n");
				return static_cast<decltype(status)>(-1);
			}
		}
		#endif
		if (MethodList.NLM || MethodList.MRP || MethodList.RDP || w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]
			|| MethodList.TV || MethodList.APLS || MethodList.hyperbolic || MethodList.ProxTV || MethodList.ProxTGV || MethodList.TGV || MethodList.PKMA ||
			MethodList.BSREM || MethodList.RAMLA || MethodList.MRAMLA || MethodList.MBSREM || MethodList.CPType ||
			MethodList.GGMRF || inputScalars.projector_type == 6 || type == 0) {
			if (DEBUG) {
				mexPrint("Building aux programs\n");
			}
#if defined(CUDA) || defined(HIP)
			std::vector<std::string> optionsAux;
			optionsAux.push_back(buffer0);
#if defined(HIP)
			optionsAux.push_back("-DHIP");
#else
			optionsAux.push_back("-DCUDA");
#endif
			if (inputScalars.useMAD) {
#if defined(HIP)
				// HIPRTC is Clang-based and does not accept NVRTC's --use_fast_math; use the Clang flag instead.
				optionsAux.push_back("-ffast-math");
#else
				optionsAux.push_back("--use_fast_math");
#endif
				optionsAux.push_back("-DUSEMAD");
			}
#elif defined(METAL)
			std::vector<std::string> optionsAux;
			ADD_OPT(optionsAux, "-DMETAL");
			if (inputScalars.useMAD)
				ADD_OPT(optionsAux, "-DUSEMAD");
#endif // END CUDA
			std::string auxKernelPath = kernelFile + "auxKernels.cl";
			std::ifstream sourceFileAux(auxKernelPath.c_str());
			std::string contentAAux((std::istreambuf_iterator<char>(sourceFileAux)), std::istreambuf_iterator<char>());
			// The auxiliary kernels only use the general header, not the orthogonal/volume header.
			contentAux = headerPrefixAux + contentAAux;
#if defined(CUDA) || defined(HIP)
			// Ensure the orthogonal/volume header is not supplied to (nor included in) the aux program.
			nvrtcOrthHeader.clear();
			if (inputScalars.use64BitIndices) {
				optionsAux.push_back("-DLTYPE=long long");
				optionsAux.push_back("-DLTYPE3=long3");
			}
#elif defined(METAL)
			if (inputScalars.use64BitIndices) {
				ADD_OPT(optionsAux, "-DLTYPE=long");
				ADD_OPT(optionsAux, "-DLTYPE3=long3");
			}
#elif defined(OPENCL)
			std::string optionsAux;
			optionsAux = "-cl-single-precision-constant";
			ADD_OPT(optionsAux, "-DOPENCL");
			if (inputScalars.useMAD) {
				ADD_OPT(optionsAux, "-cl-fast-relaxed-math");
				ADD_OPT(optionsAux, "-DUSEMAD");
			}
			if (inputScalars.use64BitIndices) {
				ADD_OPT(optionsAux, "-DLTYPE=long");
				ADD_OPT(optionsAux, "-DLTYPE3=long3");
			}
#endif // END CUDA
			if (inputScalars.largeDim)
				ADD_OPT(optionsAux, "-DLARGEDIM");
			if (inputScalars.useExtendedFOV)
				ADD_OPT(optionsAux, "-DEFOV");
			if (inputScalars.useImages)
				ADD_OPT(optionsAux, "-DUSEIMAGES");
			if (type == 2) {
				if (inputScalars.use_psf)
					ADD_OPT(optionsAux, "-DPSF");
			}
			else if (type == 0) {
				if (inputScalars.CT)
					ADD_OPT(optionsAux, "-DCT");
				if (inputScalars.randoms_correction)
					ADD_OPT(optionsAux, "-DRANDOMS");
				if (inputScalars.use_psf)
					ADD_OPT(optionsAux, "-DPSF");
			}
			else
				ADD_OPT(optionsAux, "-DAF");
			if (inputScalars.priorMask) {
				ADD_OPT(optionsAux, "-DMASKPRIOR");
				if (inputScalars.maskBPZ > 1)
					ADD_OPT(optionsAux, "-DMASKBP3D");
			}
			if (inputScalars.eFOV && !inputScalars.multiResolution)
				ADD_OPT(optionsAux, "-DEFOVZ");
			if (MethodList.MRP) {
				ADD_OPT(optionsAux, "-DMEDIAN");
				ADD_OPT_INT(optionsAux, "-DSEARCH_WINDOW_X", w_vec.Ndx);
				ADD_OPT_INT(optionsAux, "-DSEARCH_WINDOW_Y", w_vec.Ndy);
				ADD_OPT_INT(optionsAux, "-DSEARCH_WINDOW_Z", inputScalars.Nz[0] == 1 ? 0U : w_vec.Ndz);
			}
			if (MethodList.NLM) {
				ADD_OPT(optionsAux, "-DNLM_");
#if defined(CUDA) && defined(AF)
				// The Gaussian weights are read from the constant memory of the module, see fillNLMConstWeights
				ADD_OPT(optionsAux, "-DNLMCONSTWEIGHTS");
#endif
				if (w_vec.NLM_MRP) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 2);
				}
				else if (w_vec.NLTV) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 1);
				}
				else if (w_vec.NLRD) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 3);
				}
				else if (w_vec.NLLange) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 4);
				}
				else if (w_vec.NLLangeFiltered) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 5);
				}
				else if (w_vec.NLGGMRF) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 6);
					// Compile-time selections of the GGMRF powers, see GGMRFDerivative in general_opencl_functions.h
					if (w_vec.GGMRF_p == w_vec.GGMRF_q)
						ADD_OPT(optionsAux, "-DGGMRFPEQQ");
					if (w_vec.GGMRF_p == 2.f)
						ADD_OPT(optionsAux, "-DGGMRFP2");
				}
				else if (w_vec.NLGM) {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 7);
				}
				else {
					ADD_OPT_INT(optionsAux, "-DNLTYPE", 0);
				}
				if (w_vec.NLAdaptive)
					ADD_OPT(optionsAux, "-DNLMADAPTIVE");
				if (w_vec.NLMaxWeight)
					ADD_OPT(optionsAux, "-DNLMAXWEIGHT");
				if (w_vec.NLM_anatomical)
					ADD_OPT(optionsAux, "-DNLMREF");
				ADD_OPT_INT(optionsAux, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(optionsAux, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(optionsAux, "-DSWINDOWZ", w_vec.Ndz);
				ADD_OPT_INT(optionsAux, "-DPWINDOWX", w_vec.Nlx);
				ADD_OPT_INT(optionsAux, "-DPWINDOWY", w_vec.Nly);
				ADD_OPT_INT(optionsAux, "-DPWINDOWZ", w_vec.Nlz);
			}
			if (MethodList.GGMRF) {
				ADD_OPT(optionsAux, "-DGGMRF");
				ADD_OPT_INT(optionsAux, "-DSWPRIORTYPE", 1);
				// Compile-time selections of the GGMRF powers, see GGMRFDerivative in general_opencl_functions.h
				if (w_vec.GGMRF_p == w_vec.GGMRF_q)
					ADD_OPT(optionsAux, "-DGGMRFPEQQ");
				if (w_vec.GGMRF_p == 2.f)
					ADD_OPT(optionsAux, "-DGGMRFP2");
				ADD_OPT_INT(optionsAux, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(optionsAux, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(optionsAux, "-DSWINDOWZ", w_vec.Ndz);
			}
			if (MethodList.hyperbolic) {
				ADD_OPT(optionsAux, "-DHYPER");
				ADD_OPT_INT(optionsAux, "-DSWPRIORTYPE", 2);
				ADD_OPT_INT(optionsAux, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(optionsAux, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(optionsAux, "-DSWINDOWZ", w_vec.Ndz);
			}
			if (MethodList.RDP) {
				ADD_OPT(optionsAux, "-DRDP");
				if (w_vec.RDPLargeNeighbor) {
					ADD_OPT(optionsAux, "-DRDPCORNERS");
					ADD_OPT_INT(optionsAux, "-DSWINDOWX", w_vec.Ndx);
					ADD_OPT_INT(optionsAux, "-DSWINDOWY", w_vec.Ndy);
					ADD_OPT_INT(optionsAux, "-DSWINDOWZ", w_vec.Ndz);
				}
				if (w_vec.RDP_anatomical)
					ADD_OPT(optionsAux, "-DRDPREF");
			}
			if (MethodList.TV && !w_vec.data.TV_use_anatomical) {
				ADD_OPT(optionsAux, "-DTVGRAD");
				if (w_vec.data.TVtype == 6)
					ADD_OPT(optionsAux, "-DTVW1");
				else if (w_vec.data.TVtype == 4)
					ADD_OPT(optionsAux, "-DSATV");
				else if (w_vec.data.TVtype == 2)
					ADD_OPT(optionsAux, "-DJPTV");
				if (w_vec.derivType > 0) {
					ADD_OPT_INT(optionsAux, "-DDIFFTYPE", w_vec.derivType);
				}
			}
			else if ((MethodList.TV && w_vec.data.TV_use_anatomical) || MethodList.APLS) {
				ADD_OPT(optionsAux, "-DTVGRAD");
				if (w_vec.data.TVtype == 1)
					ADD_OPT(optionsAux, "-DANATOMICAL1");
				else if (w_vec.data.TVtype == 2)
					ADD_OPT(optionsAux, "-DANATOMICAL2");
				else if (w_vec.data.TVtype == 5 || MethodList.APLS)
					ADD_OPT(optionsAux, "-DANATOMICAL3");
				if (w_vec.derivType > 0) {
					ADD_OPT_INT(optionsAux, "-DDIFFTYPE", w_vec.derivType);
				}
			}
			if (MethodList.ProxTV) {
				ADD_OPT(optionsAux, "-DPROXTV");
				if (w_vec.UseL2Ball)
					ADD_OPT(optionsAux, "-DL2");
				if (w_vec.derivType > 0) {
					ADD_OPT_INT(optionsAux, "-DDIFFTYPE", w_vec.derivType);
				}
			}
			if (MethodList.ProxTGV || MethodList.TGV) {
				ADD_OPT(optionsAux, "-DPROXTV");
				ADD_OPT(optionsAux, "-DPROXTGV");
				if (w_vec.UseL2Ball)
					ADD_OPT(optionsAux, "-DL2");
				if (w_vec.derivType > 0) {
					ADD_OPT_INT(optionsAux, "-DDIFFTYPE", w_vec.derivType);
				}
				if (!inputScalars.TGV2D)
					ADD_OPT(optionsAux, "-DTGVZ");
			}
			if (local_sizePrior[1] > 0ULL) {
				ADD_OPT_INT(optionsAux, "-DLOCAL_SIZE", local_sizePrior[0]);
				ADD_OPT_INT(optionsAux, "-DLOCAL_SIZE2", local_sizePrior[1]);
				ADD_OPT_INT(optionsAux, "-DLOCAL_SIZE3", local_sizePrior[2]);
			}
			else {
				ADD_OPT_INT(optionsAux, "-DLOCAL_SIZE", local_sizePrior[0]);
			}
			ADD_OPT_INT(optionsAux, "-DCDRF_TZPT", cdrfTZPT);
			ADD_OPT_INT(optionsAux, "-DCDRF_YPT", cdrfYPT);
			ADD_OPT_INT(optionsAux, "-DCDRF_RMAX", cdrfRMax);
			// The model of the collimator response of the type-6 kernels (option CDRFModel), see cdrfTap in auxKernels.cl
			if (inputScalars.projector_type == 6) {
				ADD_OPT_INT(optionsAux, "-DCDRF_MODEL", static_cast<int>(inputScalars.cdrfModel6));
				// How the backprojection rotates a view back into the image (option type6BPRotation): the exact adjoint (default) or the fast gather
				if (inputScalars.bpRot6 == 1U)
					ADD_OPT(optionsAux, "-DTYPE6_BP_FAST");
				ADD_OPT_INT(optionsAux, "-DROT_ZPT", rotZPT(inputScalars));
			}
			if (MethodList.PKMA)
				ADD_OPT(optionsAux, "-DPKMA");
			else if (MethodList.MBSREM || MethodList.MRAMLA)
				ADD_OPT(optionsAux, "-DMBSREM");
			else if (MethodList.BSREM || MethodList.RAMLA)
				ADD_OPT(optionsAux, "-DBSREM");
			else if (MethodList.CPType) {
				ADD_OPT(optionsAux, "-DPDHG");
				if (inputScalars.subsets > 1)
					ADD_OPT(optionsAux, "-DSUBSETS");
			}
			if (inputScalars.projector_type == 6)
				ADD_OPT(optionsAux, "-DROTATE");
#if defined(CUDA) || defined(HIP)
			status = buildProgram(inputScalars.verbose, contentAux, programAux, optionsAux);
			if (status == NVRTC_SUCCESS && DEBUG) {
				mexPrint("Aux program built\n");
			}
			else if (status != NVRTC_SUCCESS)
				return status;
			if (status == NVRTC_SUCCESS)
				memAlloc.auxMod = true;
#elif defined(METAL)
			if (MethodList.MRP || MethodList.NLM || MethodList.RDP || MethodList.GGMRF || MethodList.hyperbolic ||
				MethodList.TV || MethodList.APLS || MethodList.ProxTV || MethodList.ProxTGV || MethodList.TGV ||
				MethodList.CPType || MethodList.PKMA || MethodList.BSREM || MethodList.MBSREM || MethodList.MRAMLA ||
				MethodList.RAMLA || inputScalars.projector_type == 6 || w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]) {
				status = buildProgram(inputScalars.verbose, contentAux, programAux, optionsAux);
				if (status != SUCCESS_VALUE)
					return status;
				memAlloc.auxMod = true;
			}
			else {
				programAux = nullptr;
				status = SUCCESS_VALUE;
			}
#elif defined(OPENCL)
			status = buildProgram(inputScalars.verbose, contentAux, CLContext, CLDeviceID, programAux, inputScalars.atomic_64bit, 
				inputScalars.atomic_32bit, optionsAux);
#endif // END CUDA
		}
		if (DEBUG) {
			mexPrintBase("status = %u\n", status);
			mexPrintBase("w_vec.NLM_MRP = %u\n", w_vec.NLM_MRP);
			mexPrintBase("w_vec.NLTV = %u\n", w_vec.NLTV);
			mexPrintBase("w_vec.NLRD = %u\n", w_vec.NLRD);
			mexPrintBase("w_vec.NLLange = %u\n", w_vec.NLLange);
			mexPrintBase("w_vec.NLLangeFiltered = %u\n", w_vec.NLLangeFiltered);
			mexEval();
		}
		return status;
			}

	/// <summary>
	/// Builds one backend program from the supplied source
	/// </summary>
	/// <param name="verbose the level of verbosity"></param>
	/// <param name="contentFP program code"></param>
#if defined(OPENCL)
	/// <param name="CLContext OpenCL context"></param>
	/// <param name="CLDeviceID OpenCL device ID"></param>
#endif // END CUDA
	/// <param name="program the program where to store the built program"></param>
#if defined(OPENCL)
	/// <param name="atomic_64bit are 64-bit (int64) atomics used"></param>
	/// <param name="atomic_32bit are 32-bit (int) atomics used"></param>
#endif // END CUDA
	/// <param name="options preprocessor values for the build"></param>
	/// <returns></returns>
#if defined(METAL)
	inline STATUS_t buildProgram(const int8_t verbose, std::string& content, PROGRAMHANDLE_t& program, std::vector<std::string>& options) {
		if (!mtlDevice) {
			mexPrint("No Metal device available");
			return -1;
		}
		if (DEBUG || verbose >= 3) {
			for (size_t ll = 0; ll < options.size(); ll++)
				mexPrintBase("%s ", options[ll].c_str());
			mexPrintBase("%s\n", "");
		}
		NS::Error* err = nullptr;
		NS::SharedPtr<MTL::CompileOptions> compileOptions = NS::TransferPtr(MTL::CompileOptions::alloc()->init());
		compileOptions->setMathMode(std::find(options.begin(), options.end(), "-DUSEMAD") != options.end() ? MTL::MathModeFast : MTL::MathModeRelaxed);
		NS::SharedPtr<NS::Dictionary> macros = makeMetalPreprocessorMacros(options);
		compileOptions->setPreprocessorMacros(macros.get());
		program = NS::TransferPtr(mtlDevice->newLibrary(
			NS::String::string(content.c_str(), NS::UTF8StringEncoding),
			compileOptions.get(),
			&err));
		if (!program) {
			const char* msg = (err && err->localizedDescription())
				? err->localizedDescription()->utf8String()
				: "unknown Metal compile error";
			mexPrintBase("newLibrary failed: %s\n", msg);
			return -1;
		}
		if (DEBUG || verbose >= 3)
			mexPrint("Metal program built\n");
		return SUCCESS_VALUE;
	}
#else
#if defined(CUDA) || defined(HIP)
	// ---- On-disk cache of the compiled CUDA/HIP program (PTX / code object) ----
	// The key is a 128-bit hash of the full source (including the headers), all compile options (which contain the target
	// architecture) and the NVRTC/HIPRTC version. KERNEL_CACHE=0 disables the cache, KERNEL_CACHE_DIR selects the folder.
	// Any problem (missing folder, bad header, size or checksum mismatch, module load failure) falls back to compiling.
	static uint64_t kcHash1(const void* data, const size_t n, uint64_t h) {
		const unsigned char* p = static_cast<const unsigned char*>(data);
		for (size_t i = 0; i < n; i++) {
			h ^= p[i];
			h *= 1099511628211ULL;
		}
		return h;
	}

	static uint64_t kcHash2(const void* data, const size_t n, uint64_t h) {
		const unsigned char* p = static_cast<const unsigned char*>(data);
		for (size_t i = 0; i < n; i++) {
			h = (h ^ p[i]) * 0x9E3779B97F4A7C15ULL;
			h ^= h >> 29;
		}
		return h;
	}

	static std::string kcGetEnv(const char* name, bool& isSet) {
		std::string value;
		isSet = false;
#if defined(_WIN32)
		char* buf = nullptr;
		size_t len = 0;
		if (_dupenv_s(&buf, &len, name) == 0 && buf != nullptr) {
			value = buf;
			isSet = true;
			std::free(buf);
		}
#else
		const char* v = std::getenv(name);
		if (v != nullptr) {
			value = v;
			isSet = true;
		}
#endif
		return value;
	}

	static std::string kcDirectory() {
		bool isSet = false;
		const std::string en = kcGetEnv("KERNEL_CACHE", isSet);
		if (isSet && (en == "0" || en == "off" || en == "false"))
			return std::string();
		std::string dir = kcGetEnv("KERNEL_CACHE_DIR", isSet);
		if (!isSet || dir.empty()) {
#if defined(_WIN32)
			std::string t = kcGetEnv("TEMP", isSet);
			if (!isSet || t.empty())
				t = kcGetEnv("TMP", isSet);
			if (!isSet || t.empty())
				t = ".";
			dir = t + "/omega_kernel_cache";
#else
			// The user id is part of the name, such that cached code is never taken from a folder of another user
			std::string t = kcGetEnv("TMPDIR", isSet);
			if (!isSet || t.empty())
				t = "/tmp";
			dir = t + "/omega_kernel_cache_" + std::to_string(static_cast<unsigned long>(getuid()));
#endif
		}
#if defined(_WIN32)
		_mkdir(dir.c_str());
#else
		mkdir(dir.c_str(), 0700);
#endif
		return dir;
	}

	inline std::string kcKey(const std::string& content, const std::vector<std::string>& options) const {
		uint64_t h1 = 14695981039346656037ULL, h2 = 0x243F6A8885A308D3ULL;
		auto add = [&](const std::string& s) {
			const uint64_t n = static_cast<uint64_t>(s.size());
			h1 = kcHash1(&n, sizeof(n), h1);
			h1 = kcHash1(s.data(), s.size(), h1);
			h2 = kcHash2(&n, sizeof(n), h2);
			h2 = kcHash2(s.data(), s.size(), h2);
		};
		add(content);
		add(nvrtcKernelHeader);
		add(nvrtcOrthHeader);
		for (const std::string& opt : options)
			add(opt);
		int vMaj = 0, vMin = 0;
		nvrtcVersion(&vMaj, &vMin);
		add("rtc" + std::to_string(vMaj) + "." + std::to_string(vMin));
		char hex[40];
		std::snprintf(hex, sizeof(hex), "%016llx%016llx", static_cast<unsigned long long>(h1), static_cast<unsigned long long>(h2));
		return std::string(hex);
	}

	struct KernelCacheHeader {
		char magic[8];
		char key[32];
		uint64_t size;
		uint64_t checksum;
	};

	static bool kcRead(const std::string& path, const std::string& key, std::vector<char>& data) {
		std::ifstream f(path.c_str(), std::ios::binary);
		if (!f)
			return false;
		KernelCacheHeader hdr;
		f.read(reinterpret_cast<char*>(&hdr), sizeof(hdr));
		if (!f || std::memcmp(hdr.magic, "OMGKC001", 8) != 0 || key.size() != 32 || std::memcmp(hdr.key, key.data(), 32) != 0)
			return false;
		if (hdr.size == 0ULL || hdr.size > (1ULL << 30))
			return false;
		data.resize(static_cast<size_t>(hdr.size));
		f.read(data.data(), static_cast<std::streamsize>(hdr.size));
		if (!f || f.gcount() != static_cast<std::streamsize>(hdr.size))
			return false;
		char extra;
		f.read(&extra, 1);
		if (f.gcount() != 0) // the file is longer than the header says
			return false;
		return kcHash1(data.data(), data.size(), 14695981039346656037ULL) == hdr.checksum;
	}

	static void kcWrite(const std::string& path, const std::string& key, const char* data, const size_t size) {
		if (key.size() != 32 || size == 0)
			return;
		static unsigned int counter = 0;
#if defined(_WIN32)
		const unsigned long pid = static_cast<unsigned long>(_getpid());
#else
		const unsigned long pid = static_cast<unsigned long>(getpid());
#endif
		const std::string tmp = path + ".tmp" + std::to_string(pid) + "_" + std::to_string(counter++);
		KernelCacheHeader hdr;
		std::memset(&hdr, 0, sizeof(hdr));
		std::memcpy(hdr.magic, "OMGKC001", 8);
		std::memcpy(hdr.key, key.data(), 32);
		hdr.size = static_cast<uint64_t>(size);
		hdr.checksum = kcHash1(data, size, 14695981039346656037ULL);
		{
			std::ofstream f(tmp.c_str(), std::ios::binary | std::ios::trunc);
			if (!f)
				return;
			f.write(reinterpret_cast<const char*>(&hdr), sizeof(hdr));
			f.write(data, static_cast<std::streamsize>(size));
			f.flush();
			if (!f) {
				f.close();
				std::remove(tmp.c_str());
				return;
			}
		}
		// The rename is atomic, a reader sees either the whole file or none
		if (std::rename(tmp.c_str(), path.c_str()) != 0) {
			// Windows does not replace an existing file, the content of the existing one is identical (same key)
			std::remove(path.c_str());
			if (std::rename(tmp.c_str(), path.c_str()) != 0)
				std::remove(tmp.c_str());
		}
	}

	inline nvrtcResult buildProgram(const int8_t verbose, std::string & content, CUmodule & module, std::vector<std::string>&options) {
		nvrtcResult status = NVRTC_SUCCESS;
		STATUS_t status2 = SUCCESS_VALUE;
		nvrtcProgram program;
		if (DEBUG || verbose >= 3) {
			for (int ll = 0; ll < options.size(); ll++)
				mexPrintBase("%s ", options[ll].c_str());
			mexPrintBase("%s\n", "");
#elif defined(OPENCL)
	inline STATUS_t buildProgram(const int8_t verbose, std::string contentFP, cl::Context & CLContext, cl::Device & CLDeviceID, 
		cl::Program & program, bool& atomic_64bit, const bool atomic_32bit, std::string options) {
		STATUS_t status = SUCCESS_VALUE;
		size_t pituus;
		if (atomic_64bit) {
			pituus = options.length();
			options += " -DCAST=long";
			options += " -DATOMIC";
			ADD_OPT_INT(options, "-DTH", TH);
#endif // END CUDA
		}
#if defined(CUDA) || defined(HIP)
		// Try the on-disk cache of the compiled program first
		const std::string cacheDir = kcDirectory();
		std::string cacheKey, cachePath;
		if (!cacheDir.empty()) {
			cacheKey = kcKey(content, options);
			cachePath = cacheDir + "/omega_" + cacheKey + ".bin";
			std::vector<char> cached;
			if (kcRead(cachePath, cacheKey, cached)) {
				CUmodule cachedModule = nullptr;
				if (cuModuleLoadDataEx(&cachedModule, cached.data(), 0, 0, 0) == CUDA_SUCCESS) {
					module = cachedModule;
					if (verbose >= 2)
						mexPrintBase("Kernel cache hit: %s\n", cachePath.c_str());
					return NVRTC_SUCCESS;
				}
			}
			if (verbose >= 2)
				mexPrintBase("Kernel cache miss: %s\n", cachePath.c_str());
		}
		// Supply the headers as actual headers (resolved by the #include directives in the source) instead
		// of concatenating them into the source string. opencl_functions_orth3D.h is only passed when it is
		// used (i.e. for the projector programs; it is empty for the auxiliary kernels).
		std::vector<const char*> headerSources, headerNames;
		headerSources.push_back(nvrtcKernelHeader.c_str());
		headerNames.push_back("general_opencl_functions.h");
		if (!nvrtcOrthHeader.empty()) {
			headerSources.push_back(nvrtcOrthHeader.c_str());
			headerNames.push_back("opencl_functions_orth3D.h");
		}
		status = nvrtcCreateProgram(&program, content.c_str(), "32bit", static_cast<int>(headerNames.size()), headerSources.data(), headerNames.data());
		if (status != NVRTC_SUCCESS) {
			std::cerr << nvrtcGetErrorString(status) << std::endl;
			return status;
#elif defined(OPENCL)
		else if (atomic_32bit) {
			options += " -DCAST=int";
			options += " -DATOMIC32";
			ADD_OPT_INT(options, "-DTH", TH32);
#endif // END CUDA
		}
#if defined(CUDA) || defined(HIP)
		// Build the program
		std::vector<const char*> optionsC;
		optionsC.reserve(options.size());
		for (const std::string& opt : options)
			optionsC.push_back(opt.c_str());
		status = nvrtcCompileProgram(program, optionsC.size(), optionsC.data());
		// Build log in case of failure
		if (status != NVRTC_SUCCESS) {
			std::cerr << nvrtcGetErrorString(status) << std::endl;
			mexPrint("Failed to build CUDA program. Build log: \n");
			size_t len;
			char* buffer;
			nvrtcGetProgramLogSize(program, &len);
			buffer = (char*)calloc(len, sizeof(size_t));
			nvrtcGetProgramLog(program, buffer);
			mexPrintBase("%s\n", buffer);
			free(buffer);
			nvrtcDestroyProgram(&program);
			return status;
#elif defined(OPENCL)
		else {
			options += " -DCAST=float";
#endif // END CUDA
		}
#if defined(CUDA) || defined(HIP)
		else if (verbose > 1)
			mexPrint("CUDA program built\n");
			size_t ptxSize;
			status = nvrtcGetPTXSize(program, &ptxSize);
			if (status != NVRTC_SUCCESS) {
				std::cerr << nvrtcGetErrorString(status) << std::endl;
				return status;
#elif defined(OPENCL)
		if (DEBUG || verbose >= 3)
			mexPrintBase("%s\n", options.c_str());
		if (atomic_64bit) {
			cl::string apu = CLDeviceID.getInfo<CL_DEVICE_EXTENSIONS>();
			cl::string apu2 = "cl_khr_int64_base_atomics";
			// NOTE: find returns npos when the extension is missing, size_t is unsigned (var < 0 is never true)
			size_t var = apu.find(apu2);
			if (var == cl::string::npos) {
				options.erase(pituus, options.size() + 1);
				options += " -DCAST=float";
				status = -1;
#endif // END CUDA
			}
#if defined(CUDA) || defined(HIP)
			char* ptx = new char[ptxSize];
			status = nvrtcGetPTX(program, ptx);
			if (status != NVRTC_SUCCESS) {
				std::cerr << nvrtcGetErrorString(status) << std::endl;
				return status;
#elif defined(OPENCL)
			else {
				std::vector<std::string> testi;
				testi.push_back(contentFP);
				cl::Program::Sources source(testi);
				program = cl::Program(CLContext, source);
				status = program.build({ CLDeviceID }, options.c_str());
				if (status == CL_SUCCESS && (DEBUG || verbose >= 3)) {
					mexPrint("OpenCL program (64-bit atomics) built\n");
#endif // END CUDA
				}
#if defined(CUDA) || defined(HIP)
				status2 = cuModuleLoadDataEx(&module, ptx, 0, 0, 0);
				CUDA_CHECK(status2, "\n", NVRTC_ERROR_BUILTIN_OPERATION_FAILURE);
				if (!cacheDir.empty())
					kcWrite(cachePath, cacheKey, ptx, ptxSize);
#elif defined(OPENCL)
				else if (status != CL_SUCCESS) {
					mexPrint("Failed to build 64-bit atomics program.\n");
#endif // END CUDA
					if (DEBUG) {
#if defined(CUDA) || defined(HIP)
						mexPrintBase("ptxSize = %u\n", ptxSize);
#elif defined(OPENCL)
						getErrorString(status);
						std::vector<cl::Device> dev;
						CLContext.getInfo(CL_CONTEXT_DEVICES, &dev);
						for (int ll = 0; ll < dev.size(); ll++) {
							cl_build_status status = program.getBuildInfo<CL_PROGRAM_BUILD_STATUS>(dev[ll]);
							if (status != CL_BUILD_ERROR)
								continue;
							std::string name = dev[ll].getInfo<CL_DEVICE_NAME>();
							std::string buildlog = program.getBuildInfo<CL_PROGRAM_BUILD_LOG>(dev[ll]);
							mexPrintBase("Build log for %s:\n %s", name.c_str(), buildlog.c_str());
#endif // END CUDA
						}
#if defined(CUDA) || defined(HIP)
						// Destroy the program.
						status = nvrtcDestroyProgram(&program);
						if (status != NVRTC_SUCCESS) {
							std::cerr << nvrtcGetErrorString(status) << std::endl;
							return status;
#endif // END CUDA
						}
#if defined(CUDA) || defined(HIP)
						delete[] ptx;
#elif defined(OPENCL)
						options.erase(pituus, options.size() + 1);
						options += " -DCAST=float";
					}
				}
			}
		else
			status = -1;
		// If not, use 32-bit atomic add (float)
		if (status != CL_SUCCESS) {
			status = CL_SUCCESS;
			atomic_64bit = false;
			std::vector<std::string> testi;
			testi.push_back(contentFP);
			cl::Program::Sources source(testi);
			program = cl::Program(CLContext, source);
			status = program.build({ CLDeviceID }, options.c_str());
			if (status == CL_SUCCESS && (DEBUG || verbose >= 3)) {
				mexPrint("OpenCL program built\n");
			}
			else if (status != CL_SUCCESS) {
				mexPrint("Failed to build OpenCL program.\n");
				getErrorString(status);
				std::vector<cl::Device> dev;
				CLContext.getInfo(CL_CONTEXT_DEVICES, &dev);
				for (int ll = 0; ll < dev.size(); ll++) {
					cl_build_status status = program.getBuildInfo<CL_PROGRAM_BUILD_STATUS>(dev[ll]);
					if (status != CL_BUILD_ERROR)
						continue;
					std::string name = dev[ll].getInfo<CL_DEVICE_NAME>();
					std::string buildlog = program.getBuildInfo<CL_PROGRAM_BUILD_LOG>(dev[ll]);
					mexPrintBase("Build log for %s:\n %s", name.c_str(), buildlog.c_str());
				}
			}
		}
#endif // END CUDA
		return status;
	}
#endif // END METAL buildProgram

		/// <summary>
	/// Creates the necessary backend kernels from the input programs
	/// </summary>
	/// <param name="kernelFP forward projection kernel"></param>
	/// <param name="kernelBP backprojection kernel"></param>
	/// <param name="kernelNLM NLM kernel"></param>
	/// <param name="kernelMed MRP kernel"></param>
	/// <param name="kernelRDP RDP kernel"></param>
	/// <param name="programFP program containing forward projection"></param>
	/// <param name="programBP program containing backprojection"></param>
	/// <param name="programAux program containing NLM/MRP/RDP"></param>
	/// <param name="MethodList reconstruction algorithms selected"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters"></param>
	/// <returns></returns>
        inline STATUS_t createKernels(KERNELHANDLE_t & kernelFP, KERNELHANDLE_t & kernelBP, KERNELHANDLE_t & kernelNLM, KERNELHANDLE_t & kernelMed,
			KERNELHANDLE_t & kernelRDP, KERNELHANDLE_t & kernelGGMRF, const PROGRAMHANDLE_t & programFP, const PROGRAMHANDLE_t & programBP, const PROGRAMHANDLE_t & programAux,
#if defined(METAL) || defined(OPENCL)
			const PROGRAMHANDLE_t & programSens, 
#endif // END METAL/OPENCL
            const RecMethods & MethodList, const Weighting & w_vec, const scalarStruct & inputScalars, const int type = -1) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(METAL)
#ifdef AF
			MTL::CommandQueue* arrayFireQueue = afmtl::getQueue();
			queueFP = NS::RetainPtr(arrayFireQueue);
			queueBP = NS::RetainPtr(arrayFireQueue);
#else
			queueFP = NS::TransferPtr(mtlDevice->newCommandQueue());
			queueBP = NS::TransferPtr(mtlDevice->newCommandQueue());
#endif
			if (!queueFP || !queueBP) {
				mexPrint("Unable to create Metal command queues");
				return -1;
			}
#endif // END METAL
			// Kernel for the OS-methods (OSEM, RAMLA, RBI, BSREM, etc.)
			if (inputScalars.FPType == 4 || inputScalars.BPType == 4) {
				if (inputScalars.FPType == 4) {
					CREATE_KERNEL(kernelFP, programFP, "projectorType4Forward", "Failed to create projector type 4 FP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 4 FP successfully created\n");
					}
				}
				if (inputScalars.BPType == 4) {
					if (inputScalars.FPType == 4 && inputScalars.CT)
						GET_KERNEL(kernelBP, programBP, "projectorType4Backward");
					else if (!inputScalars.CT)
						GET_KERNEL(kernelBP, programBP, "projectorType4Forward");
					else
						CREATE_KERNEL(kernelBP, programBP, "projectorType4Backward", "Failed to create projector type 4 BP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 4 BP successfully created\n");
					}
				}
			}
			if (inputScalars.FPType == 5 || inputScalars.BPType == 5) {
				if (inputScalars.FPType == 5) {
					CREATE_KERNEL(kernelFP, programFP, "projectorType5Forward", "Failed to create projector type 5 FP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 5 FP successfully created\n");
					}
				}
				if (inputScalars.BPType == 5) {
					if (inputScalars.FPType == 5)
						GET_KERNEL(kernelBP, programFP, "projectorType5Backward");
					else
						GET_KERNEL(kernelBP, programBP, "projectorType5Backward");
					KCHECK("Failed to create projector type 5 BP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 5 BP successfully created\n");
					}
				}
			}
			if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 1 || 
				inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				if ((inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3)) {
					GET_KERNEL(kernelFP, programFP, "projectorType123");
					KCHECK("Failed to create projector type 1-3 FP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 1-3 FP successfully created\n");
					}
				}
				if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					GET_KERNEL(kernelBP, programBP, "projectorType123");
					KCHECK("Failed to create projector type 1-3 BP kernel\n");
					if (DEBUG || inputScalars.verbose >= 3) {
						mexPrint(BACKEND_STR " kernel for projector type 1-3 BP successfully created\n");
					}
				}
			}
		if (MethodList.MRP) {
			CREATE_KERNEL(kernelMed, programAux, "medianFilter3D", "Failed to create Median kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Median kernel successfully created\n");
			}
		}
		if (MethodList.NLM) {
			CREATE_KERNEL(kernelNLM, programAux, "NLM", "Failed to create NLM kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("NLM kernel successfully created\n");
			}
		}
		if (MethodList.RDP) {
			CREATE_KERNEL(kernelRDP, programAux, "RDPKernel", "Failed to create RDP kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("RDP kernel successfully created\n");
			}
		}
		if (MethodList.GGMRF) {
			CREATE_KERNEL(kernelGGMRF, programAux, "GGMRFKernel", "Failed to create GGMRF kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("GGMRF kernel successfully created\n");
			}
		}
		if (MethodList.TV || MethodList.APLS) {
			CREATE_KERNEL(kernelTV, programAux, "TVKernel", "Failed to create TV kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("TV kernel successfully created\n");
			}
		}
		if (MethodList.hyperbolic) {
			CREATE_KERNEL(kernelHyper, programAux, "hyperbolicKernel", "Failed to create hyperbolic prior kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Hyperbolic prior kernel successfully created\n");
			}
		}
		if (MethodList.PKMA || MethodList.BSREM || MethodList.MBSREM || MethodList.MRAMLA || MethodList.RAMLA) {
			CREATE_KERNEL(kernelPoisson, programAux, "PoissonUpdate", "Failed to create Poisson Update kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Poisson Update kernel successfully created\n");
			}
		}
		if (MethodList.CPType) {
			CREATE_KERNEL(kernelPDHG, programAux, "PDHGUpdate", "Failed to create PDHG Update kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("PDHG Update kernel successfully created\n");
			}
		}
		if (MethodList.ProxTV || MethodList.ProxTGV || MethodList.TGV) {
			CREATE_KERNEL(kernelProxTVDiv, programAux, "ProxTVDivergence", "Failed to create proximal TV divergence kernel\n");
			CREATE_KERNEL(kernelProxTVGrad, programAux, "ProxTVGradient", "Failed to create proximal TV gradient kernel\n");
		}
		if (MethodList.ProxTGV || MethodList.TGV) {
			CREATE_KERNEL(kernelProxTGVDiv, programAux, "ProxTGVDivergence", "Failed to create proximal TGV divergence kernel\n");
			CREATE_KERNEL(kernelProxTGVSymmDeriv, programAux, "ProxTGVSymmDeriv", "Failed to create proximal TGV symmetric derivative kernel\n");
		}
#if !defined(METAL)
	#if defined(OPENCL)
		if (type == 0) {
			kernelsumma = cl::Kernel(programAux, "summa", &status);
			OCL_CHECK(status, "Failed to create implementation 3 kernels\n", -1);
			kernelEstimate = cl::Kernel(programAux, "computeEstimate", &status);
			OCL_CHECK(status, "Failed to create implementation 3 kernels\n", -1);
			kernelForward = cl::Kernel(programAux, "forward", &status);
			if (inputScalars.use_psf) {
				kernelPSFf = cl::Kernel(programAux, "Convolution3D_f", &status);
				kernelPSF = cl::Kernel(programAux, "Convolution3D", &status);
			}
			OCL_CHECK(status, "Failed to create implementation 3 kernels\n", -1);
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Implementation 3 kernels successfully created\n");
			}
		}
#endif // END CUDA
#endif // END non-Metal auxiliary kernel creation
		if (w_vec.precondTypeMeas[1] || w_vec.precondTypeIm[5]) {
			CREATE_KERNEL(kernelElementMultiply, programAux, "vectorElementMultiply", "Failed to create element-wise multiplication kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Element-wise kernels successfully created\n");
			}
			CREATE_KERNEL(kernelElementDivision, programAux, "vectorElementDivision", "Failed to create element-wise division kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Element-wise kernels successfully created\n");
			}
			}
		if (inputScalars.computeSensImag && inputScalars.listmode > 0) {
			if (inputScalars.BPType == 4)
				GET_KERNEL(kernelSensList, programSens, "projectorType4Forward");
			else
				CREATE_KERNEL(kernelSensList, programSens, "projectorType123", "Failed to create sensitivity image kernels\n");
		}
		if (inputScalars.projector_type == 6) {
			CREATE_KERNEL(kernelRotate, programAux, "rotate", "Failed to create bilinear rotation kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Bilinear rotation kernel successfully created\n");
			}
			CREATE_KERNEL(kernelConvCDRF, programAux, "convolveCDRF", "Failed to create the collimator response convolution kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Collimator response convolution kernel successfully created\n");
			}
			// The fused per-view kernels, see type6FusedAllowed in functions.hpp
			CREATE_KERNEL(kernelCDRFWeights, programAux, "cdrfWeights", "Failed to create the collimator response weight kernel\n");
			CREATE_KERNEL(kernelCDRFAxial, programAux, "cdrfAxial", "Failed to create the fused axial collimator response kernel\n");
			CREATE_KERNEL(kernelCDRFAxialGW, programAux, "cdrfAxialGW", "Failed to create the tiled axial collimator response kernel with global weights\n");
			CREATE_KERNEL(kernelCDRFAxialDirect, programAux, "cdrfAxialDirect", "Failed to create the untiled axial collimator response kernel\n");
			CREATE_KERNEL(kernelCDRFTransFP, programAux, "cdrfTransFP", "Failed to create the fused transaxial collimator response kernel (forward projection)\n");
			CREATE_KERNEL(kernelCDRFTransFPDirect, programAux, "cdrfTransFPDirect", "Failed to create the untiled transaxial collimator response kernel (forward projection)\n");
			CREATE_KERNEL(kernelCDRFTransBP, programAux, "cdrfTransBP", "Failed to create the fused transaxial collimator response kernel (backprojection)\n");
			CREATE_KERNEL(kernelCDRFTransBPDirect, programAux, "cdrfTransBPDirect", "Failed to create the untiled transaxial collimator response kernel (backprojection)\n");
			CREATE_KERNEL(kernelResampleTo, programAux, "resampleToDetector", "Failed to create the detector resampling kernel\n");
			CREATE_KERNEL(kernelResampleFrom, programAux, "resampleFromDetector", "Failed to create the detector resampling kernel (backprojection)\n");
			// The batched variants, see TYPE6_BATCH in functions.hpp
			CREATE_KERNEL(kernelRotateB, programAux, "rotateB", "Failed to create the batched bilinear rotation kernel\n");
			CREATE_KERNEL(kernelRotateBackB, programAux, "rotateBackB", "Failed to create the batched rotation kernel of the backprojection\n");
			CREATE_KERNEL(kernelCDRFAxialB, programAux, "cdrfAxialB", "Failed to create the batched axial collimator response kernel\n");
			CREATE_KERNEL(kernelCDRFTransFPB, programAux, "cdrfTransFPB", "Failed to create the batched transaxial collimator response kernel (forward projection)\n");
			CREATE_KERNEL(kernelCDRFTransBPB, programAux, "cdrfTransBPB", "Failed to create the batched transaxial collimator response kernel (backprojection)\n");
			CREATE_KERNEL(kernelResampleToB, programAux, "resampleToDetectorB", "Failed to create the batched detector resampling kernel\n");
			if (DEBUG || inputScalars.verbose >= 3) {
				mexPrint("Fused collimator response kernels successfully created\n");
			}
		}
		return status;
	}

#if !defined(METAL)
	// Smallest number of subsets for which no subset of a time step with nProj projections has more than limit projections. Follows the
	// split of the projections into subsets: subset type 0 (contiguous blocks, the last subset takes the remainder), subset type 12
	// (pairs of projections half a rotation apart) and the other types (balanced: the first subsets have one extra projection).
	// Returns 0 if no number of subsets is enough
	static inline int64_t minSubsetsForProjections(const int64_t nProj, const int64_t limit, const uint32_t subsetType) {
		if (nProj <= 0 || limit <= 0)
			return 0;
		for (int64_t N = 1; N <= nProj; N++) {
			int64_t maxLen = 0;
			if (N == 1)
				maxLen = nProj;
			else if (subsetType == 0) {
				const int64_t val = nProj / N;
				maxLen = (std::max)(val, nProj - val * (N - 1));
			}
			else if (subsetType == 12)
				maxLen = 2 * ((nProj / 2 + N - 1) / N);
			else
				maxLen = (nProj + N - 1) / N;
			if (maxLen <= limit)
				return N;
		}
		return 0;
	}

	// Maximum width, height and depth of a 3D texture/image of the device. Returns false if the limits could not be queried
	inline bool getMax3DTextureSize(int64_t& maxW, int64_t& maxH, int64_t& maxD) const {
#if defined(CUDA) || defined(HIP)
		int w = 0, h = 0, d = 0;
		if (cuDeviceGetAttribute(&w, CU_DEVICE_ATTRIBUTE_MAXIMUM_TEXTURE3D_WIDTH, CUDeviceID[0]) != CUDA_SUCCESS ||
			cuDeviceGetAttribute(&h, CU_DEVICE_ATTRIBUTE_MAXIMUM_TEXTURE3D_HEIGHT, CUDeviceID[0]) != CUDA_SUCCESS ||
			cuDeviceGetAttribute(&d, CU_DEVICE_ATTRIBUTE_MAXIMUM_TEXTURE3D_DEPTH, CUDeviceID[0]) != CUDA_SUCCESS)
			return false;
#elif defined(OPENCL)
		cl_int s1 = CL_SUCCESS, s2 = CL_SUCCESS, s3 = CL_SUCCESS;
		const size_t w = CLDeviceID[0].getInfo<CL_DEVICE_IMAGE3D_MAX_WIDTH>(&s1);
		const size_t h = CLDeviceID[0].getInfo<CL_DEVICE_IMAGE3D_MAX_HEIGHT>(&s2);
		const size_t d = CLDeviceID[0].getInfo<CL_DEVICE_IMAGE3D_MAX_DEPTH>(&s3);
		if (s1 != CL_SUCCESS || s2 != CL_SUCCESS || s3 != CL_SUCCESS)
			return false;
#endif
		if (w <= 0 || h <= 0 || d <= 0)
			return false;
		maxW = static_cast<int64_t>(w);
		maxH = static_cast<int64_t>(h);
		maxD = static_cast<int64_t>(d);
		return true;
	}

	// CT: gives a clear error if a 3D texture needed by the projectors exceeds the maximum 3D texture size of the device (otherwise the
	// texture creation fails with an obscure error). Checks the texture of the measurements of the type 4 and 5 backprojection (one layer
	// per projection of a subset, when the layered 2D texture is not used) and the textures of the image volume of the forward
	// projections. Has to be called after the layered texture decisions of createProgram. Returns -1 if a texture does not fit
	inline int checkTextureLimits(const scalarStruct& inputScalars, const RecMethods& MethodList) const {
		if (!inputScalars.CT || inputScalars.listmode != 0 || inputScalars.useBuffers)
			return 0;
		const bool bpTexture = (inputScalars.BPType == 4 || inputScalars.BPType == 5) && !backprojectionImageLayered(inputScalars);
		// The FDK does not forward project
		const bool fpTexture = !MethodList.FDK && inputScalars.FPType >= 1 && inputScalars.FPType <= 5;
		if (!bpTexture && !fpTexture)
			return 0;
		int64_t limW = 0, limH = 0, limD = 0;
		if (!getMax3DTextureSize(limW, limH, limD))
			return 0;
		if (bpTexture) {
			const int64_t extra = inputScalars.BPType == 5 ? 1 : 0;
			const int64_t texW = static_cast<int64_t>(inputScalars.nRowsD) + extra;
			const int64_t texH = static_cast<int64_t>(inputScalars.nColsD) + extra;
			if (texW > limW) {
				char msg[512];
				std::snprintf(msg, sizeof(msg), "The width of the projection images (nRowsD%s = %lld) exceeds the maximum 3D texture width of the device (%lld). "
					"The projections are read from a 3D texture.\n", extra ? " + 1" : "", static_cast<long long>(texW), static_cast<long long>(limW));
				mexPrint(msg);
				return -1;
			}
			if (texH > limH) {
				char msg[512];
				std::snprintf(msg, sizeof(msg), "The height of the projection images (nColsD%s = %lld) exceeds the maximum 3D texture height of the device (%lld). "
					"The projections are read from a 3D texture.\n", extra ? " + 1" : "", static_cast<long long>(texH), static_cast<long long>(limH));
				mexPrint(msg);
				return -1;
			}
			if (inputScalars.maxProjPerCall > limD) {
				const int64_t minSubsets = minSubsetsForProjections(inputScalars.maxProjPerFrame, limD, inputScalars.subsetType);
				char msg[512];
				const int len = std::snprintf(msg, sizeof(msg), "The number of projections in a subset (%lld) exceeds the maximum 3D texture depth of the device (%lld).",
					static_cast<long long>(inputScalars.maxProjPerCall), static_cast<long long>(limD));
				if (minSubsets > 0 && len > 0 && len < static_cast<int>(sizeof(msg)))
					std::snprintf(msg + len, sizeof(msg) - len, " Use at least %lld subsets.", static_cast<long long>(minSubsets));
				mexPrint(msg);
				mexPrint("\n");
				return -1;
			}
		}
		if (fpTexture) {
			// largeDim is available only with the projector types 4 and 14 (the forward projection of type 4 or 1 and the backprojection of
			// type 4) and with the algorithms PDHG, PKMA and FDK
			const bool largeDimSupported = inputScalars.BPType == 4 && (inputScalars.FPType == 1 || inputScalars.FPType == 4) &&
				(MethodList.PDHG || MethodList.PDHGKL || MethodList.PDHGL1 || MethodList.PDDY || MethodList.PKMA || MethodList.FDK);
			// Checks one texture of the image volume. zDim is the index (0 = width, 1 = height, 2 = depth) of the dimension that is the
			// axial direction of the volume and zExtra the number of added elements in it. largeDim divides only that one
			auto checkTexture = [&](const char* texName, const int64_t dims[3], const char* const dimNames[3], const int zDim, const int64_t zExtra,
				const int64_t Nz, const bool chunk) -> int {
				const int64_t limits[3] = { limW, limH, limD };
				const char* const limNames[3] = { "width", "height", "depth" };
				for (int jj = 0; jj < 3; jj++) {
					if (dims[jj] <= limits[jj])
						continue;
					char msg[768];
					const int len = std::snprintf(msg, sizeof(msg), "The %s texture exceeds the maximum 3D texture %s of the device in the %s: %lld%s, the limit is %lld.", texName,
						limNames[jj], dimNames[jj], static_cast<long long>(dims[jj]), (jj == zDim && chunk) ? " (in one largeDim chunk)" : "",
						static_cast<long long>(limits[jj]));
					if (jj == zDim && !chunk && inputScalars.nMultiVolumes == 0 && largeDimSupported) {
						int64_t minChunks = 0;
						for (int64_t N = 2; N <= Nz; N++) {
							if (Nz / N + Nz % N + zExtra <= limits[jj]) {
								minChunks = N;
								break;
							}
						}
						if (minChunks > 0 && len > 0 && len < static_cast<int>(sizeof(msg)))
							std::snprintf(msg + len, sizeof(msg) - len, " Use largeDim (options.largeDim = true) with at least %lld subsets.", static_cast<long long>(minChunks));
					}
					mexPrint(msg);
					mexPrint("\n");
					return -1;
				}
				return 0;
			};
			for (int kk = 0; kk <= inputScalars.nMultiVolumes; kk++) {
				const int64_t nx = static_cast<int64_t>(inputScalars.Nx[kk]);
				const int64_t ny = static_cast<int64_t>(inputScalars.Ny[kk]);
				int64_t nz = static_cast<int64_t>(inputScalars.Nz[kk]);
				// With largeDim the first subvolume is the largest
				const bool chunk = inputScalars.largeDim && kk == 0 && inputScalars.subsets > 1U;
				if (chunk)
					nz = nz / static_cast<int64_t>(inputScalars.subsets) + nz % static_cast<int64_t>(inputScalars.subsets);
				if (inputScalars.FPType != 5) {
					const int64_t dims[3] = { nx, ny, nz * static_cast<int64_t>(inputScalars.nRekos) };
					const char* const names[3] = { "x-direction (Nx)", "y-direction (Ny)", "z-direction (Nz)" };
					if (checkTexture("forward projection image", dims, names, 2, 0, static_cast<int64_t>(inputScalars.Nz[kk]), chunk) != 0)
						return -1;
				}
				else if (!inputScalars.layeredFP5) {
					const int64_t dimsA[3] = { ny + 1, nz + 1, nx };
					const char* const namesA[3] = { "y-direction (Ny + 1)", "z-direction (Nz + 1)", "x-direction (Nx)" };
					if (checkTexture("integral image of the type 5 forward projection", dimsA, namesA, 1, 1, static_cast<int64_t>(inputScalars.Nz[kk]), chunk) != 0)
						return -1;
					const int64_t dimsB[3] = { nx + 1, nz + 1, ny };
					const char* const namesB[3] = { "x-direction (Nx + 1)", "z-direction (Nz + 1)", "y-direction (Ny)" };
					if (checkTexture("integral image of the type 5 forward projection", dimsB, namesB, 1, 1, static_cast<int64_t>(inputScalars.Nz[kk]), chunk) != 0)
						return -1;
				}
			}
		}
		return 0;
	}
#endif

	// True if the backprojection input image (measurements of type 4, integral image of the projections of type 5) is a 2D layered texture
	inline bool backprojectionImageLayered(const scalarStruct& inputScalars) const {
		return inputScalars.BPType == 5 ? inputScalars.layeredBP5 : inputScalars.layeredBP;
	}

	// Number of detector columns handled by one thread of the type 5 forward projection, the user option NVOXELSFP (at least 1). The footprint
	// of the first column is reused for the others, which is exact only when the detector columns are parallel to the z-axis and the detector
	// rows are perpendicular to it. With a tilted or in-plane rotated detector values larger than 1 are approximate
	inline uint32_t forwardProjectionColumns(const scalarStruct& inputScalars) const {
		return inputScalars.NVOXELSFP > 0U ? inputScalars.NVOXELSFP : 1U;
	}

	// Number of voxels in the axial direction handled by one thread of the type 5 backprojection, the user option NVOXELS5 (at least 1). Two of
	// the four integral image values of the previous voxel are reused, which is exact only when the detector panel is not tilted or rotated in
	// its plane. The curved detector of helical CT always uses one voxel per thread. Metal honors NVOXELS5, whose default remains one.
	inline uint64_t backprojectionVoxelsType5(const scalarStruct& inputScalars) const {
		if (inputScalars.useHelical)
			return 1ULL;
		return inputScalars.NVOXELS5 > 0U ? static_cast<uint64_t>(inputScalars.NVOXELS5) : 1ULL;
	}

	// Number of voxels in the axial direction handled by one thread of the helical type 4 or 5 backprojection
	inline int64_t projectionWindowVoxels(const scalarStruct& inputScalars) const {
		return inputScalars.BPType == 5 ? static_cast<int64_t>(backprojectionVoxelsType5(inputScalars)) : static_cast<int64_t>(NVOXELSHELICAL);
	}

	// Number of axial voxel blocks of volume ii
	inline int64_t projectionWindowBlocks(const scalarStruct& inputScalars, const int ii) const {
		const int64_t nv = projectionWindowVoxels(inputScalars);
		return (static_cast<int64_t>(inputScalars.Nz[ii]) + nv - 1) / nv;
	}

	// For each axial voxel block of volume ii, the range of projections that can reach the detector. Every projection is tested, so
	// the range is correct for any projection order, though it only stays narrow when the source height is monotonic
	inline void computeProjectionWindow(std::vector<int32_t>& window, const float* xs, const float* angles, const int64_t nProj,
		const scalarStruct& inputScalars, const float dPitchY, const int ii) const {
		const int64_t nv = projectionWindowVoxels(inputScalars);
		const int64_t nBlocks = projectionWindowBlocks(inputScalars, ii);
		const double rr = static_cast<double>(inputScalars.helicalRadius);
		const double dz = static_cast<double>(inputScalars.dz[ii]);
		const double bz = static_cast<double>(inputScalars.bz[ii]);
		const double zEnd = bz + static_cast<double>(inputScalars.Nz[ii]) * dz;
		// Corners of the image box in the transaxial plane
		const double cornerX[2] = { static_cast<double>(inputScalars.bx[ii]),
			static_cast<double>(inputScalars.bx[ii]) + static_cast<double>(inputScalars.Nx[ii]) * static_cast<double>(inputScalars.dx[ii]) };
		const double cornerY[2] = { static_cast<double>(inputScalars.by[ii]),
			static_cast<double>(inputScalars.by[ii]) + static_cast<double>(inputScalars.Ny[ii]) * static_cast<double>(inputScalars.dy[ii]) };
		// Axial half extent of the detector with one row of margin on each side
		const double halfWidth = (static_cast<double>(inputScalars.nColsD) / 2. + 1.) * static_cast<double>(dPitchY);
		std::vector<int32_t> first(nBlocks, std::numeric_limits<int32_t>::max());
		std::vector<int32_t> last(nBlocks, 0);
		for (int64_t k = 0; k < nProj; k++) {
			const double sX = static_cast<double>(xs[k * 6]), sY = static_cast<double>(xs[k * 6 + 1]), sZ = static_cast<double>(xs[k * 6 + 2]);
			const double dX = static_cast<double>(xs[k * 6 + 3]), dY = static_cast<double>(xs[k * 6 + 4]), dZ = static_cast<double>(xs[k * 6 + 5]);
			const double a = static_cast<double>(angles[k]);
			// Arc center. The source is inside the detector cylinder, so the ray from the source to a point of the image box has
			// to travel at least r - |s - C| in the transaxial plane, relative to the largest transaxial distance to the box
			const double cX = dX - rr * std::cos(a);
			const double cY = dY + rr * std::sin(a);
			const double dSC = std::sqrt((sX - cX) * (sX - cX) + (sY - cY) * (sY - cY));
			double maxDist = 0.;
			for (int cx = 0; cx < 2; cx++)
				for (int cy = 0; cy < 2; cy++)
					maxDist = std::max(maxDist, std::sqrt((cornerX[cx] - sX) * (cornerX[cx] - sX) + (cornerY[cy] - sY) * (cornerY[cy] - sY)));
			const double tMin = maxDist > 0. ? (rr - dSC) / maxDist : 0.;
			const double zMin = dZ - halfWidth;
			const double zMax = dZ + halfWidth;
			for (int64_t b = 0; b < nBlocks; b++) {
				const double zLow = bz + static_cast<double>(b * nv) * dz;
				const double zHigh = std::min(zLow + static_cast<double>(nv) * dz, zEnd);
				const bool invisible = (zLow > sZ && sZ + tMin * (zLow - sZ) > zMax) || (zHigh < sZ && sZ + tMin * (zHigh - sZ) < zMin);
				if (!invisible) {
					first[b] = std::min(first[b], static_cast<int32_t>(k));
					last[b] = std::max(last[b], static_cast<int32_t>(k + 1));
				}
			}
		}
		window.assign(static_cast<size_t>(2 * nBlocks), 0);
		for (int64_t b = 0; b < nBlocks; b++) {
			// A block with no visible projection gets an empty range
			if (first[b] != std::numeric_limits<int32_t>::max()) {
				window[2 * b] = first[b];
				window[2 * b + 1] = last[b];
			}
		}
	}
public:
#if defined(METAL)
	inline int refreshPriorImageTextureFromBuffer(const DEVBUFF_t& source, const size_t width,
		const size_t height, const size_t depth, const int volume) {
		if (volume < 0 || FPTexCache.size() <= static_cast<size_t>(volume) || !FPTexCache[static_cast<size_t>(volume)])
			return -1;
		const MetalTextureSpec spec = metalTextureSpec(width, height, depth, true);
		const int status = copyMetalBufferToTexture(source, FPTexCache[static_cast<size_t>(volume)], spec);
		if (status != SUCCESS_VALUE)
			return status;
		vec_opencl.d_image_os = FPTexCache[static_cast<size_t>(volume)];
		return SUCCESS_VALUE;
	}
#endif

	struct ImageAttenuationGrid {
		uint32_t Nx = 1U, Ny = 1U, Nz = 1U;
		float dx = 1.f, dy = 1.f, dz = 1.f;
		float bx = 0.f, by = 0.f, bz = 0.f;
		size_t size = 1ULL;
	};

	inline ImageAttenuationGrid imageAttenuationGrid(const scalarStruct& inputScalars, const bool coarse) const {
		ImageAttenuationGrid grid;
		const size_t resolution = (coarse && inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0) ? 1ULL : 0ULL;
		const size_t metadataOffset = resolution * 3ULL;
		if (inputScalars.imageAttenuationGridDims[metadataOffset] > 0U &&
			inputScalars.imageAttenuationGridDims[metadataOffset + 1ULL] > 0U &&
			inputScalars.imageAttenuationGridDims[metadataOffset + 2ULL] > 0U) {
			grid.Nx = inputScalars.imageAttenuationGridDims[metadataOffset];
			grid.Ny = inputScalars.imageAttenuationGridDims[metadataOffset + 1ULL];
			grid.Nz = inputScalars.imageAttenuationGridDims[metadataOffset + 2ULL];
			grid.dx = inputScalars.imageAttenuationGridSpacing[metadataOffset];
			grid.dy = inputScalars.imageAttenuationGridSpacing[metadataOffset + 1ULL];
			grid.dz = inputScalars.imageAttenuationGridSpacing[metadataOffset + 2ULL];
			grid.bx = inputScalars.imageAttenuationGridOrigin[metadataOffset];
			grid.by = inputScalars.imageAttenuationGridOrigin[metadataOffset + 1ULL];
			grid.bz = inputScalars.imageAttenuationGridOrigin[metadataOffset + 2ULL];
		}
		else {
			grid.Nx = inputScalars.Nx[0]; grid.Ny = inputScalars.Ny[0]; grid.Nz = inputScalars.Nz[0];
			grid.dx = inputScalars.dx[0]; grid.dy = inputScalars.dy[0]; grid.dz = inputScalars.dz[0];
			grid.bx = inputScalars.bx[0]; grid.by = inputScalars.by[0]; grid.bz = inputScalars.bz[0];
		}
		grid.size = static_cast<size_t>(grid.Nx) * grid.Ny * grid.Nz;
		return grid;
	}

	inline size_t imageAttenuationFrameStride(const scalarStruct& inputScalars) const {
		if (inputScalars.multiResolution && inputScalars.SPECT && inputScalars.CTAttenuation && inputScalars.attenuation_correction && inputScalars.nMultiVolumes > 0)
			return imageAttenuationGrid(inputScalars, false).size + imageAttenuationGrid(inputScalars, true).size;
		return static_cast<size_t>(inputScalars.im_dim[0]);
	}

	ProjectorClass()
#if defined(METAL)
		: autoreleasePool(NS::TransferPtr(NS::AutoreleasePool::alloc()->init()))
#endif
	{}

#if defined(METAL) || defined(OPENCL) || defined(CUDA) || defined(HIP) // Used for implementations 3 and 5
#if defined(METAL) || defined(OPENCL)
	inline DEVBUFF_t makeDeviceBuffer(const size_t bytes, const UINT64_t flags, STATUS_t& status) {
		DEVBUFF_t buffer{};
#if defined(METAL)
		(void)flags;
		buffer = NS::TransferPtr(mtlDevice->newBuffer(static_cast<NS::UInteger>(bytes), (MTL::ResourceOptions)MTL::ResourceStorageModeShared));
		status = buffer.get() ? SUCCESS_VALUE : -1;
#elif defined(OPENCL)
		buffer = cl::Buffer(CLContext, static_cast<cl_mem_flags>(flags), bytes, NULL, &status);
#endif
		return buffer;
	}

	inline STATUS_t writeDeviceBuffer(DEVBUFF_t& buffer, const void* input, const size_t bytes) {
#if defined(METAL)
		if (!buffer || !buffer->contents())
			return -1;
		std::memcpy(buffer->contents(), input, bytes);
		return SUCCESS_VALUE;
#elif defined(OPENCL)
		return CLCommandQueue[0].enqueueWriteBuffer(buffer, CL_FALSE, 0, bytes, input);
#endif
	}

	inline STATUS_t readDeviceBuffer(const DEVBUFF_t& buffer, void* output, const size_t bytes) {
#if defined(METAL)
		if (!buffer || !buffer->contents())
			return -1;
		std::memcpy(output, buffer->contents(), bytes);
		return SUCCESS_VALUE;
#elif defined(OPENCL)
		return CLCommandQueue[0].enqueueReadBuffer(buffer, CL_FALSE, 0, bytes, output);
#endif
	}

	template <typename T>
	inline STATUS_t fillDeviceBuffer(DEVBUFF_t& buffer, const T value, const size_t bytes) {
#if defined(METAL)
		if (!buffer || !buffer->contents())
			return -1;
		if (value == static_cast<T>(0)) {
			std::memset(buffer->contents(), 0, bytes);
		}
		else {
			size_t offset = 0;
			while (offset + sizeof(T) <= bytes) {
				std::memcpy(static_cast<unsigned char*>(buffer->contents()) + offset, &value, sizeof(T));
				offset += sizeof(T);
			}
			if (offset < bytes)
				std::memcpy(static_cast<unsigned char*>(buffer->contents()) + offset, &value, bytes - offset);
		}
		return SUCCESS_VALUE;
#elif defined(OPENCL)
		return CLCommandQueue[0].enqueueFillBuffer(buffer, value, 0, bytes);
#endif
	}
#elif defined(CUDA) || defined(HIP)
	// Allocate (driver API) device memory
	// flags is the OpenCL cl_mem_flags, but those are not used with CUDA/HIP
	// Every allocation made here is owned by this object and released in the class destructor
	inline AFDEVBUFF_t makeDeviceBuffer(const size_t bytes, const UINT64_t flags, STATUS_t& status) {
		(void)flags;
		CUdeviceptr buffer = 0;
		status = cuMemAlloc(&buffer, bytes);
		if (status != CUDA_SUCCESS)
			return nullptr;
		ownedBuffers.push_back(buffer);
		return reinterpret_cast<AFDEVBUFF_t>(buffer);
	}

	inline STATUS_t writeDeviceBuffer(AFDEVBUFF_t& buffer, const void* input, const size_t bytes) {
		// const_cast is required because under HIP, cuMemcpyHtoDAsync aliases to hipMemcpyHtoDAsync,
		// whose src parameter is non-const in some ROCm versions
		return cuMemcpyHtoDAsync(reinterpret_cast<CUdeviceptr>(buffer), const_cast<void*>(input), bytes, CLCommandQueue[0]);
	}

	inline STATUS_t readDeviceBuffer(const AFDEVBUFF_t& buffer, void* output, const size_t bytes) {
		return cuMemcpyDtoHAsync(output, reinterpret_cast<CUdeviceptr>(buffer), bytes, CLCommandQueue[0]);
	}

	template <typename T>
	inline STATUS_t fillDeviceBuffer(AFDEVBUFF_t& buffer, const T value, const size_t bytes) {
		CUdeviceptr ptr = reinterpret_cast<CUdeviceptr>(buffer);
		if (value == static_cast<T>(0)) {
			return cuMemsetD8Async(ptr, 0, bytes, CLCommandQueue[0]);
		}
		else if (sizeof(T) == 4 && bytes % 4 == 0) {
			unsigned int pattern = 0u;
			std::memcpy(&pattern, &value, sizeof(unsigned int));
			return cuMemsetD32Async(ptr, pattern, bytes / 4, CLCommandQueue[0]);
		}
		else {
			std::vector<unsigned char> hostPattern(bytes);
			size_t offset = 0;
			while (offset + sizeof(T) <= bytes) {
				std::memcpy(hostPattern.data() + offset, &value, sizeof(T));
				offset += sizeof(T);
			}
			if (offset < bytes)
				std::memcpy(hostPattern.data() + offset, &value, bytes - offset);
			// Synchronous copy is required here: hostPattern is a local staging buffer that is
			// destroyed when this function returns, so an async HtoD copy would race its destruction
			// hostPattern is a non-const local vector, so its data() is already a non-const pointer
			// (no const_cast needed here, unlike writeDeviceBuffer's const void* input)
			return cuMemcpyHtoD(ptr, hostPattern.data(), bytes);
		}
	}

	// Wrap memory owned by someone else (e.g. a MATLAB gpuArray)
	inline AFDEVBUFF_t adoptDeviceBuffer(void* devicePtr) {
		return reinterpret_cast<AFDEVBUFF_t>(devicePtr);
	}
	// Device-to-device copy of `bytes` bytes
	inline STATUS_t copyDeviceBuffer(AFDEVBUFF_t& dst, const void* src, const size_t bytes) {
		return cuMemcpyDtoDAsync(reinterpret_cast<CUdeviceptr>(dst), reinterpret_cast<CUdeviceptr>(const_cast<void*>(src)), bytes, CLCommandQueue[0]);
	}
#endif

	inline STATUS_t finishDeviceQueue() {
		STATUS_t status = SUCCESS_VALUE;
		FINISH_QUEUE(status, "Queue finish failed\n", status);
		return status;
	}

	// Synchronize every queue/stream, not just the main one
	// OpenCL can have one queue per device in the multi-GPU case
	inline STATUS_t finishAllDeviceQueues() {
#if defined(OPENCL)
		STATUS_t status = SUCCESS_VALUE;
		for (size_t i = 0; i < CLCommandQueue.size(); i++) {
			status = CLCommandQueue[i].finish();
			if (status != SUCCESS_VALUE)
				return status;
		}
		return status;
#else
		return finishDeviceQueue();
#endif
	}

	// Create a 3D float image/texture for the forward projection input from a HOST pointer
	// X/Y/Z are the image dimensions, in the same (x, y, z) order on every backend 
	// Public (unlike createCudaTexture3DFromHost and the CREATE_FLOAT_TEXTURE3D_FROM_HOST macro it wraps, which are
	// only usable from inside this class) so that free functions such as the multi-GPU reconstruction
	// path can build the FP input texture through a ProjectorClass object
#if defined(CUDA) || defined(HIP)
	// Release a texture/array previously created by makeImageTextureFrom{Host,Device} and tracked in
	// ownedTextures/ownedArrays, if any, freeing it immediately instead of waiting for the destructor.
	// Without this, repeated calls (e.g. multi_gpu_reconstruction.h type 1 allocating a new full-image
	// FP input texture per subset/volume) leak one texture and CUDA array per call.
	inline void releaseOwnedTexture(TEX3D_t& tex) {
		if (tex != 0) {
			for (size_t kk = 0; kk < ownedTextures.size(); kk++) {
				if (ownedTextures[kk] == tex) {
					// The kernel that reads this texture may still be in flight
					getErrorString(cuStreamSynchronize(CLCommandQueue[0]));
					getErrorString(cuTexObjectDestroy(ownedTextures[kk]));
					getErrorString(cuArrayDestroy(ownedArrays[kk]));
					ownedTextures.erase(ownedTextures.begin() + kk);
					ownedArrays.erase(ownedArrays.begin() + kk);
					tex = 0;
					break;
				}
			}
		}
	}
#endif

	inline STATUS_t makeImageTextureFromHost(TEX3D_t& tex, TEXARRAY_t& array, const float* src,
		const size_t X, const size_t Y, const size_t Z,
		const decltype(BACKEND_TEXTURE_POINT) filter = BACKEND_TEXTURE_POINT,
		const unsigned int flags = BACKEND_TEXTURE_DEFAULT_FLAGS) {
		STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
		releaseOwnedTexture(tex);
#endif
		CREATE_FLOAT_TEXTURE3D_FROM_HOST(tex, array, src, X, Y, Z, filter, flags);
#if defined(CUDA) || defined(HIP)
		// Track the CUarray/CUtexObject so the destructor can release them; OpenCL/Metal are tied to the object
		// lifetime (cl::Image3D / NS::SharedPtr) and need no tracking
		if (status == SUCCESS_VALUE) {
			ownedTextures.push_back(tex);
			ownedArrays.push_back(array);
		}
#endif
		return status;
	}

#if defined(CUDA) || defined(HIP)
	// Create a 3D float image/texture for the forward projection input from a raw DEVICE pointer
	// (e.g. MATLAB's gpuArray)
	// Takes a void* rather than DEVBUFF_t because the multi-GPU caller
	// holds the address as AFDEVBUFF_t (CUdeviceptr*), not the plain CUdeviceptr that DEVBUFF_t is
	// on this backend; CREATE_FLOAT_TEXTURE3D_FROM_DEVICE reinterpret_casts it to CUdeviceptr itself
	inline STATUS_t makeImageTextureFromDevice(TEX3D_t& tex, TEXARRAY_t& array, const void* src,
		const size_t X, const size_t Y, const size_t Z,
		const decltype(BACKEND_TEXTURE_POINT) filter = BACKEND_TEXTURE_POINT,
		const unsigned int flags = BACKEND_TEXTURE_DEFAULT_FLAGS) {
		STATUS_t status = SUCCESS_VALUE;
		releaseOwnedTexture(tex);
		// hipDeviceptr_t is void*, so the const must be dropped before the macro's reinterpret_cast
		CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(tex, array, const_cast<void*>(src), X, Y, Z, filter, flags);
		if (status == SUCCESS_VALUE) {
			ownedTextures.push_back(tex);
			ownedArrays.push_back(array);
		}
		return status;
	}
#else
	// Create a 3D float image/texture for the forward projection input from the backend's native
	// device buffer type (cl::Buffer on OpenCL, NS::SharedPtr<MTL::Buffer> on Metal)
	inline STATUS_t makeImageTextureFromDevice(TEX3D_t& tex, TEXARRAY_t& array, const DEVBUFF_t& src,
		const size_t X, const size_t Y, const size_t Z,
		const decltype(BACKEND_TEXTURE_POINT) filter = BACKEND_TEXTURE_POINT,
		const unsigned int flags = BACKEND_TEXTURE_DEFAULT_FLAGS) {
		STATUS_t status = SUCCESS_VALUE;
		CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(tex, array, src, X, Y, Z, filter, flags);
		return status;
	}
#endif
#endif

#if defined(METAL)
	inline STATUS_t updateMetalIntegralTexture(TEX3D_t& texture, const DEVBUFF_t& source,
		const size_t width, const size_t height, const size_t slices, const bool layered) {
		const auto spec = metalTextureSpec(width, height, slices, true, layered);
		const auto textureType = layered ? MTL::TextureType2DArray : MTL::TextureType3D;
		if (!texture || texture->textureType() != textureType ||
			texture->width() != spec.width || texture->height() != spec.height ||
			(layered ? texture->arrayLength() != spec.arrayLength() : texture->depth() != spec.depth)) {
			texture = createMetalFloatTextureEmpty(spec);
		}
		return copyMetalBufferToTexture(source, texture, spec);
	}

	NS::SharedPtr<MTL::Device> mtlDevice;
	NS::SharedPtr<MTL::CommandQueue> queueFP, queueBP;
	METAL_im_vectors vec_opencl;
	ScalarKernelParams kParams;
#endif // END METAL
#if defined(CUDA) || defined(HIP)
	std::vector<CUdevice> CUDeviceID;
	std::vector<CUstream> CLCommandQueue;
#elif defined(OPENCL)
	cl::Context CLContext;
	std::vector<cl::Device> CLDeviceID;
	std::vector<cl::CommandQueue> CLCommandQueue;
	OpenCL_im_vectors vec_opencl;
#endif // END CUDA

	KERNELHANDLE_t kernelMBSREM, kernelFP, kernelBP, kernelNLM, kernelMed, kernelRDP, kernelProxTVq, kernelProxTVDiv, kernelProxTVGrad,
		kernelElementMultiply, kernelElementDivision, kernelTV, kernelProxTGVSymmDeriv, kernelProxTGVDiv, kernelProxTGVq, kernelPoisson,
		kernelPDHG, kernelProxRDP, kernelProxq, kernelProxTrans, kernelProxNLM, kernelGGMRF, kernelsumma, kernelEstimate, kernelPSF,
		kernelPSFf, kernelDiv, kernelMult, kernelForward, kernelSensList, kernelApu, kernelHyper, kernelRotate, kernelConvCDRF,
		kernelCDRFWeights, kernelCDRFAxial, kernelCDRFAxialGW, kernelCDRFAxialDirect, kernelCDRFTransFP, kernelCDRFTransFPDirect, kernelCDRFTransBP, kernelCDRFTransBPDirect,
		kernelResampleTo, kernelResampleFrom, kernelRotateB, kernelRotateBackB, kernelCDRFAxialB, kernelCDRFTransFPB, kernelCDRFTransBPB, kernelResampleToB;
	// The tiling of the fused type-6 kernels, see the CDRF_ defines of auxKernels.cl (they are passed to the build as
	// -D options): axial outputs per thread of cdrfAxial, transaxial outputs per thread of cdrfTransFP and cdrfTransBP, and
	// the largest radius that those three can handle (they make the weights of the response themselves in shared memory,
	// (cdrfRMax + 1) x 64 floats = 12.5 KB, and cdrfAxial also has a tile of (CDRF_TZ + 2 * cdrfRMax) x 64 floats = 32 KB
	// with 256 threads). With a larger radius the *Direct kernels are used, with the weights of cdrfWeights. The same
	// weights are used for the large regions (CDRFParams6::globalW, see type6GlobalWeights in functions.hpp), where the
	// tiled cdrfAxialGW (32 KB) and the *Direct transaxial kernels (the global weights variants of cdrfTransFP and
	// cdrfTransBP, 1 KB) read them instead of the kernels making them in shared memory
	static constexpr int cdrfTZPT = 8, cdrfYPT = 4;
#ifdef METAL
	static constexpr int cdrfRMax = 24; // Keep the axial tile within Metal's threadgroup memory limit.
#else
	static constexpr int cdrfRMax = 48;
#endif
	// The number of slices of the volume that a thread of the rotation back of the backprojection handles (ROT_ZPT in auxKernels.cl, the rotate
	// kernel with accumulate and rotateBackB). The exact adjoint of the rotation (option type6BPRotation = 'adjoint') makes the weights of a column
	// of the volume once for all its slices; the fast gather (bpRot6 = 1) has one thread per voxel
	static constexpr int rotBPZPT = 4;
	inline int rotZPT(const scalarStruct& inputScalars) const { return inputScalars.bpRot6 == 1U ? 1 : rotBPZPT; }
	// The threads along the x run and the lanes of the work-groups of those kernels, from the local size of the auxiliary kernels
	inline size_t cdrfTileX() const {
		const size_t nT = local_sizePrior[0] * local_sizePrior[1];
		return (nT % 64ULL == 0ULL) ? 64ULL : ((nT % 32ULL == 0ULL) ? 32ULL : 1ULL);
	}
	inline size_t cdrfLanes() const { return local_sizePrior[0] * local_sizePrior[1] / cdrfTileX(); }


	// Device buffers shared across backends
	DEVBUFF_t d_xcenter, d_ycenter, d_zcenter, d_V, d_TOFCenter, d_eFOVIndices, d_weights, d_angle, d_g, d_uref,
		d_rayShiftsDetector, d_rayShiftsSource, d_maskPriorB, d_gFilter;
	TEX3D_t d_gFilterTexture{};
	TEXARRAY_t d_gFilterArray{};
	std::vector<std::vector<DEVBUFF_t>> d_maskBPB;
	std::vector<std::vector<DEVBUFF_t>> d_attenB;
	AFDEVBUFF_t d_output, d_meanBP, d_meanFP, d_inputB, d_W, d_gaussianNLM;
	AFDEVBUFF_t d_qX, d_qY, d_qZ;
	AFDEVBUFF_t d_rX, d_rY, d_rXY, d_rZ, d_rXZ, d_rYZ;
	AFDEVBUFF_t d_vX, d_vY, d_vZ;
	AFDEVBUFF_t d_vector, d_input;
	AFDEVBUFF_t d_im, d_rhs, d_U, d_refIm, d_RDPref;
	// Sensitivity image used by fastPDHG
	AFDEVBUFF_t d_precond;
	// Stored fused prior gradient of the main volume (fastPDHG with regEveryIter > 1)
	AFDEVBUFF_t d_priorGradStore;
	AFDEVBUFF_t d_outputCT;
	TEX2D_t d_maskFP, d_maskPrior;
	std::vector<std::vector<TEX2D_t>> d_maskBP;
	std::vector<std::vector<TEX3D_t>> d_maskBP3;
	TEX3D_t d_maskPrior3;
	TEX3D_t d_inputImage, d_urefIm, d_inputI, d_RDPrefI;

	// Texture3D d_imageX, d_imageY; // Unused
	TEXARRAY_t atArray, uRefArray, maskArrayPrior, BPArray, FPArray, integArrayXY, imArray, RDPrefArray;
	std::vector<std::vector<TEXARRAY_t>> maskArrayBP;
	std::vector<std::vector<TEX3D_t>> d_attenIm;
	std::vector<std::vector<TEXARRAY_t>> attenuationArrays;
	// Type-6 SPECT collimator response workspaces and persistent rotation sources.
	AFDEVBUFF_t d_convFilter, d_cdrfAtt, d_cdrfWAx, d_cdrfWTr, d_cdrfRAx, d_cdrfRTr, d_cdrfBP;
	int prmOffBlocks = 0, prmCursor = 0, prmCapBlocks = 0;
#if defined(CUDA) || defined(HIP)
	static constexpr int prmArenas = 2;
	CUdeviceptr d_prmDev = 0;
	size_t prmDevCap = 0ULL;
	float* prmHost[prmArenas] = { nullptr };
	size_t prmHostCap[prmArenas] = { 0ULL };
	CUevent prmEv[prmArenas] = { nullptr };
	bool prmEvSet[prmArenas] = { false };
	int prmCur = 0;
#elif defined(OPENCL)
	static constexpr int prmArenas = 2;
	std::vector<float> prmHostCL[prmArenas];
	cl::Event prmEvCL[prmArenas];
	bool prmEvSetCL[prmArenas] = { false };
	int prmCur = 0;
#endif
	std::shared_ptr<void> type6AttCache;
	TEX3D_t d_rotI[rotSlotsType6];
	TEXARRAY_t rotArray[rotSlotsType6];
	bool rotTexInit[rotSlotsType6] = { false };
	bool type6Error = false;
	int forceTexFail6 = 0;


#if defined(OPENCL)
	// 1x1x1 placeholder for the fastPDHG prior image argument (image3d_t) when the BP measurements are in a layered image2d_array
	cl::Image3D d_dummyImage3D;
#endif

#if defined(CUDA) || defined(HIP)
	CUmodule programFP, programBP, programAux, programSens;
	std::vector<void*> FPArgs, BPArgs, SensArgs;
	CUDA_im_vectors vec_opencl;
#endif // END CUDA
	std::chrono::steady_clock::time_point tStartLocal, tStartGlobal, tStartAll;
	std::chrono::steady_clock::time_point tEndLocal, tEndGlobal, tEndAll;
	// Distance from the origin to the corner of the image, voxel size and distance from the origin to the opposite corner of the image
	std::vector<FLOAT3_t> b, d, bmax;
	// Axial extent of the full volume with largeDim, where b/bmax above only cover the current subvolume
	float bzGlobalFP[2] = { 0.f, 0.f }, bzGlobalBP[2] = { 0.f, 0.f };
	// FDK projection-angle offset of the current measurement chunk and the total projection count (largeDim chunks)
	int64_t fdkAngleOffset = 0LL, fdkNProjections = 0LL;
	std::vector<INT3_t> d_N;
	UCHAR_t no_norm = 0;
	size_t memSize = 0ULL;

#if defined(OPENCL)
	// Raw data support back in the future?
//  std::vector<DEVBUFF_t> d_LFull, d_zindexFull, d_xyindexFull; // Unused
	// Image origin
	cl::detail::size_t_array origin = { { 0, 0, 0 } };
	cl::detail::size_t_array region = { { 0, 0, 0 } };
	// Image format
	cl::ImageFormat format;
	cl::ImageFormat formatMask;
#elif defined(METAL)
	std::array<NS::UInteger, 3> origin = { 0, 0, 0 };
	std::array<NS::UInteger, 3> region = { 0, 0, 0 };
#endif // END CUDA
	std::vector<std::vector<TEX3D_t>> d_maskFP3;
	std::vector<std::vector<TEXARRAY_t>> maskArrayFP;
	std::vector<AFDEVBUFF_t> d_Summ;
	std::vector<AFDEVBUFF_t> d_meas, d_rand, d_imTemp, d_imFinal;
	// Vector device buffers common to both backends
	std::vector<std::vector<DEVBUFF_t>> d_maskFPB;
	std::vector<std::vector<DEVBUFF_t>> d_detectorVector;
	// d_normFull = sinogram normalization of the list-mode sensitivity image, d_sensXY/d_sensZ = lookup tables from the detector/ring pair to its bin/plane
	std::vector<DEVBUFF_t> d_normFull, d_sensXY, d_sensZ, d_xFull, d_zFull;
	std::vector<DEVBUFF_t> d_L;
	std::vector<DEVBUFF_t> d_zindex, d_xyindex, d_T;
	std::vector<std::vector<DEVBUFF_t>> d_norm, d_atten, d_scat, d_x, d_z, d_trIndex, d_axIndex, d_TOFIndex;
	// Precomputed per-projection geometry for the BDD backprojection (16 floats per projection, one buffer per subset)
	std::vector<DEVBUFF_t> d_geomProj5;
	// Host-side storage for the above geometry
	std::vector<std::vector<float>> geomProj5Host;
	// First and one past the last projection of each axial voxel block in helical backprojection, one buffer per subset and volume
	std::vector<std::vector<DEVBUFF_t>> d_projWindow;
	// Host-side storage for the above
	std::vector<std::vector<std::vector<int32_t>>> projWindowHost;
	bool useProjWindow = false;
	bool sharedProjectionGeometry = false;
	bool sharedProjectionIndices = false;
	std::vector<std::vector<size_t>> erotusBP, erotusPDHG;
#if defined(CUDA) || defined(HIP)
	// Buffers allocated by makeDeviceBuffer and owned by this object; released in the destructor.
	std::vector<CUdeviceptr> ownedBuffers;
	// Textures/arrays created by makeImageTextureFrom*; released in the destructor.
	std::vector<CUtexObject> ownedTextures;
	std::vector<CUarray> ownedArrays;
	// True when this object retained the CUDA/HIP primary context itself (non-ArrayFire init path);
	// only then does the destructor release it.
	bool ownsContext = false;
	// This is used to define the additional queues/streams in the multi-resolution case
	// Note that these are only used in the multi-resolution case
	std::vector<CUstream> sideQueues;
	CUevent evMain = nullptr;
	std::vector<CUevent> evSide;
	// Persistent per-volume FP input arrays/textures
	// Previously these were always recreated
	// The downside is that multi-resolution case uses more memory now
	std::vector<CUarray> FPArrayCache;
	std::vector<CUtexObject> FPTexCache;
	// Texture object for fastPDHG when using FPType == 4 --> priors require same texture but integer coordinates
	// with nearest neighbor
	std::vector<CUtexObject> FPTexCachePrior;
	std::vector<CUarray> intArrayCacheXY;
	std::vector<CUtexObject> intTexCacheXY;
	std::vector<CUarray> intArrayCacheYZ;
	std::vector<CUtexObject> intTexCacheYZ;
#elif defined(METAL)
	// One queue and retained last command buffer per multi-resolution volume.
	// Waiting for the last command buffer is sufficient because Metal queues
	// execute their own command buffers in submission order.
	std::vector<NS::SharedPtr<MTL::CommandQueue>> sideQueues;
	std::vector<NS::SharedPtr<MTL::CommandBuffer>> sideCommandBuffers;
	// Persistent per-volume FP input textures, refreshed from the current
	// ArrayFire image estimate before every forward projection.
	std::vector<TEX3D_t> FPTexCache;
#elif defined(OPENCL)
	std::vector<cl::CommandQueue> sideQueues;
	// Persistent per-volume FP input images
	std::vector<cl::Image3D> d_imageCache;
	std::vector<cl::Image3D> d_intImageCacheXY;
	std::vector<cl::Image3D> d_intImageCacheYZ;
#endif
	// Cached dimensions of the above (3 entries per volume; third entry 0 = not yet created)
	std::vector<size_t> imageCacheDims, intImageCacheDimsXY, intImageCacheDimsYZ;
	// Cached dimensions of the persistent BP input image/texture (third entry 0 = not yet created)
	size_t BPImageDims[3] = { 0, 0, 0 };
	// True if the persistent BP input image/texture is a 2D layered one
	bool BPImageLayered = false;
	// True (per volume) if the cached integral images of the type 5 forward projection are 2D layered ones
	std::vector<char> intImageLayeredXY, intImageLayeredYZ;
	// ==== End Mod additions ====
	// fastPDHG requirements
	// Set to 1 only for the backprojections of the actual reconstruction loop
	// The same kernel is also used for the sensitivity image and the power method, where the image estimate must not be touched
		uint8_t fastStep = 0;
		bool fastPDHGBuilt = false;
	uint8_t fastPositivity = 0;
	// Boolean value to determine whether regularization is used (NLM, RDP, GGMRF, hyperbolic prior, gradient-based TV)
	bool fastNLMUsed = false;
	// 0 = PDHG (and its variants, default), 1 = Poisson (PKMA/MBSREM/BSREM)
	uint8_t fastAlg = 0;
	// True if the fused prior gradient is stored and reused between the regularization subiterations (regEveryIter > 1)
	bool fastRegReuseUsed = false;
	// 1 = reuse the stored prior gradient in this subiteration, 0 = compute (and store) it
	uint8_t fastRegReuse = 0;
	// Scalar values required specifically for the fastPDHG
	float fastTheta = 0.f, fastTau = 0.f, fastBeta = 0.f, fastEpps = 1e-6f;
	// Poisson-algorithm (PKMA/MBSREM/BSREM) relaxation parameter and alphaM (PKMA) / U (MBSREM) / 1 (BSREM)
	float fastLambda = 0.f, fastAlpha = 1.f;
	// Prior parameters, always passed as a block: h (sigma^2), gamma, GGMRF p/q/c and the adaptive NLM constant
	float fastNLM[6] = { 1.f, 1.f, 0.f, 0.f, 0.f, 0.f };
	// largeDim axial offsets
	// Only for largeDim cases
	int64_t fastImOffset = 0;
	int fastPriorZOffset = 0;
	// The RDP reference texture uploaded once for fastPDHG, freed by the owning backend
	bool RDPRefPersistent = false;
#if defined(CUDA) || defined(HIP)
	~ProjectorClass() {
		if (memAlloc.FPMod)
			getErrorString(cuModuleUnload(programFP));
		if (memAlloc.BPMod)
			getErrorString(cuModuleUnload(programBP));
		if (memAlloc.auxMod)
			getErrorString(cuModuleUnload(programAux));
		if (memAlloc.SensMod)
			getErrorString(cuModuleUnload(programSens));
		if (memAlloc.attenM) {
			for (const auto& timestepBuffers : d_atten)
				for (const auto& buffer : timestepBuffers)
					getErrorString(cuMemFree(buffer));
		}
		if (memAlloc.V)
			getErrorString(cuMemFree(d_V));
		if (memAlloc.odrtPSF) {
			if (memAlloc.odrtPSFImage) {
				getErrorString(cuTexObjectDestroy(d_gFilterTexture));
				getErrorString(cuArrayDestroy(d_gFilterArray));
			}
			else {
				getErrorString(cuMemFree(d_gFilter));
			}
		}
		if (memAlloc.atten) {
			for (size_t tt = 0; tt < d_attenB.size(); ++tt) {
				for (size_t resolution = 0; resolution < d_attenB[tt].size(); ++resolution) {
					if (memAlloc.useBuffers) {
						if (d_attenB[tt][resolution] != 0)
							getErrorString(cuMemFree(d_attenB[tt][resolution]));
					}
					else {
						if (tt < d_attenIm.size() && resolution < d_attenIm[tt].size() && d_attenIm[tt][resolution] != 0)
							getErrorString(cuTexObjectDestroy(d_attenIm[tt][resolution]));
						if (tt < attenuationArrays.size() && resolution < attenuationArrays[tt].size() && attenuationArrays[tt][resolution])
							getErrorString(cuArrayDestroy(attenuationArrays[tt][resolution]));
					}
				}
			}
		}
		for (int tt = 0; tt < memAlloc.tSteps; tt++) {
			if (memAlloc.xSteps >= 0) {
				for (int kk = 0; kk <= memAlloc.xSteps / memAlloc.tSteps; kk++) {
					getErrorString(cuMemFree(d_x[tt][kk]));
				}
			}
			if (memAlloc.zType == 0) {
				getErrorString(cuMemFree(d_z[tt][memAlloc.zSteps]));
			}
			else if (memAlloc.zType == 1) {
				for (int kk = 0; kk <= memAlloc.zSteps / memAlloc.tSteps; kk++) {
					getErrorString(cuMemFree(d_z[tt][kk]));
				}
			}
			if (memAlloc.extra) {
				for (int kk = 0; kk < memAlloc.eSteps / memAlloc.tSteps; kk++) {
					getErrorString(cuMemFree(d_scat[tt][kk]));
				}
			}
			if (memAlloc.indexBased) {
				// When the data is loaded one subset at a time, only a single buffer at [0][0] exists
				int nIndex = memAlloc.iSteps / memAlloc.tSteps;
				if (nIndex == 0)
					nIndex = tt == 0 ? memAlloc.iSteps : 0;
				for (int kk = 0; kk < nIndex; kk++) {
					getErrorString(cuMemFree(d_trIndex[tt][kk]));
					getErrorString(cuMemFree(d_axIndex[tt][kk]));
				}
			}
			if (memAlloc.TOFIndex) {
				// When the data is loaded one subset at a time, only a single buffer at [0][0] exists
				int nTOF = memAlloc.TOFSteps / memAlloc.tSteps;
				if (nTOF == 0)
					nTOF = tt == 0 ? memAlloc.TOFSteps : 0;
				for (int kk = 0; kk < nTOF; kk++) {
					getErrorString(cuMemFree(d_TOFIndex[tt][kk]));
				}
			}
		}
		if (memAlloc.offsetT) {
			for (int kk = 0; kk < memAlloc.oSteps; kk++) {
				getErrorString(cuMemFree(d_T[kk]));
			}
		}
		if (memAlloc.geom5) {
			for (auto& buffer : d_geomProj5)
				if (buffer)
					getErrorString(cuMemFree(buffer));
		}
		if (memAlloc.projWindow) {
			// One buffer per subset and volume, the unallocated ones are zero
			for (auto& perSubset : d_projWindow)
				for (auto& buffer : perSubset)
					if (buffer)
						getErrorString(cuMemFree(buffer));
		}
		if (memAlloc.TOF) {
			getErrorString(cuMemFree(d_TOFCenter));
		}
		if (memAlloc.eFOV) {
			getErrorString(cuMemFree(d_eFOVIndices));
		}
		if (memAlloc.rayShifts) {
			getErrorString(cuMemFree(d_rayShiftsDetector));
			getErrorString(cuMemFree(d_rayShiftsSource));
			for (auto& perTimestep : d_detectorVector)
				for (auto& buffer : perTimestep)
					getErrorString(cuMemFree(buffer));
		}
		if (memAlloc.GGMRF) {
			getErrorString(cuMemFree(d_weights));
		}
		if (memAlloc.norm) {
			for (const auto& timestepBuffers : d_norm)
				for (const auto& buffer : timestepBuffers)
					getErrorString(cuMemFree(buffer));
		}
		if (memAlloc.angle)
			getErrorString(cuMemFree(d_angle));
		if (memAlloc.xFull)
			getErrorString(cuMemFree(d_xFull[0]));
		if (memAlloc.zFull)
			getErrorString(cuMemFree(d_zFull[0]));
		if (memAlloc.normSens) {
			getErrorString(cuMemFree(d_normFull[0]));
			if (memAlloc.normSensLookup) {
				getErrorString(cuMemFree(d_sensXY[0]));
				getErrorString(cuMemFree(d_sensZ[0]));
			}
		}
		if (memAlloc.maskFP) {
			if (memAlloc.useBuffers) {
				for (const auto& timestepBuffers : d_maskFPB)
					for (const auto& buffer : timestepBuffers)
						getErrorString(cuMemFree(buffer));
			}
			else {
				if (d_maskFP3.size() > 0) {
					for (const auto& timestepTextures : d_maskFP3)
						for (const auto& texture : timestepTextures)
							getErrorString(cuTexObjectDestroy(texture));
				}
				else {
					getErrorString(cuTexObjectDestroy(d_maskFP));
				}
				for (const auto& timestepArrays : maskArrayFP)
					for (const auto& array : timestepArrays)
						getErrorString(cuArrayDestroy(array));
			}
		}
		if (memAlloc.maskBP) {
			if (memAlloc.useBuffers) {
				for (const auto& timestepBuffers : d_maskBPB)
					for (const auto& buffer : timestepBuffers)
						getErrorString(cuMemFree(buffer));
			}
			else {
				if (!d_maskBP3.empty()) {
					for (const auto& timestepTextures : d_maskBP3)
						for (const auto& texture : timestepTextures)
							getErrorString(cuTexObjectDestroy(texture));
				}
				else {
					for (const auto& timestepTextures : d_maskBP)
						for (const auto& texture : timestepTextures)
							getErrorString(cuTexObjectDestroy(texture));
				}
				for (const auto& timestepArrays : maskArrayBP)
					for (const auto& array : timestepArrays)
						getErrorString(cuArrayDestroy(array));
			}
		}
		if (memAlloc.priorMask) {
			if (memAlloc.priorMaskBuffer) {
				getErrorString(cuMemFree(d_maskPriorB));
			}
			else {
				getErrorString(cuTexObjectDestroy(d_maskPrior));
				getErrorString(cuArrayDestroy(maskArrayPrior));
			}
		}
		if (memAlloc.NLMRef == 1) {
			getErrorString(cuTexObjectDestroy(d_urefIm));
			getErrorString(cuArrayDestroy(uRefArray));
		}
		else if (memAlloc.NLMRef == 2) {
			getErrorString(cuMemFree(d_uref));
		}
		if (RDPRefPersistent) {
			getErrorString(cuTexObjectDestroy(d_RDPrefI));
			getErrorString(cuArrayDestroy(RDPrefArray));
		}
		for (size_t kk = 0; kk < FPTexCache.size(); kk++) {
			if (imageCacheDims[kk * 3 + 2] != 0) {
				getErrorString(cuTexObjectDestroy(FPTexCache[kk]));
				if (kk < FPTexCachePrior.size())
					getErrorString(cuTexObjectDestroy(FPTexCachePrior[kk]));
				getErrorString(cuArrayDestroy(FPArrayCache[kk]));
			}
		}
		for (size_t kk = 0; kk < intTexCacheXY.size(); kk++) {
			if (intImageCacheDimsXY[kk * 3 + 2] != 0) {
				getErrorString(cuTexObjectDestroy(intTexCacheXY[kk]));
				getErrorString(cuArrayDestroy(intArrayCacheXY[kk]));
			}
		}
		for (size_t kk = 0; kk < intTexCacheYZ.size(); kk++) {
			if (intImageCacheDimsYZ[kk * 3 + 2] != 0) {
				getErrorString(cuTexObjectDestroy(intTexCacheYZ[kk]));
				getErrorString(cuArrayDestroy(intArrayCacheYZ[kk]));
			}
		}
		if (BPImageDims[2] != 0) {
			getErrorString(cuTexObjectDestroy(d_inputImage));
			getErrorString(cuArrayDestroy(BPArray));
		}
		releaseRotTex();
		for (int kk = 0; kk < prmArenas; kk++) {
			if (prmEv[kk] != nullptr)
				getErrorString(cuEventDestroy(prmEv[kk]));
			if (prmHost[kk] != nullptr)
				getErrorString(cuMemFreeHost(prmHost[kk]));
		}
		if (d_prmDev != 0)
			getErrorString(cuMemFree(d_prmDev));
		for (size_t kk = 0; kk < sideQueues.size(); kk++)
			getErrorString(cuStreamDestroy(sideQueues[kk]));
		for (size_t kk = 0; kk < evSide.size(); kk++)
			getErrorString(cuEventDestroy(evSide[kk]));
		if (evMain != nullptr)
			getErrorString(cuEventDestroy(evMain));
		// Textures/arrays created by makeImageTextureFrom* (implementations 3/5 gpuArray support)
		// Freed before ownedBuffers and the primary context release below
		for (size_t kk = 0; kk < ownedTextures.size(); kk++)
			getErrorString(cuTexObjectDestroy(ownedTextures[kk]));
		ownedTextures.clear();
		for (size_t kk = 0; kk < ownedArrays.size(); kk++)
			getErrorString(cuArrayDestroy(ownedArrays[kk]));
		ownedArrays.clear();
		// Buffers allocated by makeDeviceBuffer (implementations 3/5 gpuArray support)
		for (size_t kk = 0; kk < ownedBuffers.size(); kk++)
			getErrorString(cuMemFree(ownedBuffers[kk]));
		ownedBuffers.clear();
		// Only release the primary context if this object retained it itself (non-ArrayFire init
		// path in addProjector)
		// Must be done last, after every other CUDA/HIP release above
		// The CUDeviceID.empty() guard defends against an early addProjector failure that set
		// ownsContext before CUDeviceID.push_back(curDevice) ran
		if (ownsContext && !CUDeviceID.empty())
			getErrorString(cuDevicePrimaryCtxRelease(CUDeviceID[0]));
	}
#elif defined(OPENCL) || defined(METAL)
	~ProjectorClass() {}
#endif // END CUDA

	/// <summary>
	/// Create the additional queues/streams for the multi-resolution case,
	/// The main queue/stream is always the ArrayFire queue/stream, the other volumes use their own ones
	/// </summary>
	/// <param name="n">Number of queues, one for the main image plus each multi-resolution volume</param>
	inline int initSideQueues(const int n) {
		if (n <= 0 || static_cast<int>(sideQueues.size()) >= n)
			return 0;
#if defined(METAL)
		for (int kk = static_cast<int>(sideQueues.size()); kk < n; kk++) {
			auto queue = NS::TransferPtr(mtlDevice->newCommandQueue());
			if (!queue) {
				mexPrint("Failed to create Metal side command queue\n");
				return -1;
			}
			sideQueues.push_back(std::move(queue));
			sideCommandBuffers.emplace_back(nullptr);
		}
		return 0;
#else
#if defined(CUDA) || defined(HIP)
		CUresult status = CUDA_SUCCESS;
		if (evMain == nullptr) {
			status = cuEventCreate(&evMain, CU_EVENT_DISABLE_TIMING);
			CUDA_CHECK(status, "Failed to create main stream event\n", -1);
		}
		for (int kk = static_cast<int>(sideQueues.size()); kk < n; kk++) {
			CUstream s;
			// Create the stream
			status = cuStreamCreate(&s, CU_STREAM_NON_BLOCKING);
			CUDA_CHECK(status, "Failed to create side stream\n", -1);
			sideQueues.push_back(s);
			CUevent e;
			// Create the event to make sure all relevant computations are complete after the BP
			status = cuEventCreate(&e, CU_EVENT_DISABLE_TIMING);
			CUDA_CHECK(status, "Failed to create side stream event\n", -1);
			evSide.push_back(e);
		}
#else
		cl_int status = CL_SUCCESS;
		for (int kk = static_cast<int>(sideQueues.size()); kk < n; kk++) {
			sideQueues.push_back(cl::CommandQueue(CLContext, CLDeviceID[0], 0, &status));
			OCL_CHECK(status, "Failed to create side command queue\n", -1);
		}
#endif
		return 0;
#endif
	}

	/// <summary>
	/// This function forces the main queue/stream to wait for all the side queues/streams
	// This makes sure that the computations will only proceed after all the BPs are done
	/// </summary>
	inline int joinSideQueues() {
#if defined(CUDA) || defined(HIP)
		CUresult status = CUDA_SUCCESS;
		for (size_t kk = 0; kk < sideQueues.size(); kk++) {
			status = cuEventRecord(evSide[kk], sideQueues[kk]);
			CUDA_CHECK(status, "Failed to record side stream event\n", -1);
			status = cuStreamWaitEvent(CLCommandQueue[0], evSide[kk], 0);
			CUDA_CHECK(status, "Failed to make main stream wait for side stream\n", -1);
		}
#elif defined(METAL)
		int result = 0;
		for (auto& commandBuffer : sideCommandBuffers) {
			if (!commandBuffer)
				continue;
			commandBuffer->waitUntilCompleted();
			if (commandBuffer->status() == MTL::CommandBufferStatusError) {
				NS::Error* error = commandBuffer->error();
				const char* message = error && error->localizedDescription()
					? error->localizedDescription()->utf8String() : "unknown Metal error";
				mexPrintBase("Metal side-queue backprojection failed: %s\n", message);
				result = -1;
			}
			commandBuffer.reset();
		}
		return result;
#elif defined(OPENCL)
		cl_int status = CL_SUCCESS;
		if (sideQueues.size() > 0) {
			std::vector<cl::Event> waitList(sideQueues.size());
			for (size_t kk = 0; kk < sideQueues.size(); kk++) {
				status = sideQueues[kk].enqueueMarkerWithWaitList(nullptr, &waitList[kk]);
				OCL_CHECK(status, "Failed to enqueue side queue marker\n", -1);
				status = sideQueues[kk].flush();
				OCL_CHECK(status, "Failed to flush side queue\n", -1);
			}
			status = CLCommandQueue[0].enqueueBarrierWithWaitList(&waitList);
			OCL_CHECK(status, "Failed to enqueue main queue barrier\n", -1);
		}
#endif
		return 0;
	}
	template <typename OptionList>
	inline bool addFastPDHGOptions(OptionList& os_options, const scalarStruct& inputScalars, const Weighting& w_vec,
		const RecMethods& MethodList, const size_t nVoxZ) {
		const bool pdhgAlgorithm = MethodList.PDHG || MethodList.PDHGKL || MethodList.PDHGL1;
		const bool poissonAlgorithm = MethodList.PKMA || MethodList.MBSREM || MethodList.BSREM;
		if (!pdhgAlgorithm && !poissonAlgorithm)
			return false;
		ADD_OPT(os_options, "-DFASTPDHG");
		if (poissonAlgorithm) {
			fastAlg = 1;
			ADD_OPT_INT(os_options, "-DFASTALG", 1);
			if (MethodList.PKMA)
				ADD_OPT(os_options, "-DPKMA");
			else if (MethodList.MBSREM)
				ADD_OPT(os_options, "-DMBSREM");
			else
				ADD_OPT(os_options, "-DBSREM");
		}
		else
			fastAlg = 0;

		if (!MethodList.BSREM) {
			if (w_vec.precondTypeIm[0])
				ADD_OPT_INT(os_options, "-DFASTPRECOND", 1);
			else if (w_vec.precondTypeIm[1])
				ADD_OPT_INT(os_options, "-DFASTPRECOND", 2);

			bool nlmTileZEmitted = false;
			auto addFastSWLocalCache = [&](const bool anatomical) {
				if (!FASTNLMLOCALCACHE || anatomical)
					return;
				const size_t cacheSize = (local_size[0] + 2ULL * w_vec.Ndx) * (local_size[1] + 2ULL * w_vec.Ndy)
					* (nVoxZ + 2ULL * w_vec.Ndz) * sizeof(float);
				ADD_OPT(os_options, "-DFASTSWLOCAL");
				if (!nlmTileZEmitted) {
					ADD_OPT_INT(os_options, "-DFASTNLMTILEZ", nVoxZ);
					nlmTileZEmitted = true;
				}
				if (DEBUG) {
					mexPrintBase("Caching the search-window neighborhood of fastPDHG in local memory, %u bytes per work-group\n",
						static_cast<uint32_t>(cacheSize));
					mexEval();
				}
			};
			if (MethodList.NLM) {
				fastNLMUsed = true;
				ADD_OPT(os_options, "-DFASTNLM");
#if defined(CUDA) && defined(AF)
				ADD_OPT(os_options, "-DNLMCONSTWEIGHTS");
#endif
				if (w_vec.NLM_MRP)
					ADD_OPT_INT(os_options, "-DNLTYPE", 2);
				else if (w_vec.NLTV)
					ADD_OPT_INT(os_options, "-DNLTYPE", 1);
				else if (w_vec.NLRD)
					ADD_OPT_INT(os_options, "-DNLTYPE", 3);
				else if (w_vec.NLLange)
					ADD_OPT_INT(os_options, "-DNLTYPE", 4);
				else if (w_vec.NLLangeFiltered)
					ADD_OPT_INT(os_options, "-DNLTYPE", 5);
				else if (w_vec.NLGGMRF) {
					ADD_OPT_INT(os_options, "-DNLTYPE", 6);
					if (w_vec.GGMRF_p == w_vec.GGMRF_q)
						ADD_OPT(os_options, "-DGGMRFPEQQ");
					if (w_vec.GGMRF_p == 2.f)
						ADD_OPT(os_options, "-DGGMRFP2");
				}
				else if (w_vec.NLGM)
					ADD_OPT_INT(os_options, "-DNLTYPE", 7);
				else
					ADD_OPT_INT(os_options, "-DNLTYPE", 0);
				if (w_vec.NLAdaptive)
					ADD_OPT(os_options, "-DNLMADAPTIVE");
				if (w_vec.NLMaxWeight)
					ADD_OPT(os_options, "-DNLMAXWEIGHT");
				if (w_vec.NLM_anatomical)
					ADD_OPT(os_options, "-DNLMREF");
				ADD_OPT_INT(os_options, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(os_options, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(os_options, "-DSWINDOWZ", w_vec.Ndz);
				ADD_OPT_INT(os_options, "-DPWINDOWX", w_vec.Nlx);
				ADD_OPT_INT(os_options, "-DPWINDOWY", w_vec.Nly);
				ADD_OPT_INT(os_options, "-DPWINDOWZ", w_vec.Nlz);
				if (FASTNLMLOCALCACHE) {
					const size_t cacheSize = (local_size[0] + 2ULL * (w_vec.Ndx + w_vec.Nlx))
						* (local_size[1] + 2ULL * (w_vec.Ndy + w_vec.Nly))
						* (nVoxZ + 2ULL * (w_vec.Ndz + w_vec.Nlz)) * sizeof(float) * (w_vec.NLM_anatomical ? 2ULL : 1ULL);
					ADD_OPT(os_options, "-DFASTNLMLOCAL");
					ADD_OPT_INT(os_options, "-DFASTNLMTILEZ", nVoxZ);
					nlmTileZEmitted = true;
					if (DEBUG) {
						mexPrintBase("Caching the NLM neighborhood of fastPDHG in local memory, %u bytes per work-group\n",
							static_cast<uint32_t>(cacheSize));
						mexEval();
					}
				}
			}
			else if (MethodList.RDP) {
				fastNLMUsed = true;
				ADD_OPT(os_options, "-DFASTRDP");
				if (w_vec.RDPLargeNeighbor) {
					ADD_OPT(os_options, "-DFASTRDPCORNERS");
					ADD_OPT_INT(os_options, "-DSWPRIORTYPE", 0);
					ADD_OPT_INT(os_options, "-DSWINDOWX", w_vec.Ndx);
					ADD_OPT_INT(os_options, "-DSWINDOWY", w_vec.Ndy);
					ADD_OPT_INT(os_options, "-DSWINDOWZ", w_vec.Ndz);
					addFastSWLocalCache(w_vec.RDP_anatomical);
					if (w_vec.RDP_anatomical)
						ADD_OPT(os_options, "-DPRIORREF");
				}
			}
			else if (MethodList.GGMRF) {
				fastNLMUsed = true;
				ADD_OPT(os_options, "-DFASTGGMRF");
				ADD_OPT_INT(os_options, "-DSWPRIORTYPE", 1);
				if (w_vec.GGMRF_p == w_vec.GGMRF_q)
					ADD_OPT(os_options, "-DGGMRFPEQQ");
				if (w_vec.GGMRF_p == 2.f)
					ADD_OPT(os_options, "-DGGMRFP2");
				ADD_OPT_INT(os_options, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(os_options, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(os_options, "-DSWINDOWZ", w_vec.Ndz);
				addFastSWLocalCache(false);
			}
			else if (MethodList.hyperbolic) {
				fastNLMUsed = true;
				ADD_OPT(os_options, "-DFASTHYPER");
				ADD_OPT_INT(os_options, "-DSWPRIORTYPE", 2);
				ADD_OPT_INT(os_options, "-DSWINDOWX", w_vec.Ndx);
				ADD_OPT_INT(os_options, "-DSWINDOWY", w_vec.Ndy);
				ADD_OPT_INT(os_options, "-DSWINDOWZ", w_vec.Ndz);
				addFastSWLocalCache(false);
			}
			else if (MethodList.TV) {
				fastNLMUsed = true;
				ADD_OPT(os_options, "-DFASTTV");
				if (w_vec.data.TVtype == 4)
					ADD_OPT(os_options, "-DSATV");
				else if (w_vec.data.TVtype == 2)
					ADD_OPT(os_options, "-DJPTV");
			}
		}
		if (fastNLMUsed && inputScalars.regEveryIter > 1) {
			fastRegReuseUsed = true;
			ADD_OPT(os_options, "-DFASTREGREUSE");
		}
		return true;
	}

	// Whether the type-6 (rotation-based SPECT) projector is used
	static inline bool usesType6(const scalarStruct& inputScalars) {
		return inputScalars.projector_type == 6 || inputScalars.FPType == 6 || inputScalars.BPType == 6;
	}

	// The rotation images of the type-6 projector cannot be made on this device (see rotTextureSupported): the projector uses buffers
	// instead, for both projections and every rotation, which is the same as options.useImages = false. It has to be decided before the
	// kernels are compiled, since they are compiled for either images or buffers (USEIMAGES)
	inline void rotImagesFallbackType6(scalarStruct& inputScalars, const char* reason) {
		inputScalars.useImages = false;
		mexPrintBase("Warning: %s. The SPECT projector type 6 uses buffers instead of textures for the rotation, the same as useImages = false\n", reason);
		mexEval();
	}

	/// <summary>
	/// This function creates the projector class object
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="MethodList specifies the algorithms and priors used"></param>
	/// <param name="header_directory the location of the kernel and header files"></param>
	/// <returns></returns>
	inline int addProjector(scalarStruct & inputScalars, Weighting & w_vec, const RecMethods & MethodList, const char* header_directory, const int type = -1) {
		// Decided once here, before the kernels are built and the buffers allocated
		useProjWindow = inputScalars.CT && inputScalars.useHelical && !inputScalars.useParallelBeam && !inputScalars.largeDim &&
			inputScalars.listmode == 0 && inputScalars.subsetType != 12 && (inputScalars.BPType == 4 || inputScalars.BPType == 5);
		// Set-up the local group size
#if defined(CUDA)
		local_size[0] = 32ULL;
#elif defined(METAL) || defined(OPENCL) || defined(HIP)
		// HIP needs to use 64 since CDNA is wave64, not 32 like RDNA (list-mode data has its own default below)
		local_size[0] = 64ULL;
#endif // END CUDA
		local_size[1] = 1ULL;
		local_size[2] = 1ULL;
		if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3 || (inputScalars.BPType == 4 && 
			(!inputScalars.CT && !inputScalars.PET && !inputScalars.SPECT)))
			local_size[0] = 128ULL;
		if (inputScalars.BPType == 4 || inputScalars.BPType == 5 || ((inputScalars.PET || inputScalars.SPECT || inputScalars.CT) && inputScalars.listmode == 0)) {
			if (inputScalars.nColsD > 1 && !(inputScalars.BPType == 4 && (!inputScalars.CT && !inputScalars.PET && !inputScalars.SPECT))) {
				local_size[0] = 16ULL;
				local_size[1] = 16ULL;
				// The multi-bin TOF kernels need many registers per thread, smaller blocks (16 x 8 instead of 16 x 16) give a
				// higher occupancy (measured on an NVIDIA RTX 4090 with CUDA and OpenCL: up to 23 % faster, never slower). Same rule as in the Python operator (init.py)
				if (inputScalars.TOF && inputScalars.nBins > 1)
					local_size[1] = 8ULL;
			}
		}
		// PET sinogram data (1D launch, subset types 1-5) with projector type 1 (both FP and BP): 256 instead of 128. Measured on an RTX 4090,
		// RTX 3090, TITAN RTX and RX 7900 XT: 256 was never more than 3.4 % slower than 128 for type 1 and up to 32 % faster, types 2 and 3
		// were best at 128 (kept). Capped to the device limit below for OpenCL and HIP (1024 on all NVIDIA GPUs, no cap needed with CUDA).
		// Same rule as in the Python operator (init.py). Not applied to Metal (not measured)
		bool sinogramType1LocalSize = false;
#if !defined(METAL)
		// (PET is false for the subset types 1-5, so PET data is identified here as neither CT nor SPECT)
		if (inputScalars.localSize[0] <= 0 && !inputScalars.CT && !inputScalars.SPECT && inputScalars.listmode == 0 && local_size[1] == 1ULL
			&& inputScalars.FPType == 1 && inputScalars.BPType == 1) {
			local_size[0] = 256ULL;
			sinogramType1LocalSize = true;
		}
#endif
		// List-mode (and index-based) data: 32 instead of 128/64, see listmodeLocalSize. The wave64 AMD GPUs get 512 (type 1) or 128/64 once the device is known
		if (inputScalars.localSize[0] <= 0 && inputScalars.listmode > 0 && local_size[1] == 1ULL)
			local_size[0] = listmodeLocalSize(false, 0ULL, inputScalars.FPType, inputScalars.BPType);
		// Override the above defaults with user-supplied values (per dimension). A negative input value
		// keeps the corresponding default computed above.
		for (int ls = 0; ls < 3; ls++)
			if (inputScalars.localSize[ls] > 0)
				local_size[ls] = static_cast<size_t>(inputScalars.localSize[ls]);
		if (DEBUG) {
			mexPrintBase("inputScalars.nColsD = %u\n", inputScalars.nColsD);
			mexPrintBase("inputScalars.nRowsD = %u\n", inputScalars.nRowsD);
			mexPrintBase("local_size[0] = %u\n", local_size[0]);
			mexPrintBase("local_size[1] = %u\n", local_size[1]);
			mexEval();
		}
		// Local group for priors
		local_sizePrior[0] = 16ULL;
		local_sizePrior[1] = 16ULL;
		local_sizePrior[2] = 1ULL;
		STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
		nvrtcResult status2 = NVRTC_SUCCESS;
#endif // END CUDA

#if defined(CUDA) || defined(HIP)
#ifdef AF
		// Create the CUDA/HIP context and stream and assign the device
		int af_id = af::getDevice();
		CUDeviceID.push_back(afcu::getNativeId(af_id));
		CLCommandQueue.push_back(afcu::getStream(af_id));
#else
		// Implementations 3 and 5 do not use ArrayFire
		// MATLAB's gpuArray memory lives in the device's primary context, so attach to the 
		// context that is already current (set by mxInitGPU) and only retain the primary 
		// context ourselves when there is none
		status = cuInit(0);
		CHECK(status, "Failed to initialize the CUDA driver API\n", -1);
		CUcontext CUContext = nullptr;
		status = cuCtxGetCurrent(&CUContext);
		CUdevice curDevice = 0;
		if (status != CUDA_SUCCESS || CUContext == nullptr) {
			int deviceCount = 0;
			status = cuDeviceGetCount(&deviceCount);
			CHECK(status, "Failed to query the number of CUDA devices\n", -1);
			if (deviceCount <= 0) {
				mexPrint("No CUDA devices found\n");
				return -1;
			}
			int devNum = static_cast<int>(inputScalars.platform);
			if (devNum < 0 || devNum >= deviceCount)
				devNum = 0;
			status = cuDeviceGet(&curDevice, devNum);
			CHECK(status, "Failed to get the CUDA device\n", -1);
			status = cuDevicePrimaryCtxRetain(&CUContext, curDevice);
			CHECK(status, "Failed to retain the CUDA primary context\n", -1);
			// Set immediately after the retain succeeds (not after cuCtxSetCurrent) so that a
			// later failure in this block still leaves the destructor able to release the
			// primary context we just retained, instead of leaking it
			ownsContext = true;
			status = cuCtxSetCurrent(CUContext);
			CHECK(status, "Failed to set the CUDA context\n", -1);
		}
		else {
			status = cuCtxGetDevice(&curDevice);
			CHECK(status, "Failed to get the CUDA device of the current context\n", -1);
		}
		CUDeviceID.push_back(curDevice);
		// The legacy default stream, which synchronizes with the work MATLAB submits through the
		// CUDA runtime API
		CLCommandQueue.push_back(reinterpret_cast<CUstream>(0));
#endif
		// The rotation images of the type-6 projector are linearly filtered 3D textures, which HIP does not make on gfx90a (see
		// rotTextureSupported). Checked here, once, before the kernels are compiled, so that both projections and every rotation use
		// the same (images or buffers)
		type6Error = false;
		forceTexFail6 = type6ForceTexFailEnv();
		if (usesType6(inputScalars) && inputScalars.useImages) {
			STATUS_t texStatus = SUCCESS_VALUE;
			if (forceTexFail6 == 1)
				rotImagesFallbackType6(inputScalars, "TYPE6_FORCE_TEX_FAIL=1 is set, so the rotation textures are treated as not supported");
			else if (!rotTextureSupported(texStatus)) {
#if defined(HIP)
				const char* texErr = hipGetErrorString(texStatus);
#else
				const char* texErr = nullptr;
				if (cuGetErrorString(texStatus, &texErr) != CUDA_SUCCESS || texErr == nullptr)
					texErr = "unknown error";
#endif
				const std::string reason = std::string("This device cannot create the linearly filtered 3D float texture of the rotation (") + texErr + ")";
				rotImagesFallbackType6(inputScalars, reason.c_str());
			}
		}

#if defined(HIP)
		// List-mode data: 512 (type 1) or 128/64 on the wave64 AMD GPUs (the 32 set above is for the wave32 ones)
		if (inputScalars.localSize[0] <= 0 && inputScalars.listmode > 0 && local_size[1] == 1ULL) {
			hipDeviceProp_t hipPropLS;
			if (hipGetDeviceProperties(&hipPropLS, CUDeviceID[0]) == hipSuccess)
				local_size[0] = listmodeLocalSize(isWave64HipArch(hipPropLS.gcnArchName), static_cast<size_t>(hipPropLS.maxThreadsPerBlock),
					inputScalars.FPType, inputScalars.BPType);
		}
		// Sinogram type 1 default (256) capped to the device limit
		if (sinogramType1LocalSize) {
			hipDeviceProp_t hipPropLS2;
			if (hipGetDeviceProperties(&hipPropLS2, CUDeviceID[0]) == hipSuccess && hipPropLS2.maxThreadsPerBlock > 0
				&& local_size[0] > static_cast<size_t>(hipPropLS2.maxThreadsPerBlock))
				local_size[0] = static_cast<size_t>(hipPropLS2.maxThreadsPerBlock);
		}
#endif
		// Make sure the local memory tile of the tiled priors fits the shared memory of the device
		if (limitPriorLocalSize(MethodList, w_vec, inputScalars) != 0)
			return -1;
		// Has to be done before the programs are built, as the fastPDHG build options depend on these
		setupFastPDHGLocalSize(inputScalars, MethodList, w_vec);
		status2 = createProgram(programFP, programBP, programAux, header_directory, inputScalars, MethodList, w_vec, local_size, type);
		if (status2 != NVRTC_SUCCESS) {
			std::cerr << "Error while creating program" << std::endl;
			return -1;
		}
		if (checkTextureLimits(inputScalars, MethodList) != 0)
			return -1;
#if defined(CUDA) && defined(AF)
		// The NLM kernels read the Gaussian weights of the patch from the constant memory of their module
		if (MethodList.NLM) {
			// The auxiliary program contains the NLM kernel whenever NLM is selected
			if (memAlloc.auxMod) {
				if (fillNLMConstWeights(programAux, w_vec, true) != 0)
					return -1;
			}
			// The backprojection program contains the NLM gradient only with fastPDHG
			if (memAlloc.BPMod) {
				if (fillNLMConstWeights(programBP, w_vec, false) != 0)
					return -1;
			}
			// With FPType 5 and BPType 5 the backprojection kernel is in the forward projection program
			if (memAlloc.FPMod) {
				if (fillNLMConstWeights(programFP, w_vec, false) != 0)
					return -1;
			}
		}
#endif
#elif defined(METAL)
		PROGRAMHANDLE_t programFP, programBP, programAux, programSens;
		if (limitPriorLocalSize(MethodList, w_vec, inputScalars) != 0)
			return -1;
		status = createProgram(programFP, programBP, programAux, programSens, header_directory, inputScalars, MethodList, w_vec, local_size, type);
		CHECK(status, "Error while creating Metal program\n", -1);
#elif defined(OPENCL)
		// Create the OpenCL context and command queue and assign the device
#ifdef AF
		// getQueue(true) already retains the queue, so the wrapper adopts that reference (retaining again would leak one reference per call).
		// The context assignment does not retain (cl::Context::operator=(cl_context)), so getContext(true) is already balanced
		CLContext = afcl::getContext(true);
		CLCommandQueue.push_back(cl::CommandQueue(afcl::getQueue(true), false));
		// Use AF command queue to query for the current OpenCL device
		CLDeviceID.push_back(CLCommandQueue[0].getInfo<CL_QUEUE_DEVICE>(&status));
		OCL_CHECK(status, "\n", -1);
#else
		status = clGetPlatformsContext(inputScalars.platform, CLContext, CLCommandQueue, inputScalars.usedDevices, CLDeviceID);
#endif
		// Force OpenCL CPUs to use buffers
		// Images tend to be much slower on CPUs
		const cl_device_type devType = CLDeviceID[0].getInfo<CL_DEVICE_TYPE>(&status);
		if ((devType & CL_DEVICE_TYPE_CPU) && inputScalars.useImages) {
			inputScalars.useImages = false;
		}

		// The rotation images of the type-6 projector need image support (see the CUDA/HIP check above). Checked before the kernels are
		// compiled, so that both projections and every rotation use the same (images or buffers)
		type6Error = false;
		forceTexFail6 = type6ForceTexFailEnv();
		if (usesType6(inputScalars) && inputScalars.useImages) {
			cl_int imStatus = CL_SUCCESS;
			const cl_bool imageSupport = CLDeviceID[0].getInfo<CL_DEVICE_IMAGE_SUPPORT>(&imStatus);
			if (forceTexFail6 == 1)
				rotImagesFallbackType6(inputScalars, "TYPE6_FORCE_TEX_FAIL=1 is set, so the rotation images are treated as not supported");
			else if (imStatus != CL_SUCCESS || imageSupport != CL_TRUE)
				rotImagesFallbackType6(inputScalars, "This device does not support images (CL_DEVICE_IMAGE_SUPPORT)");
		}
		// For NVIDIA cards, 32 local size seems more optimal with 1D kernelFP (unless the user gave an explicit value)


		// The former NVIDIA rule (32 for the 1D type 1 launches) was removed: PET sinogram type 1 now defaults to 256, list-mode data has its own default

		std::string deviceName = CLDeviceID[0].getInfo<CL_DEVICE_VENDOR>(&status);
		// Sinogram type 1 default (256) capped to the device limit (CL_DEVICE_MAX_WORK_GROUP_SIZE)
		if (sinogramType1LocalSize) {
			const size_t maxWorkGroupSino = static_cast<size_t>(CLDeviceID[0].getInfo<CL_DEVICE_MAX_WORK_GROUP_SIZE>(&status));
			if (maxWorkGroupSino > 0ULL && local_size[0] > maxWorkGroupSino)
				local_size[0] = maxWorkGroupSino;
		}
		// List-mode data: 512 (type 1) or 128/64 on the wave64 AMD GPUs (the 32 set above is for the wave32 ones), capped to the device limit
		if (inputScalars.localSize[0] <= 0 && inputScalars.listmode > 0 && local_size[1] == 1ULL) {
			cl_uint gfxipMajor = 0;
			const std::string deviceExt = CLDeviceID[0].getInfo<CL_DEVICE_EXTENSIONS>(&status);
			if (deviceExt.find("cl_amd_device_attribute_query") != std::string::npos
				&& clGetDeviceInfo(CLDeviceID[0](), CL_DEVICE_GFXIP_MAJOR_AMD, sizeof(cl_uint), &gfxipMajor, nullptr) != CL_SUCCESS)
				gfxipMajor = 0;
			const size_t maxWorkGroup = static_cast<size_t>(CLDeviceID[0].getInfo<CL_DEVICE_MAX_WORK_GROUP_SIZE>(&status));
			local_size[0] = listmodeLocalSize(isWave64OpenCL(deviceName, deviceExt, static_cast<unsigned int>(gfxipMajor)), maxWorkGroup,
				inputScalars.FPType, inputScalars.BPType);
		}
		if (DEBUG) {
			std::string deviceName2 = CLDeviceID[0].getInfo<CL_DEVICE_NAME>(&status);
			UINT64_t apu = CLDeviceID[0].getInfo<CL_DEVICE_MAX_MEM_ALLOC_SIZE>(&status);
			UINT32_t apu2 = CLDeviceID[0].getInfo<CL_DEVICE_ADDRESS_BITS>(&status);
			mexPrintBase("CL_DEVICE_MAX_MEM_ALLOC_SIZE = %llu\n", apu);
			mexPrintBase("CL_DEVICE_ADDRESS_BITS = %u\n", apu2);
			mexPrint(deviceName.c_str());
			mexPrint(deviceName2.c_str());
			mexEval();
		}
		// Make sure the local memory tile of the tiled priors fits the local memory of the device
		if (limitPriorLocalSize(MethodList, w_vec, inputScalars) != 0)
			return -1;
#endif // END CUDA
		// Use the prior local sizes with fastPDHG and check whether the prior neighborhood fits in local memory
		// CUDA and HIP do this before the programs are built (see above)
		// TODO: Make the prior local size adjustable
#if defined(OPENCL)
		setupFastPDHGLocalSize(inputScalars, MethodList, w_vec);
#endif
#if defined(CUDA) || defined(HIP)
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("CUDA programs successfully created\n");
		}
#elif defined(METAL)
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Metal programs successfully created\n");
		}
#elif defined(OPENCL)
		UINT64_t constantBufferSize = CLDeviceID[0].getInfo<CL_DEVICE_MAX_CONSTANT_BUFFER_SIZE>(&status);

		if ((inputScalars.size_of_x + inputScalars.size_z) * sizeof(float) >= constantBufferSize)
			constantBuffer = true;
		if (DEBUG) {
			mexPrintBase("CL_DEVICE_MAX_CONSTANT_BUFFER_SIZE = %u\n", constantBufferSize);
			mexPrintBase("(inputScalars.size_of_x + inputScalars.size_z) * sizeof(float) = %u\n", (inputScalars.size_of_x + inputScalars.size_z) * sizeof(float));
			mexPrintBase("inputScalars.size_of_x = %u\n", inputScalars.size_of_x);
			mexPrintBase("inputScalars.size_z = %u\n", inputScalars.size_z);
			mexEval();
		}
#endif // END CUDA
        if (DEBUG || inputScalars.verbose >= 3)
            mexPrint(BACKEND_STR " programs successfully created\n");

#if defined(CUDA) || defined(HIP)
		status = createKernels(kernelFP, kernelBP, kernelNLM, kernelMed, kernelRDP, kernelGGMRF, programFP, programBP, programAux, 
			MethodList, w_vec, inputScalars, type);
		CUDA_CHECK(status, "Failed to create kernels\n", -1);
#elif defined(METAL)
		status = createKernels(kernelFP, kernelBP, kernelNLM, kernelMed, kernelRDP, kernelGGMRF, programFP, programBP, programAux, 
			programSens, MethodList, w_vec, inputScalars, type);
		CHECK(status, "Failed to create Metal kernels\n", -1);
#elif defined(OPENCL)
		cl::Program programFP, programBP, programAux, programSens;

		status = createProgram(CLContext, CLDeviceID[0], programFP, programBP, programAux, programSens, header_directory, inputScalars, 
			MethodList, w_vec, local_size, type);
		OCL_CHECK(status, "Error while creating program\n", -1);
		if (checkTextureLimits(inputScalars, MethodList) != 0)
			return -1;
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint(BACKEND_STR " kernels successfully created\n");
#if defined(OPENCL)
		status = createKernels(kernelFP, kernelBP, kernelNLM, kernelMed, kernelRDP, kernelGGMRF, programFP, programBP, programAux, 
			programSens, MethodList, w_vec, inputScalars, type);
		OCL_CHECK(status, "Failed to create kernels\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("OpenCL kernels successfully created\n");
		}
		format.image_channel_order = CL_A;
		format.image_channel_data_type = CL_FLOAT;
		formatMask.image_channel_order = CL_A;
		formatMask.image_channel_data_type = CL_UNSIGNED_INT8;
#endif // END CUDA

		if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0) {
			erotus[0] = inputScalars.nRowsD % local_size[0];
			if (inputScalars.FPType == 5)
				erotus[1] = ((inputScalars.nColsD + forwardProjectionColumns(inputScalars) - 1) / forwardProjectionColumns(inputScalars)) % local_size[1];
			else
				erotus[1] = inputScalars.nColsD % local_size[1];
			if (erotus[1] > 0)
				erotus[1] = (local_size[1] - erotus[1]);
			if (erotus[0] > 0)
				erotus[0] = (local_size[0] - erotus[0]);
		}

		if ((MethodList.ProxTGV || MethodList.ProxTV)) {
			erotusPriorEFOV[0] = inputScalars.NxPrior % local_sizePrior[0];
			erotusPriorEFOV[1] = inputScalars.NyPrior % local_sizePrior[1];
			erotusPriorEFOV[2] = inputScalars.NzPrior % local_sizePrior[2];
			if (erotusPriorEFOV[0] > 0)
				erotusPriorEFOV[0] = (local_sizePrior[0] - erotusPriorEFOV[0]);
			if (erotusPriorEFOV[1] > 0)
				erotusPriorEFOV[1] = (local_sizePrior[1] - erotusPriorEFOV[1]);
			if (erotusPriorEFOV[2] > 0)
				erotusPriorEFOV[2] = (local_sizePrior[2] - erotusPriorEFOV[2]);
			SET_LAUNCH_RANGE3(globalPriorEFOV,
				inputScalars.NxPrior + erotusPriorEFOV[0],
				inputScalars.NyPrior + erotusPriorEFOV[1],
				inputScalars.NzPrior + erotusPriorEFOV[2],
				local_sizePrior);
		}

		erotusBP.resize(2);
		erotusPDHG.resize(2);
		if (MethodList.CPType || MethodList.PKMA || MethodList.BSREM || MethodList.RAMLA || MethodList.MRAMLA || MethodList.MBSREM) {
			for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
				erotusPDHG[0].emplace_back(inputScalars.Nx[ii] % local_sizePrior[0]);
				erotusPDHG[1].emplace_back(inputScalars.Ny[ii] % local_sizePrior[1]);
				if (erotusPDHG[0][ii] > 0)
					erotusPDHG[0][ii] = (local_sizePrior[0] - erotusPDHG[0][ii]);
				if (erotusPDHG[1][ii] > 0)
					erotusPDHG[1][ii] = (local_sizePrior[1] - erotusPDHG[1][ii]);
			}
		}
		for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
			erotusBP[0].emplace_back(inputScalars.Nx[ii] % local_size[0]);
			erotusBP[1].emplace_back(inputScalars.Ny[ii] % local_size[1]);
			if (erotusBP[0][ii] > 0)
				erotusBP[0][ii] = (local_size[0] - erotusBP[0][ii]);
			if (erotusBP[1][ii] > 0)
				erotusBP[1][ii] = (local_size[1] - erotusBP[1][ii]);
		}
		SET_RANGE2(local, local_size[0], local_size[1]);
		SET_RANGE3(localPrior, local_sizePrior[0], local_sizePrior[1], local_sizePrior[2]);
		erotusPrior[0] = inputScalars.Nx[0] % local_sizePrior[0];
		erotusPrior[1] = inputScalars.Ny[0] % local_sizePrior[1];
		erotusPrior[2] = inputScalars.Nz[0] % local_sizePrior[2];
		if (erotusPrior[0] > 0)
			erotusPrior[0] = (local_sizePrior[0] - erotusPrior[0]);
		if (erotusPrior[1] > 0)
			erotusPrior[1] = (local_sizePrior[1] - erotusPrior[1]);
		if (erotusPrior[2] > 0)
			erotusPrior[2] = (local_sizePrior[2] - erotusPrior[2]);
		SET_LAUNCH_RANGE3(globalPrior,
			inputScalars.Nx[0] + erotusPrior[0],
			inputScalars.Ny[0] + erotusPrior[1],
			inputScalars.Nz[0] + erotusPrior[2],
			localPrior);
		d_NOrig = make_vec3<INT3_t>(static_cast<INT32_t>(inputScalars.NxOrig), static_cast<INT32_t>(inputScalars.NyOrig), static_cast<INT32_t>(inputScalars.NzOrig));
		d_NPrior = make_vec3<INT3_t>(static_cast<INT32_t>(inputScalars.NxPrior), static_cast<INT32_t>(inputScalars.NyPrior), static_cast<INT32_t>(inputScalars.NzPrior));
		dPitch = { w_vec.dPitchX, w_vec.dPitchY };
		if (inputScalars.SPECT) {
			ellipseCenter = make_vec3<FLOAT3_t>(inputScalars.ellipseCenterX, inputScalars.ellipseCenterY, inputScalars.ellipseCenterZ);
			ellipseRadii = make_vec3<FLOAT3_t>(inputScalars.ellipseRadiusX, inputScalars.ellipseRadiusY, inputScalars.ellipseRadiusZ);
		}
		b.resize(inputScalars.nMultiVolumes + 1);
		d.resize(inputScalars.nMultiVolumes + 1);
		d_N.resize(inputScalars.nMultiVolumes + 1);
		bmax.resize(inputScalars.nMultiVolumes + 1);
		for (int ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
			b[ii] = make_vec3<FLOAT3_t>(inputScalars.bx[ii], inputScalars.by[ii], inputScalars.bz[ii]);
			d[ii] = make_vec3<FLOAT3_t>(inputScalars.dx[ii], inputScalars.dy[ii], inputScalars.dz[ii]);
			d_N[ii] = make_vec3<INT3_t>(static_cast<INT32_t>(inputScalars.Nx[ii]), static_cast<INT32_t>(inputScalars.Ny[ii]), static_cast<INT32_t>(inputScalars.Nz[ii]));
			bmax[ii] = make_vec3<FLOAT3_t>(static_cast<float>(inputScalars.Nx[ii]) * inputScalars.dx[ii] + inputScalars.bx[ii],
				static_cast<float>(inputScalars.Ny[ii]) * inputScalars.dy[ii] + inputScalars.by[ii],
				static_cast<float>(inputScalars.Nz[ii]) * inputScalars.dz[ii] + inputScalars.bz[ii]);
		}
		if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
			const size_t sensitivityDetectorRows = inputScalars.SPECT ? inputScalars.nRowsD : inputScalars.det_per_ring;
			const size_t sensitivityDetectorCols = inputScalars.SPECT ? inputScalars.nColsD : inputScalars.det_per_ring;
			erotusSens[0] = sensitivityDetectorRows % local_size[0];
			erotusSens[1] = sensitivityDetectorCols % local_size[1];
			if (erotusSens[1] > 0)
				erotusSens[1] = (local_size[1] - erotusSens[1]);
			if (erotusSens[0] > 0)
				erotusSens[0] = (local_size[0] - erotusSens[0]);
			d_xFull.resize(1);
			d_zFull.resize(1);
			d_normFull.resize(1);
			d_sensXY.resize(1);
			d_sensZ.resize(1);
		}
		if (d_Summ.size() < 1)
			d_Summ.resize(1);
#if defined(OPENCL) || defined(METAL)
		region = { inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0] * inputScalars.nRekos };
#endif // END CUDA
		return 0;
		}

	/// <summary>
	/// This function first creates the necessary OpenCL/CUDA/HIP/Metal buffers and then writes the data to them
	/// </summary>
	/// <param name="length the number of measurements/projection/sinograms per subset"></param>
	/// <param name="x the x/y/z coordinates for the detectors (PET and SPECT) or source and detector (CT). z-coordinate applies only for CT"></param>
	/// <param name="z_det the z coordinates for the detectors (PET and SPECT) or the directional vectors for the detector panel pixels (CT)"></param>
	/// <param name="xy_index subset indices for subsets types &lt; 8, x/y dimensions"></param>
	/// <param name="z_index same as above but for z dimension"></param>
	/// <param name="L raw data detector indices"></param>
	/// <param name="pituus cumulative sum of length"></param>
	/// <param name="atten attenuation image"></param>
	/// <param name="norm normalization matrix"></param>
	/// <param name="extraCorr scatter data (for multiplicative scatter correction)"></param>
	/// <param name="x_center x-coordinates of the voxel centers"></param>
	/// <param name="y_center y-coordinates of the voxel centers"></param>
	/// <param name="z_center z-coordinates of the voxel centers"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="MethodList specifies the algorithms and priors used"></param>
	/// <param name="Sin measurement data (sinograms or projections)"></param>
	/// <param name="sc_ra randoms and/or scatter data (for additive scatter correction or for randoms correction)"></param>
	/// <returns></returns>
	inline STATUS_t createAndWriteBuffers(const std::vector<int64_t>&length, const float* x, const float* z_det, const uint32_t * xy_index,
		const uint16_t * z_index, const uint16_t * L, const int64_t * pituus, const float* atten, const float* norm, const float* extraCorr,
		const scalarStruct & inputScalars, const Weighting & w_vec, const RecMethods & MethodList) {
		STATUS_t status = SUCCESS_VALUE;
		size_t vecSize = 1;
		if ((inputScalars.PET || inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0)
			vecSize = static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD);
		const size_t maskPriorDepth = backprojectionMaskDepth(inputScalars, 0);
		const size_t maskPriorBytes = sizeof(uint8_t) * backprojectionMaskElements(inputScalars, 0);
		size_t maskBPFrameStride = 0;
		if (inputScalars.maskBP && inputScalars.projector_type != 6) {
			const size_t frameSize = backprojectionMaskFrameSize(inputScalars);
			maskBPFrameStride = backprojectionMaskFrameStride(inputScalars, frameSize);
			if (w_vec.maskBP == nullptr ||
				(inputScalars.size_maskBP != 0 && inputScalars.size_maskBP != frameSize && maskBPFrameStride == 0)) {
				mexPrint("maskBP must contain one packed mask or one packed mask per timestep.\n");
				return (STATUS_t)(-1);
			}
		}
		const size_t frameViews = static_cast<size_t>(pituus[inputScalars.subsets]);
		const size_t totalViews = static_cast<size_t>(pituus[static_cast<size_t>(inputScalars.Nt) * inputScalars.subsets]);
		const size_t detectorStride = inputScalars.pitch ? 6 : (inputScalars.useHelical ? 1 : 2);
		const bool projectionGeometry = (inputScalars.CT || inputScalars.SPECT) &&
			inputScalars.listmode == 0 && inputScalars.projector_type != 6;
		const bool sharedGeometry = projectionGeometry && inputScalars.size_of_x == frameViews * 6 &&
			inputScalars.size_z == frameViews * detectorStride;
		sharedProjectionGeometry = sharedGeometry;
		const bool projectionMask = inputScalars.maskFP && inputScalars.maskFPZ > 1 &&
			!(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads);
		const bool sharedMask = projectionMask && inputScalars.maskFPZ == frameViews;
		const bool usesSubsetIndices = !(inputScalars.CT || inputScalars.SPECT || inputScalars.PET) &&
			inputScalars.listmode == 0 && !inputScalars.raw && inputScalars.subsets > 1 &&
			(inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7);
		const bool sharedSubsetIndices = usesSubsetIndices && inputScalars.sizeXY == frameViews && inputScalars.sizeZ == frameViews;
		sharedProjectionIndices = sharedSubsetIndices;
		const bool sharedIndices = inputScalars.PET || inputScalars.raw || sharedSubsetIndices;
		if (usesSubsetIndices && (!xy_index || !z_index || (!sharedSubsetIndices &&
			(inputScalars.sizeXY != totalViews || inputScalars.sizeZ != totalViews)))) {
			mexPrint("Projection subset indices must cover one shared frame or all frames.\n");
			return (STATUS_t)(-1);
		}
		if (projectionGeometry && (!x || !z_det || (!sharedGeometry &&
			(inputScalars.size_of_x != totalViews * 6 || inputScalars.size_z != totalViews * detectorStride)))) {
			mexPrint("Projection coordinates and detector directions must cover one shared frame or all frames.\n");
			return (STATUS_t)(-1);
		}
		if (projectionMask && (!w_vec.maskFP || (!sharedMask && inputScalars.maskFPZ != totalViews))) {
			mexPrint("Forward projection mask must cover one shared frame or all frames.\n");
			return (STATUS_t)(-1);
		}
		// Check for the correct size of the inputs
		{
			bool missing = false;
			auto needNonEmpty = [&](const char* name, const size_t have) {
				if (have == 0) {
					mexPrintBase("%s is empty, but this configuration requires it\n", name);
					mexEval();
					missing = true;
				}
			};
			if (inputScalars.projector_type != 6) {
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3)
					needNonEmpty("V (tube-of-response volume)", inputScalars.size_V);
				if ((!(inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) || inputScalars.indexBased)
					needNonEmpty("x (detector coordinates)", inputScalars.size_of_x);
				if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
					needNonEmpty("x (full detector coordinates, required for the sensitivity image)", inputScalars.size_of_x);
					needNonEmpty("z (full detector coordinates, required for the sensitivity image)", inputScalars.size_z);
					if (inputScalars.normSensLookup) {
						needNonEmpty("normSens (sinogram normalization, required for the sensitivity image)", inputScalars.size_normSens);
						needNonEmpty("sensBins (bins per plane of the normalization sinogram)", inputScalars.sensBins);
						needNonEmpty("sensXY (normalization lookup table)", w_vec.sensXY == nullptr ? 0ULL : 1ULL);
						needNonEmpty("sensZ (normalization lookup table)", w_vec.sensZ == nullptr ? 0ULL : 1ULL);
					}
					else if (inputScalars.normSensFull) {
						needNonEmpty("normSens (pair normalization table, required for the sensitivity image)", inputScalars.size_normSens);
						needNonEmpty("normSens (pair normalization table)", w_vec.normSens == nullptr ? 0ULL : 1ULL);
						// The kernel computes the table index with 32-bit arithmetic
						if (inputScalars.size_normSens > 0xFFFFFFFFULL) {
							mexPrintBase("The pair normalization table normSens has %llu elements, but at most 4294967295 elements are supported\n",
								static_cast<unsigned long long>(inputScalars.size_normSens));
							mexEval();
							missing = true;
						}
					}
				}
			}
			for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
				for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
					const size_t idx = static_cast<size_t>(kk) + static_cast<size_t>(timestep) * static_cast<size_t>(inputScalars.subsets);
					if (kk >= length.size() || idx >= length.size()) {
						mexPrintBase("length has %llu entries, but subset/timestep indexing needs at least ",
							static_cast<unsigned long long>(length.size()));
						mexPrintBase("%llu\n", static_cast<unsigned long long>(idx + 1));
						mexEval();
						missing = true;
					}
					else if (length[kk] <= 0 || length[idx] <= 0) {
						mexPrintBase("subset %u ", kk);
						mexPrintBase("of timestep %u contains no measurements\n", timestep);
						mexEval();
						missing = true;
					}
					else if (inputScalars.listmode == 0 && (sharedGeometry || sharedMask || sharedIndices || inputScalars.offset) &&
						length[idx] != length[kk]) {
						mexPrint("Shared projection geometry, indices, offset weights and masks require matching subset lengths across frames.\n");
						missing = true;
					}
				}
			if (missing)
				return (STATUS_t)(-1);
			if (inputScalars.Nt > 1U && inputScalars.scatter == 1U && inputScalars.size_scat > 1ULL) {
				const size_t firstFrameSize = static_cast<size_t>(pituus[inputScalars.subsets]) * vecSize;
				const size_t allFramesSize = static_cast<size_t>(pituus[static_cast<size_t>(inputScalars.Nt) * inputScalars.subsets]) * vecSize;
				const bool sharedScatter = inputScalars.size_scat == firstFrameSize;
				if (!sharedScatter && inputScalars.size_scat != allFramesSize) {
					mexPrintBase("Dynamic scatter correction has %llu elements; expected %llu for a shared frame or %llu for all frames\n",
						static_cast<unsigned long long>(inputScalars.size_scat),
						static_cast<unsigned long long>(firstFrameSize),
						static_cast<unsigned long long>(allFramesSize));
					mexEval();
					return (STATUS_t)(-1);
				}
				if (sharedScatter) {
					for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
						for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
							const size_t indD = static_cast<size_t>(kk) + static_cast<size_t>(timestep) * inputScalars.subsets;
							const size_t end = (static_cast<size_t>(pituus[kk]) + static_cast<size_t>(length[indD])) * vecSize;
							if (end > firstFrameSize) {
								mexPrintBase("Shared scatter correction covers %llu elements.\n",
									static_cast<unsigned long long>(firstFrameSize));
								mexPrintBase("Subset %u of timestep %u requires data through element %llu\n", kk, timestep,
									static_cast<unsigned long long>(end));
								mexEval();
								return (STATUS_t)(-1);
							}
						}
					}
				}
			}
		}
		// NLM anatomical reference image
		if (w_vec.NLM_anatomical && MethodList.NLM) {
			if (inputScalars.useImages) {
				CREATE_FLOAT_TEXTURE3D_FROM_HOST(d_urefIm, uRefArray, w_vec.NLM_ref, inputScalars.Nx[0], inputScalars.Ny[0], inputScalars.Nz[0],
					BACKEND_TEXTURE_POINT, BACKEND_TEXTURE_DEFAULT_FLAGS);
			}
			else
				ALLOC_BUFFER(d_uref, CL_MEM_READ_ONLY, sizeof(float) * inputScalars.im_dim[0]);
			CHECK(status, "\n", (STATUS_t)(-1));
			memAlloc.NLMRef = inputScalars.useImages ? 1 : 2;
		}
		// Create the prior image copy if needed, reuse the forward projection one otherwise
		// We define the image here and later input the current estimate to this image, if necessary
		if (inputScalars.projector_type == 6 || (inputScalars.FPType == 5 &&
			(MethodList.NLM || MethodList.RDP || MethodList.TV || MethodList.GGMRF || MethodList.APLS || MethodList.hyperbolic))) {
			if (inputScalars.useImages && !inputScalars.largeDim) {
				CREATE_FLOAT_TEXTURE3D_EMPTY(d_inputI, imArray, region[0], region[1], region[2]);
				CHECK(status, "Failed to create prior image\n", (STATUS_t)(-1));
			}
			// The rotation-based projector uses its own images so that neither the image being rotated
			// nor the attenuation map has to be re-uploaded for every projection. They have to hold the
			// largest volume and the largest rotation grid, which are not the main volume with
			// multi-resolution
			if (inputScalars.useImages && !inputScalars.largeDim && inputScalars.projector_type == 6) {
				int maxNx = 0, maxNy = 0, maxNz = 0;
				rotGridMaxType6(inputScalars, maxNx, maxNy, maxNz);
				CREATE_FLOAT_TEXTURE3D_EMPTY(d_rotI[0], rotArray[0], maxNx, maxNy, maxNz);
#if defined(OPENCL)
				// The forced failure of TYPE6_FORCE_TEX_FAIL=2 (CUDA/HIP make these images in transferRotTex, the macro does nothing there)
				if (forceTexFail6 == 2)
					status = CL_INVALID_OPERATION;
#endif
				if (status != SUCCESS_VALUE)
					type6Error = true;
				CHECK(status, "Failed to create rotation image\n", (STATUS_t)(-1));
				CREATE_FLOAT_TEXTURE3D_EMPTY(d_rotI[1], rotArray[1], maxNx, maxNy, maxNz);
				if (status != SUCCESS_VALUE)
					type6Error = true;
				CHECK(status, "Failed to create rotation image\n", (STATUS_t)(-1));
			}
		}
		// RDP reference image
		if (MethodList.RDP && w_vec.RDPLargeNeighbor && w_vec.RDP_anatomical) {
			if (inputScalars.useImages) {
				CREATE_FLOAT_TEXTURE3D_EMPTY(d_RDPrefI, RDPrefArray, region[0], region[1], region[2]);
				CHECK(status, "Failed to create RDP reference image\n", (STATUS_t)(-1));
			}
		}
		// Create the necessary buffers
		// Distance-based weighting for GGMRF, RDP and hyperbolic prior
		if (MethodList.GGMRF || (MethodList.RDP && w_vec.RDPLargeNeighbor) || MethodList.hyperbolic) {
			ALLOC_BUFFER(d_weights, CL_MEM_READ_ONLY, sizeof(float) * ((w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1) - 1));
			CHECK(status, "\n", (STATUS_t)(-1));
			memAlloc.GGMRF = true;
		}
		memAlloc.tSteps = inputScalars.Nt;
		if (inputScalars.priorMask) {
			// Prior kernels select their storage from useImages.
			memAlloc.priorMaskBuffer = !inputScalars.useImages;
			if (memAlloc.priorMaskBuffer) {
				ALLOC_BUFFER(d_maskPriorB, CL_MEM_READ_ONLY, maskPriorBytes);
			}
			else {
				if (inputScalars.maskBPZ > 1) {
					CREATE_MASK_TEXTURE3D_FROM_HOST(d_maskPrior, d_maskPrior3, maskArrayPrior, w_vec.maskPrior,
						inputScalars.Nx[0], inputScalars.Ny[0], maskPriorDepth, maskPriorDepth, maskPriorDepth, BACKEND_TEXTURE_READ_AS_INTEGER);
				}
				else {
					CREATE_MASK_TEXTURE2D_FROM_HOST(d_maskPrior, maskArrayPrior, w_vec.maskPrior,
						inputScalars.Nx[0], inputScalars.Ny[0], BACKEND_TEXTURE_READ_AS_INTEGER);
				}
				if (DEBUG) {
					mexPrintBase("imX = %u\n", inputScalars.Nx[0]);
					mexPrintBase("imY = %u\n", inputScalars.Ny[0]);
					mexPrintBase("imZ = %u\n", static_cast<unsigned int>(maskPriorDepth));
					mexEval();
				}
			}
			memAlloc.priorMask = true;
			CHECK(status, "\n", (STATUS_t)(-1));
		}
		if (inputScalars.projector_type != 6) {
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				ALLOC_BUFFER(d_V, CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_V);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.V = true;
			}
			if (inputScalars.SPECT &&
				(inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3)) {
				if (inputScalars.useImages) {
					const float dummyPSFValue = 0.f;
					const float* psfValues = inputScalars.gFilterData ? inputScalars.gFilterData : &dummyPSFValue;
					const size_t nu = inputScalars.gFilterNu ? inputScalars.gFilterNu : 1U;
					const size_t nv = inputScalars.gFilterNv ? inputScalars.gFilterNv : 1U;
					const size_t nd = inputScalars.gFilterNd ? inputScalars.gFilterNd : 1U;
#if defined(CUDA) || defined(HIP)
					auto psfTextureSpec = cudaFloatTextureSpec(nv, nu, nd, BACKEND_TEXTURE_LINEAR, 0);
					psfTextureSpec.addressMode = CUaddress_mode::CU_TR_ADDRESS_MODE_BORDER;
					status = createCudaTexture3DFromHost(d_gFilterTexture, d_gFilterArray, psfValues, psfTextureSpec);
#else
					CREATE_FLOAT_TEXTURE3D_FROM_HOST(d_gFilterTexture, d_gFilterArray, psfValues,
						nu, nv, nd, BACKEND_TEXTURE_LINEAR, 0);
#endif
					if (status != SUCCESS_VALUE) {
#if defined(CUDA) || defined(HIP)
						if (d_gFilterTexture)
							getErrorString(cuTexObjectDestroy(d_gFilterTexture));
						if (d_gFilterArray)
							getErrorString(cuArrayDestroy(d_gFilterArray));
						d_gFilterTexture = 0;
						d_gFilterArray = nullptr;
#endif
					}
					CHECK(status, "Failed to create SPECT ODRT PSF image/texture\n", (STATUS_t)(-1));
					memAlloc.odrtPSFImage = true;
					memAlloc.odrtPSF = true;
					memSize += sizeof(float) * inputScalars.size_gFilter;
				}
				else {
					ALLOC_BUFFER(d_gFilter, CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_gFilter);
					CHECK(status, "\n", (STATUS_t)(-1));
					memAlloc.odrtPSF = true;
				}
			}
			// Detector coordinates
			if ((!(inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) || inputScalars.indexBased) {
				ALLOC_BUFFER(d_x[0][0], CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_of_x);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.xSteps++;
			}
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				ALLOC_BUFFER(d_xFull[0], CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_of_x);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.xFull = true;
			}
			// Mask images. Dynamic SPECT keeps separate resources per timestep;
			// detector-head stacks are shared within each timestep.
			if (inputScalars.maskFP || inputScalars.maskBP) {
				if (inputScalars.maskFP) {
					if (inputScalars.useBuffers) {
						d_maskFPB.resize(inputScalars.Nt);
						for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
							if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads)) {
								d_maskFPB[timestep].resize(inputScalars.subsetsUsed);
								for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
									const uint32_t indD = kk + timestep * inputScalars.subsets;
									ALLOC_BUFFER(d_maskFPB[timestep][kk], CL_MEM_READ_ONLY, sizeof(uint8_t) * inputScalars.nRowsD * inputScalars.nColsD * length[indD]);
									CHECK(status, "\n", (STATUS_t)(-1));
								}
							}
							else {
								d_maskFPB[timestep].resize(1);
								const size_t maskDepth = (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? inputScalars.nHeads : 1ULL;
								ALLOC_BUFFER(d_maskFPB[timestep][0], CL_MEM_READ_ONLY, sizeof(uint8_t) * inputScalars.nRowsD * inputScalars.nColsD * maskDepth);
								CHECK(status, "\n", (STATUS_t)(-1));
							}
						}
					}
					else if (inputScalars.maskFPZ > 1) {
						d_maskFP3.resize(inputScalars.Nt);
						maskArrayFP.resize(inputScalars.Nt);
						for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
							if (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) {
								d_maskFP3[timestep].resize(1);
								maskArrayFP[timestep].resize(1);
								CREATE_MASK_TEXTURE3D_FROM_HOST(d_maskFP3[timestep][0], d_maskFP3[timestep][0], maskArrayFP[timestep][0], w_vec.maskFP,
									inputScalars.nRowsD, inputScalars.nColsD, inputScalars.nHeads, inputScalars.nHeads, inputScalars.nHeads, BACKEND_TEXTURE_READ_AS_INTEGER);
								CHECK(status, "\n", (STATUS_t)(-1));
							}
							else {
								d_maskFP3[timestep].resize(inputScalars.subsetsUsed);
								maskArrayFP[timestep].resize(inputScalars.subsetsUsed);
								for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
									const uint32_t indD = kk + timestep * inputScalars.subsets;
									CREATE_MASK_TEXTURE3D_FROM_HOST(d_maskFP3[timestep][kk], d_maskFP3[timestep][kk], maskArrayFP[timestep][kk], &w_vec.maskFP[pituus[sharedMask ? kk : indD] * vecSize],
										inputScalars.nRowsD, inputScalars.nColsD, length[indD], length[indD], length[indD], BACKEND_TEXTURE_READ_AS_INTEGER);
									CHECK(status, "\n", (STATUS_t)(-1));
								}
							}
						}
					}
					else {
						maskArrayFP.resize(1);
						maskArrayFP[0].resize(1);
						CREATE_MASK_TEXTURE2D_FROM_HOST(d_maskFP, maskArrayFP[0][0], w_vec.maskFP,
							inputScalars.nRowsD, inputScalars.nColsD, BACKEND_TEXTURE_READ_AS_INTEGER);
						CHECK(status, "\n", (STATUS_t)(-1));
					}
					memAlloc.maskFP = true;
				}
				if (inputScalars.maskBP)
					memAlloc.maskBP = true;
			}
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				ALLOC_BUFFER(d_zFull[0], CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_z);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.zFull = true;
			}
			// Sinogram normalization and its lookup tables, or the full pair table, for the list-mode sensitivity image
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag && (inputScalars.normSensLookup || inputScalars.normSensFull)) {
#if defined(OPENCL)
				{
					// A single OpenCL buffer cannot be larger than CL_DEVICE_MAX_MEM_ALLOC_SIZE
					cl_int statusMax = CL_SUCCESS;
					const UINT64_t maxAlloc = CLDeviceID[0].getInfo<CL_DEVICE_MAX_MEM_ALLOC_SIZE>(&statusMax);
					if (statusMax == CL_SUCCESS && static_cast<UINT64_t>(sizeof(float)) * static_cast<UINT64_t>(inputScalars.size_normSens) > maxAlloc) {
						mexPrintBase("The normalization of the sensitivity image (options.normSens, %llu MB) is larger than the maximum size of a single buffer of the device (%llu MB)\n",
							static_cast<unsigned long long>((sizeof(float) * static_cast<UINT64_t>(inputScalars.size_normSens)) >> 20),
							static_cast<unsigned long long>(maxAlloc >> 20));
						mexEval();
						return (STATUS_t)(-1);
					}
				}
#endif // END OPENCL
				ALLOC_BUFFER(d_normFull[0], CL_MEM_READ_ONLY, sizeof(float) * inputScalars.size_normSens);
				if (status != SUCCESS_VALUE) {
					mexPrintBase("Allocating the normalization of the sensitivity image (options.normSens, %llu MB) failed\n",
						static_cast<unsigned long long>((sizeof(float) * inputScalars.size_normSens) >> 20));
					mexEval();
				}
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.normSens = true;
				if (inputScalars.normSensLookup) {
					ALLOC_BUFFER(d_sensXY[0], CL_MEM_READ_ONLY, sizeof(uint32_t) * static_cast<size_t>(inputScalars.det_per_ring) * static_cast<size_t>(inputScalars.det_per_ring));
					CHECK(status, "\n", (STATUS_t)(-1));
					ALLOC_BUFFER(d_sensZ[0], CL_MEM_READ_ONLY, sizeof(uint32_t) * static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.rings));
					CHECK(status, "\n", (STATUS_t)(-1));
					memAlloc.normSensLookup = true;
				}
			}
			if (inputScalars.SPECT) {
				ALLOC_BUFFER(d_rayShiftsDetector, CL_MEM_READ_ONLY, sizeof(float) * 2 * inputScalars.n_rays * inputScalars.n_rays3D * inputScalars.nRowsD *
					inputScalars.nColsD * inputScalars.nHeads);
				CHECK(status, "\n", (STATUS_t)(-1));
				ALLOC_BUFFER(d_rayShiftsSource, CL_MEM_READ_ONLY, sizeof(float) * 2 * inputScalars.n_rays * inputScalars.n_rays3D * inputScalars.nRowsD *
					inputScalars.nColsD * inputScalars.nHeads);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.rayShifts = true;
			}
			if (inputScalars.CT && MethodList.FDK && inputScalars.useFDKWeights) {
				ALLOC_BUFFER(d_angle, CL_MEM_READ_ONLY, sizeof(float) * inputScalars.nProjections);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.angle = true;
			}
			// TOF bin centers
			if (inputScalars.TOF) {
				ALLOC_BUFFER(d_TOFCenter, CL_MEM_READ_ONLY, sizeof(float) * inputScalars.nBins);
				CHECK(status, "\n", (STATUS_t)(-1));
				memAlloc.TOF = true;
			}
			const auto maskBPFlags = (inputScalars.BPType == 4 && !inputScalars.CT) ? BACKEND_TEXTURE_NORMALIZED : BACKEND_TEXTURE_READ_AS_INTEGER;
			for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
				if (inputScalars.maskBP) {
					size_t maskBPTextureOffset = timestep * maskBPFrameStride;
					for (size_t volume = 0; volume < inputScalars.nMultiVolumes + 1; volume++) {
						const size_t maskBPDepth = backprojectionMaskDepth(inputScalars, volume);
						const size_t maskBPElements = backprojectionMaskElements(inputScalars, volume);
						if (inputScalars.useBuffers) {
							ALLOC_BUFFER(d_maskBPB[timestep][volume], CL_MEM_READ_ONLY, sizeof(uint8_t) * maskBPElements);
						}
						else {
							if (inputScalars.maskBPZ > 1) {
								CREATE_MASK_TEXTURE3D_FROM_HOST(d_maskBP3[timestep][volume], d_maskBP3[timestep][volume], maskArrayBP[timestep][volume], &w_vec.maskBP[maskBPTextureOffset],
									inputScalars.Nx[volume], inputScalars.Ny[volume], maskBPDepth, maskBPDepth, maskBPDepth, maskBPFlags);
							}
							else {
								CREATE_MASK_TEXTURE2D_FROM_HOST(d_maskBP[timestep][volume], maskArrayBP[timestep][volume], &w_vec.maskBP[maskBPTextureOffset],
									inputScalars.Nx[volume], inputScalars.Ny[volume], maskBPFlags);
							}
							maskBPTextureOffset += maskBPElements;
						}
						CHECK(status, "\n", (STATUS_t)(-1));
					}
				}
				if (inputScalars.attenuation_correction && inputScalars.CTAttenuation) {
					const bool multiResolutionAttenuation = inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0;
					const size_t attenuationFrameStride = imageAttenuationFrameStride(inputScalars);
					const bool dynamicAttenuation = inputScalars.Nt > 1 && inputScalars.size_atten == attenuationFrameStride * static_cast<size_t>(inputScalars.Nt);
					const size_t attenuationFrame = dynamicAttenuation ? timestep : 0ULL;
					if (multiResolutionAttenuation) {
						if (dynamicAttenuation || timestep == 0) {
							for (size_t resolution = 0; resolution < 2; ++resolution) {
								const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, resolution == 1);
								const size_t mapOffset = attenuationFrame * attenuationFrameStride + (resolution == 1 ? imageAttenuationGrid(inputScalars, false).size : 0ULL);
								if (inputScalars.useBuffers) {
									ALLOC_BUFFER(d_attenB[timestep][resolution], CL_MEM_READ_ONLY, sizeof(float) * grid.size);
								}
								else {
								const bool interpolationTexture = inputScalars.FPType == 4 || inputScalars.BPType == 4;
								CREATE_FLOAT_TEXTURE3D_FROM_HOST(d_attenIm[timestep][resolution], attenuationArrays[timestep][resolution], &atten[mapOffset],
										grid.Nx, grid.Ny, grid.Nz,
										interpolationTexture ? BACKEND_TEXTURE_LINEAR : BACKEND_TEXTURE_POINT,
										interpolationTexture ? BACKEND_TEXTURE_NORMALIZED : BACKEND_TEXTURE_DEFAULT_FLAGS);
									CHECK(status, "\n", (STATUS_t)(-1));
								}
								memAlloc.atten = true;
								memAlloc.attenSize++;
							}
						}
					}
					else if (dynamicAttenuation || timestep == 0) {
						const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, false);
						if (inputScalars.useBuffers)
							ALLOC_BUFFER(d_attenB[timestep][0], CL_MEM_READ_ONLY, sizeof(float) * grid.size);
						else {
							const bool interpolationTexture = inputScalars.FPType == 4 || inputScalars.BPType == 4;
							const size_t mapOffset = dynamicAttenuation ? timestep * attenuationFrameStride : 0ULL;
							CREATE_FLOAT_TEXTURE3D_FROM_HOST(d_attenIm[timestep][0], attenuationArrays[timestep][0], &atten[mapOffset],
								grid.Nx, grid.Ny, grid.Nz,
								interpolationTexture ? BACKEND_TEXTURE_LINEAR : BACKEND_TEXTURE_POINT,
								interpolationTexture ? BACKEND_TEXTURE_NORMALIZED : BACKEND_TEXTURE_DEFAULT_FLAGS);
							CHECK(status, "\n", (STATUS_t)(-1));
						}
						memAlloc.atten = true;
						memAlloc.attenSize++;
					}
				}
				for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
					const uint32_t indD = kk + timestep * inputScalars.subsets;
					if (inputScalars.SPECT) {
						const size_t detectorIndex = static_cast<size_t>(kk) + static_cast<size_t>(timestep) * static_cast<size_t>(inputScalars.subsets);
						const size_t detectorCount = inputScalars.listmode > 0
							? (w_vec.detectorVectorSize > 0 ? w_vec.detectorVectorSize : static_cast<size_t>(inputScalars.nProjections))
							: static_cast<size_t>(length[detectorIndex]);
						ALLOC_BUFFER(d_detectorVector[timestep][kk], CL_MEM_READ_ONLY, sizeof(uint32_t) * detectorCount);
						CHECK(status, "\n", (STATUS_t)(-1));
					}
					if (inputScalars.CT || inputScalars.SPECT) {
						// The event projector still needs one six-coordinate LOR per event.
						// Full-view SPECT sensitivity geometry is stored separately in d_xFull.
						const size_t coordinateCount = static_cast<size_t>(length[indD]) * 6ULL;
						ALLOC_BUFFER(d_x[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * coordinateCount);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.xSteps++;
					}
					// First condition: load all data at once 
					// Second condition: load one subset at a time (only 1 buffer required, loadCoord reloads it for each subset/timestep)
					else if (inputScalars.listmode > 0 && !inputScalars.indexBased && (inputScalars.loadTOF || (kk == inputScalars.osa_iter0 && timestep == inputScalars.timestep0))) {
						ALLOC_BUFFER(d_x[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[kk + timestep * inputScalars.subsets] * 6);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.xSteps++;
						if (DEBUG) {
							mexPrintBase("length[kk + timestep * inputScalars.subsets] * 6 = %u\n", length[kk + timestep * inputScalars.subsets] * 6);
							mexEval();
						}
					}
					if (inputScalars.SPECT && inputScalars.listmode == 1) {
						const size_t coordinateCount = static_cast<size_t>(length[kk + timestep * inputScalars.subsets]) * 5ULL;
						ALLOC_BUFFER(d_z[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * coordinateCount);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.zType = 1;
						memAlloc.zSteps++;
					}
					else if ((inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode != 1) {
						size_t coef = 2;
						if (inputScalars.useHelical)
							coef = 1;
						else if (inputScalars.pitch)
							coef = 6;
						ALLOC_BUFFER(d_z[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[indD] * coef);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.zType = 1;
						memAlloc.zSteps++;
					}
					else {
						const uint32_t zTimestep = inputScalars.listmode > 0 ? 0U : timestep;
						const uint32_t zSubset = inputScalars.listmode > 0 ? 0U : kk;
						if (inputScalars.PET && inputScalars.listmode == 0) {
							// Multiple layers: the layer combination is stored as the third value
							if (inputScalars.nLayers > 1)
								ALLOC_BUFFER(d_z[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[kk] * 3);
							else
								ALLOC_BUFFER(d_z[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[kk] * 2);
							memAlloc.zType = 1;
							memAlloc.zSteps++;
						}
						else if (kk == inputScalars.osa_iter0 && (inputScalars.listmode == 0 || inputScalars.indexBased)) {
							ALLOC_BUFFER(d_z[zTimestep][zSubset], CL_MEM_READ_ONLY, sizeof(float) * (inputScalars.size_z > 0 ? inputScalars.size_z : static_cast<size_t>(1)));
							memAlloc.zType = 0;
							memAlloc.zSteps = kk;
						}
						else {
							ALLOC_BUFFER(d_z[zTimestep][zSubset], CL_MEM_READ_ONLY, sizeof(float) * (inputScalars.size_z > 0 ? inputScalars.size_z : static_cast<size_t>(1)));
							memAlloc.zType = 0;
							memAlloc.zSteps = kk;
						}
						CHECK(status, "\n", (STATUS_t)(-1));
					}
					if (inputScalars.size_scat > 1 && inputScalars.scatter == 1U) { // Scatter correction buffer
						ALLOC_BUFFER(d_scat[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[indD] * vecSize);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.extra = true;
						memAlloc.eSteps++;
					}
					if (inputScalars.size_norm > 1 && inputScalars.normalization_correction) {
						const size_t normElements = (inputScalars.SPECT && inputScalars.normZ == inputScalars.nHeads)
							? static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD) * static_cast<size_t>(inputScalars.nHeads)
							: static_cast<size_t>(length[indD]) * vecSize;
						ALLOC_BUFFER(d_norm[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * normElements);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.norm = true;
						memAlloc.nSteps++;
					}
					if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation) {
						ALLOC_BUFFER(d_atten[timestep][kk], CL_MEM_READ_ONLY, sizeof(float) * length[indD] * vecSize);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.attenM = true;
						memAlloc.aSteps++;
					}
					if (inputScalars.listmode > 0 && inputScalars.indexBased) {
						if (inputScalars.loadTOF || (kk == inputScalars.osa_iter0 && !inputScalars.loadTOF && timestep == inputScalars.timestep0)) {
							ALLOC_BUFFER(d_trIndex[timestep][kk], CL_MEM_READ_ONLY, sizeof(uint16_t) * length[kk + timestep * inputScalars.subsets] * 2);
							CHECK(status, "\n", (STATUS_t)(-1));
							ALLOC_BUFFER(d_axIndex[timestep][kk], CL_MEM_READ_ONLY, sizeof(uint16_t) * length[kk + timestep * inputScalars.subsets] * 2);
							CHECK(status, "\n", (STATUS_t)(-1));
							memAlloc.indexBased = true;
							memAlloc.iSteps++;
						}
					}
					if (inputScalars.listmode > 0 && inputScalars.TOF) {
						if (inputScalars.loadTOF || (kk == inputScalars.osa_iter0 && !inputScalars.loadTOF && timestep == inputScalars.timestep0)) {
							ALLOC_BUFFER(d_TOFIndex[timestep][kk], CL_MEM_READ_ONLY, sizeof(uint8_t) * length[kk + timestep * inputScalars.subsets]);
							CHECK(status, "\n", (STATUS_t)(-1));
							memAlloc.TOFIndex = true;
							memAlloc.TOFSteps++;
						}
					}
				}
			}
			for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
				// Redundancy weighting
				if (inputScalars.offset && ((inputScalars.BPType == 4 && inputScalars.CT) || inputScalars.BPType == 5)) {
					ALLOC_BUFFER(d_T[kk], CL_MEM_READ_ONLY, sizeof(float) * length[kk]);
					CHECK(status, "\n", (STATUS_t)(-1));
					memAlloc.offsetT = true;
					memAlloc.oSteps++;
				}
				for (uint32_t timestep = 0; timestep < (sharedGeometry ? 1U : inputScalars.Nt); timestep++) {
					const uint32_t indD = kk + timestep * inputScalars.subsets;
					if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.listmode == 0 && !inputScalars.useHelical) {
						ALLOC_BUFFER(d_geomProj5[indD], CL_MEM_READ_ONLY, sizeof(float) * length[indD] * 16);
						CHECK(status, "\n", (STATUS_t)-1);
#if defined(CUDA) || defined(HIP)
						memAlloc.geom5 = true;
#endif // END CUDA
					}
					// First and one past the last projection of each axial voxel block, for each volume
					if (useProjWindow) {
						for (uint32_t ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
							ALLOC_BUFFER(d_projWindow[indD][ii], CL_MEM_READ_ONLY, sizeof(int32_t) * 2 * projectionWindowBlocks(inputScalars, ii));
							CHECK(status, "\n", (STATUS_t)-1);
#if defined(CUDA) || defined(HIP)
							memAlloc.projWindow = true;
							memAlloc.pwSteps++;
#endif // END CUDA
						}
					}
				}
				// Indices corresponding to the detector index (Sinogram data) or the detector number (raw data) at each measurement
				// Note that raw data format is not used at the moment
				if (inputScalars.raw && inputScalars.listmode != 1) {
					ALLOC_BUFFER(d_L[kk], CL_MEM_READ_ONLY, sizeof(uint16_t) * length[kk] * 2);
					CHECK(status, "\n", (STATUS_t)(-1));
					memAlloc.raw = true;
					memAlloc.lSteps++;
				}
				else if (usesSubsetIndices) {
					for (uint32_t timestep = 0; timestep < (sharedSubsetIndices ? 1U : inputScalars.Nt); timestep++) {
						const uint32_t indD = kk + timestep * inputScalars.subsets;
						ALLOC_BUFFER(d_xyindex[indD], CL_MEM_READ_ONLY, sizeof(uint32_t) * length[indD]);
						CHECK(status, "\n", (STATUS_t)(-1));
						ALLOC_BUFFER(d_zindex[indD], CL_MEM_READ_ONLY, sizeof(uint16_t) * length[indD]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memAlloc.subInd = true;
						memAlloc.iSteps++;
					}
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			ALLOC_BUFFER(d_eFOVIndices, CL_MEM_READ_ONLY, sizeof(uint8_t) * inputScalars.Nz[0]);
			CHECK(status, "\n", (STATUS_t)(-1));
			memAlloc.eFOV = true;
		}
		CHECK(status, "Buffer creation failed\n", (STATUS_t)(-1));
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Buffer creation succeeded\n");
		}

		// assign values to the buffers
		if (inputScalars.priorMask) {
			if (memAlloc.priorMaskBuffer) {
				WRITE_BUFFER(d_maskPriorB, maskPriorBytes, w_vec.maskPrior);
				CHECK(status, "\n", (STATUS_t)(-1));
			}
			memSize += maskPriorBytes;
		}
		if (MethodList.GGMRF || (MethodList.RDP && w_vec.RDPLargeNeighbor) || MethodList.hyperbolic) {
			WRITE_BUFFER(d_weights, sizeof(float) * ((w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1) - 1), w_vec.weights);
			memSize += (sizeof(float) * (w_vec.Ndx * 2 + 1) * (w_vec.Ndy * 2 + 1) * (w_vec.Ndz * 2 + 1));
			CHECK(status, "\n", (STATUS_t)(-1));
		}
		if (w_vec.NLM_anatomical && MethodList.NLM) {
			if (!inputScalars.useImages) {
				WRITE_BUFFER(d_uref, sizeof(float) * inputScalars.im_dim[0], w_vec.NLM_ref);
				CHECK(status, "\n", (STATUS_t)(-1));
			}
			memSize += (sizeof(float) * inputScalars.im_dim[0]);
		}
		if (inputScalars.projector_type != 6) {
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				WRITE_BUFFER(d_V, sizeof(float) * inputScalars.size_V, inputScalars.V);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.size_V);
			}
			if (memAlloc.odrtPSF && !memAlloc.odrtPSFImage) {
				// An OpenCL non-blocking upload must not outlive MATLAB-owned option
				// memory. The lookup is static, so upload it synchronously once.
				const float dummyPSFValue = 0.f;
				const float* psfValues = inputScalars.gFilterData ? inputScalars.gFilterData : &dummyPSFValue;
#if defined(OPENCL)
				status = CLCommandQueue[0].enqueueWriteBuffer(d_gFilter, CL_TRUE, 0,
					sizeof(float) * inputScalars.size_gFilter, psfValues);
#else
				WRITE_BUFFER(d_gFilter, sizeof(float) * inputScalars.size_gFilter, psfValues);
#endif
				CHECK(status, "Failed to upload SPECT ODRT gFilter\n", (STATUS_t)(-1));
				memSize += sizeof(float) * inputScalars.size_gFilter;
			}
			if ((!(inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) || inputScalars.indexBased) {
				WRITE_BUFFER(d_x[0][0], sizeof(float) * inputScalars.size_of_x, x);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.size_of_x);
			}
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				WRITE_BUFFER(d_xFull[0], sizeof(float) * inputScalars.size_of_x, x);
				CHECK(status, "\n", (STATUS_t)(-1));
				WRITE_BUFFER(d_zFull[0], sizeof(float) * inputScalars.size_z, z_det);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.size_of_x + sizeof(float) * inputScalars.size_z);
			}
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag && inputScalars.normSensLookup) {
				const size_t sizeSensXY = sizeof(uint32_t) * static_cast<size_t>(inputScalars.det_per_ring) * static_cast<size_t>(inputScalars.det_per_ring);
				const size_t sizeSensZ = sizeof(uint32_t) * static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.rings);
				WRITE_BUFFER(d_normFull[0], sizeof(float) * inputScalars.size_normSens, w_vec.normSens);
				CHECK(status, "\n", (STATUS_t)(-1));
				WRITE_BUFFER(d_sensXY[0], sizeSensXY, w_vec.sensXY);
				CHECK(status, "\n", (STATUS_t)(-1));
				WRITE_BUFFER(d_sensZ[0], sizeSensZ, w_vec.sensZ);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.size_normSens + sizeSensXY + sizeSensZ);
			}
			else if (inputScalars.listmode > 0 && inputScalars.computeSensImag && inputScalars.normSensFull) {
				// Full pair table
				WRITE_BUFFER(d_normFull[0], sizeof(float) * inputScalars.size_normSens, w_vec.normSens);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.size_normSens);
			}
			if (inputScalars.maskFP) {
				if (inputScalars.useBuffers) {
					if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
						for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
							for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
								const uint32_t indD = kk + timestep * inputScalars.subsets;
								WRITE_BUFFER(d_maskFPB[timestep][kk], sizeof(uint8_t) * inputScalars.nRowsD * inputScalars.nColsD * length[indD], &w_vec.maskFP[pituus[sharedMask ? kk : indD] * vecSize]);
							}
					else {
						for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++)
							WRITE_BUFFER(d_maskFPB[timestep][0], sizeof(uint8_t) * inputScalars.nRowsD * inputScalars.nColsD *
								((inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? inputScalars.nHeads : 1ULL), w_vec.maskFP);
					}
					CHECK(status, "\n", (STATUS_t)(-1));
				}
				const size_t maskFPDepth = inputScalars.maskFPZ > 1 ? static_cast<size_t>(inputScalars.maskFPZ) : 1ULL;
				memSize += sizeof(uint8_t) * static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD) * maskFPDepth;
			}
			if (inputScalars.CT && MethodList.FDK && inputScalars.useFDKWeights) {
				WRITE_BUFFER(d_angle, sizeof(float) * inputScalars.nProjections, w_vec.angles);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.nProjections);
			}
			if (inputScalars.TOF) {
				WRITE_BUFFER(d_TOFCenter, sizeof(float) * inputScalars.nBins, inputScalars.TOFCenter);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += (sizeof(float) * inputScalars.nBins);
			}
			if (inputScalars.SPECT) {
				const size_t rayShiftSize = static_cast<size_t>(2) * inputScalars.n_rays * inputScalars.n_rays3D * inputScalars.nRowsD * inputScalars.nColsD * inputScalars.nHeads;
				WRITE_BUFFER(d_rayShiftsDetector, sizeof(float) * rayShiftSize, w_vec.rayShiftsDetector);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += sizeof(float) * rayShiftSize;
				WRITE_BUFFER(d_rayShiftsSource, sizeof(float) * rayShiftSize, w_vec.rayShiftsSource);
				CHECK(status, "\n", (STATUS_t)(-1));
				memSize += sizeof(float) * rayShiftSize;
			}

			if (DEBUG) {
				mexPrint("Timestep phase\n");
			}
			for (uint32_t timestep = 0; timestep < inputScalars.Nt; timestep++) {
				if (inputScalars.maskBP) {
					size_t maskBPBufferOffset = timestep * maskBPFrameStride;
					for (size_t volume = 0; volume < inputScalars.nMultiVolumes + 1; volume++) {
						const size_t maskBPElements = backprojectionMaskElements(inputScalars, volume);
						if (inputScalars.useBuffers) {
							WRITE_BUFFER(d_maskBPB[timestep][volume], sizeof(uint8_t) * maskBPElements, &w_vec.maskBP[maskBPBufferOffset]);
							CHECK(status, "\n", (STATUS_t)(-1));
							maskBPBufferOffset += maskBPElements;
						}
						memSize += (sizeof(uint8_t) * maskBPElements) / 1048576ULL;
					}
				}
				if (inputScalars.attenuation_correction && inputScalars.CTAttenuation) {
					const bool multiResolutionAttenuation = inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0;
					const size_t attenuationFrameStride = imageAttenuationFrameStride(inputScalars);
					const bool dynamicAttenuation = inputScalars.Nt > 1 && inputScalars.size_atten == attenuationFrameStride * static_cast<size_t>(inputScalars.Nt);
					const size_t attenuationFrame = dynamicAttenuation ? timestep : 0ULL;
					if (multiResolutionAttenuation && inputScalars.useBuffers && (dynamicAttenuation || timestep == 0)) {
						for (size_t resolution = 0; resolution < 2; ++resolution) {
							const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, resolution == 1);
							const size_t mapOffset = attenuationFrame * attenuationFrameStride + (resolution == 1 ? imageAttenuationGrid(inputScalars, false).size : 0ULL);
							WRITE_BUFFER(d_attenB[timestep][resolution], sizeof(float) * grid.size, &atten[mapOffset]);
							CHECK(status, "\n", (STATUS_t)(-1));
							memSize += sizeof(float) * grid.size;
						}
					}
					else if (!multiResolutionAttenuation && inputScalars.useBuffers && (dynamicAttenuation || timestep == 0)) {
						const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, false);
						const size_t mapOffset = dynamicAttenuation ? timestep * attenuationFrameStride : 0ULL;
						WRITE_BUFFER(d_attenB[timestep][0], sizeof(float) * grid.size, &atten[mapOffset]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * grid.size;
					}
				}
				for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
					const uint32_t indD = kk + timestep * inputScalars.subsets;
					if (inputScalars.SPECT) {
						const size_t detectorIndex = static_cast<size_t>(kk) + static_cast<size_t>(timestep) * static_cast<size_t>(inputScalars.subsets);
						if (inputScalars.listmode > 0) {
							const size_t detectorCount = w_vec.detectorVectorSize > 0
								? w_vec.detectorVectorSize : static_cast<size_t>(inputScalars.nProjections);
							WRITE_BUFFER(d_detectorVector[timestep][kk], sizeof(uint32_t) * detectorCount,
								w_vec.detectorVector);
						}
						else {
							WRITE_BUFFER(d_detectorVector[timestep][kk], sizeof(uint32_t) * length[detectorIndex],
								&w_vec.detectorVector[pituus[detectorIndex]]);
						}
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(uint32_t) * (inputScalars.listmode > 0
							? (w_vec.detectorVectorSize > 0 ? w_vec.detectorVectorSize : static_cast<size_t>(inputScalars.nProjections))
							: static_cast<size_t>(length[detectorIndex]));
					}
					if (inputScalars.SPECT && inputScalars.listmode == 1) {
						const size_t eventIndex = static_cast<size_t>(kk) +
							static_cast<size_t>(timestep) * static_cast<size_t>(inputScalars.subsets);
						const float* listCoordZ = w_vec.listCoordZ ? w_vec.listCoordZ : z_det;
						WRITE_BUFFER(d_z[timestep][kk], sizeof(float) * length[eventIndex] * 5,
							&listCoordZ[pituus[eventIndex] * 5]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * length[eventIndex] * 5;
					}
					else if ((inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) {
						size_t kerroin = 2;
						if (inputScalars.pitch)
							kerroin = 6;
						else if (inputScalars.useHelical)
							kerroin = 1;
						WRITE_BUFFER(d_z[timestep][kk], sizeof(float) * length[indD] * kerroin, &z_det[pituus[sharedGeometry ? kk : indD] * kerroin]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * length[indD] * kerroin;
					}
					else {
						const uint32_t zTimestep = inputScalars.listmode > 0 ? 0U : timestep;
						const uint32_t zSubset = inputScalars.listmode > 0 ? 0U : kk;
						if (inputScalars.PET && inputScalars.listmode == 0) {
							// Source and detector z per sinogram, with multiple layers also the layer combination as the third "dimension"
							const int64_t kerroin = inputScalars.nLayers > 1 ? 3 : 2;
							WRITE_BUFFER(d_z[timestep][kk], sizeof(float) * length[kk] * kerroin, &z_det[pituus[kk] * kerroin]);
							memSize += (sizeof(float) * length[kk] * kerroin);
						}
						else if (kk == inputScalars.osa_iter0 && inputScalars.size_z > 0) {
							WRITE_BUFFER(d_z[zTimestep][zSubset], sizeof(float) * inputScalars.size_z, z_det);
							memSize += (sizeof(float) * inputScalars.size_z);
						}
						CHECK(status, "\n", (STATUS_t)(-1));
					}
					if ((inputScalars.CT || inputScalars.SPECT) && inputScalars.listmode == 0) {
						WRITE_BUFFER(d_x[timestep][kk], sizeof(float) * length[indD] * 6, &x[pituus[sharedGeometry ? kk : indD] * 6]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * length[indD] * 6;
					}
					else if (inputScalars.listmode > 0 && !inputScalars.indexBased) {
						if (inputScalars.SPECT || inputScalars.loadTOF ||
							(kk == inputScalars.osa_iter0 && timestep == inputScalars.timestep0)) {
							WRITE_BUFFER(d_x[timestep][kk], sizeof(float) * length[kk + timestep * inputScalars.subsets] * 6, 
								&w_vec.listCoord[pituus[kk + timestep * inputScalars.subsets] * 6]);
							CHECK(status, "\n", (STATUS_t)(-1));
							if (DEBUG) {
								mexPrintBase("length[kk + timestep * inputScalars.subsets] * 6 = %u\n", length[kk + timestep * inputScalars.subsets] * 6);
								mexPrintBase("pituus[kk + timestep * inputScalars.subsets] * 6 = %u\n", pituus[kk + timestep * inputScalars.subsets] * 6);
								mexPrintBase("w_vec.listCoord[pituus[kk + timestep * inputScalars.subsets] * 6] = %f\n", w_vec.listCoord[pituus[kk + timestep * inputScalars.subsets] * 6]);
								mexEval();
							}
							memSize += (sizeof(float) * length[kk] * 6);
						}
					}
					if (inputScalars.size_scat > 1ULL && inputScalars.scatter == 1U) { // Load scatter data
						// createAndWriteBuffers validates whether this is a shared frame or
						// a full concatenation. Use cumulative boundaries for the latter.
						const size_t oneFrameScatterSize = static_cast<size_t>(pituus[inputScalars.subsets]) * vecSize;
						const size_t scatterOffset = inputScalars.Nt > 1U && inputScalars.size_scat != oneFrameScatterSize
							? static_cast<size_t>(pituus[indD]) * vecSize
							: static_cast<size_t>(pituus[kk]) * vecSize;
						WRITE_BUFFER(d_scat[timestep][kk], sizeof(float) * length[indD] * vecSize, &extraCorr[scatterOffset]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * length[indD] * vecSize;
					}
					if (inputScalars.size_norm > 1ULL && inputScalars.normalization_correction) {
						if (inputScalars.SPECT && inputScalars.normZ == inputScalars.nHeads)
							WRITE_BUFFER(d_norm[timestep][kk], sizeof(float) * inputScalars.nRowsD * inputScalars.nColsD * inputScalars.nHeads, norm);
						else {
							const size_t copySize = static_cast<size_t>(length[indD]) * vecSize;
							size_t correctionOffset = static_cast<size_t>(pituus[indD]) * vecSize;
							if (inputScalars.Nt > 1U && inputScalars.size_norm ==
								static_cast<size_t>(pituus[inputScalars.subsets]) * vecSize)
								correctionOffset = static_cast<size_t>(pituus[kk]) * vecSize;
							WRITE_BUFFER(d_norm[timestep][kk], sizeof(float) * copySize, &norm[correctionOffset]);
						}
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * ((inputScalars.SPECT && inputScalars.normZ == inputScalars.nHeads)
							? static_cast<size_t>(inputScalars.nRowsD) * static_cast<size_t>(inputScalars.nColsD) * static_cast<size_t>(inputScalars.nHeads)
							: static_cast<size_t>(length[indD]) * vecSize);
					}
					if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation) {
						const size_t copySize = static_cast<size_t>(length[indD]) * vecSize;
						size_t correctionOffset = static_cast<size_t>(pituus[indD]) * vecSize;
						if (inputScalars.Nt > 1U && inputScalars.size_atten ==
							static_cast<size_t>(pituus[inputScalars.subsets]) * vecSize)
							correctionOffset = static_cast<size_t>(pituus[kk]) * vecSize;
						WRITE_BUFFER(d_atten[timestep][kk], sizeof(float) * copySize, &atten[correctionOffset]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += sizeof(float) * length[indD] * vecSize;
					}
					if (inputScalars.listmode > 0 && inputScalars.indexBased) {
						// First condition: load all data at once. Second condition: load one subset at a time (only 1 buffer required for each timestep).
						if (inputScalars.loadTOF || (kk == inputScalars.osa_iter0 && !inputScalars.loadTOF && timestep == inputScalars.timestep0)) {
							WRITE_BUFFER(d_trIndex[timestep][kk], sizeof(uint16_t) * length[kk + timestep * inputScalars.subsets] * 2, 
								&w_vec.trIndex[pituus[kk + timestep * inputScalars.subsets] * 2]);
							CHECK(status, "\n", (STATUS_t)(-1));
							memSize += (sizeof(uint16_t) * length[kk] * 2);
							WRITE_BUFFER(d_axIndex[timestep][kk], sizeof(uint16_t) * length[kk + timestep * inputScalars.subsets] * 2, 
								&w_vec.axIndex[pituus[kk + timestep * inputScalars.subsets] * 2]);
							CHECK(status, "\n", (STATUS_t)(-1));
							memSize += (sizeof(uint16_t) * length[kk] * 2);
						}
					}
					if (inputScalars.listmode > 0 && inputScalars.TOF) {
						if (inputScalars.loadTOF || (kk == inputScalars.osa_iter0 && !inputScalars.loadTOF && timestep == inputScalars.timestep0)) {
							WRITE_BUFFER(d_TOFIndex[timestep][kk], sizeof(uint8_t) * length[kk + timestep * inputScalars.subsets], 
								&w_vec.TOFIndices[pituus[kk + timestep * inputScalars.subsets]]);
							CHECK(status, "\n", (STATUS_t)(-1));
							memSize += (sizeof(uint8_t) * length[kk]);
						}
					}
				}
			}
			for (uint32_t kk = inputScalars.osa_iter0; kk < inputScalars.subsetsUsed; kk++) {
				if (inputScalars.offset && ((inputScalars.BPType == 4 && inputScalars.CT) || inputScalars.BPType == 5)) {
					WRITE_BUFFER(d_T[kk], sizeof(float) * length[kk], &inputScalars.T[pituus[kk]]);
					CHECK(status, "\n", (STATUS_t)(-1));
				}
				// Per projection: s (3), d3 (3), normX (3), normY (3), crossP (3), upperPart (1), i.e. 16 floats.
				// Previously computed in the kernel itself
				for (uint32_t timestep = 0; timestep < (sharedGeometry ? 1U : inputScalars.Nt); timestep++) {
					const uint32_t indD = kk + timestep * inputScalars.subsets;
					if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.listmode == 0 && !inputScalars.useHelical) {
						const float indX = static_cast<float>(inputScalars.nRowsD) / 2.f;
						const float indY = static_cast<float>(inputScalars.nColsD) / 2.f;
						const size_t uvStride = inputScalars.pitch ? 6 : 2;
						const float* xs = &x[pituus[indD] * 6];
						const float* uv = &z_det[pituus[indD] * uvStride];
						geomProj5Host[indD].resize(static_cast<size_t>(length[indD]) * 16);
						for (int64_t pp = 0; pp < length[indD]; pp++) {
							const float sX = xs[pp * 6], sY = xs[pp * 6 + 1], sZ = xs[pp * 6 + 2];
							const float dX = xs[pp * 6 + 3], dY = xs[pp * 6 + 4], dZ = xs[pp * 6 + 5];
							float aXx, aXy, aXz, aYx, aYy, aYz;
							if (inputScalars.pitch) {
								aXx = uv[pp * 6] * indX; aXy = uv[pp * 6 + 1] * indX; aXz = uv[pp * 6 + 2] * indX;
								aYx = uv[pp * 6 + 3] * indY; aYy = uv[pp * 6 + 4] * indY; aYz = uv[pp * 6 + 5] * indY;
							}
							else {
								aXx = uv[pp * 2] * indX; aXy = uv[pp * 2 + 1] * indX; aXz = 0.f;
								aYx = 0.f; aYy = 0.f; aYz = indY * w_vec.dPitchY;
							}
							// d3 = d - apuX - apuY
							const float d3x = dX - aXx - aYx, d3y = dY - aXy - aYy, d3z = dZ - aXz - aYz;
							// d2 = apuX - apuY
							const float d2x = aXx - aYx, d2y = aXy - aYy, d2z = aXz - aYz;
							const float nXl = std::sqrt(aXx * aXx + aXy * aXy + aXz * aXz);
							const float nYl = std::sqrt(aYx * aYx + aYy * aYy + aYz * aYz);
							// d3 - d = -apuX - apuY
							const float ddx = d3x - dX, ddy = d3y - dY, ddz = d3z - dZ;
							// crossP = cross(d2, d3 - d)
							const float cx = d2y * ddz - d2z * ddy;
							const float cy = d2z * ddx - d2x * ddz;
							const float cz = d2x * ddy - d2y * ddx;
							// upperPart = dot(crossP, s - d)
							const float up = cx * (sX - dX) + cy * (sY - dY) + cz * (sZ - dZ);
							float* g = &geomProj5Host[indD][pp * 16];
							g[0] = sX; g[1] = sY; g[2] = sZ;
							g[3] = d3x; g[4] = d3y; g[5] = d3z;
							g[6] = aXx / nXl; g[7] = aXy / nXl; g[8] = aXz / nXl;
							g[9] = aYx / nYl; g[10] = aYy / nYl; g[11] = aYz / nYl;
							g[12] = cx; g[13] = cy; g[14] = cz;
							g[15] = up;
						}
						WRITE_BUFFER(d_geomProj5[indD], sizeof(float) * length[indD] * 16, geomProj5Host[indD].data());
						CHECK(status, "\n", (STATUS_t)-1);
						memSize += (sizeof(float) * length[indD] * 16);
					}
					// Projection window of the helical backprojection. The host vector has to stay alive until the (possibly non-blocking)
					// write has finished
					if (useProjWindow) {
						for (uint32_t ii = 0; ii <= inputScalars.nMultiVolumes; ii++) {
							computeProjectionWindow(projWindowHost[indD][ii], &x[pituus[indD] * 6], &z_det[pituus[indD] * detectorStride], length[indD], inputScalars,
								w_vec.dPitchY, ii);
							WRITE_BUFFER(d_projWindow[indD][ii], sizeof(int32_t) * projWindowHost[indD][ii].size(), projWindowHost[indD][ii].data());
							CHECK(status, "\n", (STATUS_t)-1);
							memSize += (sizeof(int32_t) * projWindowHost[indD][ii].size());
						}
					}
				}
				if (inputScalars.raw && inputScalars.listmode != 1) {
					WRITE_BUFFER(d_L[kk], sizeof(uint16_t) * length[kk] * 2, &L[pituus[kk] * 2]);
					CHECK(status, "\n", (STATUS_t)(-1));
					memSize += (sizeof(uint16_t) * length[kk] * 2);
				}
				else if (usesSubsetIndices) {
					for (uint32_t timestep = 0; timestep < (sharedSubsetIndices ? 1U : inputScalars.Nt); timestep++) {
						const uint32_t indD = kk + timestep * inputScalars.subsets;
						WRITE_BUFFER(d_zindex[indD], sizeof(uint16_t) * length[indD], &z_index[pituus[indD]]);
						CHECK(status, "\n", (STATUS_t)(-1));
						WRITE_BUFFER(d_xyindex[indD], sizeof(uint32_t) * length[indD], &xy_index[pituus[indD]]);
						CHECK(status, "\n", (STATUS_t)(-1));
						memSize += (sizeof(uint32_t) * length[indD] + sizeof(uint16_t) * length[indD]);
					}
				}
			}
			FINISH_QUEUE(status, "Buffer write failed\n", (STATUS_t)(-1));
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			WRITE_BUFFER(d_eFOVIndices, sizeof(uint8_t) * inputScalars.Nz[0], w_vec.eFOVIndices);
			CHECK(status, "\n", (STATUS_t)(-1));
			memSize += (sizeof(uint8_t) * inputScalars.Nz[0]);
		}
		CHECK(status, "Buffer write failed\n", (STATUS_t)(-1));
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Buffer write succeeded\n");
		}
		return SUCCESS_VALUE;
	}

	/// <summary>
	/// Resizes required vectors and then calls the function to create and write buffers. Also creates two necessary images
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="x the x/y/z coordinates for the detectors (PET and SPECT) or source and detector (CT). z-coordinate applies only for CT"></param>
	/// <param name="z_det the z coordinates for the detectors (PET and SPECT) or the directional vectors for the detector panel pixels (CT)"></param>
	/// <param name="xy_index subset indices for subsets types &lt; 8, x/y dimensions"></param>
	/// <param name="z_index same as above but for z dimension"></param>
	/// <param name="lor1 LORs to be discarded, i.e. the ray does not intersect the image"></param>
	/// <param name="L raw data detector indices"></param>
	/// <param name="pituus cumulative sum of length"></param>
	/// <param name="atten attenuation image"></param>
	/// <param name="norm normalization matrix"></param>
	/// <param name="extraCorr scatter data (for multiplicative scatter correction)"></param>
	/// <param name="V precomputed volume values for the volume of intersection based projector"></param>
	/// <param name="x_center x-coordinates of the voxel centers"></param>
	/// <param name="y_center y-coordinates of the voxel centers"></param>
	/// <param name="z_center z-coordinates of the voxel centers"></param>
	/// <param name="sc_ra randoms and/or scatter data (for additive scatter correction or for randoms correction)"></param>
	/// <param name="TOFCenter TOF bin center values"></param>
	/// <param name="length the number of measurements/projection/sinograms per subset"></param>
	/// <param name="Sin measurement data (sinograms or projections)"></param>
	/// <param name="reko_type for reconstruction algorithms requiring unique operations in FP or BP"></param>
	/// <param name="MethodList specifies the algorithms and priors used"></param>
	/// <returns></returns>
	inline int createBuffers(scalarStruct & inputScalars, Weighting & w_vec, const float* x, const float* z_det, const uint32_t * xy_index,
		const uint16_t * z_index, const uint16_t * L, const int64_t * pituus, const float* atten, const float* norm, const float* extraCorr,
		const std::vector<int64_t>&length, const RecMethods & MethodList, const int type = 0) {
		STATUS_t status = SUCCESS_VALUE;
#if defined(METAL)
		if (type == 0 && d_Summ.empty()) {
			d_Summ.resize(inputScalars.nMultiVolumes + 1);
			float zero = 0.f;
			for (uint32_t ii = 0; ii <= inputScalars.nMultiVolumes; ++ii) {
				ALLOC_BUFFER(d_Summ[ii], CL_MEM_READ_WRITE, sizeof(zero));
				CHECK(status, "Failed to create Metal sensitivity placeholder\n", -1);
				WRITE_BUFFER(d_Summ[ii], sizeof(zero), &zero);
				CHECK(status, "Failed to initialize Metal sensitivity placeholder\n", -1);
			}
		}
#elif defined(OPENCL)
		// The sensitivity image is only allocated (through ArrayFire) when it is actually computed
		// On GPUs, it doesn't matter if d_Summ is not allocated if it's not used, but with CPUs
		// it needs to be allocated
		// This affects all algorithms that don't specifically compute the sensitivity image
		if (d_Summ.size() < static_cast<size_t>(inputScalars.nMultiVolumes) + 1ULL)
			d_Summ.resize(inputScalars.nMultiVolumes + 1);
		for (uint32_t ii = 0; ii <= inputScalars.nMultiVolumes; ++ii) {
			// Only the entries that are not already backed by an ArrayFire allocation
			if (d_Summ[ii]() == NULL) {
				ALLOC_BUFFER(d_Summ[ii], CL_MEM_READ_WRITE, sizeof(float));
				OCL_CHECK(status, "Failed to create the sensitivity image placeholder\n", -1);
			}
		}
#endif // END METAL
		if (inputScalars.raw)
			d_L.resize(inputScalars.subsetsUsed);
		if ((inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7) && inputScalars.subsets > 1) {
			d_xyindex.resize(length.size());
			d_zindex.resize(length.size());
		}
			if (inputScalars.normalization_correction)
				d_norm.resize(inputScalars.Nt);
			if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation)
				d_atten.resize(inputScalars.Nt);
			if (inputScalars.attenuation_correction && inputScalars.CTAttenuation) {
				d_attenB.resize(inputScalars.Nt);
				d_attenIm.resize(inputScalars.Nt);
				attenuationArrays.resize(inputScalars.Nt);
				const size_t attenuationResolutionCount = (inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0) ? 2ULL : 1ULL;
				for (uint32_t timestep = 0; timestep < inputScalars.Nt; ++timestep) {
					d_attenB[timestep].resize(attenuationResolutionCount);
					d_attenIm[timestep].resize(attenuationResolutionCount);
					attenuationArrays[timestep].resize(attenuationResolutionCount);
				}
			}
			if (inputScalars.maskBP) {
				if (inputScalars.useBuffers)
					d_maskBPB.resize(inputScalars.Nt);
				else {
					maskArrayBP.resize(inputScalars.Nt);
					if (inputScalars.maskBPZ > 1)
						d_maskBP3.resize(inputScalars.Nt);
					else
						d_maskBP.resize(inputScalars.Nt);
				}
				for (int tt = 0; tt < inputScalars.Nt; tt++) {
					if (inputScalars.useBuffers)
						d_maskBPB[tt].resize(inputScalars.nMultiVolumes + 1);
					else {
						maskArrayBP[tt].resize(inputScalars.nMultiVolumes + 1);
						if (inputScalars.maskBPZ > 1)
							d_maskBP3[tt].resize(inputScalars.nMultiVolumes + 1);
						else
							d_maskBP[tt].resize(inputScalars.nMultiVolumes + 1);
					}
				}
			}
			for (int tt = 0; tt < inputScalars.Nt; tt++) {
				if (inputScalars.normalization_correction)
					d_norm[tt].resize(inputScalars.subsetsUsed);
				if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation)
					d_atten[tt].resize(inputScalars.subsetsUsed);
			}
			if (inputScalars.projector_type != 6) {
			d_scat.resize(inputScalars.Nt);
			d_x.resize(inputScalars.Nt);
			d_z.resize(inputScalars.Nt);
            d_detectorVector.resize(inputScalars.Nt);
			d_trIndex.resize(inputScalars.Nt);
			d_axIndex.resize(inputScalars.Nt);
				d_TOFIndex.resize(inputScalars.Nt);
				for (int tt = 0; tt < inputScalars.Nt; tt++) {
					d_scat[tt].resize(inputScalars.subsetsUsed);
				d_x[tt].resize(inputScalars.subsetsUsed);
				d_z[tt].resize(inputScalars.subsetsUsed);
                d_detectorVector[tt].resize(inputScalars.subsetsUsed);
				d_trIndex[tt].resize(inputScalars.subsetsUsed);
				d_axIndex[tt].resize(inputScalars.subsetsUsed);
				d_TOFIndex[tt].resize(inputScalars.subsetsUsed);
			}
		}
		if (inputScalars.offset && ((inputScalars.BPType == 4 && inputScalars.CT) || inputScalars.BPType == 5))
			d_T.resize(inputScalars.subsetsUsed);
		if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.listmode == 0 && !inputScalars.useHelical) {
			d_geomProj5.resize(length.size());
			geomProj5Host.resize(length.size());
		}
		if (useProjWindow) {
			d_projWindow.resize(length.size());
			projWindowHost.resize(length.size());
			for (size_t kk = 0; kk < length.size(); kk++) {
				d_projWindow[kk].resize(inputScalars.nMultiVolumes + 1);
				projWindowHost[kk].resize(inputScalars.nMultiVolumes + 1);
			}
		}

		status = createAndWriteBuffers(length, x, z_det, xy_index, z_index, L, pituus, atten, norm, extraCorr, inputScalars, w_vec, MethodList);
		if (status != SUCCESS_VALUE) {
			return status;
		}
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrintBase("Allocated a total of %u MB\n", memSize / 1048576ULL);
		return 0;
	}

	/// <summary>
	/// Inputs constant values to the kernels, i.e. values that do not change in each time step or iteration
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <returns></returns>
	inline int initializeKernel(scalarStruct & inputScalars, Weighting & w_vec) {
#if defined(METAL)
		kParams.nRowsD = inputScalars.nRowsD;
		kParams.nColsD = inputScalars.nColsD;
		kParams.dPitch = dPitch;
		kParams.ellipseCenter = make_vec3<FLOAT3_t>(inputScalars.ellipseCenterX, inputScalars.ellipseCenterY, inputScalars.ellipseCenterZ);
		kParams.ellipseRadii = make_vec3<FLOAT3_t>(inputScalars.ellipseRadiusX, inputScalars.ellipseRadiusY, inputScalars.ellipseRadiusZ);
		kParams.ellipsePower = inputScalars.ellipsePower;
		kParams.dL = inputScalars.dL;
		kParams.global_factor = inputScalars.global_factor;
		kParams.epps = inputScalars.epps;
		kParams.det_per_ring = inputScalars.det_per_ring;
		kParams.sigma_x = inputScalars.sigma_x;
		kParams.coneOfResponseStdCoeffA = inputScalars.coneOfResponseStdCoeffA;
		kParams.coneOfResponseStdCoeffB = inputScalars.coneOfResponseStdCoeffB;
		kParams.coneOfResponseStdCoeffC = inputScalars.coneOfResponseStdCoeffC;
		kParams.gFilterNu = inputScalars.gFilterNu;
		kParams.gFilterNv = inputScalars.gFilterNv;
		kParams.gFilterNd = inputScalars.gFilterNd;
		kParams.gFilterDu = inputScalars.gFilterDu;
		kParams.gFilterDv = inputScalars.gFilterDv;
		kParams.gFilterDd = inputScalars.gFilterDd;
		kParams.gFilterCustom = inputScalars.gFilterCustom;
		kParams.tube_width = inputScalars.tube_width;
		kParams.cylRadiusProj3 = inputScalars.cylRadiusProj3;
		kParams.bmin = inputScalars.bmin;
		kParams.bmax = inputScalars.bmax;
		kParams.Vmax = inputScalars.Vmax;
		kParams.rings = inputScalars.rings;
		kParams.helicalRadius = inputScalars.helicalRadius;
		return 0;
#else
		// Set the kernelFP parameters that do not change
		if (inputScalars.FPType == 4 || inputScalars.FPType == 5 || inputScalars.FPType == 7) {
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.nRowsD);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.nColsD);
			KARG(FPArgs, kernelFP, kernelIndFP, dPitch);
			if (inputScalars.useHelical) {
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.helicalRadius);
			}
		}

		if (inputScalars.BPType == 4 || inputScalars.BPType == 5 || inputScalars.BPType == 7) {
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.nRowsD);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.nColsD);
			KARG(BPArgs, kernelBP, kernelIndBP, dPitch);
			if (inputScalars.useHelical)
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.helicalRadius);
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.nRowsD);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.nColsD);
				KARG(SensArgs, kernelSensList, kernelIndSens, dPitch);
			}
		}
		if (inputScalars.FPType == 4) {
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.dL);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.global_factor);
		}
		if (inputScalars.BPType == 4 && !inputScalars.CT) {
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.dL);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.global_factor);
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.dL);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.global_factor);
			}
		}
		if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.global_factor);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.epps);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.nRowsD);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.det_per_ring);
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.sigma_x);
			if (inputScalars.SPECT) {
				KARG(FPArgs, kernelFP, kernelIndFP, d_rayShiftsDetector);
				KARG(FPArgs, kernelFP, kernelIndFP, d_rayShiftsSource);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.coneOfResponseStdCoeffA);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.coneOfResponseStdCoeffB);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.coneOfResponseStdCoeffC);
				if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
					if (inputScalars.useImages) {
						KARG(FPArgs, kernelFP, kernelIndFP, d_gFilterTexture);
					}
					else {
						KARG(FPArgs, kernelFP, kernelIndFP, d_gFilter);
					}
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterNu);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterNv);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterNd);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterDu);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterDv);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterDd);
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.gFilterCustom);
				}
				KARG(FPArgs, kernelFP, kernelIndFP, ellipseCenter);
				KARG(FPArgs, kernelFP, kernelIndFP, ellipseRadii);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.ellipsePower);
			}
			KARG(FPArgs, kernelFP, kernelIndFP, dPitch);
			if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				if (inputScalars.FPType == 2) {
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.tube_width);
				}
				else {
					KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.cylRadiusProj3);
				}
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.bmin);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.bmax);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.Vmax);
			}
		}
		if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.global_factor);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.epps);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.nRowsD);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.det_per_ring);
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.sigma_x);
			if (inputScalars.SPECT) {
				KARG(BPArgs, kernelBP, kernelIndBP, d_rayShiftsDetector);
				KARG(BPArgs, kernelBP, kernelIndBP, d_rayShiftsSource);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.coneOfResponseStdCoeffA);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.coneOfResponseStdCoeffB);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.coneOfResponseStdCoeffC);
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					if (inputScalars.useImages) {
						KARG(BPArgs, kernelBP, kernelIndBP, d_gFilterTexture);
					}
					else {
						KARG(BPArgs, kernelBP, kernelIndBP, d_gFilter);
					}
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterNu);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterNv);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterNd);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterDu);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterDv);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterDd);
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.gFilterCustom);
				}
				KARG(BPArgs, kernelBP, kernelIndBP, ellipseCenter);
				KARG(BPArgs, kernelBP, kernelIndBP, ellipseRadii);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.ellipsePower);
			}
			KARG(BPArgs, kernelBP, kernelIndBP, dPitch);
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				if (inputScalars.BPType == 2) {
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.tube_width);
				}
				else {
					KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.cylRadiusProj3);
				}
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.bmin);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.bmax);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.Vmax);
			}
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.global_factor);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.epps);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.nRowsD);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.det_per_ring);
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.sigma_x);
				if (inputScalars.SPECT) {
					KARG(SensArgs, kernelSensList, kernelIndSens, d_rayShiftsDetector);
					KARG(SensArgs, kernelSensList, kernelIndSens, d_rayShiftsSource);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.coneOfResponseStdCoeffA);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.coneOfResponseStdCoeffB);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.coneOfResponseStdCoeffC);
					if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
						if (inputScalars.useImages) {
							KARG(SensArgs, kernelSensList, kernelIndSens, d_gFilterTexture);
						}
						else {
							KARG(SensArgs, kernelSensList, kernelIndSens, d_gFilter);
						}
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterNu);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterNv);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterNd);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterDu);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterDv);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterDd);
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.gFilterCustom);
					}
					KARG(SensArgs, kernelSensList, kernelIndSens, ellipseCenter);
					KARG(SensArgs, kernelSensList, kernelIndSens, ellipseRadii);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.ellipsePower);
				}
				KARG(SensArgs, kernelSensList, kernelIndSens, dPitch);
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					if (inputScalars.BPType == 2) {
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.tube_width);
					}
					else
						KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.cylRadiusProj3);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.bmin);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.bmax);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.Vmax);
				}
			}
		}
		if (DEBUG) {
			mexPrintBase("inputScalars.nBins = %u\n", inputScalars.nBins);
			mexPrintBase("inputScalars.helicalRadius = %f\n", inputScalars.helicalRadius);
			mexEval();
		}
		if (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3) {
			if (inputScalars.TOF) {
				KARG(FPArgs, kernelFP, kernelIndFP, d_TOFCenter);
			}
			if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				KARG(FPArgs, kernelFP, kernelIndFP, d_V);
			}
			KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.nColsD);
		}
		if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
			if (inputScalars.TOF)
				KARG(BPArgs, kernelBP, kernelIndBP, d_TOFCenter);
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				KARG(BPArgs, kernelBP, kernelIndBP, d_V);
			}
			KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.nColsD);
			if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
				if (inputScalars.TOF)
					KARG(SensArgs, kernelSensList, kernelIndSens, d_TOFCenter);
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					KARG(SensArgs, kernelSensList, kernelIndSens, d_V);
				}
				KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.nColsD);
			}
		}
		if ((inputScalars.BPType == 4 || inputScalars.FPType == 4) && !inputScalars.CT && inputScalars.TOF) {
			if (inputScalars.FPType == 4) {
				KARG(FPArgs, kernelFP, kernelIndFP, d_TOFCenter);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.sigma_x);
				KARG(FPArgs, kernelFP, kernelIndFP, inputScalars.epps);
			}
			if (inputScalars.BPType == 4) {
				KARG(BPArgs, kernelBP, kernelIndBP, d_TOFCenter);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.sigma_x);
				KARG(BPArgs, kernelBP, kernelIndBP, inputScalars.epps);
				if (inputScalars.listmode > 0 && inputScalars.computeSensImag) {
					KARG(SensArgs, kernelSensList, kernelIndSens, d_TOFCenter);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.sigma_x);
					KARG(SensArgs, kernelSensList, kernelIndSens, inputScalars.epps);
				}
			}
		}
		if (DEBUG) {
#if defined(CUDA) || defined(HIP)
			mexPrintBase("kernelIndFP = %u\n", FPArgs.size());
			mexPrintBase("kernelIndBP = %u\n", BPArgs.size());
#elif defined(OPENCL)
			mexPrintBase("kernelIndFP = %u\n", kernelIndFP);
			mexPrintBase("kernelIndBP = %u\n", kernelIndBP);
#endif // END CUDA
			mexEval();
		}
		return 0;
#endif
	}

	template <typename T>
	inline int loadCoord(uint32_t currentSubset, scalarStruct & inputScalars, const int64_t length, const T * listCoord, 
		const T * listCoordAx = nullptr, const uint8_t * TOFIndices = nullptr) {
		STATUS_t status = SUCCESS_VALUE;
		if (inputScalars.indexBased) {
#if defined(CUDA) || defined(HIP)
			// CUDA/HIP must explicitly release the previous allocation; OpenCL's cl::Buffer reassignment does this itself.
			getErrorString(cuMemFree(d_trIndex[0][0]));
			getErrorString(cuMemFree(d_axIndex[0][0]));
#endif // END CUDA
			ALLOC_BUFFER(d_trIndex[0][0], CL_MEM_READ_ONLY, sizeof(uint16_t) * length * 2);
			CHECK(status, "\n", -1);
			ALLOC_BUFFER(d_axIndex[0][0], CL_MEM_READ_ONLY, sizeof(uint16_t) * length * 2);
			CHECK(status, "\n", -1);
			WRITE_BUFFER(d_trIndex[0][0], sizeof(uint16_t) * length * 2, listCoord);
			CHECK(status, "\n", -1);
			WRITE_BUFFER(d_axIndex[0][0], sizeof(uint16_t) * length * 2, listCoordAx);
			CHECK(status, "\n", -1);
		}
		else {
#if defined(CUDA) || defined(HIP)
			getErrorString(cuMemFree(d_x[0][0]));
#endif // END CUDA
			ALLOC_BUFFER(d_x[0][0], CL_MEM_READ_ONLY, sizeof(float) * length * 6);
			CHECK(status, "\n", -1);
			WRITE_BUFFER(d_x[0][0], sizeof(float) * length * 6, listCoord);
			CHECK(status, "\n", -1);
		}
		if (inputScalars.TOF) {
#if defined(CUDA) || defined(HIP)
			getErrorString(cuMemFree(d_TOFIndex[0][0]));
#endif // END CUDA
			ALLOC_BUFFER(d_TOFIndex[0][0], CL_MEM_READ_ONLY, sizeof(uint8_t) * length);
			CHECK(status, "\n", -1);
			WRITE_BUFFER(d_TOFIndex[0][0], sizeof(uint8_t) * length, TOFIndices);
			CHECK(status, "\n", -1);
		}
		return 0;
#if defined(OPENCL)
	}

	// Global size of the image-domain kernels launched with localPrior: the image size rounded up to a multiple of the
	// local size (the kernels have bounds checks against N)
	cl::NDRange imageGlobalPrior(const scalarStruct & inputScalars, const int ii) const {
		auto roundUp = [](const size_t n, const size_t l) { return l > 0 ? ((n + l - 1) / l) * l : n; };
		return cl::NDRange(roundUp(static_cast<size_t>(inputScalars.Nx[ii]), static_cast<size_t>(localPrior[0])),
			roundUp(static_cast<size_t>(inputScalars.Ny[ii]), static_cast<size_t>(localPrior[1])),
			roundUp(static_cast<size_t>(inputScalars.Nz[ii]), static_cast<size_t>(localPrior[2])));
	}

	int computeConvolutionF(const scalarStruct & inputScalars, const int ii = 0) {
		STATUS_t status = SUCCESS_VALUE;
		cl::NDRange	globalC = imageGlobalPrior(inputScalars, ii);

		FINISH_QUEUE(status, "\n", -1);
		UINT32_t kernelInd = 0U;
		KARG(kArgs, kernelPSFf, kernelInd, d_imFinal[ii]);
		KARG(kArgs, kernelPSFf, kernelInd, d_imTemp[ii]);
		KARG(kArgs, kernelPSFf, kernelInd, d_g);
		KARG(kArgs, kernelPSFf, kernelInd, inputScalars.g_dim_x);
		KARG(kArgs, kernelPSFf, kernelInd, inputScalars.g_dim_y);
		KARG(kArgs, kernelPSFf, kernelInd, inputScalars.g_dim_z);
		KARG(kArgs, kernelPSFf, kernelInd, d_N[ii]);
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelPSFf, cl::NDRange(), globalC, localPrior, NULL);
		OCL_CHECK(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Convolution kernel launched successfully\n");
		}
		FINISH_QUEUE(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Convolution computed");

		return status;
	}

	template <typename T>
	int computeConvolution(const scalarStruct & inputScalars, cl::Buffer & input, const int ii = 0, const T & cType = 0) {
		STATUS_t status = SUCCESS_VALUE;
		cl::NDRange	globalC = imageGlobalPrior(inputScalars, ii);

		cl::Buffer d_BPApu = cl::Buffer(CLContext, CL_MEM_READ_WRITE, sizeof(T) * inputScalars.im_dim[ii], NULL, &status);
		FINISH_QUEUE(status, "\n", -1);
		UINT32_t kernelInd = 0U;
		KARG(kArgs, kernelPSF, kernelInd, input);
		KARG(kArgs, kernelPSF, kernelInd, d_BPApu);
		KARG(kArgs, kernelPSF, kernelInd, d_g);
		KARG(kArgs, kernelPSF, kernelInd, inputScalars.g_dim_x);
		KARG(kArgs, kernelPSF, kernelInd, inputScalars.g_dim_y);
		KARG(kArgs, kernelPSF, kernelInd, inputScalars.g_dim_z);
		KARG(kArgs, kernelPSF, kernelInd, d_N[ii]);
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelPSF, cl::NDRange(), globalC, localPrior, NULL);
		OCL_CHECK(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Convolution kernel launched successfully\n");
		}
		FINISH_QUEUE(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3)
			mexPrint("Convolution computed");
		status = CLCommandQueue[0].enqueueCopyBuffer(d_BPApu, input, 0, 0, sizeof(T) * inputScalars.im_dim[ii]);
		OCL_CHECK(status, "\n", -1);
		FINISH_QUEUE(status, "\n", -1);

		return status;
	}

	int computeForward(const scalarStruct & inputScalars, const std::vector<int64_t>&length, const uint32_t osa_iter, const uint32_t timestep = 0) {
		STATUS_t status = SUCCESS_VALUE;
		cl::NDRange localF = { 64, 1, 1 };
		int indD = osa_iter + timestep * inputScalars.subsets;
		if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0)
			global = { inputScalars.nRowsD * inputScalars.nColsD * static_cast<size_t>(length[indD]) * inputScalars.nBins, 1, 1 };
		else
			if (inputScalars.listmode == 0)
				global = { static_cast<cl::size_type>(length[indD]) * inputScalars.nBins, 1, 1 };
			else
				global = { static_cast<cl::size_type>(length[indD]), 1, 1 };

		// The unrounded element count, the kernel skips the padding work-items
		const int64_t nMeas = static_cast<int64_t>(global[0]);
		size_t erotusF = global[0] % localF[0];
		if (erotusF > 0)
			erotusF = localF[0] - erotusF;
		global = { static_cast<cl::size_type>(global[0] + erotusF), 1, 1 };
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", global[0]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("erotus[0] = %u\n", erotus[0]);
			mexPrintBase("erotus[1] = %u\n", erotus[1]);
			mexPrintBase("global.dimensions() = %u\n", global.dimensions());
			mexPrintBase("length[indD] = %u\n", length[indD]);
			mexPrintBase("listmode = %u\n", inputScalars.listmode);
			mexEval();
		}
		UINT32_t kernelInd = 0U;
		KARG(kArgs, kernelForward, kernelInd, d_output);
		KARG(kArgs, kernelForward, kernelInd, d_meas[osa_iter]);
		KARG(kArgs, kernelForward, kernelInd, nMeas);
		if (inputScalars.CT)
			KARG(kArgs, kernelForward, kernelInd, d_outputCT);
		if (inputScalars.randoms_correction)
			KARG(kArgs, kernelForward, kernelInd, d_rand[osa_iter]);
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelForward, cl::NDRange(), global, localF, NULL);
		OCL_CHECK(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Forward step kernel launched successfully\n");
		}
		FINISH_QUEUE(status, "\n", -1);
		if (inputScalars.verbose >= 3)
			mexPrint("Forward step computed");

		return status;
	}

	int computeEstimate(const scalarStruct & inputScalars, const int ii = 0, const int uu = 0, const int timestep = 0) {
		STATUS_t status = SUCCESS_VALUE;
		global = imageGlobalPrior(inputScalars, ii);

		UINT32_t kernelInd = 0U;
		KARG(kArgs, kernelEstimate, kernelInd, d_Summ[uu]);
		KARG(kArgs, kernelEstimate, kernelInd, vec_opencl.d_rhs_os[ii]);
		KARG(kArgs, kernelEstimate, kernelInd, d_imFinal[ii]);
		KARG(kArgs, kernelEstimate, kernelInd, inputScalars.epps);
		KARG(kArgs, kernelEstimate, kernelInd, d_N[ii]);
		KARG(kArgs, kernelEstimate, kernelInd, no_norm);
		if (inputScalars.CT)
			KARG(kArgs, kernelEstimate, kernelInd, inputScalars.flat);
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelEstimate, cl::NDRange(), global, localPrior, NULL);
		OCL_CHECK(status, "\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Estimate step kernel launched successfully\n");
		}
		FINISH_QUEUE(status, "\n", -1);
		if (inputScalars.verbose >= 3)
			mexPrint("Estimate step computed");

		return status;
#endif // END CUDA
	}

	/// <summary>
	/// Compute the forward projection for the selected projector type
	/// </summary>
	/// <param name="vec image estimates and backprojection"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="outputFP the output forward projection array"></param>
	/// <param name="osa_iter current subset (sub-iteration)"></param>
	/// <param name="length the number of measurements/projection/sinograms per subset"></param>
	/// <param name="m_size for projector types 1-3, the total number of LORs"></param>
	/// <returns></returns>
#if defined(CUDA) || defined(HIP)
	inline int forwardProjection(scalarStruct & inputScalars, Weighting & w_vec, uint32_t osa_iter, uint32_t timestep, 
		const std::vector<int64_t>&length1, uint64_t m_size, int ii = 0, const int uu = 0) {
#elif defined(METAL) || defined(OPENCL)
	inline int forwardProjection(const scalarStruct & inputScalars, Weighting & w_vec, const uint32_t osa_iter, const uint32_t timestep, 
		const std::vector<int64_t>&length, uint64_t m_size, const int32_t ii = 0, const int uu = 0) {
#endif // END CUDA
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrintVar("Starting forward projection for projector type = ", inputScalars.FPType);
		STATUS_t status = SUCCESS_VALUE;
		// CUDA/HIP kernel argument vectors retain pointers until launch.
		ImageAttenuationGrid attenuationGridArg{};
#if defined(CUDA) || defined(HIP)
		std::vector<int64_t> length = length1;
		std::vector<void*> kTemp = FPArgs;
#elif defined(OPENCL)
		kernelIndFPSubIter = kernelIndFP;
#elif defined(METAL)
		if (!queueFP || !kernelFP) {
			mexPrint("Unable to create Metal forward-projection encoder");
			return -1;
		}
		NS::SharedPtr<MTL::CommandBuffer> commandBuffer = NS::RetainPtr(queueFP->commandBuffer());
		NS::SharedPtr<MTL::ComputeCommandEncoder> encoder = NS::RetainPtr(commandBuffer->computeCommandEncoder());
		if (!commandBuffer || !encoder) {
			mexPrint("Unable to create Metal forward-projection encoder");
			return -1;
		}
		encoder->setComputePipelineState(kernelFP.get());
#endif // END CUDA
		// Per-launch copy of the work-group range: the 1D branch below has to flatten it, and local is a
		// member shared with the backprojection and with the other, multidimensional launches here.
		const uint32_t indD = osa_iter + timestep * inputScalars.subsets;
		WORKRANGE_t localFP = local;
		if (inputScalars.FPType == 5) {
			SET_LAUNCH_RANGE3(global, inputScalars.nRowsD + erotus[0], (inputScalars.nColsD + forwardProjectionColumns(inputScalars) - 1) / forwardProjectionColumns(inputScalars) + erotus[1],
				length[indD], localFP);
		}
		else if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0) {
			SET_LAUNCH_RANGE3(global, inputScalars.nRowsD + erotus[0], inputScalars.nColsD + erotus[1],
				length[indD], localFP);
		}
		else {
			erotus[0] = length[indD] % local_size[0];
			if (erotus[0] > 0)
				erotus[0] = (local_size[0] - erotus[0]);
			SET_RANGE2(localFP, local_size[0], 1);
			SET_LAUNCH_RANGE3(global, length[indD] + erotus[0], 1, 1, localFP);
		}
#if defined(METAL)
		kParams.d_N = { static_cast<unsigned int>(VEC_X(d_N[ii])), static_cast<unsigned int>(VEC_Y(d_N[ii])), static_cast<unsigned int>(VEC_Z(d_N[ii])) };
		kParams.d = d[ii];
		kParams.b = b[ii];
		kParams.d_bmax = bmax[ii];
		kParams.d_Scale4 = inputScalars.d_Scale4[ii];
		kParams.d_Scale5 = inputScalars.d_Scale[ii];
		kParams.dSize5 = inputScalars.dSize[ii];
		kParams.rings = inputScalars.rings;
		kParams.det_per_ring = inputScalars.det_per_ring;
		kParams.nProjections = length[indD];
		kParams.no_norm = no_norm;
		kParams.m_size = m_size;
		kParams.currentSubset = osa_iter;
		kParams.aa = ii;
		if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && inputScalars.multiResolution &&
			inputScalars.SPECT && inputScalars.nMultiVolumes > 0) {
			const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, ii > 0);
			kParams.atnNx = grid.Nx; kParams.atnNy = grid.Ny; kParams.atnNz = grid.Nz;
			kParams.atnDx = grid.dx; kParams.atnDy = grid.dy; kParams.atnDz = grid.dz;
			kParams.atnBx = grid.bx; kParams.atnBy = grid.by; kParams.atnBz = grid.bz;
		}
		if (inputScalars.FPType == 2)
			kParams.orthWidth = inputScalars.tube_width;
		if (inputScalars.FPType == 3)
			kParams.orthWidth = inputScalars.cylRadiusProj3;
		SET_KERNEL_ARG_BYTES(encoder, kParams, sizeof(kParams), 0);
#endif // END METAL
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", global[0]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("localFP[0] = %u\n", localFP[0]);
			mexPrintBase("localFP[1] = %u\n", localFP[1]);
			mexPrintBase("localFP[2] = %u\n", localFP[2]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("erotus[0] = %u\n", erotus[0]);
			mexPrintBase("erotus[1] = %u\n", erotus[1]);
			mexPrintBase("d_N[ii].s0 = %u\n", VEC_X(d_N[ii]));
			mexPrintBase("d_N[ii].s1 = %u\n", VEC_Y(d_N[ii]));
			mexPrintBase("d_N[ii].s2 = %u\n", VEC_Z(d_N[ii]));
			mexPrintBase("d[ii].s0 = %f\n", VEC_X(d[ii]));
			mexPrintBase("d[ii].s1 = %f\n", VEC_Y(d[ii]));
			mexPrintBase("d[ii].s2 = %f\n", VEC_Z(d[ii]));
			mexPrintBase("b[ii].s0 = %f\n", VEC_X(b[ii]));
			mexPrintBase("b[ii].s1 = %f\n", VEC_Y(b[ii]));
			mexPrintBase("b[ii].s2 = %f\n", VEC_Z(b[ii]));
			mexPrintBase("bmax[ii].s0 = %f\n", VEC_X(bmax[ii]));
			mexPrintBase("bmax[ii].s1 = %f\n", VEC_Y(bmax[ii]));
			mexPrintBase("bmax[ii].s2 = %f\n", VEC_Z(bmax[ii]));
#if defined(OPENCL)
			mexPrintBase("global.dimensions() = %u\n", global.dimensions());
			mexPrintBase("localFP.dimensions() = %u\n", localFP.dimensions());
#endif // END CUDA
			mexPrintBase("kernelIndFPSubIter = %u\n", kernelIndFPSubIter);
			mexPrintBase("kernelIndFP = %u\n", kernelIndFP);
			mexPrintBase("size_x = %u\n", inputScalars.nRowsD);
			mexPrintBase("size_y = %u\n", inputScalars.nColsD);
			mexPrintBase("m_size = %u\n", m_size);
			mexPrintBase("FPType = %u\n", inputScalars.FPType);
			if (inputScalars.FPType == 4) {
				mexPrintBase("dL = %f\n", inputScalars.dL);
				mexPrintBase("d_Scale4[ii].s[0] = %f\n", VEC_X(inputScalars.d_Scale4[ii]));
				mexPrintBase("d_Scale4[ii].s[1] = %f\n", VEC_Y(inputScalars.d_Scale4[ii]));
				mexPrintBase("d_Scale4[ii].s[2] = %f\n", VEC_Z(inputScalars.d_Scale4[ii]));
			}
			mexPrintBase("length[osa_iter] = %u\n", length[osa_iter + timestep * inputScalars.subsets]);
			mexPrintBase("listmode = %u\n", inputScalars.listmode);
			mexPrintBase("maskBP = %u\n", inputScalars.maskBP);
			mexPrintBase("maskFP = %u\n", inputScalars.maskFP);
			mexPrintBase("no_norm = %u\n", no_norm);
			mexPrintBase("ii = %u\n", ii);
			mexPrintBase("NVOXELS = %u\n", NVOXELS);
			mexPrintBase("NVOXELS5 = %u\n", static_cast<uint32_t>(backprojectionVoxelsType5(inputScalars)));
			mexPrintBase("osa_iter = %u\n", osa_iter);
			mexPrintBase("timestep = %u\n", timestep);
			mexPrintBase("memSize = %u\n", memSize);
			mexPrintBase("subsetType = %u\n", inputScalars.subsetType);
			mexEval();
		}
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			FINISH_QUEUE(status, "", (STATUS_t)(-1));
			INIT_TIMER(tStart, tEnd);
		}
#if (defined(CUDA) || defined(HIP) || defined(OPENCL)) && !defined(AF)
		// ArrayFire and the projector share a stream; custom reconstruction inputs need an explicit synchronization.
		FINISH_QUEUE(status, "FP kernel failed\n", (STATUS_t)(-1));
#endif
#if defined(METAL)
		kernelIndFPSubIter = 1U;
		if (inputScalars.FPType >= 1 && inputScalars.FPType <= 3) {
			if (inputScalars.SPECT) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 1);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_rayShiftsDetector);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_rayShiftsSource);
			}
			if (inputScalars.TOF) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 3);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFCenter);
			}
			if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 4);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_V);
			}
		}
		else if (inputScalars.FPType == 4 && !inputScalars.CT && inputScalars.TOF) {
			KARG_METAL_SLOT(kernelIndFPSubIter, 1);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFCenter);
		}
#endif
		if (!inputScalars.CT && (inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3 || inputScalars.FPType == 4)) {
#if defined(METAL)
			if (inputScalars.FPType == 4)
				KARG_METAL_SLOT(kernelIndFPSubIter, 2);
			else
				KARG_METAL_SLOT(kernelIndFPSubIter, 5);
#endif
			if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_atten[timestep][osa_iter]);
			}
			else if (inputScalars.attenuation_correction && inputScalars.CTAttenuation) {
				const size_t attenuationFrameStride = imageAttenuationFrameStride(inputScalars);
				const bool dynamicAttenuation = inputScalars.Nt > 1 && inputScalars.size_atten == attenuationFrameStride * static_cast<size_t>(inputScalars.Nt);
				const size_t attenuationFrame = dynamicAttenuation ? timestep : 0ULL;
				const size_t attenuationResolution = (inputScalars.multiResolution && inputScalars.SPECT && ii > 0) ? 1ULL : 0ULL;
				if (inputScalars.useBuffers) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_attenB[attenuationFrame][attenuationResolution]);
				}
				else {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_attenIm[attenuationFrame][attenuationResolution]);
				}
			}
		}
		if (inputScalars.FPType == 5 || inputScalars.FPType == 4) {
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, d_N[ii]);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, b[ii]);
			if (inputScalars.FPType == 5) {
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, inputScalars.dSize[ii]);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, d[ii]);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, inputScalars.d_Scale[ii]);
			}
			else {
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, bmax[ii]);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, inputScalars.d_Scale4[ii]);
				if (inputScalars.largeDim) {
					// Only volume 0 is divided into subvolumes
					// for the multi-resolution volumes b/bmax already span the whole volume
					bzGlobalFP[0] = (ii == 0) ? inputScalars.lDimStruct.bz[0] : VEC_Z(b[ii]);
					bzGlobalFP[1] = (ii == 0) ? inputScalars.lDimStruct.bmaxZ[inputScalars.subsets - 1] : VEC_Z(bmax[ii]);
#ifdef METAL
					kParams.dSize5 = { bzGlobalFP[0], bzGlobalFP[1] };
#endif
					KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, bzGlobalFP[0]);
					KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, bzGlobalFP[1]);
				}
			}
		}
		if (inputScalars.FPType == 4) {
			KARG_METAL_SLOT(kernelIndFPSubIter, 3);
#ifdef METAL
			if (updateMetalImageTextureFromBuffer(inputScalars, ii) != 0) {
				encoder->endEncoding();
				return -1;
			}
#endif
			KARG(kTemp, kernelFP, kernelIndFPSubIter, vec_opencl.d_image_os);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, d_output);
			if (((inputScalars.listmode == 0 || inputScalars.indexBased) && !(inputScalars.CT || inputScalars.SPECT)) || 
				(!inputScalars.loadTOF && inputScalars.listmode > 0 && !inputScalars.SPECT)) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[0][0]);
			}
			else {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[timestep][osa_iter]);
			}
			if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT)) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[timestep][osa_iter]);
			}
			else if (inputScalars.listmode > 0) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[0][0]);
			}
			else {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[timestep][inputScalars.osa_iter0]);
			}
			if (inputScalars.maskFP) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 7);
				if (inputScalars.useBuffers) {
					int subset = 0;
					if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
						subset = osa_iter;
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFPB[timestep][subset]);
				}
				else
					if (inputScalars.maskFPZ > 1) {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? d_maskFP3[timestep][0] : d_maskFP3[timestep][osa_iter]);
					}
					else {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFP);
					}
			}
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, length[osa_iter + timestep * inputScalars.subsets]);
			if ((inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7) && inputScalars.subsets > 1 && !inputScalars.CT && !inputScalars.SPECT && !inputScalars.PET && inputScalars.listmode == 0) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 9);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_xyindex[sharedProjectionIndices ? osa_iter : indD]);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_zindex[sharedProjectionIndices ? osa_iter : indD]);
			}
			if (inputScalars.listmode > 0 && inputScalars.indexBased) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 9);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_trIndex[0][0]);
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_axIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_trIndex[timestep][osa_iter]);
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_axIndex[timestep][osa_iter]);
				}
			}
			if (inputScalars.listmode > 0 && inputScalars.TOF) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 11);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFIndex[timestep][osa_iter]);
				}
			}
			if (inputScalars.raw) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 12);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_L[osa_iter]);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, inputScalars.det_per_ring);
			}
			if (inputScalars.normalization_correction) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 13);
				// TODO: Listmode normalization
				//if (inputScalars.listmode > 0 && inputScalars.indexBased)
				//	status = kernelFP.setArg(kernelIndFPSubIter++, d_norm[0]);
				//else
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_norm[timestep][osa_iter]);
			}
			if (inputScalars.scatter) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 14);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_scat[timestep][osa_iter]);
			}
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, no_norm);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, m_size);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, osa_iter);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, ii);
		}
		else if (inputScalars.FPType == 5) {
			KARG_METAL_SLOT(kernelIndFPSubIter, 1);
			if (!inputScalars.loadTOF && inputScalars.listmode > 0) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[0][0]);
			}
			else
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[timestep][osa_iter]);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[timestep][osa_iter]);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, vec_opencl.d_image_os);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, vec_opencl.d_image_os_int);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, d_output);
			if (inputScalars.meanFP) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_meanFP);
			}
			if (inputScalars.maskFP) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 7);
				if (inputScalars.useBuffers) {
					int subset = 0;
					if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
						subset = osa_iter;
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFPB[timestep][subset]);
				}
				else
					if (inputScalars.maskFPZ > 1) {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? d_maskFP3[timestep][0] : d_maskFP3[timestep][osa_iter]);
					}
					else
						KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFP);
			}
			if (inputScalars.normalization_correction) {
				// TODO: Listmode normalization
				//if (inputScalars.listmode > 0 && inputScalars.indexBased)
				//	status = kernelFP.setArg(kernelIndFPSubIter++, d_norm[0]);
				//else
				KARG_METAL_SLOT(kernelIndFPSubIter, 8);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_norm[timestep][osa_iter]);
			}
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, length[osa_iter + timestep * inputScalars.subsets]);
		}
		else if ((inputScalars.FPType == 1 || inputScalars.FPType == 2 || inputScalars.FPType == 3)) {
			if (inputScalars.maskFP) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 6);
				if (inputScalars.useBuffers) {
					int subset = 0;
					if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
						subset = osa_iter;
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFPB[timestep][subset]);
				}
				else
					if (inputScalars.maskFPZ > 1) {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? d_maskFP3[timestep][0] : d_maskFP3[timestep][osa_iter]);
					}
					else
						KARG(kTemp, kernelFP, kernelIndFPSubIter, d_maskFP);
			}
			if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT) && inputScalars.listmode == 0) {
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, length[osa_iter + timestep * inputScalars.subsets]);
			}
			KARG_METAL_SLOT(kernelIndFPSubIter, 8);
			if (((inputScalars.listmode == 0 || inputScalars.indexBased) && !(inputScalars.CT || inputScalars.SPECT)) || (!inputScalars.loadTOF && inputScalars.listmode > 0 && !inputScalars.SPECT)) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[0][0]);
			}
			else
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_x[timestep][osa_iter]);
			if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT)) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[timestep][osa_iter]);
			}
			else if (inputScalars.listmode > 0) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[0][0]);
			}
			else
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_z[timestep][inputScalars.osa_iter0]);
			if (inputScalars.normalization_correction) {
				// TODO: Listmode normalization
				//if (inputScalars.listmode > 0 && inputScalars.indexBased)
				//	status = kernelFP.setArg(kernelIndFPSubIter++, d_norm[0]);
				//else
				KARG_METAL_SLOT(kernelIndFPSubIter, 10);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_norm[timestep][osa_iter]);
			}
			if (inputScalars.scatter) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 11);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_scat[timestep][osa_iter]);
			}
			KARG_METAL_SLOT(kernelIndFPSubIter, 12);
			KARG(kTemp, kernelFP, kernelIndFPSubIter, d_Summ[uu]);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, d_N[ii]);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, d[ii]);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, b[ii]);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, bmax[ii]);
			if ((inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7) && inputScalars.subsets > 1 && !inputScalars.CT && !inputScalars.SPECT && !inputScalars.PET && inputScalars.listmode == 0) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 13);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_xyindex[sharedProjectionIndices ? osa_iter : indD]);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_zindex[sharedProjectionIndices ? osa_iter : indD]);
			}
			if (inputScalars.listmode > 0 && inputScalars.indexBased) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 15);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_trIndex[0][0]);
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_axIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_trIndex[timestep][osa_iter]);
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_axIndex[timestep][osa_iter]);
				}
			}
			if (inputScalars.listmode > 0 && inputScalars.TOF) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 17);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelFP, kernelIndFPSubIter, d_TOFIndex[timestep][osa_iter]);
				}
			}
			if (inputScalars.raw) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 18);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_L[osa_iter]);
			}
			KARG_METAL_SLOT(kernelIndFPSubIter, 19);
			if (inputScalars.useBuffers) {
				KARG(kTemp, kernelFP, kernelIndFPSubIter, vec_opencl.d_im);
			}
				else {
#if defined(METAL)
					// The ArrayFire image estimate changes after every subset and
					// d_im also changes between multiresolution volumes. Refresh
					// the Metal texture for every forward projection.
					if (updateMetalImageTextureFromBuffer(inputScalars, ii) != 0) {
						encoder->endEncoding();
						return -1;
					}
#endif
					KARG(kTemp, kernelFP, kernelIndFPSubIter, vec_opencl.d_image_os);
				}
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_output);
			if (inputScalars.SPECT) {
				KARG_METAL_SLOT(kernelIndFPSubIter, 21);
				KARG(kTemp, kernelFP, kernelIndFPSubIter, d_detectorVector[timestep][osa_iter]);
				if (inputScalars.FPType == 2 || inputScalars.FPType == 3) {
					KARG_METAL_SLOT(kernelIndFPSubIter, 22);
#if defined(METAL)
					if (inputScalars.useImages) {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, d_gFilterTexture);
					}
					else {
						KARG(kTemp, kernelFP, kernelIndFPSubIter, d_gFilter);
					}
#endif
				}
			}
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, no_norm);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, m_size);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, osa_iter);
			KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, ii);
			if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && inputScalars.multiResolution &&
				inputScalars.SPECT && inputScalars.nMultiVolumes > 0) {
				attenuationGridArg = imageAttenuationGrid(inputScalars, ii > 0);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.Nx);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.Ny);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.Nz);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.dx);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.dy);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.dz);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.bx);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.by);
				KARG_SCALAR(kTemp, kernelFP, kernelIndFPSubIter, attenuationGridArg.bz);
			}
		}
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelFP, global[0], global[1], global[2], localFP[0], localFP[1], localFP[2], 0, CLCommandQueue[0], kTemp.data(), NULL);
		CUDA_CHECK(status, "Failed to launch forward projection kernel\n", -1);
#elif defined(METAL)
		{
			const MTL::Size threadsPerThreadgroup = MTL::Size::Make(localFP[0], localFP[1], localFP[2]);
			const MTL::Size threadgroupsPerGrid = MTL::Size::Make(global[0] / localFP[0], global[1] / localFP[1], global[2] / localFP[2]);
			encoder->dispatchThreadgroups(threadgroupsPerGrid, threadsPerThreadgroup);
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#ifndef AF
			commandBuffer->waitUntilCompleted();
#endif
		}
#elif defined(OPENCL)
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelFP, cl::NDRange(), global, localFP, NULL);
		OCL_CHECK(status, "\n", -1);
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Forward projection kernel launched successfully\n");
		}
#if (defined(CUDA) || defined(HIP) || defined(OPENCL)) && !defined(AF)
		FINISH_QUEUE(status, "FP kernel failed to complete\n", (STATUS_t)(-1));
#endif
		if (DEBUG || inputScalars.verbose >= 3) {
#if defined(OPENCL)
			CLCommandQueue[0].finish();
			STOP_TIMER(tEnd);
#elif defined(METAL) || defined(CUDA) || defined(HIP)
			STOP_TIMER(tEnd);
#endif
			PRINT_TIMER(tStart, tEnd, "Forward projection completed in %f seconds\n");
#if defined(CUDA) || defined(HIP)
			cuEventDestroy(tStart);
			cuEventDestroy(tEnd);
#endif
		}
		return 0;
	}

	/// <summary>
	/// Compute the backprojection for the selected projector type
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="osa_iter current subset (sub-iteration)"></param>
	/// <param name="length the number of measurements/projection/sinograms per subset"></param>
	/// <param name="m_size for projector types 1-3, the total number of LORs"></param>
	/// <param name="compSens if true, computes the sensitivity image as well"></param>
	/// <returns></returns>
#if defined(CUDA) || defined(HIP)
	inline int backwardProjection(scalarStruct & inputScalars, Weighting & w_vec, uint32_t osa_iter, uint32_t timestep,
		std::vector<int64_t>&length, uint64_t m_size, const RecMethods & MethodList = RecMethods(), const bool compSens = false, int ii = 0, const int uu = 0,
		const int queueIdx = 0, const bool newInput = true) {
#elif defined(METAL) || defined(OPENCL)
	inline int backwardProjection(const scalarStruct & inputScalars, Weighting & w_vec, const uint32_t osa_iter, const uint32_t timestep,
		const std::vector<int64_t>&length, const uint64_t m_size, const RecMethods & MethodList = RecMethods(), const bool compSens = false, const int32_t ii = 0, const int uu = 0,
		int ee = -1, const int queueIdx = 0, const bool newInput = true) {
#endif // END CUDA
		if (inputScalars.verbose >= 3 || DEBUG)
		    mexPrintVar("Starting backprojection for projector type = ", inputScalars.BPType);
		STATUS_t status = SUCCESS_VALUE;
		// CUDA/HIP kernel argument vectors retain pointers until launch.
		ImageAttenuationGrid attenuationGridArg{};
		size_t spectSizeOfXArg = 0;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kTemp = BPArgs;
		const int ee = uu; // CUDA/HIP have no separate sensitivity-image index
#else
#if defined(OPENCL)
		kernelIndBPSubIter = kernelIndBP;
#endif
        if (ee < 0)
			ee = uu;
#endif // END CUDA
		if (inputScalars.listmode > 0 && compSens) {
			kernelApu = kernelBP;
			kernelBP = kernelSensList;
#if defined(CUDA) || defined(HIP)
			kTemp = SensArgs;
#elif defined(OPENCL)
			kernelIndBPSubIter = kernelIndSens;
#endif // END CUDA
		}
		int indD = osa_iter + timestep * inputScalars.subsets;
#if defined(METAL)
		const bool useMetalSideQueue = queueIdx > 0 && static_cast<size_t>(queueIdx) <= sideQueues.size();
		MTL::CommandQueue* activeQueue = useMetalSideQueue ? sideQueues[queueIdx - 1].get() : queueBP.get();
		if (!activeQueue || !kernelBP) {
			mexPrint("Unable to create Metal backprojection encoder");
			return -1;
		}
		NS::SharedPtr<MTL::CommandBuffer> commandBuffer = NS::RetainPtr(activeQueue->commandBuffer());
		NS::SharedPtr<MTL::ComputeCommandEncoder> encoder = NS::RetainPtr(commandBuffer->computeCommandEncoder());
		if (!commandBuffer || !encoder) {
			mexPrint("Unable to create Metal backprojection encoder");
			return -1;
		}
		encoder->setComputePipelineState(kernelBP.get());
#endif // END METAL
		WORKRANGE_t localBP = local;
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}

#if defined(METAL)
		kernelIndBPSubIter = 1U;
		if (inputScalars.BPType >= 1 && inputScalars.BPType <= 3) {
			if (inputScalars.SPECT) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 1);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_rayShiftsDetector);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_rayShiftsSource);
			}
			if (inputScalars.TOF) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 3);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFCenter);
			}
			if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 4);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_V);
			}
		}
		else if (inputScalars.BPType == 4 && !inputScalars.CT && inputScalars.TOF) {
			KARG_METAL_SLOT(kernelIndBPSubIter, 1);
			KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFCenter);
		}
		kParams.d_N = { static_cast<unsigned int>(VEC_X(d_N[ii])), static_cast<unsigned int>(VEC_Y(d_N[ii])), static_cast<unsigned int>(VEC_Z(d_N[ii])) };
		kParams.d = d[ii];
		kParams.b = b[ii];
		kParams.d_bmax = bmax[ii];
		kParams.d_Scale4 = inputScalars.d_Scale4[ii];
		kParams.d_Scale5 = inputScalars.d_Scale[ii];
		kParams.dSize5 = inputScalars.dSizeBP;
		kParams.kerroin4 = (inputScalars.BPType == 4 && w_vec.kerroin4) ? w_vec.kerroin4[ii] : 0.f;
		kParams.DSC = inputScalars.DSC;
		kParams.nProjections = compSens && inputScalars.SPECT
			? static_cast<int64_t>(inputScalars.size_of_x / 6)
			: length[indD];
		kParams.no_norm = no_norm;
		kParams.m_size = m_size;
		kParams.currentSubset = osa_iter;
		kParams.aa = ii;
		if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && inputScalars.multiResolution &&
			inputScalars.SPECT && inputScalars.nMultiVolumes > 0) {
			const ImageAttenuationGrid grid = imageAttenuationGrid(inputScalars, ii > 0);
			kParams.atnNx = grid.Nx; kParams.atnNy = grid.Ny; kParams.atnNz = grid.Nz;
			kParams.atnDx = grid.dx; kParams.atnDy = grid.dy; kParams.atnDz = grid.dz;
			kParams.atnBx = grid.bx; kParams.atnBy = grid.by; kParams.atnBz = grid.bz;
		}
		if (MethodList.FDK && inputScalars.CT && inputScalars.BPType == 4) {
			int64_t angleOffset = 0;
			for (uint32_t subset = 0; subset < osa_iter; subset++)
				angleOffset += length[subset + timestep * inputScalars.subsets];
			kParams.dSize5 = { static_cast<float>(angleOffset), static_cast<float>(inputScalars.nProjections) };
		}
		if (inputScalars.BPType == 2)
			kParams.orthWidth = inputScalars.tube_width;
		if (inputScalars.BPType == 3)
			kParams.orthWidth = inputScalars.cylRadiusProj3;
		if (fastPDHGBuilt && inputScalars.CT && (inputScalars.BPType == 4 || inputScalars.BPType == 5)) {
			kParams.theta_PDHG = fastTheta;
			kParams.tau_PDHG = fastTau;
			kParams.epps_PDHG = fastEpps;
			kParams.enforcePositivity_PDHG = fastPositivity;
			kParams.fastStep_PDHG = fastStep;
			kParams.fastImOffset_PDHG = fastImOffset;
			kParams.fastPriorZOffset_PDHG = fastPriorZOffset;
			kParams.fastLambda_PDHG = fastLambda;
			kParams.fastAlpha_PDHG = fastAlpha;
			kParams.fastBeta_PDHG = fastBeta;
			for (int nn = 0; nn < 6; nn++)
				kParams.fastNLMParams_PDHG[nn] = fastNLM[nn];
			kParams.fastRDPgamma_PDHG = w_vec.RDP_gamma;
			kParams.fastGGMRFp_PDHG = w_vec.GGMRF_p;
			kParams.fastGGMRFq_PDHG = w_vec.GGMRF_q;
			kParams.fastGGMRFc_PDHG = w_vec.GGMRF_c;
			kParams.fastGGMRFpqc_PDHG = w_vec.GGMRF_pqc;
			kParams.fastHYPERsigma_PDHG = w_vec.data.SATVPhi;
			kParams.fastTVsigma_PDHG = w_vec.data.SATVPhi;
			kParams.fastTVsmooth_PDHG = w_vec.data.TVsmoothing;
			UINT32_t fastArgumentIndex = 11;
			if (fastRegReuseUsed) {
				kParams.fastRegReuse_PDHG = fastRegReuse;
				KARG_METAL_SLOT(fastArgumentIndex, 28);
				if (fastStep && ii == 0)
					KARG(kTemp, kernelBP, fastArgumentIndex, d_priorGradStore);
				else
					KARG(kTemp, kernelBP, fastArgumentIndex, d_output);
			}
			if (fastAlg == 0) {
				KARG_METAL_SLOT(fastArgumentIndex, 11);
				KARG(kTemp, kernelBP, fastArgumentIndex, d_U);
			}
			if (!MethodList.BSREM && (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1])) {
				fastArgumentIndex = 13;
				KARG(kTemp, kernelBP, fastArgumentIndex, d_precond);
			}
			if (fastNLMUsed && !MethodList.BSREM) {
				fastArgumentIndex = 11;
				KARG_METAL_SLOT(fastArgumentIndex, 11);
				if (inputScalars.FPType == 5 || inputScalars.largeDim)
					KARG(kTemp, kernelBP, fastArgumentIndex, d_inputI);
				else
					KARG(kTemp, kernelBP, fastArgumentIndex, vec_opencl.d_image_os);
				fastArgumentIndex = 17;
				if (MethodList.NLM) {
					KARG_METAL_SLOT(fastArgumentIndex, 17);
					KARG(kTemp, kernelBP, fastArgumentIndex, d_gaussianNLM);
					if (w_vec.NLM_anatomical) {
						fastArgumentIndex = 12;
						KARG_METAL_SLOT(fastArgumentIndex, 12);
						KARG(kTemp, kernelBP, fastArgumentIndex, d_urefIm);
					}
				}
				else if (MethodList.RDP) {
					if (w_vec.RDPLargeNeighbor) {
						KARG_METAL_SLOT(fastArgumentIndex, 17);
						KARG(kTemp, kernelBP, fastArgumentIndex, d_weights);
					}
					if (w_vec.RDPLargeNeighbor && w_vec.RDP_anatomical) {
						fastArgumentIndex = 12;
						KARG_METAL_SLOT(fastArgumentIndex, 12);
						KARG(kTemp, kernelBP, fastArgumentIndex, d_RDPrefI);
					}
				}
				else if (MethodList.GGMRF) {
					KARG_METAL_SLOT(fastArgumentIndex, 17);
					KARG(kTemp, kernelBP, fastArgumentIndex, d_weights);
				}
				else if (MethodList.hyperbolic) {
					KARG_METAL_SLOT(fastArgumentIndex, 17);
					KARG(kTemp, kernelBP, fastArgumentIndex, d_weights);
				}
			}
		}
		SET_KERNEL_ARG_BYTES(encoder, kParams, sizeof(kParams), 0);
#endif
		if (!inputScalars.CT && (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3 || inputScalars.BPType == 4)) {
#if defined(METAL)
			if (inputScalars.BPType == 4)
				KARG_METAL_SLOT(kernelIndBPSubIter, 2);
			else
				KARG_METAL_SLOT(kernelIndBPSubIter, 5);
#endif
			if (inputScalars.attenuation_correction && !inputScalars.CTAttenuation) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_atten[timestep][osa_iter]);
			}
			else if (inputScalars.attenuation_correction && inputScalars.CTAttenuation) {
				if (inputScalars.multiResolution && inputScalars.SPECT && inputScalars.nMultiVolumes > 0) {
					const size_t attenuationFrameStride = imageAttenuationFrameStride(inputScalars);
					const bool dynamicAttenuation = inputScalars.Nt > 1 &&
						inputScalars.size_atten == attenuationFrameStride * static_cast<size_t>(inputScalars.Nt);
					const size_t attenuationFrame = dynamicAttenuation ? timestep : 0ULL;
					const size_t attenuationResolution = ii > 0 ? 1ULL : 0ULL;
					if (inputScalars.useBuffers) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_attenB[attenuationFrame][attenuationResolution]);
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_attenIm[attenuationFrame][attenuationResolution]);
					}
				}
				else {
					const size_t attenuationFrameStride = imageAttenuationFrameStride(inputScalars);
					const bool dynamicAttenuation = inputScalars.Nt > 1 &&
						inputScalars.size_atten == attenuationFrameStride * static_cast<size_t>(inputScalars.Nt);
					const size_t attenuationFrame = dynamicAttenuation ? timestep : 0ULL;
					if (inputScalars.useBuffers) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_attenB[attenuationFrame][0]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_attenIm[attenuationFrame][0]);
				}
			}
		}
		if (inputScalars.BPType == 1 || inputScalars.BPType == 2 || inputScalars.BPType == 3) {
			if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0) {
				SET_LAUNCH_RANGE3(global, inputScalars.nRowsD + erotus[0], inputScalars.nColsD + erotus[1], length[indD], local);
			}
			else if (inputScalars.listmode > 0 && compSens) {
				if (inputScalars.SPECT) {
					SET_LAUNCH_RANGE3(global, inputScalars.nRowsD + erotusSens[0],
						inputScalars.nColsD + erotusSens[1], inputScalars.size_of_x / 6, local);
				}
				else {
					// Ring pairs for every layer combination.
					const size_t sensitivityDepth = static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.nLayers) * static_cast<size_t>(inputScalars.nLayers);
					SET_LAUNCH_RANGE3(global, static_cast<size_t>(inputScalars.det_per_ring) + erotusSens[0],
						static_cast<size_t>(inputScalars.det_per_ring) + erotusSens[1], sensitivityDepth, local);
				}
			}
			else {
				erotus[0] = length[indD] % local_size[0];
				if (erotus[0] > 0)
					erotus[0] = (local_size[0] - erotus[0]);
				SET_LAUNCH_RANGE3(global, length[indD] + erotus[0], 1, 1, local);
			}
			if (DEBUG) {
				mexPrintBase("global[0] = %u\n", global[0]);
				mexPrintBase("localBP[0] = %u\n", localBP[0]);
				mexPrintBase("localBP[1] = %u\n", localBP[1]);
				mexPrintBase("global[1] = %u\n", global[1]);
				mexPrintBase("global[2] = %u\n", global[2]);
				if (inputScalars.listmode > 0 && compSens) {
					mexPrintBase("erotusSens[0] = %u\n", erotusSens[0]);
					mexPrintBase("erotusSens[1] = %u\n", erotusSens[1]);
				}
				else {
					mexPrintBase("erotus[0] = %u\n", erotus[0]);
					mexPrintBase("erotus[1] = %u\n", erotus[1]);
				}
#if defined(CUDA) || defined(HIP)
				mexPrintBase("kernelIndBPSubIter = %u\n", BPArgs.size());
#elif defined(OPENCL)
				mexPrintBase("global.dimensions() = %u\n", global.dimensions());
				mexPrintBase("localBP.dimensions() = %u\n", localBP.dimensions());
				mexPrintBase("kernelIndBPSubIter = %u\n", kernelIndBPSubIter);
#endif // END CUDA
				mexPrintBase("m_size = %u\n", m_size);
				mexPrintBase("nRowsD = %u\n", inputScalars.nRowsD);
				mexPrintBase("nColsD = %u\n", inputScalars.nColsD);
				mexPrintBase("length[indD] = %u\n", length[indD]);
				mexPrintBase("listmode = %u\n", inputScalars.listmode);
				mexPrintBase("rings = %u\n", inputScalars.rings);
				mexPrintBase("im_dim = %u\n", inputScalars.im_dim[ii]);
				mexPrintBase("no_norm = %u\n", no_norm);
				mexPrintBase("ii = %u\n", ii);
				mexPrintBase("memSize = %u\n", memSize);
				mexPrintBase("compSens = %u\n", compSens);
				mexPrintBase("osa_iter = %u\n", osa_iter);
				mexPrintBase("timestep = %u\n", timestep);
				mexEval();
			}
			// Set kernelBP arguments
			if (inputScalars.maskFP || inputScalars.maskBP) {
				if (inputScalars.maskFP) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 6);
					if (inputScalars.useBuffers) {
						int subset = 0;
						if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
							subset = osa_iter;
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskFPB[timestep][subset]);
					}
					else
						if (inputScalars.maskFPZ > 1) {
							KARG(kTemp, kernelBP, kernelIndBPSubIter, (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? d_maskFP3[timestep][0] : d_maskFP3[timestep][osa_iter]);
						}
						else
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskFP);
				}
				if (inputScalars.maskBP) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 7);
					if (inputScalars.useBuffers) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBPB[timestep][ii]);
					}
					else {
						if (inputScalars.maskBPZ > 1) {
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP3[timestep][ii]);
						}
						else
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP[timestep][ii]);
					}
				}
			}
			if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT) && inputScalars.listmode == 0)
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, length[indD]);
			KARG_METAL_SLOT(kernelIndBPSubIter, 8);
			if (compSens) {
#if !defined(METAL)
				if (inputScalars.SPECT) {
					spectSizeOfXArg = inputScalars.size_of_x / 6;
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, spectSizeOfXArg);
				}
#endif
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xFull[0]);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zFull[0]);
#if !defined(METAL)
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.rings);
#endif
			}
			else {
				if (((inputScalars.listmode == 0 || inputScalars.indexBased) && !(inputScalars.CT || inputScalars.SPECT)) || (!inputScalars.loadTOF && inputScalars.listmode > 0 && !inputScalars.SPECT)) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[0][0]);
				}
				else
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[timestep][osa_iter]);
				if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT)) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][osa_iter]);
				}
				else if (inputScalars.listmode > 0) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[0][0]);
				}
				else
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][inputScalars.osa_iter0]);
			}
			if (compSens) {
				// List-mode sensitivity image: the normalization is either a sinogram that is read through the two lookup tables
				// or a full pair table (d_norm[idx] in the kernel, no lookup tables)
				// (multiplicative scatter/corrVector is rejected in this case)
				if (inputScalars.normalization_correction) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 10);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_normFull[0]);
					if (inputScalars.normSensLookup) {
						KARG_METAL_SLOT(kernelIndBPSubIter, 22);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_sensXY[0]);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_sensZ[0]);
					}
				}
			}
			else {
				if (inputScalars.normalization_correction) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 10);
					// TODO: Listmode normalization
					//if (inputScalars.listmode > 0 && inputScalars.indexBased)
					//	status = kernelBP.setArg(kernelIndBPSubIter++, d_norm[0]);
					//else
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_norm[timestep][osa_iter]);
				}
				if (inputScalars.scatter) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 11);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_scat[timestep][osa_iter]);
				}
			}
			KARG_METAL_SLOT(kernelIndBPSubIter, 12);
			KARG(kTemp, kernelBP, kernelIndBPSubIter, d_Summ[ee]);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, d_N[ii]);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, d[ii]);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, b[ii]);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, bmax[ii]);
			if ((inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7) && inputScalars.subsets > 1 && !inputScalars.CT && !inputScalars.SPECT && !inputScalars.PET && inputScalars.listmode == 0) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 13);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xyindex[sharedProjectionIndices ? osa_iter : indD]);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zindex[sharedProjectionIndices ? osa_iter : indD]);
			}
			if (inputScalars.listmode > 0 && inputScalars.indexBased && !compSens) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 15);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_trIndex[0][0]);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_axIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_trIndex[timestep][osa_iter]);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_axIndex[timestep][osa_iter]);
				}
			}
			if (inputScalars.listmode > 0 && inputScalars.TOF) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 17);
				if (!inputScalars.loadTOF) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFIndex[0][0]);
				}
				else {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFIndex[timestep][osa_iter]);
				}
			}
			// TODO: Raw data?
			if (inputScalars.raw) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 18);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_L[osa_iter]);
			}
			KARG_METAL_SLOT(kernelIndBPSubIter, 19);
			KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
			KARG(kTemp, kernelBP, kernelIndBPSubIter, vec_opencl.d_rhs_os[uu]);
			if (inputScalars.SPECT) {
				KARG_METAL_SLOT(kernelIndBPSubIter, 21);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_detectorVector[timestep][osa_iter]);
				if (inputScalars.BPType == 2 || inputScalars.BPType == 3) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 22);
#if defined(METAL)
					if (inputScalars.useImages) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_gFilterTexture);
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_gFilter);
					}
#endif
				}
			}
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, no_norm);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, m_size);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, osa_iter);
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, ii);
			if (inputScalars.attenuation_correction && inputScalars.CTAttenuation && inputScalars.multiResolution &&
				inputScalars.SPECT && inputScalars.nMultiVolumes > 0) {
				attenuationGridArg = imageAttenuationGrid(inputScalars, ii > 0);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.Nx);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.Ny);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.Nz);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.dx);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.dy);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.dz);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.bx);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.by);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, attenuationGridArg.bz);
			}
			}
		else {
			if (inputScalars.CT) {
				// Projector type 7 always reads the projection data from a buffer, no image/texture is needed
				if (!inputScalars.useBuffers && inputScalars.BPType != 7) {
#if defined(CUDA) || defined(HIP)
					const bool layeredInput = backprojectionImageLayered(inputScalars);
					CUDA_ARRAY3D_DESCRIPTOR_st arr3DDesc;
					std::memset(&arr3DDesc, 0, sizeof(arr3DDesc));
					arr3DDesc.Format = CUarray_format::CU_AD_FORMAT_FLOAT;
					arr3DDesc.NumChannels = 1;
					arr3DDesc.Height = inputScalars.nColsD;
					arr3DDesc.Width = inputScalars.nRowsD;
					arr3DDesc.Depth = length[indD];
					// 2D layered texture, one layer per projection
					if (layeredInput)
						arr3DDesc.Flags = CUDA_ARRAY3D_LAYERED;
					if (inputScalars.BPType == 5) {
						arr3DDesc.Height++;
						arr3DDesc.Width++;
					}
					if (DEBUG) {
						mexPrintBase("arr3DDesc.Height = %u\n", arr3DDesc.Height);
						mexPrintBase("arr3DDesc.Width = %u\n", arr3DDesc.Width);
						mexPrintBase("arr3DDesc.Depth = %u\n", arr3DDesc.Depth);
						mexEval();
					}
					if (newInput) {
						if (BPImageDims[0] != arr3DDesc.Width || BPImageDims[1] != arr3DDesc.Height || BPImageDims[2] != arr3DDesc.Depth || BPImageLayered != layeredInput) {
							if (BPImageDims[2] != 0) {
								getErrorString(cuTexObjectDestroy(d_inputImage));
								getErrorString(cuArrayDestroy(BPArray));
							}
							status = cuArray3DCreate(&BPArray, &arr3DDesc);
							CUDA_CHECK(status, "Array creation failed\n", -1);
							CUDA_TEXTURE_DESC texDesc;
							CUDA_RESOURCE_DESC resDescIm;
							CUDA_RESOURCE_VIEW_DESC viewDesc;
							std::memset(&texDesc, 0, sizeof(texDesc));
							std::memset(&resDescIm, 0, sizeof(resDescIm));
							std::memset(&viewDesc, 0, sizeof(viewDesc));
							viewDesc.height = inputScalars.nColsD;
							viewDesc.width = inputScalars.nRowsD;
							viewDesc.depth = length[indD];
							viewDesc.format = CUresourceViewFormat::CU_RES_VIEW_FORMAT_FLOAT_1X32;
							resDescIm.resType = CUresourcetype::CU_RESOURCE_TYPE_ARRAY;
							resDescIm.res.array.hArray = BPArray;
							texDesc.addressMode[0] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
							texDesc.addressMode[1] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
							texDesc.addressMode[2] = CUaddress_mode::CU_TR_ADDRESS_MODE_CLAMP;
							texDesc.flags = CU_TRSF_NORMALIZED_COORDINATES;
							texDesc.filterMode = CUfilter_mode::CU_TR_FILTER_MODE_LINEAR;
							if (inputScalars.BPType == 5) {
								viewDesc.height++;
								viewDesc.width++;
							}
							// The resource view is not used with the layered texture
							status = cuTexObjectCreate(&d_inputImage, &resDescIm, &texDesc, layeredInput ? nullptr : &viewDesc);
							CUDA_CHECK(status, "Image creation failed\n", -1);
							BPImageLayered = layeredInput;
							BPImageDims[0] = arr3DDesc.Width;
							BPImageDims[1] = arr3DDesc.Height;
							BPImageDims[2] = arr3DDesc.Depth;
						}
						CUDA_MEMCPY3D cpy3d;
						std::memset(&cpy3d, 0, sizeof(cpy3d));
						cpy3d.srcMemoryType = CUmemorytype::CU_MEMORYTYPE_DEVICE;
						cpy3d.srcDevice = reinterpret_cast<CUdeviceptr>(d_output);
						cpy3d.srcPitch = inputScalars.nRowsD * sizeof(float);
						cpy3d.srcHeight = inputScalars.nColsD;
						cpy3d.dstMemoryType = CUmemorytype::CU_MEMORYTYPE_ARRAY;
						cpy3d.dstArray = BPArray;
						cpy3d.WidthInBytes = inputScalars.nRowsD * sizeof(float);
						cpy3d.Height = inputScalars.nColsD;
						cpy3d.Depth = length[indD];
						if (inputScalars.BPType == 5) {
							cpy3d.srcPitch += sizeof(float);
							cpy3d.srcHeight++;
							cpy3d.WidthInBytes += sizeof(float);
							cpy3d.Height++;
						}
						status = cuMemcpy3DAsync(&cpy3d, CLCommandQueue[0]);
						CUDA_CHECK(status, "Array mem copy failed\n", -1);
					}
#elif defined(OPENCL)
					const bool layeredInput = backprojectionImageLayered(inputScalars);
					cl::size_type imX = inputScalars.nRowsD;
					cl::size_type imY = inputScalars.nColsD;
					cl::size_type imZ = length[indD];
					if (inputScalars.BPType == 5) {
						imX++;
						imY++;
					}
					if (DEBUG) {
						mexPrintBase("image width = %u\n", imX);
						mexPrintBase("image height = %u\n", imY);
						mexPrintBase("image depth = %u\n", imZ);
						mexEval();
					}
					cl::detail::size_t_array region = { imX, imY, imZ };
					// Make the inputs persistent such that they are only created when required
					if (newInput) {
						if (BPImageDims[0] != imX || BPImageDims[1] != imY || BPImageDims[2] != imZ || BPImageLayered != layeredInput) {
							if (layeredInput) {
								// 2D image array, one layer per projection (held as a generic image handle in d_inputImage)
								cl::Image2DArray layeredImage(CLContext, CL_MEM_READ_ONLY, format, imZ, imX, imY, 0, 0, NULL, &status);
								OCL_CHECK(status, "Image creation failed\n", -1);
								d_inputImage = cl::Image3D(layeredImage(), true);
							}
							else {
								d_inputImage = cl::Image3D(CLContext, CL_MEM_READ_ONLY, format, imX, imY, imZ, 0, 0, NULL, &status);
								OCL_CHECK(status, "Image creation failed\n", -1);
							}
							BPImageLayered = layeredInput;
							BPImageDims[0] = imX;
							BPImageDims[1] = imY;
							BPImageDims[2] = imZ;
						}
						status = CLCommandQueue[0].enqueueCopyBufferToImage(d_output, d_inputImage, 0, origin, region);
						OCL_CHECK(status, "Image copy failed\n", -1);
					}
				#elif defined(METAL)
					size_t textureHeight = inputScalars.nColsD;
					size_t textureWidth = inputScalars.nRowsD;
					const size_t textureDepth = length[indD];
					const bool layeredInput = backprojectionImageLayered(inputScalars);
					if (inputScalars.BPType == 5) {
						textureHeight++;
						textureWidth++;
					}
					if (newInput) {
						if (!d_output) {
							mexPrint("Metal backprojection input buffer is unavailable\n");
							return -1;
						}
						const auto spec = metalTextureSpec(textureWidth, textureHeight, textureDepth, true, layeredInput);
						if (!d_inputImage || BPImageDims[0] != textureWidth || BPImageDims[1] != textureHeight ||
							BPImageDims[2] != textureDepth || BPImageLayered != layeredInput) {
							d_inputImage = createMetalFloatTextureEmpty(spec);
							if (!d_inputImage) {
								mexPrint("Metal backprojection input texture creation failed\n");
								return -1;
							}
							BPImageDims[0] = textureWidth;
							BPImageDims[1] = textureHeight;
							BPImageDims[2] = textureDepth;
							BPImageLayered = layeredInput;
						}
						if (copyMetalBufferToTexture(d_output, d_inputImage, spec) != SUCCESS_VALUE)
							return -1;
					}
					else if (!d_inputImage) {
						mexPrint("Metal backprojection input texture cannot be reused before it is initialized\n");
						return -1;
					}
#endif // END CUDA
				}
#if defined(CUDA) || defined(HIP)
			if (inputScalars.BPType == 4) {
				global[0] = (inputScalars.Nx[ii] + erotusBP[0][ii]) / localBP[0];
				global[1] = (inputScalars.Ny[ii] + erotusBP[1][ii]) / localBP[1];
#elif defined(OPENCL) || defined(METAL)
				if (inputScalars.BPType == 4)
#endif // END CUDA
					if (!inputScalars.largeDim)
						if (!inputScalars.useHelical)
#if defined(CUDA) || defined(HIP)
							global[2] = (inputScalars.Nz[ii] + NVOXELS - 1) / NVOXELS;
#elif defined(OPENCL) || defined(METAL)
							SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], (inputScalars.Nz[ii] + NVOXELS - 1) / NVOXELS);
#endif // END CUDA
						else
#if defined(CUDA) || defined(HIP)
							global[2] = (inputScalars.Nz[ii] + NVOXELSHELICAL - 1) / NVOXELSHELICAL;
#elif defined(OPENCL) || defined(METAL)
							SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], (inputScalars.Nz[ii] + NVOXELSHELICAL - 1) / NVOXELSHELICAL);
#endif // END CUDA
					else
#if defined(CUDA) || defined(HIP)
						global[2] = inputScalars.Nz[ii];
			}
#elif defined(OPENCL) || defined(METAL)
						SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], inputScalars.Nz[ii]);
#endif // END CUDA
				else if (inputScalars.BPType == 5) {
					const uint64_t nVoxelsZ5 = backprojectionVoxelsType5(inputScalars);
#if defined(CUDA) || defined(HIP)
					global[0] = (inputScalars.Nx[ii] + erotusBP[0][ii]) / localBP[0];
					global[1] = (inputScalars.Ny[ii] + erotusBP[1][ii]) / localBP[1];
					global[2] = (inputScalars.Nz[ii] + nVoxelsZ5 - 1) / nVoxelsZ5;
#elif defined(METAL)
					const uint64_t axialBlocks = (inputScalars.Nz[ii] + nVoxelsZ5 - 1) / nVoxelsZ5;
					// Metal dispatches whole threadgroups. The shader discards padded axial blocks.
					const uint64_t axialThreads = ((axialBlocks + localBP[2] - 1) / localBP[2]) * localBP[2];
					SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], axialThreads);
#elif defined(OPENCL)
					SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], (inputScalars.Nz[ii] + nVoxelsZ5 - 1) / nVoxelsZ5);
#endif // END CUDA
				}
#if defined(CUDA) || defined(HIP)
			else {
				global[0] = (inputScalars.Nx[ii] + erotusBP[0][ii]) / localBP[0];
				global[1] = (inputScalars.Ny[ii] + erotusBP[1][ii]) / localBP[1];
				global[2] = inputScalars.Nz[ii];
			}
#elif defined(OPENCL) || defined(METAL)
				else
					SET_RANGE3(global, inputScalars.Nx[ii] + erotusBP[0][ii], inputScalars.Ny[ii] + erotusBP[1][ii], inputScalars.Nz[ii]);
#endif // END CUDA
				if (DEBUG) {
					mexPrintBase("global[0] = %u\n", global[0]);
					mexPrintBase("localBP[0] = %u\n", localBP[0]);
					mexPrintBase("localBP[1] = %u\n", localBP[1]);
					mexPrintBase("global[1] = %u\n", global[1]);
					mexPrintBase("global[2] = %u\n", global[2]);
					mexPrintBase("erotusBP[0] = %u\n", erotusBP[0][ii]);
					mexPrintBase("erotusBP[1] = %u\n", erotusBP[1][ii]);
#if defined(CUDA) || defined(HIP)
					mexPrintBase("kernelIndBPSubIter = %u\n", BPArgs.size());
#elif defined(OPENCL)
					mexPrintBase("kernelIndBPSubIter = %u\n", kernelIndBPSubIter);
					mexPrintBase("global.dimensions() = %u\n", global.dimensions());
					mexPrintBase("localBP.dimensions() = %u\n", localBP.dimensions());
#endif // END CUDA
					mexPrintBase("m_size = %u\n", m_size);
					mexPrintBase("nRowsD = %u\n", inputScalars.nRowsD);
					mexPrintBase("nColsD = %u\n", inputScalars.nColsD);
					mexPrintBase("length[indD] = %u\n", length[indD]);
					mexPrintBase("listmode = %u\n", inputScalars.listmode);
					mexPrintBase("im_dim = %u\n", inputScalars.im_dim[ii]);
					mexPrintBase("no_norm = %u\n", no_norm);
					mexPrintBase("memSize = %u\n", memSize);
					if (inputScalars.BPType == 4) {
						mexPrintBase("dL = %f\n", inputScalars.dL);
						mexPrintBase("kerroin4[ii] = %f\n", w_vec.kerroin4[ii]);
					}
					mexEval();
				}
				if (inputScalars.offset && inputScalars.BPType != 7) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 1);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_T[osa_iter]);
				}
				if (inputScalars.BPType == 5 || inputScalars.BPType == 4 || inputScalars.BPType == 7) {
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, d_N[ii]);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, b[ii]);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, d[ii]);
					if (inputScalars.BPType == 5) {
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.d_Scale[ii]);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.dSizeBP);
					}
					else if (inputScalars.BPType == 4) {
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.kerroin4[ii]);
					}
				}
				if (inputScalars.BPType == 4) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 2);
					if (inputScalars.useBuffers) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_inputImage);
					// Must match the condition that adds -DFDK to the kernel build options
					if (inputScalars.CT && MethodList.FDK && inputScalars.useFDKWeights) {
						fdkAngleOffset = 0LL;
						for (uint32_t subset = 0; subset < osa_iter; subset++)
							fdkAngleOffset += length[subset + timestep * inputScalars.subsets];
						fdkNProjections = static_cast<int64_t>(inputScalars.nProjections);
						KARG_METAL_SLOT(kernelIndBPSubIter, 3);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_angle);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.DSC);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fdkAngleOffset);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fdkNProjections);
					}
					KARG_METAL_SLOT(kernelIndBPSubIter, 4);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, vec_opencl.d_rhs_os[uu]);
					KARG_METAL_SLOT(kernelIndBPSubIter, 5);
					if (compSens) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xFull[0]);
					}
					else
						if (!inputScalars.loadTOF && inputScalars.listmode > 0) {
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[0][0]);
						}
						else
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[timestep][osa_iter]);
					KARG_METAL_SLOT(kernelIndBPSubIter, 6);
					if (compSens) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zFull[0]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][osa_iter]);
					// Only when the kernel was built with -DPROJWINDOW
					if (useProjWindow) {
#if defined(METAL)
						KARG_METAL_SLOT(kernelIndBPSubIter, 10);
#endif
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_projWindow[sharedProjectionGeometry ? osa_iter : indD][ii]);
					}
					KARG_METAL_SLOT(kernelIndBPSubIter, 7);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_Summ[ee]);
				}
				else {
					KARG_METAL_SLOT(kernelIndBPSubIter, 5);
					if (compSens) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xFull[0]);
					}
					else
						if (!inputScalars.loadTOF && inputScalars.listmode > 0) {
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[0][0]);
						}
							else
								KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[timestep][osa_iter]);
					KARG_METAL_SLOT(kernelIndBPSubIter, 6);
					if (compSens) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zFull[0]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][osa_iter]);
					// Only when the kernel was built with -DGEOM5
					if (inputScalars.BPType == 5 && inputScalars.CT && inputScalars.listmode == 0 && !inputScalars.useHelical)
					{
						KARG_METAL_SLOT(kernelIndBPSubIter, 26);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_geomProj5[sharedProjectionGeometry ? osa_iter : indD]);
					}
					// Only when the kernel was built with -DPROJWINDOW
					if (useProjWindow) {
						KARG_METAL_SLOT(kernelIndBPSubIter, 27);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_projWindow[sharedProjectionGeometry ? osa_iter : indD][ii]);
					}
					KARG_METAL_SLOT(kernelIndBPSubIter, 2);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_inputImage);
					KARG_METAL_SLOT(kernelIndBPSubIter, 4);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, vec_opencl.d_rhs_os[uu]);
					KARG_METAL_SLOT(kernelIndBPSubIter, 7);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_Summ[ee]);
					if (inputScalars.meanBP) {
						if (inputScalars.BPType == 5)
							KARG_METAL_SLOT(kernelIndBPSubIter, 8);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_meanBP);
					}
				}
				// The type 5 kernel has no normalization argument: the projections are normalized before the integral image is formed
				if (inputScalars.normalization_correction && inputScalars.BPType != 5) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 8);
					// TODO: Listmode normalization
					//if (inputScalars.listmode > 0 && inputScalars.indexBased)
					//	status = kernelBP.setArg(kernelIndBPSubIter++, d_norm[0]);
					//else
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_norm[timestep][osa_iter]);
				}
			}
			else {
				if ((inputScalars.CT || inputScalars.SPECT || inputScalars.PET) && inputScalars.listmode == 0) {
					SET_LAUNCH_RANGE3(global,
						inputScalars.nRowsD + erotus[0],
						inputScalars.nColsD + erotus[1],
						length[indD],
						localBP);
				}
				else if (inputScalars.listmode > 0 && compSens) {
					if (inputScalars.SPECT) {
						SET_LAUNCH_RANGE3(global, inputScalars.nRowsD + erotusSens[0],
							inputScalars.nColsD + erotusSens[1], inputScalars.size_of_x / 6, localBP);
					}
					else {
						SET_LAUNCH_RANGE3(global, static_cast<size_t>(inputScalars.det_per_ring) + erotusSens[0],
							static_cast<size_t>(inputScalars.det_per_ring) + erotusSens[1],
							static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.rings) * static_cast<size_t>(inputScalars.nLayers) * static_cast<size_t>(inputScalars.nLayers), localBP);
					}
				}
				else {
					erotus[0] = length[indD] % local_size[0];
					if (erotus[0] > 0)
						erotus[0] = (local_size[0] - erotus[0]);
					// See the matching comment in forwardProjection: this launch is measurement driven and its
					// global range is 1D, so the 2D member range (forced to {16, 16} by fastPDHG for
					// projector types 4 and 5) has to be flattened, or global[1] == 1 is indivisible by it.
					SET_RANGE2(localBP, local_size[0], 1);
					SET_LAUNCH_RANGE3(global, length[indD] + erotus[0], 1, 1, localBP);
				}
				if (DEBUG) {
					mexPrintBase("global[0] = %u\n", global[0]);
					mexPrintBase("localBP[0] = %u\n", localBP[0]);
					mexPrintBase("localBP[1] = %u\n", localBP[1]);
					mexPrintBase("global[1] = %u\n", global[1]);
					mexPrintBase("global[2] = %u\n", global[2]);
					if (compSens) {
						mexPrintBase("erotusSens[0] = %u\n", erotusSens[0]);
						mexPrintBase("erotusSens[1] = %u\n", erotusSens[1]);
					}
					else {
						mexPrintBase("erotus[0] = %u\n", erotus[0]);
						mexPrintBase("erotus[1] = %u\n", erotus[1]);
					}
#if defined(CUDA) || defined(HIP)
					mexPrintBase("kernelIndBPSubIter = %u\n", BPArgs.size());
#elif defined(OPENCL)
					mexPrintBase("global.dimensions() = %u\n", global.dimensions());
					mexPrintBase("localBP.dimensions() = %u\n", localBP.dimensions());
					mexPrintBase("kernelIndBPSubIter = %u\n", kernelIndBPSubIter);
#endif // END CUDA
					mexPrintBase("m_size = %u\n", m_size);
					mexPrintBase("nRowsD = %u\n", inputScalars.nRowsD);
					mexPrintBase("nColsD = %u\n", inputScalars.nColsD);
					mexPrintBase("length[indD] = %u\n", length[indD]);
					mexPrintBase("listmode = %u\n", inputScalars.listmode);
					mexPrintBase("im_dim = %u\n", inputScalars.im_dim[ii]);
					mexPrintBase("no_norm = %u\n", no_norm);
					mexPrintBase("osa_iter = %u\n", osa_iter);
					mexPrintBase("memSize = %u\n", memSize);
					mexEval();
				}
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, d_N[ii]);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, b[ii]);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, bmax[ii]);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.d_Scale4[ii]);
				if (inputScalars.largeDim) {
					// Non-CT BP 4 needs the same volume information as FP
					bzGlobalBP[0] = (ii == 0) ? inputScalars.lDimStruct.bz[0] : VEC_Z(b[ii]);
					bzGlobalBP[1] = (ii == 0) ? inputScalars.lDimStruct.bmaxZ[inputScalars.subsets - 1] : VEC_Z(bmax[ii]);
#ifdef METAL
					kParams.dSize5 = { bzGlobalBP[0], bzGlobalBP[1] };
#endif
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, bzGlobalBP[0]);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, bzGlobalBP[1]);
				}
				KARG_METAL_SLOT(kernelIndBPSubIter, 1);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, vec_opencl.d_rhs_os[uu]);
				KARG_METAL_SLOT(kernelIndBPSubIter, 3);
				if (compSens) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xFull[0]);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zFull[0]);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.rings);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.det_per_ring);
				}
				else {
					if (((inputScalars.listmode == 0 || inputScalars.indexBased) && !(inputScalars.CT || inputScalars.SPECT)) || (!inputScalars.loadTOF && inputScalars.listmode > 0 && !inputScalars.SPECT)) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[0][0]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_x[timestep][osa_iter]);
					if ((inputScalars.CT || inputScalars.PET || inputScalars.SPECT)) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][osa_iter]);
					}
					else if (inputScalars.listmode > 0) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[0][0]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_z[timestep][inputScalars.osa_iter0]);
				}
				if (inputScalars.maskFP || inputScalars.maskBP) {
					if (inputScalars.maskFP) {
						KARG_METAL_SLOT(kernelIndBPSubIter, 7);
						if (inputScalars.useBuffers) {
							int subset = 0;
							if (inputScalars.maskFPZ > 1 && !(inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads))
								subset = osa_iter;
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskFPB[timestep][subset]);
						}
						else
							if (inputScalars.maskFPZ > 1) {
								KARG(kTemp, kernelBP, kernelIndBPSubIter, (inputScalars.SPECT && inputScalars.maskFPZ == inputScalars.nHeads) ? d_maskFP3[timestep][0] : d_maskFP3[timestep][osa_iter]);
							}
							else
								KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskFP);
					}
					if (inputScalars.maskBP) {
						KARG_METAL_SLOT(kernelIndBPSubIter, 8);
						if (inputScalars.useBuffers) {
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBPB[timestep][ii]);
						}
						else {
							if (inputScalars.maskBPZ > 1) {
								KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP3[timestep][ii]);
							}
							else
								KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP[timestep][ii]);
						}
					}
				}
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, length[indD]);
				if ((inputScalars.subsetType == 3 || inputScalars.subsetType == 6 || inputScalars.subsetType == 7) && inputScalars.subsets > 1 && !inputScalars.CT && !inputScalars.SPECT && !inputScalars.PET && inputScalars.listmode == 0) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 9);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_xyindex[sharedProjectionIndices ? osa_iter : indD]);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_zindex[sharedProjectionIndices ? osa_iter : indD]);
				}
				if (inputScalars.listmode > 0 && inputScalars.indexBased && !compSens) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 9);
					if (!inputScalars.loadTOF) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_trIndex[0][0]);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_axIndex[0][0]);
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_trIndex[timestep][osa_iter]);
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_axIndex[timestep][osa_iter]);
					}
				}
				if (inputScalars.listmode > 0 && inputScalars.TOF) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 11);
					if (!inputScalars.loadTOF) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFIndex[0][0]);
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_TOFIndex[timestep][osa_iter]);
					}
				}
				if (inputScalars.raw) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 12);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_L[osa_iter]);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, inputScalars.det_per_ring);
				}
				if (inputScalars.normalization_correction) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 13);
					if (compSens) {
						// List-mode sensitivity image: the normalization is either a sinogram that is read through the two lookup tables
						// or a full pair table (d_norm[idx] in the kernel, no lookup tables)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_normFull[0]);
						if (inputScalars.normSensLookup) {
							KARG_METAL_SLOT(kernelIndBPSubIter, 16);
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_sensXY[0]);
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_sensZ[0]);
						}
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_norm[timestep][osa_iter]);
					}

				}
				if (inputScalars.scatter) {
					KARG_METAL_SLOT(kernelIndBPSubIter, 14);
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_scat[timestep][osa_iter]);
				}
				KARG_METAL_SLOT(kernelIndBPSubIter, 15);
				KARG(kTemp, kernelBP, kernelIndBPSubIter, d_Summ[ee]);
				}
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, no_norm);
			if (inputScalars.CT && inputScalars.maskBP && (inputScalars.BPType == 4 || inputScalars.BPType == 5 || inputScalars.BPType == 7)) {
				KARG_METAL_SLOT(kernelIndBPSubIter, inputScalars.BPType == 5 ? 10 : 9);
				if (inputScalars.useBuffers) {
					KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBPB[timestep][ii]);
				}
				else {
					if (inputScalars.maskBPZ > 1) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP3[timestep][ii]);
					}
					else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_maskBP[timestep][ii]);
				}
			}
			if (inputScalars.CT) {
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, length[indD]);
			}
			else {
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, m_size);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, osa_iter);
			}
			KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, ii);
#ifndef METAL
			// fastPDHG backprojection inputs
			if (inputScalars.fastPDHG && inputScalars.CT && (inputScalars.BPType == 4 || inputScalars.BPType == 5)) {
				// Input the PDHG backprojection update only in the case of PDHG type algorithm
				// Add preconditioner if used
				const bool fastPrecondActive = !MethodList.BSREM && (w_vec.precondTypeIm[0] || w_vec.precondTypeIm[1]);
				if (fastStep != 0) {
					if (fastAlg == 0)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_U);
					if (fastPrecondActive)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_precond);
				}
				else {
					if (fastAlg == 0)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
					if (fastPrecondActive)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
				}
				if (fastNLMUsed) {
					// Use either the same cached image texture as with FPTypes 1-4
					if (fastStep == 0) {
#if defined(OPENCL)
						if (backprojectionImageLayered(inputScalars)) {
							// d_inputImage is an image2d_array here, which cannot be passed as image3d_t. The kernel does not read
							// this argument when fastStep == 0, so a tiny valid 3D image is used as the placeholder
							if (!d_dummyImage3D()) {
								cl_int statusDummy = CL_SUCCESS;
								d_dummyImage3D = cl::Image3D(CLContext, CL_MEM_READ_ONLY, format, 1, 1, 1, 0, 0, NULL, &statusDummy);
								OCL_CHECK(statusDummy, "Placeholder image creation failed\n", -1);
							}
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_dummyImage3D);
						}
						else
#endif
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_inputImage);
					}
					// Or use the copy for FPType 5 or largeDim
					else if (inputScalars.FPType == 5 || inputScalars.largeDim) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_inputI);
					}
					else {
#if defined(CUDA) || defined(HIP)
						KARG(kTemp, kernelBP, kernelIndBPSubIter, FPTexCachePrior[0]);
#else
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_imageCache[0]);
#endif // END CUDA
					}
					if (MethodList.NLM) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_gaussianNLM);
						if (w_vec.NLM_anatomical)
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_urefIm);
						for (int nn = 0; nn < 6; nn++)
							KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastNLM[nn]);
					}
					else if (MethodList.RDP) {
						if (w_vec.RDPLargeNeighbor)
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_weights);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.RDP_gamma);
						if (w_vec.RDPLargeNeighbor && w_vec.RDP_anatomical)
							// Anatomical reference image for RDP
							KARG(kTemp, kernelBP, kernelIndBPSubIter, d_RDPrefI);
					}
					else if (MethodList.GGMRF) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_weights);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.GGMRF_p);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.GGMRF_q);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.GGMRF_c);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.GGMRF_pqc);
					}
					else if (MethodList.hyperbolic) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_weights);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.data.SATVPhi);
					}
					else if (MethodList.TV) {
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.data.SATVPhi);
						KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, w_vec.data.TVsmoothing);
					}
				}
				if (fastAlg == 0) {
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastTheta);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastTau);
				}
				else {
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastLambda);
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastAlpha);
				}
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastBeta);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastEpps);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastPositivity);
				// largeDim offsets
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastImOffset);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastPriorZOffset);
				KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastStep);
				// Stored prior gradient (only the main volume uses it, the placeholder is never accessed otherwise)
				if (fastRegReuseUsed) {
					if (fastStep != 0 && ii == 0) {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_priorGradStore);
					}
					else {
						KARG(kTemp, kernelBP, kernelIndBPSubIter, d_output);
					}
					KARG_SCALAR(kTemp, kernelBP, kernelIndBPSubIter, fastRegReuse);
				}
			}
#endif // END METAL
			}
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		if (queueIdx > 0 && static_cast<size_t>(queueIdx) <= sideQueues.size()) {
			status = cuEventRecord(evMain, CLCommandQueue[0]);
			CUDA_CHECK(status, "Failed to record main stream event\n", -1);
			status = cuStreamWaitEvent(sideQueues[queueIdx - 1], evMain, 0);
			CUDA_CHECK(status, "Failed to make side stream wait for the main stream\n", -1);
			status = cuLaunchKernel(kernelBP, global[0], global[1], global[2], localBP[0], localBP[1], localBP[2], 0, sideQueues[queueIdx - 1], kTemp.data(), 0);
		}
		else
			status = cuLaunchKernel(kernelBP, global[0], global[1], global[2], localBP[0], localBP[1], localBP[2], 0, CLCommandQueue[0], kTemp.data(), 0);
		CUDA_CHECK(status, "Failed to launch backprojection kernel\n", -1);
#elif defined(METAL)
		{
			const MTL::Size threadsPerThreadgroup = MTL::Size::Make(localBP[0], localBP[1], localBP[2]);
			const MTL::Size threadgroupsPerGrid = MTL::Size::Make(global[0] / localBP[0], global[1] / localBP[1], global[2] / localBP[2]);
			encoder->dispatchThreadgroups(threadgroupsPerGrid, threadsPerThreadgroup);
			encoder->endEncoding();
#ifdef AF
			if (useMetalSideQueue)
				af::sync();
#endif
			submitMetalCommandBuffer(commandBuffer.get());
			if (useMetalSideQueue) {
				sideCommandBuffers[queueIdx - 1] = commandBuffer;
			}
#ifndef AF
			else {
				commandBuffer->waitUntilCompleted();
				if (commandBuffer->status() == MTL::CommandBufferStatusError) {
					NS::Error* error = commandBuffer->error();
					const char* message = error && error->localizedDescription()
						? error->localizedDescription()->utf8String() : "unknown Metal error";
					mexPrintBase("Metal backprojection failed: %s\n", message);
					return -1;
				}
			}
#endif
		}
#elif defined(OPENCL)
		if (queueIdx > 0 && static_cast<size_t>(queueIdx) <= sideQueues.size()) {
			cl::Event evMain;
			status = CLCommandQueue[0].enqueueMarkerWithWaitList(nullptr, &evMain);
			OCL_CHECK(status, "Failed to enqueue main queue marker\n", -1);
			std::vector<cl::Event> waitList = { evMain };
			status = sideQueues[queueIdx - 1].enqueueBarrierWithWaitList(&waitList);
			OCL_CHECK(status, "Failed to enqueue side queue barrier\n", -1);
			status = sideQueues[queueIdx - 1].enqueueNDRangeKernel(kernelBP, cl::NDRange(), global, localBP, NULL);
			OCL_CHECK(status, "\n", -1);
			status = sideQueues[queueIdx - 1].flush();
			OCL_CHECK(status, "Failed to flush side queue\n", -1);
		}
		else {
			status = CLCommandQueue[0].enqueueNDRangeKernel(kernelBP, cl::NDRange(), global, localBP, NULL);
			OCL_CHECK(status, "\n", -1);
		}
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Backprojection kernel launched successfully\n");
		}
#if defined(CUDA) || defined(HIP)
		if (DEBUG || inputScalars.verbose >= 3)
			cuEventRecord(tEnd, queueIdx > 0 && static_cast<size_t>(queueIdx) <= sideQueues.size() ? sideQueues[queueIdx - 1] : CLCommandQueue[0]);
#ifndef AF
		status = cuCtxSynchronize();
		CUDA_CHECK(status, "Synchronization failed after backprojection\n", -1);
#endif
#elif defined(OPENCL)
#ifndef AF
		status = CLCommandQueue[0].finish();
		OCL_CHECK(status, "\n", -1);
#endif
#endif // END CUDA
		if (inputScalars.listmode > 0 && compSens) {
			kernelBP = kernelApu;
		}
		if (DEBUG || inputScalars.verbose >= 3) {
#if defined(CUDA) || defined(HIP)
			PRINT_TIMER(tStart, tEnd, "Backprojection completed in %f seconds\n");
			cuEventDestroy(tStart);
			cuEventDestroy(tEnd);
#elif defined(OPENCL)
			if (queueIdx > 0 && static_cast<size_t>(queueIdx) <= sideQueues.size())
				sideQueues[queueIdx - 1].finish();
			else
				CLCommandQueue[0].finish();
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, "Backprojection completed in %f seconds\n");
#elif defined(METAL)
			STOP_TIMER(tEnd);
			if (useMetalSideQueue)
				PRINT_TIMER(tStart, tEnd, "Backprojection submitted in %f seconds\n");
			else
				PRINT_TIMER(tStart, tEnd, "Backprojection completed in %f seconds\n");
#endif // END CUDA
		}
		return 0;
		}


	/// <summary>
	/// Release buffers needed only by the initial computation of the sensitivity image including all measurements (e.g. image-based preconditioners 2-3)
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <returns></returns>
	inline void releaseBuffer(const scalarStruct & inputScalars) {
		d_xFull.clear();
		d_zFull.clear();
		d_normFull.clear();
		d_sensXY.clear();
		d_sensZ.clear();
	}

#if defined(CUDA) && defined(AF)
	/// <summary>
	/// Copies the Gaussian weights of the NLM patch to the constant memory of a CUDA module (the cGaussianNLM array of the kernels,
	/// built with -DNLMCONSTWEIGHTS). Has to be called once after the module has been loaded
	/// </summary>
	/// <param name="module the CUDA module"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="required if true, a module without the constant array is an error; if false, such a module is skipped"></param>
	/// <returns>0 on success, -1 on failure</returns>
	inline int fillNLMConstWeights(CUmodule& module, const Weighting& w_vec, const bool required) {
		CUdeviceptr dConst = 0;
		size_t bytes = 0ULL;
		CUresult status = cuModuleGetGlobal(&dConst, &bytes, module, "cGaussianNLM");
		if (status == CUDA_ERROR_NOT_FOUND && !required)
			return 0;
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Failed to find the constant memory array of the NLM weights in the CUDA module\n");
			return -1;
		}
		const size_t nWeights = static_cast<size_t>(w_vec.gaussianNLM.elements());
		if (bytes != nWeights * sizeof(float)) {
			mexPrint("The size of the constant memory array of the NLM weights does not match the number of weights\n");
			return -1;
		}
		std::vector<float> hostWeights(nWeights);
		w_vec.gaussianNLM.host(hostWeights.data());
		status = cuMemcpyHtoD(dConst, hostWeights.data(), bytes);
		if (status != CUDA_SUCCESS) {
			getErrorString(status);
			mexPrint("Failed to copy the NLM weights to the constant memory of the CUDA module\n");
			return -1;
		}
		return 0;
	}
#endif

	/// <summary>
	/// Sets the fastPDHG work-group size to that of the priors and disables fastPDHG if the local memory tile of the fused prior does not
	/// fit the local/shared memory of the device. Has to be called after the device is known and before the programs are built
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="MethodList the reconstruction algorithms and priors selected"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	inline void setupFastPDHGLocalSize(scalarStruct& inputScalars, const RecMethods& MethodList, const Weighting& w_vec) {
#if defined(OPENCL)
		STATUS_t status = SUCCESS_VALUE;
#endif
		// Use the prior local sizes
		// TODO: Make the prior local size adjustable
		if (inputScalars.fastPDHG && (inputScalars.BPType == 4 || inputScalars.BPType == 5) && inputScalars.CT && inputScalars.listmode == 0) {
			local_size[0] = local_sizePrior[0];
			local_size[1] = local_sizePrior[1];
			local_size[2] = 1ULL;
		}
		// Check whether the prior local neighborhood can be cached in local memory
		// If not, disable fastPDHG
		if (inputScalars.fastPDHG && FASTNLMLOCALCACHE && inputScalars.CT && inputScalars.listmode == 0 && (inputScalars.BPType == 4 || inputScalars.BPType == 5)) {
			const size_t nVoxZ = (inputScalars.BPType == 5) ? static_cast<size_t>(backprojectionVoxelsType5(inputScalars))
				: (inputScalars.useHelical ? static_cast<size_t>(NVOXELSHELICAL) : static_cast<size_t>(NVOXELS));
			size_t cacheSize = 0ULL;
			int memLoc = 0;
#if defined(CUDA) || defined(HIP)
			cuDeviceGetAttribute(&memLoc, CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK, CUDeviceID[0]);
#elif defined(OPENCL)
			memLoc = static_cast<int>(CLDeviceID[0].getInfo<CL_DEVICE_LOCAL_MEM_SIZE>(&status));
#elif defined(METAL)
			if (mtlDevice)
				memLoc = static_cast<int>(mtlDevice->maxThreadgroupMemoryLength());
#endif // END CUDA
			if (MethodList.NLM)
				cacheSize = (local_size[0] + 2ULL * (w_vec.Ndx + w_vec.Nlx)) * (local_size[1] + 2ULL * (w_vec.Ndy + w_vec.Nly))
					* (nVoxZ + 2ULL * (w_vec.Ndz + w_vec.Nlz)) * sizeof(float) * (w_vec.NLM_anatomical ? 2ULL : 1ULL);
			else if ((MethodList.RDP && w_vec.RDPLargeNeighbor && !w_vec.RDP_anatomical) || MethodList.GGMRF || MethodList.hyperbolic)
				cacheSize = (local_size[0] + 2ULL * w_vec.Ndx) * (local_size[1] + 2ULL * w_vec.Ndy)
					* (nVoxZ + 2ULL * w_vec.Ndz) * sizeof(float);
			if (memLoc <= 1024 || cacheSize + 1024ULL >= static_cast<size_t>(memLoc)) {
				inputScalars.fastPDHG = false;
				if (DEBUG) {
					mexPrintBase("fastPDHG disabled: the fused prior's local-memory tile needs %u bytes per work-group, which exceeds the limit. Using the regular (multi-step) path.\n", static_cast<uint32_t>(cacheSize));
					mexEval();
				}
			}
		}
	}

	/// <summary>
	/// Shrinks the work-group of the prior kernels until the local memory tile of the tiled priors (NLM, RDP with large neighborhood, GGMRF, hyperbolic)
	/// fits the local/shared memory of the device. Has to be called after the device is known and before the programs are built
	/// </summary>
	/// <param name="MethodList the reconstruction algorithms and priors selected"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <returns>0 on success, -1 if the tile cannot fit even with a work-group of 1 x 1</returns>
	inline int limitPriorLocalSize(const RecMethods& MethodList, const Weighting& w_vec, const scalarStruct& inputScalars) {
		size_t halo[3] = { 0ULL, 0ULL, 0ULL };
		size_t nTiles = 0ULL;
		if (MethodList.NLM) {
			halo[0] = static_cast<size_t>(w_vec.Ndx) + static_cast<size_t>(w_vec.Nlx);
			halo[1] = static_cast<size_t>(w_vec.Ndy) + static_cast<size_t>(w_vec.Nly);
			halo[2] = static_cast<size_t>(w_vec.Ndz) + static_cast<size_t>(w_vec.Nlz);
			nTiles = w_vec.NLM_anatomical ? 2ULL : 1ULL;
		}
		else if ((MethodList.RDP && w_vec.RDPLargeNeighbor) || MethodList.GGMRF || MethodList.hyperbolic) {
			halo[0] = static_cast<size_t>(w_vec.Ndx);
			halo[1] = static_cast<size_t>(w_vec.Ndy);
			halo[2] = static_cast<size_t>(w_vec.Ndz);
			nTiles = (MethodList.RDP && w_vec.RDP_anatomical) ? 2ULL : 1ULL;
		}
		if (nTiles == 0ULL)
			return 0;
		int memLoc = 0;
#if defined(CUDA) || defined(HIP)
		cuDeviceGetAttribute(&memLoc, CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK, CUDeviceID[0]);
#elif defined(OPENCL)
		STATUS_t status = SUCCESS_VALUE;
		memLoc = static_cast<int>(CLDeviceID[0].getInfo<CL_DEVICE_LOCAL_MEM_SIZE>(&status));
#elif defined(METAL)
		if (mtlDevice)
			memLoc = static_cast<int>(mtlDevice->maxThreadgroupMemoryLength());
#endif // END CUDA
		// The limit could not be queried
		if (memLoc <= 0)
			return 0;
		const size_t memLimit = static_cast<size_t>(memLoc);
		const size_t origSize[2] = { local_sizePrior[0], local_sizePrior[1] };
		size_t tileBytes = (local_sizePrior[0] + 2ULL * halo[0]) * (local_sizePrior[1] + 2ULL * halo[1]) * (local_sizePrior[2] + 2ULL * halo[2]) * sizeof(float) * nTiles;
		// Same 1024 byte margin as in the fastPDHG check
		while (tileBytes + 1024ULL >= memLimit && (local_sizePrior[0] > 1ULL || local_sizePrior[1] > 1ULL)) {
			if (local_sizePrior[0] > 1ULL)
				local_sizePrior[0] /= 2ULL;
			if (local_sizePrior[1] > 1ULL)
				local_sizePrior[1] /= 2ULL;
			tileBytes = (local_sizePrior[0] + 2ULL * halo[0]) * (local_sizePrior[1] + 2ULL * halo[1]) * (local_sizePrior[2] + 2ULL * halo[2]) * sizeof(float) * nTiles;
		}
		if (tileBytes + 1024ULL >= memLimit) {
			mexPrintBase("The neighborhood (and patch) of the selected prior needs %u bytes of local memory per work-group, but the device only has %u bytes. Use a smaller neighborhood/patch size.\n",
				static_cast<uint32_t>(tileBytes), static_cast<uint32_t>(memLimit));
			mexEval();
			return -1;
		}
		if ((DEBUG || inputScalars.verbose >= 2) && (local_sizePrior[0] != origSize[0] || local_sizePrior[1] != origSize[1])) {
			mexPrintBase("Prior work-group size reduced from %u x %u ", static_cast<uint32_t>(origSize[0]), static_cast<uint32_t>(origSize[1]));
			mexPrintBase("to %u x %u to fit the neighborhood in the local memory of the device\n", static_cast<uint32_t>(local_sizePrior[0]), static_cast<uint32_t>(local_sizePrior[1]));
			mexEval();
		}
		return 0;
	}

	/// <summary>
	/// Get the total global memory of the selected device
	/// </summary>
	inline int64_t getGlobalMem() {
		STATUS_t status = SUCCESS_VALUE;
		uint64_t mem = 0ULL;
		uint64_t memFree = 0ULL;
		uint64_t memLoc = 0ULL;
#if defined(CUDA) || defined(HIP)
		size_t memTotalCuda = 0ULL;
		size_t memFreeCuda = 0ULL;
		status = cuMemGetInfo(&memFreeCuda, &memTotalCuda);
		CUDA_CHECK(status, "\n", -1);
		mem = static_cast<uint64_t>(memTotalCuda);
		memFree = static_cast<uint64_t>(memFreeCuda);
		int sharedMem = 0;
		cuDeviceGetAttribute(&sharedMem, CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK, CUDeviceID[0]);
		memLoc = static_cast<uint64_t>(sharedMem);
#elif defined(METAL)
		if (mtlDevice)
			mem = static_cast<uint64_t>(mtlDevice->recommendedMaxWorkingSetSize());
		else
			status = -1;
#elif defined(OPENCL)
		mem = static_cast<uint64_t>(CLDeviceID[0].getInfo<CL_DEVICE_GLOBAL_MEM_SIZE>(&status));
		OCL_CHECK(status, "\n", -1);
		memLoc = static_cast<uint64_t>(CLDeviceID[0].getInfo<CL_DEVICE_LOCAL_MEM_SIZE>(&status));
#endif // END CUDA
		CHECK(status, "\n", -1);
		if (DEBUG) {
			mexPrintBase("mem_loc = %u\n", memLoc);
			if (memFree > 0ULL)
				mexPrintBase("memFree = %u\n", memFree);
		}
		return static_cast<int64_t>(mem);
	}

	inline bool largeDimPriorOutputRange(const scalarStruct& inputScalars, const int kk, const UINT32_t halo, UINT2_t& range) const {
		range = { 0U, 0U };
		if (!inputScalars.largeDim)
			return true;
		if (kk < 0 || static_cast<size_t>(kk) >= inputScalars.subsetsUsed ||
			static_cast<size_t>(kk) >= inputScalars.lDimStruct.NzPr.size()) {
			mexPrint("Prior received an invalid largeDim chunk index\n");
			return false;
		}
		const UINT32_t depth = inputScalars.lDimStruct.NzPr[static_cast<size_t>(kk)];
		if (depth == 0U) {
			mexPrint("LargeDim prior chunk is empty\n");
			return false;
		}
		// A single largeDim chunk is the full volume and has no halo padding.
		if (inputScalars.subsetsUsed <= 1U) {
			range = { 0U, depth };
			return true;
		}
		if (depth < halo) {
			mexPrint("LargeDim prior chunk is smaller than its neighborhood halo\n");
			return false;
		}
		if (kk == 0)
			range = { 0U, depth - halo };
		else if (kk < static_cast<int>(inputScalars.subsetsUsed) - 1)
			range = { halo, depth - halo };
		else
			range = { halo, depth };
		if (VEC_X(range) >= VEC_Y(range)) {
			mexPrint("LargeDim prior chunk has an empty interior\n");
			return false;
		}
		return true;
	}

	inline bool largeDimPriorGlobalZOffset(const scalarStruct& inputScalars, const int kk, UINT32_t& offset) const {
		offset = 0U;
		if (!inputScalars.largeDim)
			return true;
		if (kk < 0) {
			mexPrint("Prior received an invalid largeDim eFOV chunk index\n");
			return false;
		}
		const size_t chunk = static_cast<size_t>(kk);
		if (chunk >= inputScalars.lDimStruct.cumDim.size() || chunk >= inputScalars.lDimStruct.startPr.size()) {
			mexPrint("Prior received an invalid largeDim eFOV chunk index\n");
			return false;
		}
		const int64_t planeSize = static_cast<int64_t>(inputScalars.Nx[0]) * static_cast<int64_t>(inputScalars.Ny[0]);
		const int64_t firstVoxel = inputScalars.lDimStruct.cumDim[chunk] - inputScalars.lDimStruct.startPr[chunk];
		if (planeSize <= 0 || firstVoxel < 0 || firstVoxel % planeSize != 0 ||
			static_cast<uint64_t>(firstVoxel / planeSize) > std::numeric_limits<UINT32_t>::max()) {
			mexPrint("Prior received an invalid largeDim eFOV offset\n");
			return false;
		}
		offset = static_cast<UINT32_t>(firstVoxel / planeSize);
		return true;
	}



#if defined(CUDA) || defined(HIP) || defined(OPENCL) || defined(METAL)
	/// <summary>
	/// Compute median root prior (MRP)
	/// </summary>
	/// <param name="padd the padded input array (current estimate)"></param>
	/// <param name="grad the output gradient array"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <returns></returns>
	inline int computeMRP(const scalarStruct & inputScalars, const uint64_t globalSize[], const UINT32_t halo = 0U, const int kk = 0) {
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL)
		UINT32_t kernelIndMed = 0U;
		uint64_t erotus[2] = { (localPrior[0] - globalSize[0] % localPrior[0]) % localPrior[0], (localPrior[1] - globalSize[1] % localPrior[1]) % localPrior[1] };
		cl::NDRange globalRange(globalSize[0] + erotus[0], globalSize[1] + erotus[1], globalSize[2]);
#elif defined(METAL)
		UINT32_t kernelIndMed = 0U;
		if (!queueBP || !kernelMed || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal median filter pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal median filter encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelMed.get());
#endif // END CUDA
		TimerPoint tStart, tEnd;
		STATUS_t status = SUCCESS_VALUE;
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " median kernel computation");
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
		INT3_t mrpSize = d_N[0];
		UINT2_t outputRange = { 0U, 0U };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim) {
			if (kk < 0 || static_cast<size_t>(kk) >= inputScalars.lDimStruct.NzPr.size()) {
				mexPrint("MRP received an invalid largeDim chunk index\n");
				return -1;
			}
			VEC_Z(mrpSize) = static_cast<INT32_t>(inputScalars.lDimStruct.NzPr[static_cast<size_t>(kk)]);
			if (!largeDimPriorOutputRange(inputScalars, kk, halo, outputRange))
				return -1;
			if (inputScalars.eFOV && !inputScalars.multiResolution &&
				!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
				return -1;
		}
#if defined(CUDA) || defined(HIP)
		unsigned int gSize[3];
		unsigned int erotus[2];
		erotus[0] = (localPrior[0] - (globalSize[0] % localPrior[0])) % localPrior[0];
		erotus[1] = (localPrior[1] - (globalSize[1] % localPrior[1])) % localPrior[1];
		gSize[0] = (globalSize[0] + erotus[0]) / localPrior[0];
		gSize[1] = (globalSize[1] + erotus[1]) / localPrior[1];
		gSize[2] = globalSize[2];
#endif // END CUDA
		//FINISH_QUEUE(status, "\n", -1);
		if (DEBUG) {
			mexPrintBase("globalSize[0] = %d\n", globalSize[0]);
			mexPrintBase("globalSize[1] = %d\n", globalSize[1]);
			mexPrintBase("globalSize[2] = %d\n", globalSize[2]);
#if defined(CUDA) || defined(HIP)
			mexPrintBase("erotus[0] = %d\n", erotus[0]);
			mexPrintBase("erotus[1] = %d\n", erotus[1]);
			mexPrintBase("gSize[0] = %d\n", gSize[0]);
			mexPrintBase("gSize[1] = %d\n", gSize[1]);
#elif defined(OPENCL)
			mexPrintBase("erotus[0] = %d\n", erotus[0]);
			mexPrintBase("erotus[1] = %d\n", erotus[1]);
#endif
			mexEval();
		}
		KARG(kArgs, kernelMed, kernelIndMed, d_inputB);
		KARG(kArgs, kernelMed, kernelIndMed, d_W);
		KARG_METAL_SLOT(kernelIndMed, 2U);
		KARG(kArgs, kernelMed, kernelIndMed, mrpSize);
#if !defined(METAL)
		KARG(kArgs, kernelMed, kernelIndMed, d_NOrig);
#endif
		if (inputScalars.priorMask) {
			if (!inputScalars.useImages) {
				KARG_METAL_SLOT(kernelIndMed, 3U);
				KARG(kArgs, kernelMed, kernelIndMed, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelMed, kernelIndMed, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG_METAL_SLOT(kernelIndMed, 3U);
					KARG(kArgs, kernelMed, kernelIndMed, d_maskPrior);
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndMed, 4U);
			KARG(kArgs, kernelMed, kernelIndMed, d_eFOVIndices);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndMed, 5U);
			KARG(kArgs, kernelMed, kernelIndMed, outputRange);
			if (inputScalars.eFOV && !inputScalars.multiResolution) {
				KARG_METAL_SLOT(kernelIndMed, 6U);
				KARG(kArgs, kernelMed, kernelIndMed, fovOffset);
			}
		}
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelMed, gSize[0], gSize[1], gSize[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
#elif defined(METAL)
		const auto groupWidth = (std::min)(static_cast<NS::UInteger>(globalSize[0]), kernelMed->threadExecutionWidth());
		encoder->dispatchThreads(MTL::Size::Make(globalSize[0], globalSize[1], globalSize[2]), MTL::Size::Make(groupWidth, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#elif defined(OPENCL)
		status = CLCommandQueue[0].enqueueNDRangeKernel(kernelMed, cl::NullRange, globalRange, localPrior);
#endif // END CUDA
		CHECK(status, "Failed to launch the Median filter kernel\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Median kernel launched successfully\n");
		}
		if (DEBUG || inputScalars.verbose >= 3) {
			FINISH_QUEUE(status, "Queue finish failed after MRP kernel\n", status);
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " MRP kernel completed in %f seconds\n");
		}
		return 0;
	}

	/// <summary>
	/// Non-local means (NLM) prior
	/// </summary>
	/// <param name="grad the output gradient array"></param>
	/// <param name="im the input array (current estimate)"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="w_vec specifies some of the special options/parameters used"></param>
	/// <returns></returns>
	inline int computeNLM(const scalarStruct & inputScalars, Weighting & w_vec, const float beta, const int kk = 0) {
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
		STATUS_t status = SUCCESS_VALUE;
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " NLM gradient computation");
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
		float apu = inputScalars.epps;
#elif defined(OPENCL)
		const INT3_t searchWindow = { static_cast<INT32_t>(w_vec.Ndx) , static_cast<INT32_t>(w_vec.Ndy) , static_cast<INT32_t>(w_vec.Ndz) };
		const INT3_t patchWindow = { static_cast<INT32_t>(w_vec.Nlx) , static_cast<INT32_t>(w_vec.Nly) , static_cast<INT32_t>(w_vec.Nlz) };
		UINT32_t kernelIndNLM = 0U;
#elif defined(METAL)
		UINT32_t kernelIndNLM = 0U;
		if (!queueBP || !kernelNLM || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal NLM pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		const auto group = MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]);
		if (group.width * group.height * group.depth > kernelNLM->maxTotalThreadsPerThreadgroup()) {
			mexPrint("The requested Metal NLM workgroup is too large\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal NLM encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelNLM.get());
#endif // END CUDA
		uint32_t Nz, NzOrig;
		UINT2_t nOffset;
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		else
			Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim) {
			SET_RANGE_Z(globalPrior, Nz);
			NzOrig = VEC_Z(d_N[0]);
			VEC_Z(d_N[0]) = Nz;
		}
		if (kk == 0 && inputScalars.largeDim)
			nOffset = { 0, Nz - w_vec.Nlz - w_vec.Ndz };
		else if (kk < inputScalars.subsetsUsed - 1 && kk > 0 && inputScalars.largeDim)
			nOffset = { w_vec.Nlz + w_vec.Ndz, Nz - w_vec.Nlz - w_vec.Ndz };
		else if (inputScalars.largeDim)
			nOffset = { w_vec.Nlz + w_vec.Ndz, Nz };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution &&
			!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
			return -1;
		if (DEBUG) {
			mexPrintBase("w_vec.Ndx = %u\n", w_vec.Ndx);
			mexPrintBase("w_vec.Ndy = %u\n", w_vec.Ndy);
			mexPrintBase("w_vec.Ndz = %u\n", w_vec.Ndz);
			mexPrintBase("w_vec.Nlx = %u\n", w_vec.Nlx);
			mexPrintBase("w_vec.Nly = %u\n", w_vec.Nly);
			mexPrintBase("w_vec.Nlz = %u\n", w_vec.Nlz);
			mexPrintBase("erotusPrior[0] = %u\n", erotusPrior[0]);
			mexPrintBase("erotusPrior[1] = %u\n", erotusPrior[1]);
			mexPrintBase("erotusPrior[2] = %u\n", erotusPrior[2]);
			mexPrintBase("globalPrior[0] = %u\n", globalPrior[0]);
			mexPrintBase("globalPrior[1] = %u\n", globalPrior[1]);
			mexPrintBase("globalPrior[2] = %u\n", globalPrior[2]);
			mexPrintBase("localPrior[0] = %u\n", localPrior[0]);
			mexPrintBase("localPrior[1] = %u\n", localPrior[1]);
			mexPrintBase("localPrior[2] = %u\n", localPrior[2]);
			mexPrintBase("w_vec.h2 = %f\n", w_vec.h2);
			mexPrintBase("Nz = %u\n", Nz);
			mexPrintBase("kk = %u\n", kk);
			mexPrintBase("nOffset.x = %u\n", VEC_X(nOffset));
			mexPrintBase("nOffset.y = %u\n", VEC_Y(nOffset));
			mexPrintBase("d_N[0].z = %u\n", VEC_Z(d_N[0]));
			mexPrintBase("w_vec.RDP_gamma = %f\n", w_vec.RDP_gamma);
			mexPrintBase("useImages = %d\n", inputScalars.useImages);
			mexEval();
		}
		KARG(kArgs, kernelNLM, kernelIndNLM, d_W);
		if (inputScalars.useImages) {
			// FPType == 5 caches integral images rather than the estimate and largeDim caches the unpadded chunk, so the prior uses its
			// own copy. Otherwise the wrapper refreshed the forward projection image cache with the prior's input
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				KARG(kArgs, kernelNLM, kernelIndNLM, d_inputI);
			}
			else {
#if defined(CUDA) || defined(HIP)
				KARG(kArgs, kernelNLM, kernelIndNLM, FPTexCachePrior[0]);
#elif defined(OPENCL)
				KARG(kArgs, kernelNLM, kernelIndNLM, d_imageCache[0]);
#elif defined(METAL)
				KARG(kArgs, kernelNLM, kernelIndNLM, d_inputI);
#endif
			}
		}
		else {
			KARG(kArgs, kernelNLM, kernelIndNLM, d_inputB);
		}
#if defined(METAL)
		KARG(kArgs, kernelNLM, kernelIndNLM, d_N[0]);
		const simd::float4 parameters = { w_vec.h2, inputScalars.epps, beta, w_vec.RDP_gamma };
		const simd::float4 variant = { w_vec.GGMRF_p, w_vec.GGMRF_q, w_vec.GGMRF_c, w_vec.NLAdaptiveConstant };
		KARG_METAL_SLOT(kernelIndNLM, 3U);
		KARG(kArgs, kernelNLM, kernelIndNLM, parameters);
		KARG(kArgs, kernelNLM, kernelIndNLM, variant);
		KARG(kArgs, kernelNLM, kernelIndNLM, d_gaussianNLM);
		if (w_vec.NLM_anatomical) {
			KARG_METAL_SLOT(kernelIndNLM, 6U);
			if (inputScalars.useImages)
				KARG(kArgs, kernelNLM, kernelIndNLM, d_urefIm);
			else
				KARG(kArgs, kernelNLM, kernelIndNLM, d_uref);
		}
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndNLM, 7U);
			if (inputScalars.useImages)
				KARG(kArgs, kernelNLM, kernelIndNLM, d_maskPrior);
			else
				KARG(kArgs, kernelNLM, kernelIndNLM, d_maskPriorB);
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndNLM, 8U);
			KARG(kArgs, kernelNLM, kernelIndNLM, d_eFOVIndices);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndNLM, 9U);
			KARG(kArgs, kernelNLM, kernelIndNLM, nOffset);
		}
#else
		KARG(kArgs, kernelNLM, kernelIndNLM, d_gaussianNLM);
		KARG(kArgs, kernelNLM, kernelIndNLM, d_N[0]);
		KARG(kArgs, kernelNLM, kernelIndNLM, d_NOrig);
		KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.h2);
#if defined(CUDA) || defined(HIP)
		KARG(kArgs, kernelNLM, kernelIndNLM, apu);
#elif defined(OPENCL)
		KARG(kArgs, kernelNLM, kernelIndNLM, inputScalars.epps);
#endif // END CUDA
		KARG(kArgs, kernelNLM, kernelIndNLM, beta);
		if (w_vec.NLRD || w_vec.NLLange || w_vec.NLGGMRF || w_vec.NLGM)
			KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.RDP_gamma);
		if (w_vec.NLGGMRF) {
			KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.GGMRF_p);
			KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.GGMRF_q);
			KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.GGMRF_c);
		}
		if (w_vec.NLAdaptive)
			KARG(kArgs, kernelNLM, kernelIndNLM, w_vec.NLAdaptiveConstant);
		if (w_vec.NLM_anatomical)
			if (inputScalars.useImages) {
				KARG(kArgs, kernelNLM, kernelIndNLM, d_urefIm);
			}
			else {
				KARG(kArgs, kernelNLM, kernelIndNLM, d_uref);
			}
		if (inputScalars.priorMask)
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelNLM, kernelIndNLM, d_maskPriorB);
			}
			else
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelNLM, kernelIndNLM, d_maskPrior3);
				}
				else
#endif // END CUDA
					KARG(kArgs, kernelNLM, kernelIndNLM, d_maskPrior);
		if (inputScalars.eFOV && !inputScalars.multiResolution)
			KARG(kArgs, kernelNLM, kernelIndNLM, d_eFOVIndices);
		if (inputScalars.largeDim)
			KARG(kArgs, kernelNLM, kernelIndNLM, nOffset);
		#endif
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndNLM, 10U);
			KARG(kArgs, kernelNLM, kernelIndNLM, fovOffset);
		}
		//Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelNLM, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the NLM kernel\n", status);

		if (inputScalars.useImages && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			status = cuTexObjectDestroy(d_inputI);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
			status = cuArrayDestroy(imArray);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelNLM, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the NLM kernel\n", -1);
#elif defined(METAL)
		const auto groups = MTL::Size::Make(
			(VEC_X(d_N[0]) + localPrior[0] - 1U) / localPrior[0],
			(VEC_Y(d_N[0]) + localPrior[1] - 1U) / localPrior[1],
			(VEC_Z(d_N[0]) + localPrior[2] - 1U) / localPrior[2]);
		encoder->dispatchThreadgroups(groups, group);
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			FINISH_QUEUE(status, "Queue finish failed after NLM kernel\n", status);
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " NLM gradient completed in %f seconds\n");
		}
		if (inputScalars.largeDim)
			VEC_Z(d_N[0]) = NzOrig;
		return 0;
	}

	/// <summary>
	/// Compute relative difference prior (RDP)
	/// </summary>
	/// <param name="grad the output gradient array"></param>
	/// <param name="im the input array (current estimate)"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="gamma controls the shape of the prior"></param>
	/// <param name="weights_RDP (UNUSED) the voxel weights for RDP"></param>
	/// <returns></returns>
	inline int computeRDP(const scalarStruct & inputScalars, const float gamma, const Weighting & w_vec, const float beta,
		const int kk = 0, const bool RDPLargeNeighbor = false, const bool useRDPRef = false) {
		STATUS_t status = SUCCESS_VALUE;
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " RDP gradient computation");
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
		float apu = inputScalars.epps;
#elif defined(METAL)
		UINT32_t kernelIndRDP = 0U;
		if (!queueBP || !kernelRDP || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal RDP pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		const auto group = MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]);
		if (group.width * group.height * group.depth > kernelRDP->maxTotalThreadsPerThreadgroup()) {
			mexPrint("The requested Metal RDP workgroup is too large\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal RDP encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelRDP.get());
#endif // END CUDA
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
#if defined(OPENCL)
		UINT32_t kernelIndRDP = 0U;
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
#endif // END CUDA
		uint32_t Nz, NzOrig;
		UINT2_t nOffset;
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		else
			Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim) {
			SET_RANGE_Z(globalPrior, Nz);
			NzOrig = VEC_Z(d_N[0]);
			VEC_Z(d_N[0]) = Nz;
		}
		if (kk == 0 && inputScalars.largeDim)
			nOffset = { 0, NzOrig };
		else if (kk < inputScalars.subsetsUsed - 1 && kk > 0 && inputScalars.largeDim)
			nOffset = { (Nz - NzOrig) / 2, (Nz + NzOrig) / 2 };
		else if (inputScalars.largeDim)
			nOffset = { Nz - NzOrig, Nz };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution &&
			!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
			return -1;
		//FINISH_QUEUE(status, "Queue finish failed before RDP kernel\n", -1);
		if (DEBUG) {
			mexPrintBase("inputScalars.epps = %.9f\n", inputScalars.epps);
			mexPrintBase("gamma = %f\n", gamma);
			mexPrintBase("inputScalars.Nx = %d\n", inputScalars.Nx[0]);
			mexPrintBase("inputScalars.Ny = %d\n", inputScalars.Ny[0]);
			mexPrintBase("inputScalars.Nz * inputScalars.nRekos = %d\n", inputScalars.Nz[0] * inputScalars.nRekos);
			mexPrintBase("globalPrior[0] = %d\n", globalPrior[0]);
			mexPrintBase("globalPrior[1] = %d\n", globalPrior[1]);
			mexPrintBase("globalPrior[2] = %d\n", globalPrior[2]);
			mexPrintBase("RDPLargeNeighbor = %d\n", RDPLargeNeighbor);
			mexEval();
		}
		KARG(kArgs, kernelRDP, kernelIndRDP, d_W);
		if (inputScalars.useImages) {
			// FPType == 5 caches integral images rather than the estimate and largeDim caches the unpadded chunk, so the prior uses its
			// own copy. Otherwise the wrapper refreshed the forward projection image cache with the prior's input
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				KARG(kArgs, kernelRDP, kernelIndRDP, d_inputI);
			}
			else {
#if defined(CUDA) || defined(HIP)
				KARG(kArgs, kernelRDP, kernelIndRDP, FPTexCachePrior[0]);
			#elif defined(OPENCL)
				KARG(kArgs, kernelRDP, kernelIndRDP, d_imageCache[0]);
			#elif defined(METAL)
				KARG(kArgs, kernelRDP, kernelIndRDP, d_inputI);
#endif
			}
		}
		else {
			KARG(kArgs, kernelRDP, kernelIndRDP, d_inputB);
		}
#if defined(METAL)
		KARG(kArgs, kernelRDP, kernelIndRDP, d_N[0]);
		const simd::float4 parameters = { gamma, inputScalars.epps, beta, 0.f };
		KARG_METAL_SLOT(kernelIndRDP, 3U);
		KARG(kArgs, kernelRDP, kernelIndRDP, parameters);
		if (RDPLargeNeighbor) {
			KARG_METAL_SLOT(kernelIndRDP, 5U);
			KARG(kArgs, kernelRDP, kernelIndRDP, d_weights);
			if (useRDPRef) {
				KARG_METAL_SLOT(kernelIndRDP, 6U);
				if (inputScalars.useImages)
					KARG(kArgs, kernelRDP, kernelIndRDP, d_RDPrefI);
				else
					KARG(kArgs, kernelRDP, kernelIndRDP, d_RDPref);
			}
		}
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndRDP, 7U);
			if (inputScalars.useImages)
				KARG(kArgs, kernelRDP, kernelIndRDP, d_maskPrior);
			else
				KARG(kArgs, kernelRDP, kernelIndRDP, d_maskPriorB);
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndRDP, 8U);
			KARG(kArgs, kernelRDP, kernelIndRDP, d_eFOVIndices);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndRDP, 9U);
			KARG(kArgs, kernelRDP, kernelIndRDP, nOffset);
		}
#else
		KARG(kArgs, kernelRDP, kernelIndRDP, d_N[0]);
		KARG(kArgs, kernelRDP, kernelIndRDP, d_NOrig);
		KARG(kArgs, kernelRDP, kernelIndRDP, gamma);
#if defined(CUDA) || defined(HIP)
		KARG(kArgs, kernelRDP, kernelIndRDP, apu);
#elif defined(OPENCL)
		KARG(kArgs, kernelRDP, kernelIndRDP, inputScalars.epps);
#endif // END CUDA
		KARG(kArgs, kernelRDP, kernelIndRDP, beta);
		if (inputScalars.priorMask)
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelRDP, kernelIndRDP, d_maskPriorB);
			}
			else
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelRDP, kernelIndRDP, d_maskPrior3);
				}
				else
#endif // END CUDA
					KARG(kArgs, kernelRDP, kernelIndRDP, d_maskPrior);
		if (inputScalars.eFOV && !inputScalars.multiResolution)
			KARG(kArgs, kernelRDP, kernelIndRDP, d_eFOVIndices);
		if (RDPLargeNeighbor) {
			KARG(kArgs, kernelRDP, kernelIndRDP, d_weights);
			if (useRDPRef)
				if (inputScalars.useImages) {
					KARG(kArgs, kernelRDP, kernelIndRDP, d_RDPrefI);
				}
				else {
					KARG(kArgs, kernelRDP, kernelIndRDP, d_RDPref);
				}
		}
		if (inputScalars.largeDim) {
			KARG(kArgs, kernelRDP, kernelIndRDP, nOffset);
		}
		#endif
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndRDP, 10U);
			KARG(kArgs, kernelRDP, kernelIndRDP, fovOffset);
		}
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelRDP, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the RDP kernel\n", -1);

		if (inputScalars.useImages) {
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				status = cuTexObjectDestroy(d_inputI);
				if (status != CUDA_SUCCESS) {
					getErrorString(status);
				}
				status = cuArrayDestroy(imArray);
				if (status != CUDA_SUCCESS) {
					getErrorString(status);
				}
			}
			// The persistent fastPDHG reference is freed in the destructor
			if (RDPLargeNeighbor && useRDPRef && !RDPRefPersistent) {
				status = cuTexObjectDestroy(d_RDPrefI);
				if (status != CUDA_SUCCESS) {
					getErrorString(status);
				}
				status = cuArrayDestroy(RDPrefArray);
				if (status != CUDA_SUCCESS) {
					getErrorString(status);
				}
			}
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelRDP, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the RDP kernel\n", -1);
#elif defined(METAL)
		const auto groups = MTL::Size::Make(
			(VEC_X(d_N[0]) + localPrior[0] - 1U) / localPrior[0],
			(VEC_Y(d_N[0]) + localPrior[1] - 1U) / localPrior[1],
			(VEC_Z(d_N[0]) + localPrior[2] - 1U) / localPrior[2]);
		encoder->dispatchThreadgroups(groups, group);
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			FINISH_QUEUE(status, "Queue finish failed after RDP kernel\n", -1);
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " RDP gradient completed in %f seconds\n");
		}
		if (inputScalars.largeDim)
			VEC_Z(d_N[0]) = NzOrig;
		return 0;
	}

	/// <summary>
	/// Compute relative generalized Gaussian Markov random field prior (GGMRF)
	/// </summary>
	/// <param name="grad the output gradient array"></param>
	/// <param name="im the input array (current estimate)"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="p constant controlling the powers near from the origin"></param>
	/// <param name="q constant controlling the powers distant from the origin"></param>
	/// <param name="c constant controlling the approximate threshold of transition between low and high contrast regions"></param>
	/// <param name="beta regularization parameter"></param>
	/// <returns></returns>
	inline int computeGGMRF(const scalarStruct & inputScalars, const float p, const float q, const float c, const float pqc,
		const Weighting & w_vec, const float beta, const int kk = 0) {
		STATUS_t status = SUCCESS_VALUE;
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " GGMRF gradient computation");
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
#if defined(OPENCL) || defined(METAL)
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
#endif // END CUDA
		uint32_t Nz, NzOrig;
		UINT2_t nOffset;
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		else
			Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim) {
			SET_RANGE_Z(globalPrior, Nz);
			NzOrig = VEC_Z(d_N[0]);
			VEC_Z(d_N[0]) = Nz;
		}
		if (kk == 0 && inputScalars.largeDim)
			nOffset = { 0, Nz - w_vec.Ndz };
		else if (kk < inputScalars.subsetsUsed - 1 && kk > 0 && inputScalars.largeDim)
			nOffset = { w_vec.Ndz, Nz - w_vec.Ndz };
		else if (inputScalars.largeDim)
			nOffset = { w_vec.Ndz, Nz };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution &&
			!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
			return -1;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL)
		UINT32_t kernelIndGGMRF = 0U;
#elif defined(METAL)
		UINT32_t kernelIndGGMRF = 0U;
		if (!queueBP || !kernelGGMRF || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal GGMRF pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		const auto group = MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]);
		if (group.width * group.height * group.depth > kernelGGMRF->maxTotalThreadsPerThreadgroup()) {
			mexPrint("The requested Metal GGMRF workgroup is too large\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal GGMRF encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelGGMRF.get());
#endif // END CUDA
		if (DEBUG) {
			mexPrintBase("p = %f\n", p);
			mexPrintBase("q = %f\n", q);
			mexPrintBase("c = %f\n", c);
			mexPrintBase("pqc = %f\n", pqc);
			mexPrintBase("inputScalars.Nx = %d\n", inputScalars.Nx[0]);
			mexPrintBase("inputScalars.Ny = %d\n", inputScalars.Ny[0]);
			mexPrintBase("inputScalars.Nz * inputScalars.nRekos = %d\n", inputScalars.Nz[0] * inputScalars.nRekos);
			mexPrintBase("globalPrior[0] = %d\n", globalPrior[0]);
			mexPrintBase("globalPrior[1] = %d\n", globalPrior[1]);
			mexPrintBase("globalPrior[2] = %d\n", globalPrior[2]);
			mexEval();
		}
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_W);
		if (inputScalars.useImages) {
			// FPType == 5 caches integral images rather than the estimate and largeDim caches the unpadded chunk, so the prior uses its
			// own copy. Otherwise the wrapper refreshed the forward projection image cache with the prior's input
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_inputI);
			}
			else {
#if defined(CUDA) || defined(HIP)
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, FPTexCachePrior[0]);
			#elif defined(OPENCL)
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_imageCache[0]);
			#elif defined(METAL)
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_inputI);
#endif
			}
		}
		else {
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_inputB);
		}
#if defined(METAL)
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_N[0]);
		const simd::float4 parameters = { p, q, c, pqc };
		KARG_METAL_SLOT(kernelIndGGMRF, 3U);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, parameters);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, beta);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_weights);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndGGMRF, 7U);
			if (inputScalars.useImages)
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_maskPrior);
			else
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_maskPriorB);
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndGGMRF, 8U);
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_eFOVIndices);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndGGMRF, 9U);
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, nOffset);
		}
#else
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_weights);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_N[0]);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, p);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, q);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, c);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, pqc);
		KARG(kArgs, kernelGGMRF, kernelIndGGMRF, beta);
		if (inputScalars.priorMask)
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_maskPriorB);
			}
			else
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_maskPrior3);
				}
				else
#endif // END CUDA
					KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_maskPrior);
		if (inputScalars.eFOV && !inputScalars.multiResolution)
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, d_eFOVIndices);
		if (inputScalars.largeDim) {
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, nOffset);
		}
		#endif
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndGGMRF, 10U);
			KARG(kArgs, kernelGGMRF, kernelIndGGMRF, fovOffset);
		}
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelGGMRF, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the GGMRF kernel\n", -1);

		if (inputScalars.useImages && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			status = cuTexObjectDestroy(d_inputI);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
			status = cuArrayDestroy(imArray);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelGGMRF, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the GGMRF kernel\n", -1);
#elif defined(METAL)
		const auto groups = MTL::Size::Make(
			(VEC_X(d_N[0]) + localPrior[0] - 1U) / localPrior[0],
			(VEC_Y(d_N[0]) + localPrior[1] - 1U) / localPrior[1],
			(VEC_Z(d_N[0]) + localPrior[2] - 1U) / localPrior[2]);
		encoder->dispatchThreadgroups(groups, group);
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			FINISH_QUEUE(status, "Queue finish failed after GGMRF kernel\n", -1);
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " GGMRF gradient completed in %f seconds\n");
		}
		if (inputScalars.largeDim)
			VEC_Z(d_N[0]) = NzOrig;
		return 0;
	}


	/// <summary>
	/// Divergence of the TV prior
	/// </summary>
	/// <param name="im the input array from where the divergence is computed"></param>
	/// <param name="input the backprojection, to which the divergence is added"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="alpha the regularization parameter"></param>
	/// <returns></returns>
	inline int ProxTVDiv(const scalarStruct & inputScalars) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting Proximal TV divergence");
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndCPTV = 0U;
#endif // END CUDA
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#endif // END CUDA
#if defined(METAL)
		if (!queueBP || !kernelProxTVDiv || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal proximal TV divergence pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal proximal TV divergence encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelProxTVDiv.get());
#endif
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
		if (DEBUG) {
			mexPrintBase("erotusPrior[0] = %u\n", erotusPrior[0]);
			mexPrintBase("erotusPrior[1] = %u\n", erotusPrior[1]);
			mexPrintBase("erotusPrior[2] = %u\n", erotusPrior[2]);
			mexPrintBase("globalPrior[0] = %u\n", globalPrior[0]);
			mexPrintBase("globalPrior[1] = %u\n", globalPrior[1]);
			mexPrintBase("globalPrior[2] = %u\n", globalPrior[2]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[0]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[0]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[0]));
			mexEval();
		}
		//FINISH_QUEUE(status, "Queue finish failed before divergence kernel\n", -1);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_N[0]);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_NPrior);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_qX);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_qY);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_qZ);
		KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_W);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndCPTV, 6U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_maskPrior);
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndCPTV, 7U);
			KARG(kArgs, kernelProxTVDiv, kernelIndCPTV, d_eFOVIndices);
		}
		// Compute the kernel
		// The kernel uses the coordinates of the full volume and skips the extended FOV itself. The work range
		// thus has to be that of the full volume, not of the prior (original FOV) volume
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelProxTVDiv, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the Proximal TV divergence kernel\n", -1);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelProxTVDiv, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the Proximal TV divergence kernel\n", -1);
#elif defined(METAL)
		const auto threads = MTL::Size::Make(VEC_X(d_N[0]), VEC_Y(d_N[0]), VEC_Z(d_N[0]));
		const auto width = (std::min)(threads.width, kernelProxTVDiv->threadExecutionWidth());
		encoder->dispatchThreads(threads, MTL::Size::Make(width, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		//FINISH_QUEUE(status, "Queue finish failed after divergence kernel\n", -1);
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Proximal TV divergence computed");
		return 0;
	}

	/// <summary>
	/// TV prior (gradient)
	/// </summary>
	/// <param name="im the input image (from which the gradient/TV is computed)"></param>
	/// <param name="input the output TV"></param>
	/// <param name="L2Ball if true, computes the projection from an L2 ball, otherwise from the L1 ball"></param>
	/// <param name="sigma adjustable constant for some of the priors"></param>
	/// <param name="alpha the radius of the ball of the projection, i.e. the regularization parameter"></param>
	/// <param name="v divergence of the symmetric derivative for TGV"></param>
	/// <returns></returns>
	inline int ProxTVGrad(const scalarStruct & inputScalars, const float sigma2, const float alpha, const size_t vSize) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting Proximal TV gradient");
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndCPTV = 0U;
#endif // END CUDA
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#endif // END CUDA
#if defined(METAL)
		if (!queueBP || !kernelProxTVGrad || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal proximal TV gradient pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal proximal TV gradient encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelProxTVGrad.get());
#endif
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", globalPrior[0]);
			mexPrintBase("global[1] = %u\n", globalPrior[1]);
			mexPrintBase("global[2] = %u\n", globalPrior[2]);
			mexPrintBase("erotusPrior[0] = %u\n", erotusPrior[0]);
			mexPrintBase("erotusPrior[1] = %u\n", erotusPrior[1]);
			mexPrintBase("erotusPrior[2] = %u\n", erotusPrior[2]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[0]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[0]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[0]));
			mexPrintBase("vSize = %u\n", vSize);
			mexEval();
		}
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_N[0]);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_NPrior);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_inputB);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_qX);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_qY);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_qZ);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, sigma2);
		KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, alpha);
		if (vSize > 0) {
			KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_vX);
			KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_vY);
			if (!inputScalars.TGV2D)
				KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_vZ);
		}
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndCPTV, 11U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_maskPrior);
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndCPTV, 12U);
			KARG(kArgs, kernelProxTVGrad, kernelIndCPTV, d_eFOVIndices);
		}
		// Compute the kernel
		// The kernel uses the coordinates of the full volume and skips the extended FOV itself. The work range
		// thus has to be that of the full volume, not of the prior (original FOV) volume
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelProxTVGrad, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelProxTVGrad, cl::NullRange, globalPrior, localPrior);
#elif defined(METAL)
		const auto threads = MTL::Size::Make(VEC_X(d_N[0]), VEC_Y(d_N[0]), VEC_Z(d_N[0]));
		const auto width = (std::min)(threads.width, kernelProxTVGrad->threadExecutionWidth());
		encoder->dispatchThreads(threads, MTL::Size::Make(width, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		CHECK(status, "Failed to launch the Proximal TV gradient kernel\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Proximal TV gradient kernel launched successfully\n");
		}

		//FINISH_QUEUE(status, "Queue finish failed after gradient kernel\n", -1);
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Proximal TV gradient computed");
		return 0;
	}

	/// <summary>
	/// Symmetric derivative for TGV
	/// </summary>
	/// <param name="v input array"></param>
	/// <param name="q the output symmetric derivative array"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="sigma2 the sigma value of CP/PDHG (1 for PKMA)"></param>
	/// <param name="alpha the radius of the ball of the projection, i.e. the regularization parameter"></param>
	/// <returns></returns>
	inline int ProxTGVSymmDeriv(const scalarStruct & inputScalars, const float sigma2, const float alpha) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting Proximal TGV symmetric derivative");
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndCPTGV = 0U;
#endif // END CUDA
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#endif // END CUDA
#if defined(METAL)
		if (!queueBP || !kernelProxTGVSymmDeriv || (inputScalars.priorMask && !inputScalars.useImages && !d_maskPriorB)) {
			mexPrint("Metal proximal TGV symmetric derivative pipeline or queue is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal proximal TGV symmetric derivative encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelProxTGVSymmDeriv.get());
#endif
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPriorEFOV, inputScalars.Nz[0]);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", globalPriorEFOV[0]);
			mexPrintBase("global[1] = %u\n", globalPriorEFOV[1]);
			mexPrintBase("global[2] = %u\n", globalPriorEFOV[2]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[0]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[0]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[0]));
			mexEval();
		}
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_N[0]);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_NPrior);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_vX);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_vY);
		if (!inputScalars.TGV2D)
			KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_vZ);
		KARG_METAL_SLOT(kernelIndCPTGV, 5U);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rX);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rY);
		if (!inputScalars.TGV2D)
			KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rZ);
		KARG_METAL_SLOT(kernelIndCPTGV, 8U);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rXY);
		if (!inputScalars.TGV2D) {
			KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rXZ);
			KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_rYZ);
		}
		KARG_METAL_SLOT(kernelIndCPTGV, 11U);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, sigma2);
		KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, alpha);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndCPTGV, 13U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelProxTGVSymmDeriv, kernelIndCPTGV, d_maskPrior);
				}
			}
		}
		// Compute the kernel
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelProxTGVSymmDeriv, globalPriorEFOV[0], globalPriorEFOV[1], globalPriorEFOV[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelProxTGVSymmDeriv, cl::NullRange, globalPriorEFOV, localPrior);
#elif defined(METAL)
		const auto threads = MTL::Size::Make(VEC_X(d_NPrior), VEC_Y(d_NPrior), VEC_Z(d_NPrior));
		const auto width = (std::min)(threads.width, kernelProxTGVSymmDeriv->threadExecutionWidth());
		encoder->dispatchThreads(threads, MTL::Size::Make(width, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		CHECK(status, "Failed to launch the Proximal TGV symmetric derivative kernel\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			mexPrint("Proximal TGV symmetric derivative kernel launched successfully\n");
		}
		//FINISH_QUEUE(status, "Queue finish failed after symmetric derivative kernel\n", -1);
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Proximal TGV symmetric derivative computed");
		return 0;
	}

	/// <summary>
	/// Divergence for TGV
	/// </summary>
	/// <param name="q first half of the input TGV array"></param>
	/// <param name="q2 second half of the input TGV array"></param>
	/// <param name="v output of the divergence"></param>
	/// <param name="p the TV gradient"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="alpha the regularization parameter"></param>
	/// <param name="theta theta value of CP/PDHG or the momentum parameter for PKMA"></param>
	/// <param name="tau tau value of CP/PDHG (1 for PKMA)"></param>
	/// <returns></returns>
	inline int ProxTGVDiv(const scalarStruct & inputScalars, const float theta, const float tau) {
		if (inputScalars.verbose >= 3 || DEBUG) {
			mexPrint("Starting Proximal TGV divergence");
		}
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndCPTGV = 0U;
#endif // END CUDA
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#endif // END CUDA
#if defined(METAL)
		if (!queueBP || !kernelProxTGVDiv || (inputScalars.priorMask && !inputScalars.useImages && !d_maskPriorB)) {
			mexPrint("Metal proximal TGV divergence pipeline or queue is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal proximal TGV divergence encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelProxTGVDiv.get());
#endif
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPriorEFOV, inputScalars.Nz[0]);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", globalPriorEFOV[0]);
			mexPrintBase("global[1] = %u\n", globalPriorEFOV[1]);
			mexPrintBase("global[2] = %u\n", globalPriorEFOV[2]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[0]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[0]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[0]));
			mexPrintBase("theta = %f\n", theta);
			mexPrintBase("tau = %f\n", tau);
			mexEval();
		}
		//FINISH_QUEUE(status, "\n", -1);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_N[0]);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_NPrior);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rX);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rY);
		if (!inputScalars.TGV2D)
			KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rZ);
		KARG_METAL_SLOT(kernelIndCPTGV, 5U);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rXY);
		if (!inputScalars.TGV2D) {
			KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rXZ);
			KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_rYZ);
		}
		KARG_METAL_SLOT(kernelIndCPTGV, 8U);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_vX);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_vY);
		if (!inputScalars.TGV2D)
			KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_vZ);
		KARG_METAL_SLOT(kernelIndCPTGV, 11U);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_qX);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_qY);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_qZ);
		KARG_METAL_SLOT(kernelIndCPTGV, 14U);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, theta);
		KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, tau);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndCPTGV, 16U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelProxTGVDiv, kernelIndCPTGV, d_maskPrior);
				}
			}
		}
		// Compute the kernel
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelProxTGVDiv, globalPriorEFOV[0], globalPriorEFOV[1], globalPriorEFOV[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the Proximal TGV divergence kernel\n", -1);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelProxTGVDiv, cl::NullRange, globalPriorEFOV, localPrior);
		OCL_CHECK(status, "Failed to launch the Proximal TGV divergence kernel\n", -1);
#elif defined(METAL)
		const auto threads = MTL::Size::Make(VEC_X(d_NPrior), VEC_Y(d_NPrior), VEC_Z(d_NPrior));
		const auto width = (std::min)(threads.width, kernelProxTGVDiv->threadExecutionWidth());
		encoder->dispatchThreads(threads, MTL::Size::Make(width, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		//FINISH_QUEUE(status, "Queue finish failed after divergence kernel\n", -1);
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Proximal TGV divergence complete");
		return 0;
	}

	/// <summary>
	/// In-place element-wise computations, both multiplication and division supported, for either 1D or 2D arrays
	/// </summary>
	/// <param name="vector input array"></param>
	/// <param name="input input and output array"></param>
	/// <param name="mult if true, performs multiplication, otherwise division"></param>
	/// <param name="D2 if true, assumes 2D case, otherwise 1D"></param>
	/// <returns></returns>
#endif // END GPU auxiliary prior kernels
	inline int elementWiseComp(const bool mult, const uint64_t size[], const bool D2 = false) {
#if defined(CUDA) || defined(HIP)
		const unsigned int gSize[3] = { static_cast<unsigned int>(size[0]), static_cast<unsigned int>(size[1]), static_cast<unsigned int>(size[2]) };
		std::vector<void*> kArgs;
		if (DEBUG) {
			mexPrintBase("gSize[0] = %u\n", gSize[0]);
			mexPrintBase("gSize[1] = %u\n", gSize[1]);
			mexPrintBase("gSize[2] = %u\n", gSize[2]);
			mexEval();
		}
#elif defined(OPENCL)
		cl::NDRange gSize = { static_cast<cl::size_type>(size[0]), static_cast<cl::size_type>(size[1]), static_cast<cl::size_type>(size[2]) };
		UINT32_t kernelIndE = 0U;
		cl::Kernel& kernelE = mult ? kernelElementMultiply : kernelElementDivision;
#elif defined(METAL)
		MTL::Size gSize = MTL::Size::Make(static_cast<NS::UInteger>(size[0]), static_cast<NS::UInteger>(size[1]), static_cast<NS::UInteger>(size[2]));
		UINT32_t kernelIndE = 0U;
		if (!queueBP || !(mult ? kernelElementMultiply : kernelElementDivision))
			return -1;
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!commandBuffer || !encoder)
			return -1;
		encoder->setComputePipelineState((mult ? kernelElementMultiply : kernelElementDivision).get());
#endif // END CUDA
		STATUS_t status = SUCCESS_VALUE;
		UCHAR_t D = static_cast<UCHAR_t>(D2);
#if !defined(METAL)
		// 1D launch over all elements, the kernels recover the 3D indices from the grid dimensions
		int64_t sx = static_cast<int64_t>(size[0]);
		int64_t sy = static_cast<int64_t>(size[1]);
		const uint64_t totalU = size[0] * size[1] * size[2];
		int64_t total = static_cast<int64_t>(totalU);
#endif
		//FINISH_QUEUE(status, "Failed to synchronize before element-wise kernel\n", -1);
		KARG(kArgs, kernelE, kernelIndE, d_vector);
		KARG(kArgs, kernelE, kernelIndE, d_input);
		if (mult)
			KARG(kArgs, kernelE, kernelIndE, D);
#if !defined(METAL)
		KARG(kArgs, kernelE, kernelIndE, sx);
		KARG(kArgs, kernelE, kernelIndE, sy);
		KARG(kArgs, kernelE, kernelIndE, total);
#endif
		// Compute the kernel
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(mult ? kernelElementMultiply : kernelElementDivision,
			static_cast<unsigned int>((totalU + 255) / 256), 1, 1, 256, 1, 1, 0, CLCommandQueue[0], kArgs.data(), NULL);
#elif defined(METAL)
		encoder->dispatchThreads(gSize, MTL::Size::Make(std::min<NS::UInteger>(256, static_cast<NS::UInteger>(size[0])), 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelE, cl::NullRange,
			cl::NDRange(static_cast<cl::size_type>(((totalU + 255) / 256) * 256)), cl::NDRange(256));
#endif // END CUDA
		CHECK(status, "Failed to launch the element-wise kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after element-wise kernel\n", -1);
		return 0;
	}


	/// <summary>
	/// The gradient of hyperbolic prior
	/// </summary>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="sigma adjustable weighting parameter"></param>
	/// <param name="beta regularization parameter"></param>
	/// <returns></returns>
	inline int hyperGradient(const scalarStruct & inputScalars, const float sigma, const Weighting & w_vec,
		const float beta, const int kk = 0) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " hyperbolic prior gradient computation");
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
#endif // END CUDA
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
		if (DEBUG) {
			mexPrintBase("sigma = %f\n", sigma);
			mexPrintBase("beta = %f\n", beta);
			mexEval();
		}
		uint32_t Nz, NzOrig;
		UINT2_t nOffset;
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		else
			Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim) {
			SET_RANGE_Z(globalPrior, Nz);
			NzOrig = VEC_Z(d_N[0]);
			VEC_Z(d_N[0]) = Nz;
		}
		if (kk == 0 && inputScalars.largeDim)
			nOffset = { 0, Nz - w_vec.Ndz };
		else if (kk < inputScalars.subsetsUsed - 1 && kk > 0 && inputScalars.largeDim)
			nOffset = { w_vec.Ndz, Nz - w_vec.Ndz };
		else if (inputScalars.largeDim)
			nOffset = { w_vec.Ndz, Nz };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution &&
			!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
			return -1;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL)
		UINT32_t kernelIndHyper = 0U;
#elif defined(METAL)
		UINT32_t kernelIndHyper = 0U;
		if (!queueBP || !kernelHyper || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal hyperbolic prior pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		const auto group = MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]);
		if (group.width * group.height * group.depth > kernelHyper->maxTotalThreadsPerThreadgroup()) {
			mexPrint("The requested Metal hyperbolic workgroup is too large\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal hyperbolic encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelHyper.get());
#endif // END CUDA
		//FINISH_QUEUE(status, "\n", -1);
		KARG(kArgs, kernelHyper, kernelIndHyper, d_W);
		if (inputScalars.useImages) {
			// FPType == 5 caches integral images rather than the estimate and largeDim caches the unpadded chunk, so the prior uses its
			// own copy. Otherwise the wrapper refreshed the forward projection image cache with the prior's input
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				KARG(kArgs, kernelHyper, kernelIndHyper, d_inputI);
			}
			else {
#if defined(CUDA) || defined(HIP)
				KARG(kArgs, kernelHyper, kernelIndHyper, FPTexCachePrior[0]);
			#elif defined(OPENCL)
				KARG(kArgs, kernelHyper, kernelIndHyper, d_imageCache[0]);
			#elif defined(METAL)
				KARG(kArgs, kernelHyper, kernelIndHyper, d_inputI);
#endif
			}
		}
		else {
			KARG(kArgs, kernelHyper, kernelIndHyper, d_inputB);
		}
#if !defined(METAL)
		float smooth = inputScalars.epps;
#endif
		KARG(kArgs, kernelHyper, kernelIndHyper, d_N[0]);
#if defined(METAL)
		const simd::float4 parameters = { sigma, inputScalars.epps, beta, 0.f };
		KARG_METAL_SLOT(kernelIndHyper, 3U);
		KARG(kArgs, kernelHyper, kernelIndHyper, parameters);
#else
		KARG(kArgs, kernelHyper, kernelIndHyper, d_NOrig);
		KARG(kArgs, kernelHyper, kernelIndHyper, sigma);
		KARG(kArgs, kernelHyper, kernelIndHyper, smooth);
		KARG(kArgs, kernelHyper, kernelIndHyper, beta);
#endif
		KARG_METAL_SLOT(kernelIndHyper, 5U);
		KARG(kArgs, kernelHyper, kernelIndHyper, d_weights);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndHyper, 7U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelHyper, kernelIndHyper, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelHyper, kernelIndHyper, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelHyper, kernelIndHyper, d_maskPrior);
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndHyper, 8U);
			KARG(kArgs, kernelHyper, kernelIndHyper, d_eFOVIndices);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndHyper, 9U);
			KARG(kArgs, kernelHyper, kernelIndHyper, nOffset);
			if (inputScalars.eFOV && !inputScalars.multiResolution) {
				KARG_METAL_SLOT(kernelIndHyper, 10U);
				KARG(kArgs, kernelHyper, kernelIndHyper, fovOffset);
			}
		}
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelHyper, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the hyperbolic prior gradient kernel\n", -1);

		//FINISH_QUEUE(status, "Queue finish failed after hyperbolic prior gradient kernel\n", -1);
		if (inputScalars.useImages && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			status = cuTexObjectDestroy(d_inputI);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
			status = cuArrayDestroy(imArray);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelHyper, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the hyperbolic prior gradient kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after hyperbolic prior gradient kernel\n", -1);
#elif defined(METAL)
		const auto groups = MTL::Size::Make(
			(VEC_X(d_N[0]) + localPrior[0] - 1U) / localPrior[0],
			(VEC_Y(d_N[0]) + localPrior[1] - 1U) / localPrior[1],
			(VEC_Z(d_N[0]) + localPrior[2] - 1U) / localPrior[2]);
		encoder->dispatchThreadgroups(groups, group);
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " hyperbolic prior gradient completed in %f seconds\n");
		}
		if (inputScalars.largeDim)
			VEC_Z(d_N[0]) = NzOrig;
		return 0;
	}

	/// <summary>
	/// The gradient of TV prior
	/// </summary>
	/// <param name="grad output gradient array"></param>
	/// <param name="im input image (from which the gradient is computed)"></param>
	/// <param name="inputScalars various scalar parameters defining the build parameters and what features to use"></param>
	/// <param name="sigma various adjustable parameters for some of the priors"></param>
	/// <param name="smooth smoothing value that allows differentiation"></param>
	/// <returns></returns>
	inline int TVGradient(const scalarStruct & inputScalars, const float sigma, const float smooth, const Weighting & w_vec,
		const float beta, const int kk = 0, const float C = 0.f, const int type = 0) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " TV gradient computation");
		STATUS_t status = SUCCESS_VALUE;
#if defined(OPENCL) || defined(METAL)
		if (inputScalars.largeDim)
			SET_RANGE_Z(globalPrior, inputScalars.Nz[0]);
#endif // END CUDA
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
		//FINISH_QUEUE(status, "\n", -1);
		if (DEBUG) {
			mexPrintBase("sigma = %f\n", sigma);
			mexPrintBase("smooth = %f\n", smooth);
			mexPrintBase("beta = %f\n", beta);
			if (type == 2 || type == 3)
				mexPrintBase("C = %f\n", C);
			mexEval();
		}
		uint32_t Nz, NzOrig;
		UINT2_t nOffset;
		if (inputScalars.largeDim)
			Nz = inputScalars.lDimStruct.NzPr[kk];
		else
			Nz = inputScalars.Nz[0];
		if (inputScalars.largeDim) {
			SET_RANGE_Z(globalPrior, Nz);
			NzOrig = VEC_Z(d_N[0]);
			VEC_Z(d_N[0]) = Nz;
		}
		if (kk == 0 && inputScalars.largeDim)
			nOffset = { 0, Nz - 1 };
		else if (kk < inputScalars.subsetsUsed - 1 && kk > 0 && inputScalars.largeDim)
			nOffset = { 1, Nz - 1 };
		else if (inputScalars.largeDim)
			nOffset = { 1, Nz };
		UINT32_t fovOffset = 0U;
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution &&
			!largeDimPriorGlobalZOffset(inputScalars, kk, fovOffset))
			return -1;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL)
		UINT32_t kernelIndTV = 0U;
#elif defined(METAL)
		UINT32_t kernelIndTV = 0U;
		if (!queueBP || !kernelTV || (inputScalars.eFOV && !inputScalars.multiResolution && !d_eFOVIndices)) {
			mexPrint("Metal TV pipeline, queue, or axial eFOV mask is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal TV encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelTV.get());
#endif // END CUDA
		KARG(kArgs, kernelTV, kernelIndTV, d_W);
		if (inputScalars.useImages) {
			// FPType == 5 caches integral images rather than the estimate and largeDim caches the unpadded chunk, so the prior uses its
			// own copy. Otherwise the wrapper refreshed the forward projection image cache with the prior's input
			if (inputScalars.FPType == 5 || inputScalars.largeDim) {
				KARG(kArgs, kernelTV, kernelIndTV, d_inputI);
			}
			else {
#if defined(CUDA) || defined(HIP)
				KARG(kArgs, kernelTV, kernelIndTV, FPTexCachePrior[0]);
#elif defined(OPENCL)
				KARG(kArgs, kernelTV, kernelIndTV, d_imageCache[0]);
#elif defined(METAL)
				KARG(kArgs, kernelTV, kernelIndTV, d_inputI);
#endif
			}
		}
		else {
			KARG(kArgs, kernelTV, kernelIndTV, d_inputB);
		}
		KARG(kArgs, kernelTV, kernelIndTV, d_N[0]);
#if !defined(METAL)
		KARG(kArgs, kernelTV, kernelIndTV, d_NOrig);
#endif
		KARG(kArgs, kernelTV, kernelIndTV, sigma);
		KARG(kArgs, kernelTV, kernelIndTV, smooth);
		KARG(kArgs, kernelTV, kernelIndTV, beta);
		if (inputScalars.priorMask) {
			KARG_METAL_SLOT(kernelIndTV, 6U);
			if (!inputScalars.useImages) {
				KARG(kArgs, kernelTV, kernelIndTV, d_maskPriorB);
			}
			else {
#if defined(OPENCL)
				if (inputScalars.maskBPZ > 1) {
					KARG(kArgs, kernelTV, kernelIndTV, d_maskPrior3);
				}
				else
#endif // END CUDA
				{
					KARG(kArgs, kernelTV, kernelIndTV, d_maskPrior);
				}
			}
		}
		if (inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndTV, 7U);
			KARG(kArgs, kernelTV, kernelIndTV, d_eFOVIndices);
		}
		if (inputScalars.largeDim && inputScalars.eFOV && !inputScalars.multiResolution) {
			KARG_METAL_SLOT(kernelIndTV, 11U);
			KARG(kArgs, kernelTV, kernelIndTV, fovOffset);
		}
		if (type == 2 || type == 3) {
			KARG_METAL_SLOT(kernelIndTV, 8U);
			KARG(kArgs, kernelTV, kernelIndTV, C);
		}
		if (type > 0) {
			KARG_METAL_SLOT(kernelIndTV, 9U);
			KARG(kArgs, kernelTV, kernelIndTV, d_refIm);
		}
		if (inputScalars.largeDim) {
			KARG_METAL_SLOT(kernelIndTV, 10U);
			KARG(kArgs, kernelTV, kernelIndTV, nOffset);
		}
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelTV, globalPrior[0], globalPrior[1], globalPrior[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the TV gradient kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after TV gradient kernel\n", -1);
		if (inputScalars.useImages && (inputScalars.FPType == 5 || inputScalars.largeDim)) {
			status = cuTexObjectDestroy(d_inputI);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
			status = cuArrayDestroy(imArray);
			if (status != CUDA_SUCCESS) {
				getErrorString(status);
			}
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelTV, cl::NullRange, globalPrior, localPrior);
		OCL_CHECK(status, "Failed to launch the TV gradient kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after TV gradient kernel\n", -1);
#elif defined(METAL)
		const auto threads = MTL::Size::Make(VEC_X(d_N[0]), VEC_Y(d_N[0]), VEC_Z(d_N[0]));
		const auto width = (std::min)(threads.width, kernelTV->threadExecutionWidth());
		encoder->dispatchThreads(threads, MTL::Size::Make(width, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		if (DEBUG || inputScalars.verbose >= 3) {
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " TV gradient completed in %f seconds\n");
		}
		if (inputScalars.largeDim)
			VEC_Z(d_N[0]) = NzOrig;
		return 0;
	}


	inline int PoissonUpdate(const scalarStruct & inputScalars, const float lambda, const float epps, const float alpha, const int ii = 0) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " Poisson update (PKMA/MBSREM/BSREM) computation");
		STATUS_t status = SUCCESS_VALUE;
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndPoisson = 0U;
#endif // END CUDA
#if defined(METAL)
	if (ii < 0 || static_cast<size_t>(ii) >= inputScalars.im_dim.size()) {
		mexPrint("Metal Poisson update received an invalid volume index\n");
		return -1;
	}
	const uint64_t voxelCount = inputScalars.im_dim[static_cast<size_t>(ii)];
	if (!queueBP || !kernelPoisson || !d_im || !d_rhs || voxelCount == 0 || voxelCount > UINT32_MAX) {
			mexPrint("Metal Poisson update pipeline or queue is unavailable\n");
			return -1;
		}
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!encoder) {
			mexPrint("Unable to create Metal Poisson update encoder\n");
			return -1;
		}
		encoder->setComputePipelineState(kernelPoisson.get());
#endif
		//FINISH_QUEUE(status, "\n", -1);
		SET_LAUNCH_RANGE3(global,
			inputScalars.Nx[ii] + erotusPDHG[0][ii],
			inputScalars.Ny[ii] + erotusPDHG[1][ii],
			inputScalars.Nz[ii],
			localPrior);
		UCHAR_t enforcePositivity = static_cast<UCHAR_t>(inputScalars.enforcePositivity);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", global[0]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("erotusBP[0] = %u\n", erotusBP[0][ii]);
			mexPrintBase("erotusBP[1] = %u\n", erotusBP[1][ii]);
			mexPrintBase("erotusPDHG[0] = %u\n", erotusPDHG[0][ii]);
			mexPrintBase("erotusPDHG[1] = %u\n", erotusPDHG[1][ii]);
			mexPrintBase("localPrior[0] = %u\n", localPrior[0]);
			mexPrintBase("localPrior[1] = %u\n", localPrior[1]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[ii]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[ii]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[ii]));
			mexPrintBase("lambda = %.8f\n", lambda);
			mexPrintBase("alpha = %f\n", alpha);
			mexEval();
		}
		KARG(kArgs, kernelPoisson, kernelIndPoisson, d_im);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, d_rhs);
#if defined(METAL)
		const simd::float4 parameters = { lambda, epps, alpha, enforcePositivity ? 1.f : 0.f };
		KARG_METAL_SLOT(kernelIndPoisson, 2U);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, parameters);
#else
		KARG(kArgs, kernelPoisson, kernelIndPoisson, d_N[ii]);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, lambda);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, epps);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, alpha);
		KARG(kArgs, kernelPoisson, kernelIndPoisson, enforcePositivity);
#endif
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelPoisson, global[0], global[1], global[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the Poisson update kernel\n", -1);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelPoisson, cl::NullRange, global, localPrior);
		OCL_CHECK(status, "Failed to launch the Poisson update kernel\n", -1);
#elif defined(METAL)
		const auto total = static_cast<NS::UInteger>(voxelCount);
		const auto groupWidth = (std::min)(total, kernelPoisson->threadExecutionWidth());
		encoder->dispatchThreads(MTL::Size::Make(total, 1, 1), MTL::Size::Make(groupWidth, 1, 1));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
		//FINISH_QUEUE(status, "Queue finish failed after Poisson update kernel\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " Poisson update completed in %f seconds\n");
		}
		return 0;
	}

	inline int PDHGUpdate(const scalarStruct & inputScalars, const float epps, const float theta, const float tau, const int ii = 0) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " PDHG update computation");
		STATUS_t status = SUCCESS_VALUE;
		TimerPoint tStart, tEnd;
		if (DEBUG || inputScalars.verbose >= 3) {
			INIT_TIMER(tStart, tEnd);
		}
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndPDHG = 0U;
#endif // END CUDA
#if defined(METAL)
		if (!queueBP || !kernelPDHG) {
			mexPrint("Unable to create Metal PDHG update encoder");
			return -1;
		}
		NS::SharedPtr<MTL::CommandBuffer> commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		NS::SharedPtr<MTL::ComputeCommandEncoder> encoder = NS::RetainPtr(commandBuffer->computeCommandEncoder());
		if (!commandBuffer || !encoder) {
			mexPrint("Unable to create Metal PDHG update encoder");
			return -1;
		}
		encoder->setComputePipelineState(kernelPDHG.get());
#endif
		SET_LAUNCH_RANGE3(global,
			inputScalars.Nx[ii] + erotusPDHG[0][ii],
			inputScalars.Ny[ii] + erotusPDHG[1][ii],
			inputScalars.Nz[ii],
			localPrior);
		UCHAR_t enforcePositivity = static_cast<UCHAR_t>(inputScalars.enforcePositivity);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", global[0]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("d_N.s[0] = %u\n", VEC_X(d_N[ii]));
			mexPrintBase("d_N.s[1] = %u\n", VEC_Y(d_N[ii]));
			mexPrintBase("d_N.s[2] = %u\n", VEC_Z(d_N[ii]));
			mexPrintBase("theta = %f\n", theta);
			mexPrintBase("tau = %f\n", tau);
			mexEval();
		}
		KARG(kArgs, kernelPDHG, kernelIndPDHG, d_im);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, d_rhs);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, d_U);
#if defined(METAL)
		kParams.N_PDHG = { static_cast<int>(VEC_X(d_N[ii])), static_cast<int>(VEC_Y(d_N[ii])), static_cast<int>(VEC_Z(d_N[ii])) };
		kParams.epps_PDHG = epps;
		kParams.theta_PDHG = theta;
		kParams.tau_PDHG = tau;
		kParams.enforcePositivity_PDHG = enforcePositivity;
		KARG(kArgs, kernelPDHG, kernelIndPDHG, kParams);
#else
		KARG(kArgs, kernelPDHG, kernelIndPDHG, d_N[ii]);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, epps);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, theta);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, tau);
		KARG(kArgs, kernelPDHG, kernelIndPDHG, enforcePositivity);
#endif
		// Compute the kernel
		if (DEBUG || inputScalars.verbose >= 3)
			START_TIMER(tStart);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelPDHG, global[0], global[1], global[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the PDHG update kernel\n", -1);
#elif defined(METAL)
		{
			const MTL::Size threadsPerThreadgroup = MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]);
			const MTL::Size threadgroupsPerGrid = MTL::Size::Make(
				global[0] / localPrior[0], global[1] / localPrior[1], global[2] / localPrior[2]);
			encoder->dispatchThreadgroups(threadgroupsPerGrid, threadsPerThreadgroup);
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#ifndef AF
			commandBuffer->waitUntilCompleted();
#endif
		}
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelPDHG, cl::NullRange, global, localPrior);
		OCL_CHECK(status, "Failed to launch the PDHG update kernel\n", -1);
#endif // END CUDA
		//FINISH_QUEUE(status, "Queue finish failed after PDHG update kernel\n", -1);
		if (DEBUG || inputScalars.verbose >= 3) {
			STOP_TIMER(tEnd);
			PRINT_TIMER(tStart, tEnd, BACKEND_STR " PDHG update completed in %f seconds\n");
		}
		return 0;
	}

#if defined(METAL)

	inline int transferRotTex(const scalarStruct& inputScalars, const DEVBUFF_t& input, const RotWindow& win, const int texSlot = 0) {
		if (type6Error || texSlot < 0 || texSlot >= rotSlotsType6 || !input)
			return -1;
		if (!d_rotI[texSlot]) {
			int maxNx = 0, maxNy = 0, maxNz = 0;
			if (texSlot < rotSlotEmissionType6)
				rotGridMaxType6(inputScalars, maxNx, maxNy, maxNz);
			else {
				maxNx = win.srcNx;
				maxNy = win.srcNyFull;
				maxNz = win.srcNzFull;
			}
			d_rotI[texSlot] = createMetalFloatTextureEmpty(metalTextureSpec(maxNx, maxNy, maxNz, true));
			if (!d_rotI[texSlot]) {
				type6Error = true;
				return -1;
			}
		}
		const STATUS_t status = copyMetalBufferRegionToTexture(input, d_rotI[texSlot], win);
		if (status != SUCCESS_VALUE)
			type6Error = true;
		return status == SUCCESS_VALUE ? 0 : -1;
	}

#endif

	// One pass of the separable collimator-detector response convolution, along dimension 0 when axis
	// is 0 and along dimension 1 when axis is 1. The input is in d_im, the output in d_rhs and the
	// per-plane filter bank in d_convFilter
	inline int convolveCDRF(int N0, int N1, int N2, int fRadius, int axis) {
		STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndConv = 0U;
#endif
#ifdef METAL
		if (!queueBP || !kernelConvCDRF)
			return -1;
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!commandBuffer || !encoder)
			return -1;
		encoder->setComputePipelineState(kernelConvCDRF.get());
#endif
		// The global size has to be a multiple of the local size
		const size_t e0 = (N0 % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (N0 % local_sizePrior[0]);
		const size_t e1 = (N1 % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (N1 % local_sizePrior[1]);
		WORKRANGE_t globalConv;
		SET_LAUNCH_RANGE3(globalConv, N0 + e0, N1 + e1, N2, localPrior);

		KARG(kArgs, kernelConvCDRF, kernelIndConv, d_rhs);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, d_im);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, d_convFilter);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, N0);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, N1);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, N2);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, fRadius);
		KARG(kArgs, kernelConvCDRF, kernelIndConv, axis);
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelConvCDRF, globalConv[0], globalConv[1], globalConv[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		CUDA_CHECK(status, "Failed to launch the collimator response convolution kernel\n", -1);
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelConvCDRF, cl::NullRange, globalConv, localPrior);
		OCL_CHECK(status, "Failed to launch the collimator response convolution kernel\n", -1);
#elif defined(METAL)
		encoder->dispatchThreadgroups(MTL::Size::Make(globalConv[0] / localPrior[0], globalConv[1] / localPrior[1], globalConv[2] / localPrior[2]),
			MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif
		// No queue finish here on purpose. CLCommandQueue[0] is ArrayFire's own in-order queue, so the
		// ordering against the ArrayFire operations before and after is already guaranteed, and blocking
		// once per projection would drain the pipeline and leave the device idle while the host catches
		// up. This is the same reason the rotation kernel does not finish the queue either
		return 0;
	}

		// The fused type-6 kernels. They read d_im (and d_cdrfAtt for cdrfAxial) and write d_rhs, all of
		// them are set by the caller. They make the weights of the response themselves, except for the radii that
		// they cannot handle (> cdrfRMax) and for the large regions (CDRFParams6::globalW), for which the weights of
		// cdrfWeights are in d_cdrfWAx and d_cdrfWTr. No
		// queue finish, for the same reason as in convolveCDRF above

		// The per-plane response weights of one view and volume, see the cdrfWeights kernel. The outputs
		// are d_cdrfWAx and d_cdrfWTr, (2 * radius + 1) x nPlanes elements each, and d_cdrfRAx and
		// d_cdrfRTr, the radius of each plane, nPlanes elements each
		inline int cdrfWeights(const scalarStruct & inputScalars, int nPlanes, CDRFParams6 prm) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			// One thread per plane along the first dimension, the second one selects the direction
			const size_t e0 = (nPlanes % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (nPlanes % local_sizePrior[0]);
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, nPlanes + e0, local_sizePrior[1], 1, localPrior);

#ifdef METAL
			if (!queueBP || !kernelCDRFWeights) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelCDRFWeights.get());
#endif
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, d_cdrfWAx);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, d_cdrfWTr);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, d_cdrfRAx);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, d_cdrfRTr);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, nPlanes);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.firstPlane);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.xOff);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.radius);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.dist);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.dxv);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.dyv);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.dzv);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.Az);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.Bz);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.Axy);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.Bxy);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.C);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.sigmaCoeff);
			KARG(kArgs, kernelCDRFWeights, kernelIndCDRF, prm.comp);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelCDRFWeights, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the collimator response weight kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelCDRFWeights, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the collimator response weight kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Axial collimator response pass, see the cdrfAxial kernel. The input is N0 x N1 x N2, the output is N0 x N1 x nZOut (the arrays
		// may be allocated larger, and the attenuation is read from a larger array at an offset, see CDRFLayout6). attMode: 0 none, 1 attenuate the input (forward
		// projection), 2 attenuate the output (backprojection). Unless prm.globalW is set the tiled kernel makes the
		// weights itself; otherwise a kernel is launched that reads the weights in d_cdrfWAx and the radii in
		// d_cdrfRAx (see cdrfWeights): the tiled cdrfAxialGW with radius <= cdrfRMax, the untiled one with a larger
		// radius
		inline int cdrfAxial(const scalarStruct & inputScalars, int N0, int N1, int N2, int zStart, int nZOut, int attMode, CDRFParams6 prm, const CDRFLayout6 & lay) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			// The tiled kernels when the radius allows it: work-groups of (x run, 1, z block), see the kernels.
			// Otherwise the untiled one, a thread per output. The weights are in global memory (cdrfAxialGW and the
			// untiled one) when the host made them, which it always does for a radius that the in-kernel weights cannot handle
			const bool tiled = prm.radius <= cdrfRMax;
			const bool globalW = prm.globalW || !tiled;
			KERNELHANDLE_t& kernelAx = !globalW ? kernelCDRFAxial : (tiled ? kernelCDRFAxialGW : kernelCDRFAxialDirect);
			WORKRANGE_t globalCDRF;
			if (tiled) {
				const size_t tx = cdrfTileX();
				const size_t tz = static_cast<size_t>(cdrfTZPT) * cdrfLanes();
				SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(N0) + tx - 1ULL) / tx) * local_sizePrior[0], static_cast<size_t>(N1) * local_sizePrior[1],
					(static_cast<size_t>(nZOut) + tz - 1ULL) / tz, localPrior);
			}
			else {
				const size_t e0 = (N0 % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (N0 % local_sizePrior[0]);
				const size_t e1 = (N1 % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (N1 % local_sizePrior[1]);
				SET_LAUNCH_RANGE3(globalCDRF, N0 + e0, N1 + e1, nZOut, localPrior);
			}

#ifdef METAL
			if (!queueBP || !kernelAx) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelAx.get());
#endif
			KARG(kArgs, kernelAx, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelAx, kernelIndCDRF, d_im);
			KARG(kArgs, kernelAx, kernelIndCDRF, d_cdrfAtt);
			if (globalW) {
				KARG(kArgs, kernelAx, kernelIndCDRF, d_cdrfWAx);
				KARG(kArgs, kernelAx, kernelIndCDRF, d_cdrfRAx);
			}
			KARG(kArgs, kernelAx, kernelIndCDRF, N0);
			KARG(kArgs, kernelAx, kernelIndCDRF, N1);
			KARG(kArgs, kernelAx, kernelIndCDRF, N2);
			KARG(kArgs, kernelAx, kernelIndCDRF, zStart);
			KARG(kArgs, kernelAx, kernelIndCDRF, nZOut);
			KARG(kArgs, kernelAx, kernelIndCDRF, attMode);
			int inSx = lay.inSx > 0 ? lay.inSx : N0, inSy = lay.inSy > 0 ? lay.inSy : N1;
			int outSx = lay.outSx > 0 ? lay.outSx : N0, outSy = lay.outSy > 0 ? lay.outSy : N1;
			int attSx = lay.attSx > 0 ? lay.attSx : N0, attSy = lay.attSy > 0 ? lay.attSy : N1;
			int attX0 = lay.attX0, attY0 = lay.attY0, attZ0 = lay.attZ0;
			float attDx = lay.attDx;
			int attConv = type6AttConv();
			KARG(kArgs, kernelAx, kernelIndCDRF, inSx);
			KARG(kArgs, kernelAx, kernelIndCDRF, inSy);
			KARG(kArgs, kernelAx, kernelIndCDRF, outSx);
			KARG(kArgs, kernelAx, kernelIndCDRF, outSy);
			KARG(kArgs, kernelAx, kernelIndCDRF, attX0);
			KARG(kArgs, kernelAx, kernelIndCDRF, attY0);
			KARG(kArgs, kernelAx, kernelIndCDRF, attZ0);
			KARG(kArgs, kernelAx, kernelIndCDRF, attSx);
			KARG(kArgs, kernelAx, kernelIndCDRF, attSy);
			KARG(kArgs, kernelAx, kernelIndCDRF, attDx);
			KARG(kArgs, kernelAx, kernelIndCDRF, attConv);
			KARG(kArgs, kernelAx, kernelIndCDRF, prm.xOff);
			KARG(kArgs, kernelAx, kernelIndCDRF, prm.firstPlane);
			KARG(kArgs, kernelAx, kernelIndCDRF, prm.radius);
			if (!globalW) {
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.dist);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.dxv);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.dzv);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.Az);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.Bz);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.C);
				KARG(kArgs, kernelAx, kernelIndCDRF, prm.sigmaCoeff);
			}
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelAx, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the fused axial collimator response kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelAx, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the fused axial collimator response kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Transaxial collimator response pass of the forward projection together with the sum over the depth, see the
		// cdrfTransFP kernel. The input in d_im is N0 x N1 x N2, allocated inSx x inSy x (anything), the output is the nOut x N2 projection of the rows
		// yStart ... yStart + nOut - 1 of the input, in the view'th nOut x N2 slot of d_rhs, added to what is there
		// when accumulate is set. Unless prm.globalW is set the kernel makes the weights itself, otherwise the
		// untiled one is launched, which reads the weights in d_cdrfWTr and the radii in d_cdrfRTr
		inline int cdrfTransFP(const scalarStruct & inputScalars, int N0, int N1, int N2, int inSx, int inSy, int yStart, int nOut, int view, int accumulate, CDRFParams6 prm) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			const bool tiled = !(prm.globalW || prm.radius > cdrfRMax);
			KERNELHANDLE_t& kernelTr = tiled ? kernelCDRFTransFP : kernelCDRFTransFPDirect;
			// A work-group makes lanes * cdrfYPT outputs of one z (lanes with the untiled kernel): the groups are
			// (ceil(nOut / outputs), N2)
			const size_t lanes = cdrfLanes() * (tiled ? static_cast<size_t>(cdrfYPT) : 1ULL);
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(nOut) + lanes - 1ULL) / lanes) * local_sizePrior[0], static_cast<size_t>(N2) * local_sizePrior[1], 1, localPrior);

#ifdef METAL
			if (!queueBP || !kernelTr) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelTr.get());
#endif
			KARG(kArgs, kernelTr, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelTr, kernelIndCDRF, d_im);
			if (!tiled) {
				KARG(kArgs, kernelTr, kernelIndCDRF, d_cdrfWTr);
				KARG(kArgs, kernelTr, kernelIndCDRF, d_cdrfRTr);
			}
			KARG(kArgs, kernelTr, kernelIndCDRF, N0);
			KARG(kArgs, kernelTr, kernelIndCDRF, N1);
			KARG(kArgs, kernelTr, kernelIndCDRF, N2);
			KARG(kArgs, kernelTr, kernelIndCDRF, inSx);
			KARG(kArgs, kernelTr, kernelIndCDRF, inSy);
			KARG(kArgs, kernelTr, kernelIndCDRF, yStart);
			KARG(kArgs, kernelTr, kernelIndCDRF, nOut);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.xOff);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.firstPlane);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.radius);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.norm);
			KARG(kArgs, kernelTr, kernelIndCDRF, view);
			KARG(kArgs, kernelTr, kernelIndCDRF, accumulate);
			if (tiled) {
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dist);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dxv);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dyv);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.Axy);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.Bxy);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.C);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.sigmaCoeff);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.comp);
			}
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelTr, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the fused transaxial collimator response kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelTr, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the fused transaxial collimator response kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Transaxial collimator response pass of the backprojection, see the cdrfTransBP kernel. The
		// projection in d_im (the view'th of the pNy x pNz projections stored one after another) sits at
		// (pY0, pZ0) of the N1 x N2 region, the output is N0 x N1 x N2 (allocated outSx x outSy x (anything)). With resample set (only when the kernel
		// makes the weights itself, i.e. not with prm.globalW) d_im holds the measurements instead, nRowsD x nColsD each, and the projection
		// (pNy = N1, pNz = N2, pY0 = pZ0 = 0) is made by the kernel from the view'th one of them with the
		// map trA, trB, axA, axB of resampleFromDetector. Unless prm.globalW is set the kernel makes the weights
		// itself, otherwise the untiled one is launched, which reads the weights in d_cdrfWTr and the radii
		// in d_cdrfRTr
		inline int cdrfTransBP(const scalarStruct & inputScalars, int N0, int N1, int N2, int outSx, int outSy, int pNy, int pNz, int pY0, int pZ0, int view, CDRFParams6 prm,
			int resample = 0, int nRowsD = 0, int nColsD = 0, float trA = 1.f, float trB = 0.f, float axA = 1.f, float axB = 0.f) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			const bool tiled = !(prm.globalW || prm.radius > cdrfRMax);
			if (resample != 0 && !tiled) {
				mexPrint("The projection can only be resampled inside the backprojection kernel when the kernel makes the collimator response weights");
				return -1;
			}
			KERNELHANDLE_t& kernelTr = tiled ? kernelCDRFTransBP : kernelCDRFTransBPDirect;
			// A work-group is a run of tx planes and lanes * cdrfYPT rows of one z: the groups are
			// (ceil(N0 / tx), ceil(N1 / (lanes * cdrfYPT)), N2)
			const size_t tx = cdrfTileX();
			const size_t yRows = cdrfLanes() * static_cast<size_t>(cdrfYPT);
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(N0) + tx - 1ULL) / tx) * local_sizePrior[0],
				((static_cast<size_t>(N1) + yRows - 1ULL) / yRows) * local_sizePrior[1], N2, localPrior);

#ifdef METAL
			if (!queueBP || !kernelTr) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelTr.get());
#endif
			KARG(kArgs, kernelTr, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelTr, kernelIndCDRF, d_im);
			if (!tiled) {
				KARG(kArgs, kernelTr, kernelIndCDRF, d_cdrfWTr);
				KARG(kArgs, kernelTr, kernelIndCDRF, d_cdrfRTr);
			}
			KARG(kArgs, kernelTr, kernelIndCDRF, N0);
			KARG(kArgs, kernelTr, kernelIndCDRF, N1);
			KARG(kArgs, kernelTr, kernelIndCDRF, N2);
			KARG(kArgs, kernelTr, kernelIndCDRF, outSx);
			KARG(kArgs, kernelTr, kernelIndCDRF, outSy);
			KARG(kArgs, kernelTr, kernelIndCDRF, pNy);
			KARG(kArgs, kernelTr, kernelIndCDRF, pNz);
			KARG(kArgs, kernelTr, kernelIndCDRF, pY0);
			KARG(kArgs, kernelTr, kernelIndCDRF, pZ0);
			KARG(kArgs, kernelTr, kernelIndCDRF, view);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.xOff);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.firstPlane);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.radius);
			KARG(kArgs, kernelTr, kernelIndCDRF, prm.norm);
			if (tiled) {
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dist);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dxv);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.dyv);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.Axy);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.Bxy);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.C);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.sigmaCoeff);
				KARG(kArgs, kernelTr, kernelIndCDRF, prm.comp);
				KARG(kArgs, kernelTr, kernelIndCDRF, resample);
				KARG(kArgs, kernelTr, kernelIndCDRF, nRowsD);
				KARG(kArgs, kernelTr, kernelIndCDRF, nColsD);
				KARG(kArgs, kernelTr, kernelIndCDRF, trA);
				KARG(kArgs, kernelTr, kernelIndCDRF, trB);
				KARG(kArgs, kernelTr, kernelIndCDRF, axA);
				KARG(kArgs, kernelTr, kernelIndCDRF, axB);
			}
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelTr, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the fused transaxial collimator response kernel (backprojection)\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelTr, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the fused transaxial collimator response kernel (backprojection)\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Resamples the nTr x nAx projection in d_im onto the detector, adding it to the view'th
		// nRowsD x nColsD projection of d_rhs, see the resampleToDetector kernel
		inline int resampleToDetector(const scalarStruct & inputScalars, int nTr, int nAx, int nRowsD, int nColsD, float trA, float trB, float axA, float axB, int view) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndRes = 0U;
#endif // END CUDA
			const size_t e0 = (nRowsD % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (nRowsD % local_sizePrior[0]);
			const size_t e1 = (nColsD % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (nColsD % local_sizePrior[1]);
			WORKRANGE_t globalRes;
			SET_LAUNCH_RANGE3(globalRes, nRowsD + e0, nColsD + e1, 1, localPrior);

#ifdef METAL
			if (!queueBP || !kernelResampleTo) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelResampleTo.get());
#endif
			KARG(kArgs, kernelResampleTo, kernelIndRes, d_rhs);
			KARG(kArgs, kernelResampleTo, kernelIndRes, d_im);
			KARG(kArgs, kernelResampleTo, kernelIndRes, nTr);
			KARG(kArgs, kernelResampleTo, kernelIndRes, nAx);
			KARG(kArgs, kernelResampleTo, kernelIndRes, nRowsD);
			KARG(kArgs, kernelResampleTo, kernelIndRes, nColsD);
			KARG(kArgs, kernelResampleTo, kernelIndRes, trA);
			KARG(kArgs, kernelResampleTo, kernelIndRes, trB);
			KARG(kArgs, kernelResampleTo, kernelIndRes, axA);
			KARG(kArgs, kernelResampleTo, kernelIndRes, axB);
			KARG(kArgs, kernelResampleTo, kernelIndRes, view);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelResampleTo, globalRes[0], globalRes[1], globalRes[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the detector resampling kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelResampleTo, cl::NullRange, globalRes, localPrior);
			OCL_CHECK(status, "Failed to launch the detector resampling kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalRes[0] / localPrior[0], globalRes[1] / localPrior[1], globalRes[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// The adjoint of the above: resamples the view'th nRowsD x nColsD measurement of d_im onto the
		// nTr x nAx lattice in d_rhs, see the resampleFromDetector kernel
		inline int resampleFromDetector(const scalarStruct & inputScalars, int nTr, int nAx, int nRowsD, int nColsD, float trA, float trB, float axA, float axB, int view) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndRes = 0U;
#endif // END CUDA
			const size_t e0 = (nTr % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (nTr % local_sizePrior[0]);
			const size_t e1 = (nAx % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (nAx % local_sizePrior[1]);
			WORKRANGE_t globalRes;
			SET_LAUNCH_RANGE3(globalRes, nTr + e0, nAx + e1, 1, localPrior);

#ifdef METAL
			if (!queueBP || !kernelResampleFrom) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelResampleFrom.get());
#endif
			KARG(kArgs, kernelResampleFrom, kernelIndRes, d_rhs);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, d_im);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, nTr);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, nAx);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, nRowsD);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, nColsD);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, trA);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, trB);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, axA);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, axB);
			KARG(kArgs, kernelResampleFrom, kernelIndRes, view);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelResampleFrom, globalRes[0], globalRes[1], globalRes[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the detector resampling kernel (backprojection)\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelResampleFrom, cl::NullRange, globalRes, localPrior);
			OCL_CHECK(status, "Failed to launch the detector resampling kernel (backprojection)\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalRes[0] / localPrior[0], globalRes[1] / localPrior[1], globalRes[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// The batched variants of the fused type-6 launchers (TYPE6_BATCH, see functions.hpp): one launch for nb views of one volume. The
		// per-view parameters are in d_cdrfBP (nb blocks of type6BatchStride floats, see precomp.h), the per-view arrays are stacked, a batch
		// stride apart. The sizes given are the largest ones of the batch (the views that need less return at once). No queue finish, see
		// convolveCDRF above

		// The parameter blocks of the launches of a projection (one forward projection or backprojection of the views of a call) are in one
		// buffer, d_cdrfBP: beginBatchParams makes it (room for maxBlocks blocks of type6BatchStride floats), every uploadBatchParams adds the
		// blocks of one launch sequence after those of the earlier ones, and sets prmOffBlocks to the block that they start at, which the batched
		// launchers pass to the kernels. Nothing waits for the device between the uploads, the blocks of different launches are in different places
		// of the buffer. The uploads do not wait for the queue (the AF host-to-device array constructors do, and that would drain the device once
		// for every batch). With CUDA/HIP they are asynchronous copies from a pinned buffer, which the projection before the previous one used (it
		// is waited for here, at the start of a projection, and is long done by then); the device buffer is overwritten by every projection, which is
		// safe since the queue is in order: the first copy of a projection is made after the kernels of the previous one. With OpenCL the buffer is
		// a new one for every projection (the runtime releases it when the kernels that use it have run) and the uploads are non-blocking writes
		// from a host copy of the same kind
		inline int beginBatchParams(const int maxBlocks) {
			const int blocks = (std::max)(maxBlocks, 1);
			const size_t bytes = static_cast<size_t>(blocks) * static_cast<size_t>(type6BatchStride) * sizeof(float);
			prmCursor = 0;
			prmCapBlocks = blocks;
			prmOffBlocks = 0;
#if !defined(METAL)
			prmCur = (prmCur + 1) % prmArenas;
#endif
#if defined(CUDA) || defined(HIP)
			STATUS_t status = SUCCESS_VALUE;
			if (prmEv[prmCur] == nullptr) {
				status = cuEventCreate(&prmEv[prmCur], CU_EVENT_DEFAULT);
				CUDA_CHECK(status, "Failed to create the batch parameter event\n", -1);
			}
			// The copies from this host buffer, in the projection before the previous one, have to be done
			if (prmEvSet[prmCur]) {
				status = cuEventSynchronize(prmEv[prmCur]);
				CUDA_CHECK(status, "Failed to wait for the batch parameter copy\n", -1);
				prmEvSet[prmCur] = false;
			}
			if (bytes > prmHostCap[prmCur]) {
				if (prmHost[prmCur] != nullptr) {
					status = cuMemFreeHost(prmHost[prmCur]);
					CUDA_CHECK(status, "Failed to free the pinned batch parameter buffer\n", -1);
					prmHost[prmCur] = nullptr;
					prmHostCap[prmCur] = 0ULL;
				}
				status = cuMemAllocHost(reinterpret_cast<void**>(&prmHost[prmCur]), bytes);
				CUDA_CHECK(status, "Failed to allocate the pinned batch parameter buffer\n", -1);
				prmHostCap[prmCur] = bytes;
			}
			if (bytes > prmDevCap) {
				// Freeing waits for the kernels that use the buffer (rare: only when a projection needs more blocks than any before it)
				if (d_prmDev != 0) {
					status = cuMemFree(d_prmDev);
					CUDA_CHECK(status, "Failed to free the batch parameter buffer\n", -1);
					d_prmDev = 0;
					prmDevCap = 0ULL;
				}
				status = cuMemAlloc(&d_prmDev, bytes);
				CUDA_CHECK(status, "Failed to allocate the batch parameter buffer\n", -1);
				prmDevCap = bytes;
			}
			d_cdrfBP = reinterpret_cast<AFDEVBUFF_t>(d_prmDev);
#elif defined(OPENCL)
			cl_int status = CL_SUCCESS;
			if (prmEvSetCL[prmCur]) {
				status = prmEvCL[prmCur].wait();
				OCL_CHECK(status, "Failed to wait for the batch parameter write\n", -1);
				prmEvSetCL[prmCur] = false;
			}
			prmHostCL[prmCur].resize(static_cast<size_t>(blocks) * static_cast<size_t>(type6BatchStride));
			d_cdrfBP = cl::Buffer(CLContext, CL_MEM_READ_ONLY, bytes, nullptr, &status);
			OCL_CHECK(status, "Failed to allocate the batch parameters\n", -1);
#elif defined(METAL)
			d_cdrfBP = NS::TransferPtr(mtlDevice->newBuffer(bytes, MTL::ResourceStorageModeShared));
			if (!d_cdrfBP) return -1;
#endif
			return 0;
		}

		// Adds the parameter blocks of a launch sequence (blocks blocks of type6BatchStride floats) to d_cdrfBP, see above
		inline int uploadBatchParams(const float* host, const int blocks) {
			const size_t bytes = static_cast<size_t>(blocks) * static_cast<size_t>(type6BatchStride) * sizeof(float);
			const size_t off = static_cast<size_t>(prmCursor) * static_cast<size_t>(type6BatchStride);
			if (prmCursor + blocks > prmCapBlocks) {
				mexPrint("The batch parameter buffer is full");
				return -1;
			}
#if defined(CUDA) || defined(HIP)
			STATUS_t status = SUCCESS_VALUE;
			std::memcpy(prmHost[prmCur] + off, host, bytes);
			const CUdeviceptr dst = reinterpret_cast<CUdeviceptr>(reinterpret_cast<char*>(d_prmDev) + off * sizeof(float));
			status = cuMemcpyHtoDAsync(dst, prmHost[prmCur] + off, bytes, CLCommandQueue[0]);
			CUDA_CHECK(status, "Failed to copy the batch parameters\n", -1);
			status = cuEventRecord(prmEv[prmCur], CLCommandQueue[0]);
			CUDA_CHECK(status, "Failed to record the batch parameter copy\n", -1);
			prmEvSet[prmCur] = true;
#elif defined(OPENCL)
			cl_int status = CL_SUCCESS;
			std::memcpy(prmHostCL[prmCur].data() + off, host, bytes);
			status = CLCommandQueue[0].enqueueWriteBuffer(d_cdrfBP, CL_FALSE, off * sizeof(float), bytes, prmHostCL[prmCur].data() + off, nullptr, &prmEvCL[prmCur]);
			OCL_CHECK(status, "Failed to upload the batch parameters\n", -1);
			prmEvSetCL[prmCur] = true;
#elif defined(METAL)
			std::memcpy(static_cast<char*>(d_cdrfBP->contents()) + off * sizeof(float), host, bytes);
#endif
			prmOffBlocks = prmCursor;
			prmCursor += blocks;
			return 0;
		}

		// Batched rotation of the forward projection (see the rotateB kernel): d_rhs is the stack of the rotated windows, outSx x outSy x
		// outSz each, the source is the buffer d_im or the image texSlot (as in rotateCustom). maxNxW, maxNy and maxNz are the largest
		// window of the views
		inline int rotateBatch(const scalarStruct & inputScalars, int nb, int maxNxW, int maxNy, int maxNz, int outSx, int outSy, int outSz, const int texSlot) {
			if (!rotImageReady(inputScalars, texSlot))
				return -1;
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndRot = 0U;
#endif // END CUDA
			const size_t e0 = (maxNxW % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (maxNxW % local_sizePrior[0]);
			const size_t e1 = (maxNy % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (maxNy % local_sizePrior[1]);
			WORKRANGE_t globalB;
			SET_LAUNCH_RANGE3(globalB, maxNxW + e0, maxNy + e1, static_cast<size_t>(maxNz) * static_cast<size_t>(nb), localPrior);
			int nzB = maxNz;
#ifdef METAL
			if (!queueBP || !kernelRotateB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelRotateB.get());
#endif
			KARG(kArgs, kernelRotateB, kernelIndRot, d_rhs);
			if (!inputScalars.useBuffers) {
				KARG(kArgs, kernelRotateB, kernelIndRot, d_rotI[texSlot]);
			}
			else {
				KARG(kArgs, kernelRotateB, kernelIndRot, d_im);
			}
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelRotateB, kernelIndRot, d_cdrfBP);
			KARG(kArgs, kernelRotateB, kernelIndRot, bpOff);
			KARG(kArgs, kernelRotateB, kernelIndRot, outSx);
			KARG(kArgs, kernelRotateB, kernelIndRot, outSy);
			KARG(kArgs, kernelRotateB, kernelIndRot, outSz);
			KARG(kArgs, kernelRotateB, kernelIndRot, nzB);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelRotateB, globalB[0], globalB[1], globalB[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			if (status != SUCCESS_VALUE)
				type6Error = true;
			CUDA_CHECK(status, "Failed to launch the batched bilinear image rotation kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelRotateB, cl::NullRange, globalB, localPrior);
			if (status != SUCCESS_VALUE)
				type6Error = true;
			OCL_CHECK(status, "Failed to launch the batched bilinear image rotation kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalB[0] / localPrior[0], globalB[1] / localPrior[1], globalB[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Batched rotation back of the backprojection (see the rotateBackB kernel): the nb regions of the buffer d_im (srcSx x srcSy x any,
		// srcBS elements apart) are added to the image d_rhs (nvx x nvy x nvz) by one thread per voxel of it, in the order of the views
		inline int rotateBackBatch(const scalarStruct & inputScalars, int nb, int nvx, int nvy, int nvz, int srcSx, int srcSy, int srcBS) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndRot = 0U;
#endif // END CUDA
			const size_t e0 = (nvx % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (nvx % local_sizePrior[0]);
			const size_t e1 = (nvy % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (nvy % local_sizePrior[1]);
			WORKRANGE_t globalB;
			// A thread handles rotZPT slices of the volume (ROT_ZPT in auxKernels.cl)
			const size_t zptRot = static_cast<size_t>(rotZPT(inputScalars));
			SET_LAUNCH_RANGE3(globalB, nvx + e0, nvy + e1, (static_cast<size_t>(nvz) + zptRot - 1ULL) / zptRot, localPrior);
#ifdef METAL
			if (!queueBP || !kernelRotateBackB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelRotateBackB.get());
#endif
			KARG(kArgs, kernelRotateBackB, kernelIndRot, d_rhs);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, d_im);
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelRotateBackB, kernelIndRot, d_cdrfBP);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, bpOff);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, nb);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, nvx);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, nvy);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, nvz);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, srcSx);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, srcSy);
			KARG(kArgs, kernelRotateBackB, kernelIndRot, srcBS);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelRotateBackB, globalB[0], globalB[1], globalB[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the batched rotation kernel of the backprojection\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelRotateBackB, cl::NullRange, globalB, localPrior);
			OCL_CHECK(status, "Failed to launch the batched rotation kernel of the backprojection\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalB[0] / localPrior[0], globalB[1] / localPrior[1], globalB[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Batched axial pass (see the cdrfAxialB kernel, always the tiled one that makes the weights itself): the stack d_im (inSx x inSy x
		// any, inBS elements apart) to the stack d_rhs (outSx x outSy x any, outBS apart). attMode is that of cdrfAxial, the attenuation is
		// the array d_cdrfAtt (attSx x attSy x any), read at the offsets of the view (see CDRFLayout6). maxN0, maxN1 and maxNZOut are the
		// largest region and output rows of the views. prm holds the scalars that are the same for every view
		inline int cdrfAxialBatch(const scalarStruct & inputScalars, int nb, int maxN0, int maxN1, int maxNZOut, int attMode, CDRFParams6 prm,
			int inSx, int inSy, int inBS, int outSx, int outSy, int outBS, int attSx, int attSy) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			const size_t tx = cdrfTileX();
			const size_t tz = static_cast<size_t>(cdrfTZPT) * cdrfLanes();
			int nzb = static_cast<int>((static_cast<size_t>(maxNZOut) + tz - 1ULL) / tz);
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(maxN0) + tx - 1ULL) / tx) * local_sizePrior[0], static_cast<size_t>(maxN1) * local_sizePrior[1],
				static_cast<size_t>(nzb) * static_cast<size_t>(nb), localPrior);
#ifdef METAL
			if (!queueBP || !kernelCDRFAxialB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelCDRFAxialB.get());
#endif
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, d_im);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, d_cdrfAtt);
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, d_cdrfBP);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, bpOff);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, nzb);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, attMode);
			int attConv = type6AttConv();
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, attConv);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, inSx);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, inSy);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, inBS);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, outSx);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, outSy);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, outBS);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, attSx);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, attSy);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.dxv);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.dzv);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.Az);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.Bz);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.C);
			KARG(kArgs, kernelCDRFAxialB, kernelIndCDRF, prm.sigmaCoeff);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelCDRFAxialB, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the batched axial collimator response kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelCDRFAxialB, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the batched axial collimator response kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Batched transaxial pass of the forward projection (see the cdrfTransFPB kernel, the tiled one that makes the weights itself): the
		// stack d_im (inSx x inSy x any, inBS apart) to the projections of d_rhs, view slot s at s * outSlotStride, the rows outLd apart,
		// added to what is there with accumulate. maxNOut and maxN2 are the largest output rows and axial rows of the views
		inline int cdrfTransFPBatch(const scalarStruct & inputScalars, int nb, int maxNOut, int maxN2, int inSx, int inSy, int inBS, int outSlotStride, int outLd, int accumulate,
			CDRFParams6 prm) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			const size_t lanes = cdrfLanes() * static_cast<size_t>(cdrfYPT);
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(maxNOut) + lanes - 1ULL) / lanes) * local_sizePrior[0], static_cast<size_t>(maxN2) * local_sizePrior[1],
				static_cast<size_t>(nb), localPrior);
#ifdef METAL
			if (!queueBP || !kernelCDRFTransFPB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelCDRFTransFPB.get());
#endif
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, d_im);
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, d_cdrfBP);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, bpOff);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, inSx);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, inSy);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, inBS);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, outSlotStride);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, outLd);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, accumulate);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.norm);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.dxv);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.dyv);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.Axy);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.Bxy);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.C);
			KARG(kArgs, kernelCDRFTransFPB, kernelIndCDRF, prm.sigmaCoeff);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelCDRFTransFPB, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the batched transaxial collimator response kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelCDRFTransFPB, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the batched transaxial collimator response kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Batched transaxial pass of the backprojection (see the cdrfTransBPB kernel, the tiled one that makes the weights itself): the
		// projections (or, with resample, the measurements, nRowsD x nColsD each) of d_im to the stack d_rhs (outSx x outSy x any, outBS
		// apart). maxN0, maxN1 and maxN2 are the largest region of the views
		inline int cdrfTransBPBatch(const scalarStruct & inputScalars, int nb, int maxN0, int maxN1, int maxN2, int outSx, int outSy, int outBS, CDRFParams6 prm,
			int resample, int nRowsD, int nColsD) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndCDRF = 0U;
#endif // END CUDA
			const size_t tx = cdrfTileX();
			const size_t yRows = cdrfLanes() * static_cast<size_t>(cdrfYPT);
			int n2b = maxN2;
			WORKRANGE_t globalCDRF;
			SET_LAUNCH_RANGE3(globalCDRF, ((static_cast<size_t>(maxN0) + tx - 1ULL) / tx) * local_sizePrior[0],
				((static_cast<size_t>(maxN1) + yRows - 1ULL) / yRows) * local_sizePrior[1], static_cast<size_t>(maxN2) * static_cast<size_t>(nb), localPrior);
#ifdef METAL
			if (!queueBP || !kernelCDRFTransBPB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelCDRFTransBPB.get());
#endif
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, d_rhs);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, d_im);
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, d_cdrfBP);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, bpOff);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, n2b);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, outSx);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, outSy);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, outBS);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.norm);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.dxv);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.dyv);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.Axy);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.Bxy);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.C);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, prm.sigmaCoeff);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, resample);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, nRowsD);
			KARG(kArgs, kernelCDRFTransBPB, kernelIndCDRF, nColsD);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelCDRFTransBPB, globalCDRF[0], globalCDRF[1], globalCDRF[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the batched transaxial collimator response kernel (backprojection)\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelCDRFTransBPB, cl::NullRange, globalCDRF, localPrior);
			OCL_CHECK(status, "Failed to launch the batched transaxial collimator response kernel (backprojection)\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalCDRF[0] / localPrior[0], globalCDRF[1] / localPrior[1], globalCDRF[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}

		// Batched resampling of the projections of the stack d_im (pLd rows, pBS elements apart) onto the detector: the result of each
		// view is added to its projection of d_rhs (nRowsD x nColsD, fSlotStride apart), see the resampleToDetectorB kernel
		inline int resampleToDetectorBatch(const scalarStruct & inputScalars, int nb, int nRowsD, int nColsD, int pLd, int pBS, int fSlotStride) {
			STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
			std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
			UINT32_t kernelIndRes = 0U;
#endif // END CUDA
			const size_t e0 = (nRowsD % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (nRowsD % local_sizePrior[0]);
			const size_t e1 = (nColsD % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (nColsD % local_sizePrior[1]);
			WORKRANGE_t globalRes;
			SET_LAUNCH_RANGE3(globalRes, nRowsD + e0, nColsD + e1, nb, localPrior);
#ifdef METAL
			if (!queueBP || !kernelResampleToB) return -1;
			auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
			auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
			if (!encoder) return -1;
			encoder->setComputePipelineState(kernelResampleToB.get());
#endif
			KARG(kArgs, kernelResampleToB, kernelIndRes, d_rhs);
			KARG(kArgs, kernelResampleToB, kernelIndRes, d_im);
			int bpOff = prmOffBlocks;
			KARG(kArgs, kernelResampleToB, kernelIndRes, d_cdrfBP);
			KARG(kArgs, kernelResampleToB, kernelIndRes, bpOff);
			KARG(kArgs, kernelResampleToB, kernelIndRes, nRowsD);
			KARG(kArgs, kernelResampleToB, kernelIndRes, nColsD);
			KARG(kArgs, kernelResampleToB, kernelIndRes, pLd);
			KARG(kArgs, kernelResampleToB, kernelIndRes, pBS);
			KARG(kArgs, kernelResampleToB, kernelIndRes, fSlotStride);
#if defined(CUDA) || defined(HIP)
			status = cuLaunchKernel(kernelResampleToB, globalRes[0], globalRes[1], globalRes[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
			CUDA_CHECK(status, "Failed to launch the batched detector resampling kernel\n", -1);
#elif defined(OPENCL)
			status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelResampleToB, cl::NullRange, globalRes, localPrior);
			OCL_CHECK(status, "Failed to launch the batched detector resampling kernel\n", -1);
#elif defined(METAL)
			encoder->dispatchThreadgroups(MTL::Size::Make(globalRes[0] / localPrior[0], globalRes[1] / localPrior[1], globalRes[2] / localPrior[2]),
				MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
			encoder->endEncoding();
			submitMetalCommandBuffer(commandBuffer.get());
#endif // END CUDA
			return 0;
		}


	// Whether the rotation kernels may read the source of slot texSlot: no rotation image has failed before (type6Error), and with images the
	// one of the slot has been created (CUDA/HIP: transferRotTex, OpenCL: createBuffers or ensureRotImage). A rotation that samples a texture
	// that was never created reads an invalid texture object, which is a memory access fault of the GPU and not an error that the launch
	// would return. Prints the reason the first time
	inline bool rotImageReady(const scalarStruct& inputScalars, const int texSlot) {
		if (type6Error)
			return false;
		if (inputScalars.useBuffers)
			return true;
#if defined(CUDA) || defined(HIP)
		const bool ready = texSlot >= 0 && texSlot < rotSlotsType6 && rotTexInit[texSlot];
#elif defined(OPENCL)
		const bool ready = texSlot >= 0 && texSlot < rotSlotsType6 && d_rotI[texSlot]() != nullptr;
#elif defined(METAL)
		const bool ready = texSlot >= 0 && texSlot < rotSlotsType6 && d_rotI[texSlot].get() != nullptr;
#endif
		if (!ready) {
			mexPrintBase("The rotation image %d of the SPECT projector type 6 has not been created, the projection is stopped\n", texSlot);
			mexEval();
			type6Error = true;
		}
		return ready;
	}

	// Rotates (and, for multi-resolution volumes, translates and resamples onto the rotation-axis-
	// centered grid) the source selected by texSlot (0 = emission volume, 1 = attenuation volume; see
	// transferRotTex) by cosa/sina around its own center, with an additional (offX, offY) voxel shift.
	// win describes both the source and the output windows -- see RotWindow. No queue finish here (see
	// convolveCDRF above); the caller is responsible for any synchronization it needs
	// With accumulate set the rotated image is added to d_rhs instead of replacing it, and the elements
	// that the rotation does not reach are left as they are
	inline int rotateCustom(const scalarStruct & inputScalars, float cosa, float sina, float offX, float offY, RotWindow win, const int texSlot = 0, int accumulate = 0) {
		if (inputScalars.verbose >= 3 || DEBUG)
			mexPrint("Starting " BACKEND_STR " bilinear image rotation computation");
		if (!rotImageReady(inputScalars, texSlot))
			return -1;
		STATUS_t status = SUCCESS_VALUE;
#if defined(CUDA) || defined(HIP)
		std::vector<void*> kArgs;
#elif defined(OPENCL) || defined(METAL)
		UINT32_t kernelIndRot = 0U;
#endif
#ifdef METAL
		if (!queueBP || !kernelRotate)
			return -1;
		auto commandBuffer = NS::RetainPtr(queueBP->commandBuffer());
		auto encoder = NS::RetainPtr(commandBuffer ? commandBuffer->computeCommandEncoder() : nullptr);
		if (!commandBuffer || !encoder)
			return -1;
		encoder->setComputePipelineState(kernelRotate.get());
#endif
		// Only the output window is computed, so the range follows it instead of the whole volume
		if (win.outNxW <= 0)
			win.outNxW = win.outNx;
		if (win.srcNxB <= 0)
			win.srcNxB = win.srcNx;
		const size_t eRot0 = (win.outNxW % local_sizePrior[0] == 0ULL) ? 0ULL : local_sizePrior[0] - (win.outNxW % local_sizePrior[0]);
		const size_t eRot1 = (win.outNy % local_sizePrior[1] == 0ULL) ? 0ULL : local_sizePrior[1] - (win.outNy % local_sizePrior[1]);
		// The backprojection of the exact adjoint (accumulate) has a thread for rotZPT slices of the volume
		const int zptRot = (accumulate && inputScalars.bpRot6 == 0U) ? rotZPT(inputScalars) : 1;
		SET_LAUNCH_RANGE3(global,
			win.outNxW + eRot0,
			win.outNy + eRot1,
			(static_cast<size_t>(win.outNz) + static_cast<size_t>(zptRot) - 1ULL) / static_cast<size_t>(zptRot),
			localPrior);
		if (DEBUG) {
			mexPrintBase("global[0] = %u\n", global[0]);
			mexPrintBase("global[1] = %u\n", global[1]);
			mexPrintBase("global[2] = %u\n", global[2]);
			mexPrintBase("win.srcNx = %d\n", win.srcNx);
			mexPrintBase("win.srcNyFull = %d\n", win.srcNyFull);
			mexPrintBase("win.srcNzFull = %d\n", win.srcNzFull);
			mexPrintBase("win.outNx = %d\n", win.outNx);
			mexPrintBase("win.outNyFull = %d\n", win.outNyFull);
			mexPrintBase("win.outX = %d\n", win.outX);
			mexPrintBase("win.outNxW = %d\n", win.outNxW);
			mexPrintBase("win.srcX = %d\n", win.srcX);
			mexPrintBase("win.srcNxB = %d\n", win.srcNxB);
			mexEval();
		}

		KARG(kArgs, kernelRotate, kernelIndRot, d_rhs);
		if (!inputScalars.useBuffers) {
			KARG(kArgs, kernelRotate, kernelIndRot, d_rotI[texSlot]);
		}
		else {
			KARG(kArgs, kernelRotate, kernelIndRot, d_im);
		}
		int outSx = win.outSx > 0 ? win.outSx : win.outNxW;
		int outSy = win.outSy > 0 ? win.outSy : win.outNy;
#ifdef METAL
		kParams.N_rotate = { win.srcNx, win.srcNyFull, win.srcNzFull };
		kParams.cosa_rotate = cosa;
		kParams.sina_rotate = sina;
		kParams.rotSrcNyFull = win.srcNyFull;
		kParams.rotSrcNzFull = win.srcNzFull;
		kParams.rotOutNx = win.outNx;
		kParams.rotOutNyFull = win.outNyFull;
		kParams.rotOutY = win.outY; kParams.rotOutZ = win.outZ;
		kParams.rotOutNy = win.outNy; kParams.rotOutNz = win.outNz;
		kParams.rotSrcY = win.srcY; kParams.rotSrcZ = win.srcZ;
		kParams.rotSrcNy = win.srcNy; kParams.rotSrcNz = win.srcNz;
		kParams.rotAccumulate = accumulate;
		kParams.rotOutX = win.outX; kParams.rotOutNxW = win.outNxW;
		kParams.rotSrcX = win.srcX; kParams.rotSrcNxB = win.srcNxB;
		kParams.rotOutSx = outSx; kParams.rotOutSy = outSy;
		kParams.rotOffX = offX; kParams.rotOffY = offY;
		KARG(kArgs, kernelRotate, kernelIndRot, kParams);
#else
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNx);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNyFull);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNzFull);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outNx);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outNyFull);
		KARG(kArgs, kernelRotate, kernelIndRot, cosa);
		KARG(kArgs, kernelRotate, kernelIndRot, sina);
		KARG(kArgs, kernelRotate, kernelIndRot, offX);
		KARG(kArgs, kernelRotate, kernelIndRot, offY);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outY);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outZ);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outNy);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outNz);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcY);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcZ);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNy);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNz);
		KARG(kArgs, kernelRotate, kernelIndRot, accumulate);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outX);
		KARG(kArgs, kernelRotate, kernelIndRot, win.outNxW);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcX);
		KARG(kArgs, kernelRotate, kernelIndRot, win.srcNxB);
		// The dimensions that the output is allocated with
		KARG(kArgs, kernelRotate, kernelIndRot, outSx);
		KARG(kArgs, kernelRotate, kernelIndRot, outSy);
#endif
		// Compute the kernel
#if defined(CUDA) || defined(HIP)
		status = cuLaunchKernel(kernelRotate, global[0], global[1], global[2], localPrior[0], localPrior[1], localPrior[2], 0, CLCommandQueue[0], kArgs.data(), NULL);
		if (status != SUCCESS_VALUE)
			type6Error = true;
		CUDA_CHECK(status, "Failed to launch the bilinear image rotation kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after bilinear image rotation kernel\n", -1);
		// The texture is kept alive and reused by the next projection, see transferRotTex
#elif defined(OPENCL)
		status = (CLCommandQueue[0]).enqueueNDRangeKernel(kernelRotate, cl::NullRange, global, localPrior);
		if (status != SUCCESS_VALUE)
			type6Error = true;
		OCL_CHECK(status, "Failed to launch the bilinear image rotation kernel\n", -1);
		//FINISH_QUEUE(status, "Queue finish failed after bilinear image rotation kernel\n", -1);
#elif defined(METAL)
		encoder->dispatchThreadgroups(MTL::Size::Make(global[0] / localPrior[0], global[1] / localPrior[1], global[2] / localPrior[2]),
			MTL::Size::Make(localPrior[0], localPrior[1], localPrior[2]));
		encoder->endEncoding();
		submitMetalCommandBuffer(commandBuffer.get());
#endif
		if (inputScalars.verbose >= 3)
			mexPrint(BACKEND_STR " bilinear image rotation computed");
		return 0;
		}

#if defined(OPENCL)
	// Creates the rotation image of a slot of the projector that works on every volume of a view together (the slots from
	// rotSlotEmissionType6 on, see precomp.h), when it is first used. It holds the whole source of the rotation, win.srcNx x
	// win.srcNyFull x win.srcNzFull. The two slots of the volume-by-volume projector are made with the other images instead
	inline int ensureRotImage(const RotWindow& win, const int texSlot) {
		if (type6Error)
			return -1;
		if (texSlot < rotSlotEmissionType6 || rotTexInit[texSlot])
			return 0;
		cl_int status = CL_SUCCESS;
		// TYPE6_FORCE_TEX_FAIL=2 makes the creation fail, for testing the error path
		if (forceTexFail6 == 2)
			status = CL_INVALID_OPERATION;
		else
			d_rotI[texSlot] = TEX3D_t(CLContext, CL_MEM_READ_ONLY, format, static_cast<::size_t>(win.srcNx), static_cast<::size_t>(win.srcNyFull),
				static_cast<::size_t>(win.srcNzFull), 0, 0, NULL, &status);
		if (status != CL_SUCCESS) {
			type6Error = true;
			d_rotI[texSlot] = TEX3D_t();
			getErrorString(status);
			mexPrintBase("Failed to create the rotation image of the SPECT projector type 6 (%d x %d x %d voxels), the projection is stopped. ", win.srcNx, win.srcNyFull, win.srcNzFull);
			mexPrint("Set options.useImages = false to use buffers instead\n");
			return -1;
		}
		rotTexInit[texSlot] = true;
		return 0;
	}
#endif // END OPENCL

#if defined(CUDA) || defined(HIP) || defined(METAL)
	inline int transferTex(const scalarStruct& inputScalars, AFDEVBUFF_t input, const bool RDP = false, const uint32_t Nz = 1) {
		STATUS_t status = SUCCESS_VALUE;
		if (RDP)
			CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(d_RDPrefI, RDPrefArray, input, inputScalars.Nx[0], inputScalars.Ny[0], Nz,
				BACKEND_TEXTURE_POINT, BACKEND_TEXTURE_DEFAULT_FLAGS);
		else
			CREATE_FLOAT_TEXTURE3D_FROM_DEVICE(d_inputI, imArray, input, inputScalars.Nx[0], inputScalars.Ny[0], Nz,
				BACKEND_TEXTURE_POINT, BACKEND_TEXTURE_DEFAULT_FLAGS);
		CHECK(status, "Image copy failed\n", -1);
		return 0;
	}
#endif // END CUDA/METAL

#if defined(CUDA) || defined(HIP)
	// Transfers an image to the texture used by the rotation-based SPECT projector. The array and the
	// texture object are created only on the first call, since the rotation is performed thousands of
	// times and creating and destroying a texture for each of them costs far more than the rotation
	// The array is large enough for every volume and for every rotation grid, so the source is, in
	// general, smaller than it and is placed in the corner of the array. win.srcY/srcZ/srcNy/srcNz
	// select the band of it that is uploaded, the rest of the image keeps whatever the previous
	// projection left there. The rotation kernel is told the same dimensions and band and does not read
	// outside them.
	// The copy is issued asynchronously on CLCommandQueue[0], which is ArrayFire's own stream, instead
	// of the legacy/default stream: a synchronous (legacy-stream) copy is not ordered against
	// ArrayFire's non-blocking stream, which is a race that can make the rotated source stale
	inline int transferRotTex(const scalarStruct & inputScalars, CUdeviceptr * input, const RotWindow& win, const int texSlot = 0) {
		STATUS_t status = SUCCESS_VALUE;
		if (type6Error)
			return -1;
		if (!rotTexInit[texSlot]) {
			int maxNx = 0, maxNy = 0, maxNz = 0;
			if (texSlot < rotSlotEmissionType6) {
				rotGridMaxType6(inputScalars, maxNx, maxNy, maxNz);
			}
			else {
				// The slots of the projector that works on every volume of a view hold a single image each, which
				// is the whole source of the rotation
				maxNx = win.srcNx;
				maxNy = win.srcNyFull;
				maxNz = win.srcNzFull;
			}
			const auto arraySpec = cudaFloatTextureSpec(maxNy, maxNx, maxNz,
				BACKEND_TEXTURE_LINEAR, BACKEND_TEXTURE_DEFAULT_FLAGS);
			// Created empty, since the very first upload may already be a band
			// TYPE6_FORCE_TEX_FAIL=2 makes the creation fail, for testing the error path
			if (forceTexFail6 == 2)
#if defined(HIP)
				status = hipErrorNotSupported;
#else
				status = CUDA_ERROR_NOT_SUPPORTED;
#endif
			else
				status = createCudaTexture3DEmpty(d_rotI[texSlot], rotArray[texSlot], arraySpec);
			if (status != CUDA_SUCCESS) {
				// Nothing was created (see createCudaTexture3DEmpty), and no rotation reads the slot from now on (rotImageReady)
				type6Error = true;
				getErrorString(status);
#if defined(HIP)
				(void)hipGetLastError();
#endif
				mexPrintBase("Failed to create the rotation image of the SPECT projector type 6 (%d x %d x %d voxels, linear filtering), the projection is stopped. ", maxNx, maxNy, maxNz);
				mexPrint("Set options.useImages = false to use buffers instead\n");
				return -1;
			}
			rotTexInit[texSlot] = true;
		}
		// The copy follows the source, not the array, so that only the band is transferred
		// The band is win.srcNxB planes wide, which is the row length of the source, and goes to x = win.srcX
		const size_t bandX = win.srcNxB <= 0 ? static_cast<size_t>(win.srcNx) : static_cast<size_t>(win.srcNxB);
		const auto copySpec = cudaFloatTextureSpec(win.srcNyFull, bandX, win.srcNzFull,
			BACKEND_TEXTURE_LINEAR, BACKEND_TEXTURE_DEFAULT_FLAGS);
		const size_t bandY = win.srcNy <= 0 ? static_cast<size_t>(win.srcNyFull) : static_cast<size_t>(win.srcNy);
		const size_t bandZ = win.srcNz <= 0 ? static_cast<size_t>(win.srcNzFull) : static_cast<size_t>(win.srcNz);
		status = copyCudaArray3DFromDevice(rotArray[texSlot], reinterpret_cast<CUdeviceptr>(input), copySpec,
			bandY, bandZ, static_cast<size_t>(win.srcY), static_cast<size_t>(win.srcZ), CLCommandQueue[0], static_cast<size_t>(win.srcX));
		if (status != CUDA_SUCCESS)
			type6Error = true;
		CUDA_CHECK(status, "Image copy failed\n", -1);
		return 0;
	}

	inline void releaseRotTex() {
		for (int kk = 0; kk < rotSlotsType6; kk++) {
			if (rotTexInit[kk]) {
				getErrorString(cuTexObjectDestroy(d_rotI[kk]));
				getErrorString(cuArrayDestroy(rotArray[kk]));
				rotTexInit[kk] = false;
			}
		}
	}
#endif // END CUDA
	};
