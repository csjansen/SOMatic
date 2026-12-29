#include "opencl_api.hpp"

#include <dlfcn.h>

#include "text.hpp"

namespace somatic::cl {
namespace {

// Numbers fixed by the OpenCL standard.
constexpr uint64_t kAnyDevice = 0xFFFFFFFF, kGpuDevice = 1 << 2;
constexpr uint64_t kReadWrite = 1 << 0, kCopyHostMemory = 1 << 5;
constexpr unsigned kDeviceType = 0x1000, kMaxWorkGroupSize = 0x1004, kMaxAllocation = 0x1010, kGlobalMemory = 0x101F,
                   kDeviceName = 0x102B, kDeviceExtensions = 0x1030, kBuildLog = 0x1183;

struct Library {
#define SOMATIC_CL(result, name, ...) result (*name)(__VA_ARGS__) = load<result (*)(__VA_ARGS__)>("cl" #name)
    void* handle = open();
    SOMATIC_CL(int, GetPlatformIDs, unsigned, Handle*, unsigned*);
    SOMATIC_CL(int, GetDeviceIDs, Handle, uint64_t, unsigned, Handle*, unsigned*);
    SOMATIC_CL(int, GetDeviceInfo, Handle, unsigned, size_t, void*, size_t*);
    SOMATIC_CL(Handle, CreateContext, const intptr_t*, unsigned, const Handle*, void*, void*, int*);
    SOMATIC_CL(Handle, CreateCommandQueue, Handle, Handle, uint64_t, int*);
    SOMATIC_CL(Handle, CreateProgramWithSource, Handle, unsigned, const char**, const size_t*, int*);
    SOMATIC_CL(int, BuildProgram, Handle, unsigned, const Handle*, const char*, void*, void*);
    SOMATIC_CL(int, GetProgramBuildInfo, Handle, Handle, unsigned, size_t, void*, size_t*);
    SOMATIC_CL(Handle, CreateKernel, Handle, const char*, int*);
    SOMATIC_CL(int, SetKernelArg, Handle, unsigned, size_t, const void*);
    SOMATIC_CL(Handle, CreateBuffer, Handle, uint64_t, size_t, void*, int*);
    SOMATIC_CL(int, EnqueueWriteBuffer, Handle, Handle, unsigned, size_t, size_t, const void*, unsigned, const Handle*, Handle*);
    SOMATIC_CL(int, EnqueueReadBuffer, Handle, Handle, unsigned, size_t, size_t, void*, unsigned, const Handle*, Handle*);
    SOMATIC_CL(int, EnqueueNDRangeKernel, Handle, Handle, unsigned, const size_t*, const size_t*, const size_t*, unsigned,
               const Handle*, Handle*);
    SOMATIC_CL(int, Flush, Handle);
    SOMATIC_CL(int, Finish, Handle);
    SOMATIC_CL(int, ReleaseContext, Handle);
    SOMATIC_CL(int, ReleaseCommandQueue, Handle);
    SOMATIC_CL(int, ReleaseProgram, Handle);
    SOMATIC_CL(int, ReleaseKernel, Handle);
    SOMATIC_CL(int, ReleaseMemObject, Handle);
#undef SOMATIC_CL

private:
    static void* open() {
        for (const char* name : {"libOpenCL.so.1", "libOpenCL.so", "OpenCL.dll", "/System/Library/Frameworks/OpenCL.framework/OpenCL"})
            if (void* handle = dlopen(name, RTLD_NOW | RTLD_LOCAL)) return handle;
        throw Error("No OpenCL library found. Install your graphics driver, or leave out -Device gpu to train on the processor");
    }
    template <typename Function>
    Function load(const char* name) {
        void* symbol = dlsym(handle, name);
        if (!symbol) throw Error(std::string("The OpenCL library has no ") + name);
        return reinterpret_cast<Function>(symbol);
    }
};

const Library& library() {
    static const Library loaded;
    return loaded;
}

void check(int status, const char* action) {
    if (status != 0) throw Error(std::string("The GPU could not ") + action + " (OpenCL error " + std::to_string(status) + ")");
}

template <typename T>
T deviceNumber(Handle id, unsigned what) {
    T value{};
    check(library().GetDeviceInfo(id, what, sizeof value, &value, nullptr), "describe itself");
    return value;
}

std::string deviceText(Handle id, unsigned what) {
    size_t size = 0;
    check(library().GetDeviceInfo(id, what, 0, nullptr, &size), "describe itself");
    std::string value(size, '\0');
    check(library().GetDeviceInfo(id, what, size, &value[0], nullptr), "describe itself");
    return value.c_str();
}

}  // namespace

Device::Device(Handle id)
    : id_(id), name_(deviceText(id, kDeviceName)), isGpu_(deviceNumber<uint64_t>(id, kDeviceType) & kGpuDevice),
      hasDoubles_(deviceText(id, kDeviceExtensions).find("cl_khr_fp64") != std::string::npos),
      memory_(deviceNumber<uint64_t>(id, kGlobalMemory)), maxAllocation_(deviceNumber<uint64_t>(id, kMaxAllocation)),
      maxWorkGroupSize_(deviceNumber<size_t>(id, kMaxWorkGroupSize)) {}

std::vector<Device> devices() {
    std::vector<Device> found;
    unsigned platformCount = 0;
    if (library().GetPlatformIDs(0, nullptr, &platformCount) != 0) return found;
    std::vector<Handle> platforms(platformCount);
    library().GetPlatformIDs(platformCount, platforms.data(), nullptr);
    for (const Handle platform : platforms) {
        unsigned count = 0;
        if (library().GetDeviceIDs(platform, kAnyDevice, 0, nullptr, &count) != 0) continue;
        std::vector<Handle> ids(count);
        library().GetDeviceIDs(platform, kAnyDevice, count, ids.data(), nullptr);
        for (const Handle id : ids) found.emplace_back(id);
    }
    return found;
}

void Kernel::setBytes(unsigned index, size_t bytes, const void* value) {
    check(library().SetKernelArg(handle_.get(), index, bytes, value), "accept its settings");
}

Context::Context(Device device) : device_(std::move(device)) {
    int status = 0;
    const Handle id = device_.id();
    context_ = {library().CreateContext(nullptr, 1, &id, nullptr, nullptr, &status), library().ReleaseContext};
    check(status, "start");
    queue_ = {library().CreateCommandQueue(context_.get(), id, 0, &status), library().ReleaseCommandQueue};
    check(status, "start its queue");
}

void Context::build(const char* source, const std::string& flags) {
    int status = 0;
    const Handle id = device_.id();
    program_ = {library().CreateProgramWithSource(context_.get(), 1, &source, nullptr, &status), library().ReleaseProgram};
    check(status, "load the program");
    if (library().BuildProgram(program_.get(), 1, &id, flags.c_str(), nullptr, nullptr) != 0) {
        size_t size = 0;
        library().GetProgramBuildInfo(program_.get(), id, kBuildLog, 0, nullptr, &size);
        std::string log(size, '\0');
        library().GetProgramBuildInfo(program_.get(), id, kBuildLog, size, &log[0], nullptr);
        throw Error("The GPU's driver could not build the program:\n" + log);
    }
}

Kernel Context::kernel(const char* name) const {
    int status = 0;
    std::shared_ptr<void> handle(library().CreateKernel(program_.get(), name, &status), library().ReleaseKernel);
    check(status, "find a kernel");
    return Kernel(std::move(handle));
}

void Context::run(const Kernel& kernel, const std::vector<size_t>& global, const std::vector<size_t>& local) {
    check(library().EnqueueNDRangeKernel(queue_.get(), kernel.get(), unsigned(global.size()), nullptr, global.data(),
                                         local.empty() ? nullptr : local.data(), 0, nullptr, nullptr),
          "run a kernel");
}

void Context::flush() { check(library().Flush(queue_.get()), "continue"); }
void Context::finish() { check(library().Finish(queue_.get()), "finish its work"); }

Buffer Context::createBuffer(size_t bytes, const void* values) {
    int status = 0;
    Buffer buffer(library().CreateBuffer(context_.get(), kReadWrite | kCopyHostMemory, bytes, const_cast<void*>(values), &status),
                  library().ReleaseMemObject);
    check(status, "reserve memory");
    return buffer;
}

void Context::write(const Buffer& buffer, size_t bytes, const void* values) {
    check(library().EnqueueWriteBuffer(queue_.get(), buffer.get(), 1, 0, bytes, values, 0, nullptr, nullptr), "receive data");
}

void Context::read(const Buffer& buffer, size_t bytes, void* values) {
    check(library().EnqueueReadBuffer(queue_.get(), buffer.get(), 1, 0, bytes, values, 0, nullptr, nullptr), "return data");
}

}  // namespace somatic::cl
