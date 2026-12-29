// The small part of OpenCL that SOMatic uses, found when the program runs.
//
// The few types and numbers below come from the OpenCL standard. Declaring
// them here means that building SOMatic needs no OpenCL headers or libraries.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace somatic::cl {

using Handle = void*;

class Device {
public:
    explicit Device(Handle id);
    Handle id() const { return id_; }
    const std::string& name() const { return name_; }
    bool isGpu() const { return isGpu_; }
    bool hasDoubles() const { return hasDoubles_; }
    uint64_t memory() const { return memory_; }
    uint64_t maxAllocation() const { return maxAllocation_; }
    size_t maxWorkGroupSize() const { return maxWorkGroupSize_; }

private:
    Handle id_;
    std::string name_;
    bool isGpu_, hasDoubles_;
    uint64_t memory_, maxAllocation_;
    size_t maxWorkGroupSize_;
};

// Every OpenCL device on this computer. Throws an Error without a library.
std::vector<Device> devices();

using Buffer = std::shared_ptr<void>;

// Memory that each work-group gets for itself.
struct Local {
    size_t bytes;
};

class Kernel {
public:
    explicit Kernel(std::shared_ptr<void> handle) : handle_(std::move(handle)) {}
    Handle get() const { return handle_.get(); }

    template <typename... Values>
    void setAll(const Values&... values) {
        unsigned index = 0;
        (set(index++, values), ...);
    }

private:
    std::shared_ptr<void> handle_;

    void setBytes(unsigned index, size_t bytes, const void* value);
    void set(unsigned index, const Buffer& buffer) {
        const Handle handle = buffer.get();
        setBytes(index, sizeof handle, &handle);
    }
    void set(unsigned index, const Local& local) { setBytes(index, local.bytes, nullptr); }
    template <typename Number>
    void set(unsigned index, const Number& number) {
        setBytes(index, sizeof number, &number);
    }
};

// One device with its queue of work, which runs in order.
class Context {
public:
    explicit Context(Device device);

    const Device& device() const { return device_; }
    void build(const char* source, const std::string& flags);
    Kernel kernel(const char* name) const;
    void run(const Kernel& kernel, const std::vector<size_t>& global, const std::vector<size_t>& local);
    void flush();
    void finish();

    template <typename T>
    Buffer upload(const std::vector<T>& values) {
        return createBuffer(values.size() * sizeof(T), values.data());
    }
    template <typename T>
    void overwrite(const Buffer& buffer, const std::vector<T>& values) {
        write(buffer, values.size() * sizeof(T), values.data());
    }
    template <typename T>
    void download(const Buffer& buffer, std::vector<T>& values) {
        read(buffer, values.size() * sizeof(T), values.data());
    }

private:
    Device device_;
    std::shared_ptr<void> context_, queue_, program_;

    Buffer createBuffer(size_t bytes, const void* values);
    void write(const Buffer& buffer, size_t bytes, const void* values);
    void read(const Buffer& buffer, size_t bytes, void* values);
};

}  // namespace somatic::cl
