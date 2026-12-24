#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>

#if defined(__linux__) || defined(__APPLE__)
  #include <fcntl.h>     // open
  #include <sys/mman.h>  // mmap
  #include <sys/stat.h>  // fstat
  #include <unistd.h>    // close
#endif

class MappedFile {
 public:
  MappedFile() = default;
  explicit MappedFile(std::string filename) : MappedFile() { filename_ = std::move(filename); }

  bool valid() { return addr_ != nullptr && size_ != 0; }

  template <typename T>
  T offset(size_t n_bytes) {
    return reinterpret_cast<T>(reinterpret_cast<uint8_t*>(addr_) + n_bytes);
  }

  template <typename T>
  T read_from(size_t offset) {
    T value{};
    std::memcpy(&value, static_cast<const uint8_t*>(addr_) + offset, sizeof(T));
    return value;
  }

  template <typename T>
  void read_array(T* destination, size_t offset, size_t count) {
    std::memcpy(destination, static_cast<const uint8_t*>(addr_) + offset, count * sizeof(T));
  }

  size_t size() { return size_; }
  [[nodiscard]] const std::string& filename() const { return filename_; }

  void unmap() {
    if (addr_ != nullptr && size_ != 0) {
      munmap(addr_, size_);
    }
    addr_ = nullptr;
    size_ = 0;
  }

  friend MappedFile mmap_file(const char* filename);

 private:
  void* addr_ = nullptr;
  size_t size_ = 0;
  std::string filename_;
};

MappedFile mmap_file(const char* filename);
