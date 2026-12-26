#include "infra/mmap_read.hpp"

#include <cerrno>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <string>

#ifdef _WIN32
#include <windows.h>
#endif

void MappedFile::unmap() {
  if (!addr_) return;
#ifdef _WIN32
  UnmapViewOfFile(addr_);
#else
  munmap(addr_, size_);
#endif
  addr_ = nullptr;
  size_ = 0;
}

MappedFile mmap_file(const char* filename) {
  std::string filename_str = filename;
  MappedFile mapped_file(filename_str);
#ifdef _WIN32
  HANDLE file = CreateFileA(filename, GENERIC_READ, FILE_SHARE_READ, nullptr, OPEN_EXISTING,
                            FILE_ATTRIBUTE_NORMAL, nullptr);
  if (file == INVALID_HANDLE_VALUE) {
    fprintf(stderr, "open file failed, path=%s", filename);
    return mapped_file;
  }
  LARGE_INTEGER size;
  if (!GetFileSizeEx(file, &size) || size.QuadPart <= 0 || size.QuadPart % sizeof(float) != 0) {
    CloseHandle(file);
    fprintf(stderr, "invalid file size, path=%s", filename);
    return mapped_file;
  }
  HANDLE mapping = CreateFileMappingA(file, nullptr, PAGE_READONLY, 0, 0, nullptr);
  CloseHandle(file);
  if (!mapping) return mapped_file;
  void* mapped_addr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0);
  CloseHandle(mapping);
  if (!mapped_addr) return mapped_file;
  const auto filesize = static_cast<size_t>(size.QuadPart);
#else
  int fd = open(filename, O_RDONLY);
  if (fd == -1) {
    fprintf(stderr, "open file failed, path=%s", filename);
    return mapped_file;
  }

  struct stat st;
  if (fstat(fd, &st) == -1) {
    close(fd);
    fprintf(stderr, "failed to get file size, path=%s, err=%s", filename, strerror(errno));
    return mapped_file;
  }
  size_t filesize = st.st_size;

  if (filesize % sizeof(float) != 0) {
    close(fd);
    fputs("file size is not a multiple of sizeof(float)!", stderr);
    return mapped_file;
  }

  void* mapped_addr = mmap(nullptr, filesize, PROT_READ, MAP_PRIVATE, fd, 0);

  close(fd);

  if (mapped_addr == MAP_FAILED) {
    fprintf(stderr, "failed to mmap file, path=%s", filename);
    return mapped_file;
  }

  madvise(mapped_addr, filesize, MADV_SEQUENTIAL | MADV_WILLNEED);

#endif
  mapped_file.addr_ = mapped_addr;
  mapped_file.size_ = filesize;

  return mapped_file;
}
