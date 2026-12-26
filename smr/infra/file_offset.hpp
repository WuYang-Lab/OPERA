#pragma once

#include <cstdint>
#include <cstdio>

namespace smr {
// Windows long is 32 bits even in 64-bit programs. BESD and BLD offsets
// must stay 64-bit when a dataset is larger than 2 GiB.
inline int seek_file(FILE* file, std::int64_t offset, int origin) {
#ifdef _WIN32
  return _fseeki64(file, offset, origin);
#else
  return fseeko(file, offset, origin);
#endif
}

inline std::int64_t tell_file(FILE* file) {
#ifdef _WIN32
  return _ftelli64(file);
#else
  return ftello(file);
#endif
}
}  // namespace smr
