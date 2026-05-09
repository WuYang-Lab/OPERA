#pragma once

#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace fmt {
namespace detail {
template <typename T>
std::string to_string_any(T&& value) {
  std::ostringstream oss;
  oss << std::forward<T>(value);
  return oss.str();
}

inline void collect_args(std::vector<std::string>&) {}

template <typename T, typename... Args>
void collect_args(std::vector<std::string>& out, T&& value, Args&&... args) {
  out.push_back(to_string_any(std::forward<T>(value)));
  collect_args(out, std::forward<Args>(args)...);
}

inline std::string vformat(const std::string& pattern, const std::vector<std::string>& args) {
  std::string out;
  out.reserve(pattern.size() + args.size() * 8);
  std::size_t arg_idx = 0;
  for (std::size_t i = 0; i < pattern.size(); ++i) {
    if (pattern[i] == '{' && i + 1 < pattern.size()) {
      std::size_t end = pattern.find('}', i + 1);
      if (end != std::string::npos) {
        if (arg_idx < args.size()) out += args[arg_idx++];
        i = end;
        continue;
      }
    }
    out += pattern[i];
  }
  return out;
}
}  // namespace detail

template <typename... Args>
std::string format(const std::string& pattern, Args&&... args) {
  std::vector<std::string> packed;
  packed.reserve(sizeof...(Args));
  detail::collect_args(packed, std::forward<Args>(args)...);
  return detail::vformat(pattern, packed);
}

template <typename... Args>
void print(const std::string& pattern, Args&&... args) {
  std::cout << format(pattern, std::forward<Args>(args)...);
}

template <typename... Args>
void println(const std::string& pattern, Args&&... args) {
  std::cout << format(pattern, std::forward<Args>(args)...) << std::endl;
}
}  // namespace fmt
