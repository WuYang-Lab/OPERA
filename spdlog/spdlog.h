#pragma once

#include <iostream>
#include <string>
#include <utility>

#include <fmt/base.h>

namespace spdlog {
inline void set_pattern(const std::string&) {}

template <typename... Args>
void info(const std::string& pattern, Args&&... args) {
  std::cout << fmt::format(pattern, std::forward<Args>(args)...) << std::endl;
}
}  // namespace spdlog
