// Shared text-parsing helpers for summary-data readers.

#pragma once

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>

#include <sys/stat.h>
#include <unistd.h>

#include "infra/string_utils.hpp"

namespace smr {

using string_utils::to_upper;

bool is_na(const std::string& val);

inline bool is_sep_char(char ch) {
  return ch == ' ' || ch == '\t' || ch == ',' || ch == '\n' || ch == '\r';
}

inline int split_tokens_view(const char* line, std::string_view* tokens, int max_tokens) {
  int count = 0;
  const char* p = line;
  while (*p != '\0') {
    while (*p != '\0' && is_sep_char(*p)) ++p;
    if (*p == '\0') break;
    const char* start = p;
    while (*p != '\0' && !is_sep_char(*p)) ++p;
    if (count < max_tokens) {
      tokens[count] = std::string_view(start, static_cast<std::size_t>(p - start));
    }
    ++count;
  }
  return count;
}

inline bool is_na_view(std::string_view s) {
  return s.size() == 2 && (s[0] == 'N' || s[0] == 'n') && (s[1] == 'A' || s[1] == 'a');
}

inline double parse_double_view(std::string_view s) {
  char tmp[128];
  const std::size_t len = s.size() < sizeof(tmp) - 1 ? s.size() : sizeof(tmp) - 1;
  std::memcpy(tmp, s.data(), len);
  tmp[len] = '\0';
  return std::strtod(tmp, nullptr);
}

inline int parse_int_view(std::string_view s) {
  char tmp[64];
  const std::size_t len = s.size() < sizeof(tmp) - 1 ? s.size() : sizeof(tmp) - 1;
  std::memcpy(tmp, s.data(), len);
  tmp[len] = '\0';
  return std::atoi(tmp);
}

inline std::string to_upper_string(std::string_view s) {
  std::string out(s);
  to_upper(out);
  return out;
}

inline std::size_t estimate_lines_from_file(FILE* fp, std::size_t avg_bytes_per_line) {
  if (fp == nullptr || avg_bytes_per_line == 0) return 0;
  // Only regular files have a byte length usable for line-count estimation.
  struct stat st {};
  if (::fstat(::fileno(fp), &st) != 0 || !S_ISREG(st.st_mode) || st.st_size <= 0) return 0;
  const long cur = std::ftell(fp);
  if (cur < 0 || st.st_size <= cur) return 0;
  return static_cast<std::size_t>(st.st_size - cur) / avg_bytes_per_line + 16;
}

// fopen() accepts a directory, but every read(2) on it fails with EISDIR, so such a stream
// holds no lines. The readers skip it instead of seeking, reserving for or reading it; the
// empty result then surfaces through the caller's own diagnostics.
inline bool is_directory_stream(FILE* fp) {
#if defined(__linux__) || defined(__APPLE__)
  struct stat st;
  return fstat(fileno(fp), &st) == 0 && S_ISDIR(st.st_mode);
#else
  return false;
#endif
}
}  // namespace smr
