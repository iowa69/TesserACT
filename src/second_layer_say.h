// A line of the second layer's log, made as printf does.
#pragma once

#include <cstdarg>
#include <cstdio>
#include <string>

namespace ts {
namespace secondlayer {

#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 1, 2)))
#endif
inline std::string say(const char* format, ...) {
    va_list a, b;
    va_start(a, format);
    va_copy(b, a);
    const int n = std::vsnprintf(nullptr, 0, format, a);
    va_end(a);
    std::string s(n > 0 ? static_cast<size_t>(n) + 1 : 1, '\0');
    std::vsnprintf(&s[0], s.size(), format, b);
    va_end(b);
    s.pop_back();
    return s;
}

}  // namespace secondlayer
}  // namespace ts
