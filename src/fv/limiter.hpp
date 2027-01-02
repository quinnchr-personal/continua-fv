#pragma once

#include <cmath>

namespace continua {

/// Of two slopes, the one closer to zero, or 0 if their signs differ.
inline double minmod(double a, double b) {
    if (a * b < 0)
        return 0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

} // namespace continua
