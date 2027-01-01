#pragma once
#include <algorithm>
#include <cmath>

namespace continua {

/// Burgers flux, u^2 / 2.
inline double burgers_flux(double u) {
    return 0.5 * u * u;
}

/// Speed at which waves travel in Burgers' equation, |u|.
inline double burgers_wave_speed(double u) {
    return std::abs(u);
}

/// Rusanov flux out of the owner cell. uL is the owner's value, uR the
/// neighbor's, and n the x component of the face normal, +1 or -1.
inline double rusanov_flux(double uL, double uR, double n) {

    const double s = std::max(burgers_wave_speed(uL), burgers_wave_speed(uR));
    const double average = 0.5 * (burgers_flux(uL) + burgers_flux(uR)) * n;
    const double dissipation = 0.5 * s * (uR - uL);
    return average - dissipation;
}

/// Diffusive flux out of the owner cell, -nu du/dn. distance is the distance
/// between the two cell centroids, always positive.
inline double diffusive_flux(double uL, double uR, double distance, double nu) {
    // yours: one line
    return -nu * (uR - uL) / distance;
}

} // namespace continua