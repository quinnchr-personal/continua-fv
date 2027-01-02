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
    return -nu * (uR - uL) / distance;
}

/// Derivatives of a face flux with respect to the owner's value, dL, and the
/// neighbor's, dR.
struct FluxDerivatives {
    double dL;
    double dR;
};

/// Derivatives of diffusive_flux. They do not depend on u, because that flux is
/// linear in u.
inline FluxDerivatives diffusive_flux_derivatives(double distance, double nu) {
    const double dL = nu / distance;
    const double dR = -nu / distance;
    return {dL, dR};
}

/// Derivatives of rusanov_flux. That flux has a kink where |uL| = |uR|, and
/// there the wave speed is taken to be the neighbor's.
inline FluxDerivatives rusanov_flux_derivatives(double uL, double uR, double n) {
    const bool left_is_faster = burgers_wave_speed(uL) > burgers_wave_speed(uR);
    const double sign = std::copysign(1.0, left_is_faster ? uL : uR);

    const double dL = 0.5 * uL * n + sign * (left_is_faster ? uL - 0.5 * uR : 0.5 * uR);
    const double dR = 0.5 * uR * n + sign * (left_is_faster ? -0.5 * uL : 0.5 * uL - uR);
    return {dL, dR};
}

} // namespace continua
