#include "physics/burgers.hpp"

#include <gtest/gtest.h>

// Equal states on both sides give the exact flux.
TEST(Burgers, RusanovIsConsistent) {
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(2.0, 2.0, 1.0), 2.0);
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(2.0, 2.0, -1.0), -2.0);
}

TEST(Burgers, RusanovIsConservative) {
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(1.0, 0.0, 1.0),
                     -continua::rusanov_flux(0.0, 1.0, -1.0));
}

TEST(Burgers, RusanovKnownValues) {
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(1.0, 0.0, 1.0), 0.75);
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(0.0, -1.0, 1.0), 0.75);
    EXPECT_DOUBLE_EQ(continua::rusanov_flux(1.0, -2.0, 1.0), 4.25);
}

TEST(Burgers, DiffusiveFlux) {
    EXPECT_DOUBLE_EQ(continua::diffusive_flux(1.0, 0.0, 0.5, 0.1), 0.2);
    EXPECT_DOUBLE_EQ(continua::diffusive_flux(0.0, 1.0, 0.5, 0.1), -0.2);
}

// When both sides have the same value u, the flux is u^2 / 2 * n, so its two
// derivatives add up to u * n.
TEST(Burgers, RusanovDerivativesAreConsistent) {
    for (const double n : {1.0, -1.0}) {
        for (const double u : {2.0, 0.0, -2.0}) {
            SCOPED_TRACE(testing::Message() << "u = " << u << ", n = " << n);
            const continua::FluxDerivatives d = continua::rusanov_flux_derivatives(u, u, n);
            EXPECT_DOUBLE_EQ(d.dL + d.dR, u * n);
        }
    }
}

TEST(Burgers, RusanovDerivativesKnownValues) {
    const continua::FluxDerivatives positive = continua::rusanov_flux_derivatives(2.0, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(positive.dL, 2.5);
    EXPECT_DOUBLE_EQ(positive.dR, -0.5);

    // the larger |u| is negative
    const continua::FluxDerivatives mixed = continua::rusanov_flux_derivatives(-2.0, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(mixed.dL, 1.5);
    EXPECT_DOUBLE_EQ(mixed.dR, -0.5);
}

// Compare with central differences of the flux itself. The values are chosen so
// that |uL| and |uR| always differ: where they are equal the flux has a kink.
TEST(Burgers, RusanovDerivativesMatchDifferences) {
    const double eps = 1e-4;
    for (const double n : {1.0, -1.0}) {
        for (const double uL : {2.0, 0.5, -0.5, -2.0}) {
            for (const double uR : {1.5, 1.0, -1.0, -1.5}) {
                SCOPED_TRACE(testing::Message()
                             << "uL = " << uL << ", uR = " << uR << ", n = " << n);
                const double dL = (continua::rusanov_flux(uL + eps, uR, n) -
                                   continua::rusanov_flux(uL - eps, uR, n)) /
                                  (2.0 * eps);
                const double dR = (continua::rusanov_flux(uL, uR + eps, n) -
                                   continua::rusanov_flux(uL, uR - eps, n)) /
                                  (2.0 * eps);
                const continua::FluxDerivatives d = continua::rusanov_flux_derivatives(uL, uR, n);
                EXPECT_NEAR(d.dL, dL, 1e-9);
                EXPECT_NEAR(d.dR, dR, 1e-9);
            }
        }
    }
}

TEST(Burgers, DiffusiveFluxDerivatives) {
    const continua::FluxDerivatives d = continua::diffusive_flux_derivatives(0.5, 0.1);
    EXPECT_DOUBLE_EQ(d.dL, 0.2);
    EXPECT_DOUBLE_EQ(d.dR, -0.2);
}
