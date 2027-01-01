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
