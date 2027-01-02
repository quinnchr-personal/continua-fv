#include "fv/limiter.hpp"

#include <gtest/gtest.h>

TEST(Limiter, Minmod) {
    EXPECT_DOUBLE_EQ(continua::minmod(1.0, 2.0), 1.0);
    EXPECT_DOUBLE_EQ(continua::minmod(2.0, 1.0), 1.0);
    EXPECT_DOUBLE_EQ(continua::minmod(1.0, -2.0), 0.0);
    EXPECT_DOUBLE_EQ(continua::minmod(-1.0, 2.0), 0.0);
    EXPECT_DOUBLE_EQ(continua::minmod(-1.0, -2.0), -1.0);
    EXPECT_DOUBLE_EQ(continua::minmod(0.0, 1.0), 0.0);
}
