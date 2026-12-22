#include <gtest/gtest.h>
#include <cmath>
#include <AMReX_REAL.H>

/// Round-off tolerance of the build precision: 1e-12 in double, 1e-5 in single.
static constexpr double TOL = (sizeof(amrex::Real) == 8) ? 1e-12 : 1e-5;

#include "ERF_PrescribedFire.H"

/**
 * @file ERF_GTestPrescribedFire.cpp
 * @brief The prescribed rate of spread (constant, linear gradient, floor) and
 *        the prescribed heat-flux disc and its time window.
 */

TEST(PrescribedFire, ConstantRate)
{
    for (const amrex::Real x : {amrex::Real(-50.0), amrex::Real(0.0), amrex::Real(125.0)}) {
        EXPECT_NEAR(prescribed_ros_at(0.75, 0.0, 0.0, 10.0, 20.0, 0.0, x, 3.0 * x), 0.75, TOL);
    }
}

TEST(PrescribedFire, LinearGradientAndFloor)
{
    // R = 1 + 0.004 (x - 200) - 0.002 (y - 100)
    const amrex::Real R = prescribed_ros_at(1.0, 0.004, -0.002, 200.0, 100.0, 0.0, 300.0, 150.0);
    EXPECT_NEAR(R, 1.0 + 0.4 - 0.1, 1e3 * TOL);
    // far down the gradient the rate is floored, and never negative
    EXPECT_NEAR(prescribed_ros_at(1.0, 0.004, 0.0, 200.0, 0.0, 0.05, -300.0, 0.0), 0.05, TOL);
    EXPECT_NEAR(prescribed_ros_at(1.0, 0.004, 0.0, 200.0, 0.0, 0.0, -300.0, 0.0), 0.0, TOL);
    EXPECT_NEAR(prescribed_ros_at(1.0, 0.004, 0.0, 200.0, 0.0, -1.0, -300.0, 0.0), 0.0, TOL);
}

TEST(PrescribedFire, HeatFluxDiscAndWindow)
{
    const amrex::Real q = 5.0e4, cx = 800.0, cy = 700.0, r = 100.0;
    // inside the disc, on its edge, outside
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 0.0, -1.0, 850.0, 700.0, 10.0), q, TOL * q);
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 0.0, -1.0, 900.0, 700.0, 10.0), q, TOL * q);
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 0.0, -1.0, 880.0, 780.0, 10.0), 0.0, TOL);
    // before start, at and after end, and never switched off
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 60.0, 120.0, cx, cy, 59.0), 0.0, TOL);
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 60.0, 120.0, cx, cy, 60.0), q, TOL * q);
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 60.0, 120.0, cx, cy, 120.0), 0.0, TOL);
    EXPECT_NEAR(prescribed_heat_flux_at(q, cx, cy, r, 60.0, -1.0, cx, cy, 1.0e6), q, TOL * q);
    // off when the flux is not positive
    EXPECT_NEAR(prescribed_heat_flux_at(0.0, cx, cy, r, 0.0, -1.0, cx, cy, 10.0), 0.0, TOL);
}

TEST(PrescribedFire, HeatFluxBandGeometry)
{
    // Band moving east (+x) from the line x = 100, centred on y = 500, 400 m long,
    // 50 m flaming depth, 0.5 m/s, no tail or ramp.
    const amrex::Real q = 6.0e4, x0 = 100.0, y0 = 500.0, nx = 1.0, ny = 0.0;
    const amrex::Real L = 400.0, D = 50.0, U = 0.5;
    auto f = [&](amrex::Real x, amrex::Real y, amrex::Real t) {
        return prescribed_band_flux_at(q, x0, y0, nx, ny, L, D, U, 0.0, 0.0, 0.0, 0.0, -1.0, x, y, t);
    };
    // at t = 200 s the edge is at x = 200: flaming zone 150 <= x <= 200
    EXPECT_NEAR(f(199.0, 500.0, 200.0), q, TOL * q);
    EXPECT_NEAR(f(151.0, 650.0, 200.0), q, TOL * q);
    EXPECT_NEAR(f(201.0, 500.0, 200.0), 0.0, TOL);      // ahead of the edge
    EXPECT_NEAR(f(140.0, 500.0, 200.0), 0.0, TOL);      // behind the flaming zone, no tail
    EXPECT_NEAR(f( 99.0, 500.0, 2.0),   0.0, TOL);      // behind the start line
    EXPECT_NEAR(f(180.0, 710.0, 200.0), 0.0, TOL);      // beyond the band's length
    EXPECT_NEAR(f(180.0, 500.0, -1.0),  0.0, TOL);      // before the start
}

TEST(PrescribedFire, HeatFluxBandDirectionTailRamp)
{
    // Band moving north (+y) from y = 0: n = (0, 1); tail 100 m with ratio 0.2; ramp 100 s
    const amrex::Real q = 1.0e5, L = 1000.0, D = 20.0, U = 1.0, tl = 100.0, tr = 0.2;
    auto f = [&](amrex::Real x, amrex::Real y, amrex::Real t, amrex::Real ramp) {
        return prescribed_band_flux_at(q, 0.0, 0.0, 0.0, 1.0, L, D, U, tl, tr, ramp, 0.0, -1.0, x, y, t);
    };
    // t = 300: edge at y = 300, flaming 280..300, tail behind
    EXPECT_NEAR(f(0.0, 290.0, 300.0, 0.0), q, TOL * q);
    EXPECT_NEAR(f(0.0, 180.0, 300.0, 0.0), q * tr * std::exp(-1.0), 1e3 * TOL * q);   // 100 m behind the flaming zone
    EXPECT_NEAR(f(0.0, 310.0, 300.0, 0.0), 0.0, TOL);
    // ramp: half the flux at t = 50 s
    EXPECT_NEAR(f(0.0, 40.0, 50.0, 100.0), 0.5 * q, 1e3 * TOL * q);
    // switched off at t_end
    EXPECT_NEAR(prescribed_band_flux_at(q, 0.0, 0.0, 0.0, 1.0, L, D, U, tl, tr, 0.0, 0.0, 250.0, 0.0, 240.0, 300.0), 0.0, TOL);
}

TEST(PrescribedFire, HeatFluxBandEnergyPerArea)
{
    // Time integral at one point = q (D + tr * tl) / U (no ramp): sum over a fine step
    const amrex::Real q = 5.0e4, D = 30.0, U = 0.6, tl = 60.0, tr = 0.3, dt = 0.01;
    double E = 0.0;
    for (int n = 0; n < 200000; ++n) {
        const amrex::Real t = (n + 0.5) * dt;
        E += prescribed_band_flux_at(q, 0.0, 0.0, 1.0, 0.0, 1000.0, D, U, tl, tr, 0.0, 0.0, -1.0, 120.0, 0.0, t) * dt;
    }
    const double expect = q * (D + tr * tl * (1.0 - std::exp(-(2000.0 * U - 120.0 - D) / tl))) / U;
    EXPECT_NEAR(E / expect, 1.0, (sizeof(amrex::Real) == 8) ? 1e-3 : 2e-3);
}
