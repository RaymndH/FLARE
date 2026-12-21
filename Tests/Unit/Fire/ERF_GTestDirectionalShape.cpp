#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

/// Relative round-off tolerance of the build precision.
static constexpr double REL = (sizeof(amrex::Real) == 8) ? 1e-10 : 1e-4;

#include "ERF_FireParams.H"   // ERF_CheneyGouldModel.H reads FireParams without including it
#include "ERF_DirectionalRos.H"

/**
 * @file ERF_GTestDirectionalShape.cpp
 * @brief The two shapes of the directional rate. For a peaked wind factor the
 *        Wulff shape of the projection, which is what the level set spreads
 *        from a point, falls short of the projection's own head rate; the
 *        ellipse built from the same model keeps the model's head, back and
 *        flank rates, is its own Wulff shape, and adds misaligned wind and
 *        slope as vectors.
 */

namespace {

/// Rothermel coefficients close to fuel model 1 at 5.5 % moisture, with the
/// wind cap lifted so the wind factor is a pure power law.
DirectionalRosState rothermel_state ()
{
    DirectionalRosState st;
    st.model = DIRECTIONAL_ROS_ROTHERMEL;
    st.rc = RothermelComputed{};
    st.rc.R0           = 0.0239;
    st.rc.C            = 5.4e-5;
    st.rc.B            = 2.07;
    st.rc.beta_ratio_E = 1.32;
    st.rc.beta         = 0.0010625;
    st.rc.phi_s_const  = 41.1;
    st.rc.U_max_ftmin  = 1.0e6;
    st.rc.wind_conv    = 196.85;
    st.rc.ros_conv     = 1.0;
    st.rc.I_R          = 0.0;
    return st;
}

/// Extent along +x of the Wulff shape of a normal speed F: the minimum over
/// |theta| < 90 degrees of F(theta) / cos(theta), sampled every 0.01 degree.
template <class Speed>
double wulff_extent_x (Speed&& F)
{
    const double pi = amrex::Math::pi<double>();
    double best = 1.0e300;
    for (int n = -8999; n <= 8999; ++n) {
        const double th = n * 0.01 * pi / 180.0;
        best = std::min(best, static_cast<double>(F(std::cos(th), std::sin(th))) / std::cos(th));
    }
    return best;
}

}

TEST(DirectionalShape, ProjectionWulffHeadFallsShort)
{
    const DirectionalRosState st = rothermel_state();
    const amrex::Real U = 1.5;
    auto projection = [&](double nx, double) {
        return directional_ros_cell(st, static_cast<amrex::Real>(U * nx), amrex::Real(0.0));
    };
    const double head = projection(1.0, 0.0);
    const double R0 = st.rc.R0;
    const double phi_w = head / R0 - 1.0;
    const double B = st.rc.B;
    ASSERT_GT(phi_w * (B - 1.0), 1.0);

    // min over u of R0 (1 + phi_w u^B) / u, at u = (phi_w (B - 1))^(-1/B)
    const double tip = R0 * B / (B - 1.0) * std::pow(phi_w * (B - 1.0), 1.0 / B);
    const double wulff = wulff_extent_x(projection);
    EXPECT_NEAR(wulff, tip, 1e-3 * tip);
    EXPECT_LT(wulff, 0.7 * head);
}

TEST(DirectionalShape, EllipseKeepsModelRatesAligned)
{
    const DirectionalRosState st = rothermel_state();
    const amrex::Real U = 1.5, s = 0.3;
    const DirectionalEllipse de = directional_ellipse_cell(st, U, 0.0, s, 0.0);
    const double head = directional_ros_cell(st, U, s);
    const double R0 = directional_ros_cell(st, 0.0, 0.0);
    EXPECT_NEAR(de.hx, 1.0, REL);
    EXPECT_NEAR(de.hy, 0.0, REL);
    // The projection's own rates at the head, back and flank normals
    EXPECT_NEAR(directional_ellipse_speed(de, 1.0, 0.0), head, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, -1.0, 0.0), R0, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, 0.0, 1.0), R0, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, 0.0, -1.0), R0, REL * head);
    EXPECT_NEAR(de.e.b + de.e.c, head, REL * head);
}

TEST(DirectionalShape, EllipseIsItsOwnWulffShape)
{
    const DirectionalRosState st = rothermel_state();
    const DirectionalEllipse de = directional_ellipse_cell(st, 1.5, 0.0, 0.0, 0.0);
    auto ellipse = [&](double nx, double ny) {
        return directional_ellipse_speed(de, static_cast<amrex::Real>(nx), static_cast<amrex::Real>(ny));
    };
    const double head = ellipse(1.0, 0.0);
    EXPECT_NEAR(wulff_extent_x(ellipse), head, 10.0 * REL * head);
    // backing: the same along -x
    auto reversed = [&](double nx, double ny) { return ellipse(-nx, -ny); };
    EXPECT_NEAR(wulff_extent_x(reversed), ellipse(-1.0, 0.0), 10.0 * REL * head);
}

TEST(DirectionalShape, EllipseAddsMisalignedWindAndSlope)
{
    const DirectionalRosState st = rothermel_state();
    const amrex::Real U = 1.0, s = 0.4;
    // wind along +x, upslope along +y
    const DirectionalEllipse de = directional_ellipse_cell(st, U, 0.0, 0.0, s);
    const double R0 = directional_ros_cell(st, 0.0, 0.0);
    const double dR_w = directional_ros_cell(st, U, 0.0) - R0;
    const double dR_s = directional_ros_cell(st, 0.0, s) - R0;
    const double P = std::sqrt(dR_w * dR_w + dR_s * dR_s);
    EXPECT_NEAR(de.hx, dR_w / P, REL);
    EXPECT_NEAR(de.hy, dR_s / P, REL);
    const double head = R0 + P;   // Rothermel is additive, so g = 1
    EXPECT_NEAR(directional_ellipse_speed(de, de.hx, de.hy), head, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, -de.hx, -de.hy), R0, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, -de.hy, de.hx), R0, REL * head);
}

TEST(DirectionalShape, EllipseCalmIsCircle)
{
    const DirectionalRosState st = rothermel_state();
    const DirectionalEllipse de = directional_ellipse_cell(st, 0.0, 0.0, 0.0, 0.0);
    const double R0 = st.rc.R0;
    const double pi = amrex::Math::pi<double>();
    for (int n = 0; n < 360; n += 15) {
        const double th = n * pi / 180.0;
        EXPECT_NEAR(directional_ellipse_speed(de, static_cast<amrex::Real>(std::cos(th)),
                                              static_cast<amrex::Real>(std::sin(th))), R0, REL * R0);
    }
}

TEST(DirectionalShape, EllipseMacArthurHeadAndBacking)
{
    // MacArthur takes no slope: head macarthur_ros(U), back and flanks its
    // no-wind rate.
    DirectionalRosState st;
    st.model = DIRECTIONAL_ROS_MACARTHUR;
    const amrex::Real U = 2.0;
    const DirectionalEllipse de = directional_ellipse_cell(st, 0.0, U, 0.5, 0.0);
    const double head = macarthur_ros(U);
    const double back = macarthur_ros(0.0);
    EXPECT_NEAR(de.hy, 1.0, REL);
    EXPECT_NEAR(directional_ellipse_speed(de, 0.0, 1.0), head, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, 0.0, -1.0), back, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(de, 1.0, 0.0), back, REL * head);
}

/// Relative tolerance of an inverted wind factor (a power law or a bisection).
static constexpr double REL_INV = (sizeof(amrex::Real) == 8) ? 1e-7 : 1e-3;

TEST(DirectionalShape, AndersonFlankKeepsHeadAndBack)
{
    const DirectionalRosState st = rothermel_state();
    const amrex::Real U = 1.5;
    const DirectionalEllipse dm = directional_ellipse_cell(st, U, 0.0, 0.0, 0.0);
    const DirectionalEllipse da = directional_ellipse_cell(st, U, 0.0, 0.0, 0.0,
                                                           DIRECTIONAL_ELLIPSE_LW_ANDERSON, 8.0);
    const double head = directional_ros_cell(st, U, 0.0);
    const double R0 = directional_ros_cell(st, 0.0, 0.0);
    const double LB = anderson_LW_ratio(static_cast<amrex::Real>(U));
    EXPECT_NEAR(da.e.LB, LB, REL_INV * LB);
    // head and back as with the model's flanks; only the flank rate changes
    EXPECT_NEAR(directional_ellipse_speed(da, 1.0, 0.0), head, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(da, -1.0, 0.0), R0, REL * head);
    EXPECT_NEAR(directional_ellipse_speed(da, 0.0, 1.0), dm.e.b / LB, REL_INV * head);
    EXPECT_GT(directional_ellipse_speed(da, 0.0, 1.0), directional_ellipse_speed(dm, 0.0, 1.0));
}

TEST(DirectionalShape, EffectiveWindInvertsTheWindFactor)
{
    const DirectionalRosState st = rothermel_state();
    // wind alone: the effective wind is the wind
    const amrex::Real U = 1.5;
    const double R_w = directional_ros_cell(st, U, 0.0);
    EXPECT_NEAR(directional_effective_wind(st, static_cast<amrex::Real>(R_w)), U, REL_INV * U);
    // slope alone: the wind that gives the same head rate
    const double R_s = directional_ros_cell(st, 0.0, 0.4);
    const double U_eff = directional_effective_wind(st, static_cast<amrex::Real>(R_s));
    EXPECT_NEAR(directional_ros_cell(st, static_cast<amrex::Real>(U_eff), 0.0), R_s, REL_INV * R_s);
    // no wind or slope: none
    EXPECT_NEAR(directional_effective_wind(st, st.rc.R0), 0.0, 1e-12);
    // the model's wind limit caps it: the slope's effective wind is about
    // 250 ft/min, so a 200 ft/min limit binds
    DirectionalRosState capped = st;
    capped.rc.U_max_ftmin = 200.0;
    EXPECT_NEAR(directional_effective_wind(capped, static_cast<amrex::Real>(R_s)), 200.0 / 196.85, REL_INV);
}

TEST(DirectionalShape, EffectiveWindBisectionAndCap)
{
    DirectionalRosState st;
    st.model = DIRECTIONAL_ROS_MACARTHUR;
    const amrex::Real U = 2.0;
    EXPECT_NEAR(directional_effective_wind(st, macarthur_ros(U)), U, 1e-4);
    // a strong wind saturates Anderson's fit at 8; lw_max caps it lower
    const DirectionalRosState ro = rothermel_state();
    const DirectionalEllipse d8 = directional_ellipse_cell(ro, 20.0, 0.0, 0.0, 0.0,
                                                           DIRECTIONAL_ELLIPSE_LW_ANDERSON, 8.0);
    const DirectionalEllipse d3 = directional_ellipse_cell(ro, 20.0, 0.0, 0.0, 0.0,
                                                           DIRECTIONAL_ELLIPSE_LW_ANDERSON, 3.0);
    EXPECT_NEAR(d8.e.LB, 8.0, REL);
    EXPECT_NEAR(d3.e.LB, 3.0, REL);
    EXPECT_NEAR(directional_ellipse_speed(d3, 0.0, 1.0), d3.e.b / 3.0, REL * d3.e.b);
}

// ---------------------------------------------------------------------------
// erf.fire.directional_normal: the front normal of the unsplit path
// ---------------------------------------------------------------------------

namespace {

/// R(n) of fill_directional_ros on a 16 x 16 grid of 25 m cells, wind 5 m/s
/// along +x, advective coupling, for a level set phi(x, y) given at cell centres.
template <class Phi>
amrex::MultiFab directional_rate (Phi&& phi_of, int normal_scheme)
{
    using namespace amrex;
    const int n = 16; const Real dx = 25.0;
    const Box domain(IntVect(0, 0, 0), IntVect(n - 1, n - 1, 0));
    RealBox rb({0.0, 0.0, 0.0}, {n * dx, n * dx, dx});
    Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    BoxArray ba(domain); DistributionMapping dm(ba);
    MultiFab R(ba, dm, 1, 0), phi(ba, dm, 1, 3), wind(ba, dm, 2, 0), slopes(ba, dm, 2, 0);
    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        auto p = phi.array(mfi);
        LoopOnCpu(mfi.growntilebox(3), [&] (int i, int j, int k) { p(i, j, k) = phi_of((i + 0.5) * dx, (j + 0.5) * dx); });
    }
    for (MFIter mfi(wind); mfi.isValid(); ++mfi) {
        auto w = wind.array(mfi);
        LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) { w(i, j, k, 0) = 5.0; w(i, j, k, 1) = 0.0; });
    }
    slopes.setVal(0.0);
    fill_directional_ros(R, phi, wind, slopes, geom, rothermel_state(), nullptr, false,
                         DIRECTIONAL_SHAPE_PROJECTION, DIRECTIONAL_ELLIPSE_LW_MODEL, 8.0,
                         DIRECTIONAL_WIND_COUPLING_ADVECTIVE, nullptr, nullptr, 0, 0, nullptr,
                         normal_scheme, fire_levelset::LevelSetGradient{});
    return R;
}

amrex::Real at (const amrex::MultiFab& R, int i, int j)
{
    for (amrex::MFIter mfi(R); mfi.isValid(); ++mfi) { return R.const_array(mfi)(i, j, 0); }
    return 0.0;
}

/// Signed distance to the burned rectangle x <= 200 m, |y - 200| <= 100 m.
amrex::Real rectangle (amrex::Real x, amrex::Real y)
{
    const amrex::Real a = x - 200.0, c = std::abs(y - 200.0) - 100.0;
    if (a <= 0.0 && c <= 0.0) { return std::max(a, c); }
    return std::hypot(std::max(a, amrex::Real(0.0)), std::max(c, amrex::Real(0.0)));
}

}

TEST(DirectionalShape, UpwindNormalMatchesCentralOnAPlane)
{
    // phi linear in x and y: every difference is the same, so the two normals,
    // and with them the rates, agree
    auto plane = [] (amrex::Real x, amrex::Real y) { return 0.8 * x + 0.6 * y - 150.0; };
    const amrex::MultiFab Rc = directional_rate(plane, DIRECTIONAL_NORMAL_CENTRAL);
    const amrex::MultiFab Ru = directional_rate(plane, DIRECTIONAL_NORMAL_UPWIND);
    for (int j = 2; j < 14; ++j) {
        for (int i = 2; i < 14; ++i) { EXPECT_NEAR(at(Ru, i, j), at(Rc, i, j), 1e-6 * at(Rc, i, j)); }
    }
}

TEST(DirectionalShape, UpwindNormalGivesTheFlankBesideACornerTheNoWindRate)
{
    // The first unburned row along the upper flank (y centre 312.5 m), in the
    // last burned column before the head (x centre 187.5 m). Its forward x
    // neighbour lies past the corner, so the central difference tilts the
    // normal toward the wind and gives the cell part of the head's wind term.
    // The Godunov one-sided x derivatives are zero there (backward 0, forward
    // positive), so the upwind normal is along y and the rate is R0.
    const int i = 7, j = 12;
    const amrex::MultiFab Rc = directional_rate(rectangle, DIRECTIONAL_NORMAL_CENTRAL);
    const amrex::MultiFab Ru = directional_rate(rectangle, DIRECTIONAL_NORMAL_UPWIND);
    const amrex::Real R0 = rothermel_state().rc.R0;
    EXPECT_NEAR(at(Ru, i, j), R0, 1e-6 * R0);
    EXPECT_GT(at(Rc, i, j), 1.5 * R0);
    // straight flank well behind the corner and the middle of the head: the same
    EXPECT_NEAR(at(Ru, 3, j), at(Rc, 3, j), 1e-6 * R0);
    EXPECT_NEAR(at(Ru, 8, 8), at(Rc, 8, 8), 1e-6 * at(Rc, 8, 8));
}
