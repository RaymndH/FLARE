#ifndef ERF_REINITIALIZE_H
#define ERF_REINITIALIZE_H

#include <AMReX_MultiFab.H>
#include <ERF_FireGrid.H>
#include <AMReX_Geometry.H>
#include <AMReX_Gpu.H>
#include <vector>
#include <cmath>
#include <algorithm>
#include <ERF_NumericalSchemes.H>
#include <ERF_LevelSetAdvection.H>

/**
 * @file ERF_Reinitialize.H
 * @brief Level-set reinitialization: restore phi to a metric signed distance
 * (|grad phi| = 1) without moving the front. Three schemes, selected by
 * erf.fire.levelset.reinit_scheme:
 *
 *  "wrf" (default), reinitialize_phi(): WRF-Fire's reinit_ls_rk3 /
 *  advance_ls_reinit (module_fr_fire_core.F).
 *   - Smoothed sign S(phi0) = phi0/sqrt(phi0^2 + dx^2), computed once from
 *     the field at call entry and held fixed across every outer iteration
 *     and RK stage.
 *   - Wicker & Skamarock (2002) 3-stage RK3 (not Shu-Osher SSP-RK3): every
 *     stage advances from the same fixed phi0 base,
 *       phi1 = phi0 + (dtau/3) L(phi0)
 *       phi2 = phi0 + (dtau/2) L(phi1)
 *       phi3 = phi0 +  dtau    L(phi2)
 *   - dtau = 0.01*dx by default (WRF's value) and n_outer = 1 pseudo-time
 *     steps per call (WRF's fire_lsm_reinit_iter; its comment: "1 iter each
 *     time step is enough").
 *   - Hybrid gradient: Jiang-Shu flux-form WENO5 on phi values within `band`
 *     of the front, first-order ENO1 (Godunov) elsewhere, with WRF's own band
 *     test on phi itself (not abs(phi)), reproduced as WRF has it. Note the
 *     semantics differ from the advection's: `band` here is
 *     erf.fire.levelset.weno_band_cells * dx tested as phi < band, so with
 *     weno_band_cells = 0 the advection uses WENO everywhere while this
 *     reinitialisation uses WENO on the burned side only.
 *   - WENO5's upwind side is selected by sign(S(phi0) * D4th), D4th a
 *     4th-order central difference of the current iterate (WRF's select_4th).
 *   - No subcell (Russo-Smereka) correction.
 *   - Final safeguard phi_out = min(phi_out, phi_ref) ("fire area can only
 *     increase"). WRF's phi_ref is the level set at the start of the step,
 *     before advection (module_fr_fire_model.F passes lfn to prop_ls, whose
 *     reinit_ls_rk3 ends with lfn_out = min(lfn_out, lfn_in)), so the
 *     reinitialisation may raise phi by up to the step's own advance but
 *     never above where it stood before the step. FireLayer passes that
 *     field as clamp_ref (erf.fire.levelset.reinit_clamp = "step_start", the
 *     default). Without clamp_ref ("post_advection", the form before
 *     2026-10) the reference is the advected field at call entry, which
 *     forbids raising phi anywhere: a burned side steeper than
 *     |grad phi| = 1 never relaxes, and each correction on the unburned
 *     side moves the front forward. The clamp runs even with zero
 *     iterations, so FireLayer does not call the reinitialisation at all
 *     with erf.fire.levelset.reinit_iters = 0.
 *
 *  "jiang_peng", reinitialize_phi_jiang_peng(): Jiang & Peng (2000)
 *  HJ-WENO5 with true Shu-Osher SSP-RK3. It differs from the WRF scheme in
 *  two ways: WENO is applied to one-sided divided differences (the
 *  Hamilton-Jacobi form, which ERF's advection already uses) rather than to
 *  phi values in flux form, which suits a conserved density but not phi; and
 *  the time integrator is third order for this nonlinear right-hand side,
 *  where Wicker-Skamarock is second order. The same dtau default and the same
 *  final min() safeguard apply. Neither scheme removes the error of building
 *  the gradient from independent x and y one-sided derivatives.
 *
 *  "direct", reinitialize_phi_direct(): solves the eikonal equation
 *  |grad phi| = 1 exactly instead of relaxing toward it in pseudo-time. The
 *  front is the marching-squares phi = 0 polyline; cells within
 *  erf.fire.levelset.reinit_direct_band cells of it get the signed distance
 *  to the nearest segment, cells adjacent to the front keep their value (so
 *  the front does not move), farther cells are set to +-band*dx. Serial on
 *  one rank (the fire grid is gathered), not periodic-aware; see the
 *  function's comment.
 *
 * Differences from WRF in the "wrf" scheme, by design:
 *   - Units: WRF's LFN and ERF's fire_phi are both metric signed distance at
 *     the call site (ERF_FireLayer.cpp), so there is no normalized [-1, 1]
 *     mode.
 *   - Boundary handling: ghost cells are filled with fire_fill_boundary(),
 *     the same routine the advection path uses, not WRF's
 *     continue_at_boundary extrapolation or its forced-ENO1 band near the
 *     domain edge.
 *   - Non-burnable mask / wall_extrap: WRF has no equivalent. Masked cells
 *     pass through unchanged every stage and their neighbours are read
 *     through WallStencil, the convention fill_directional_ros uses.
 */

namespace fire_levelset {

namespace wrf_reinit {

/** WRF's 1st-order ENO selection (module_fr_fire_core.F's select_eno). */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real select_eno(amrex::Real diffL, amrex::Real diffR) noexcept
{
    using namespace amrex;
    if (!(diffL > 0) && !(diffR > 0)) { return diffR; }
    if (!(diffL < 0) && !(diffR < 0)) { return diffL; }
    if (!(diffL < 0) && !(diffR > 0)) {
        return (!(std::abs(diffR) < std::abs(diffL))) ? diffR : diffL;
    }
    return 0.0_rt;
}

/** WRF's 4th-order central difference, used only to pick WENO5's upwind
 * side (module_fr_fire_core.F's select_4th). */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real select_4th(amrex::Real dx, amrex::Real p_i, amrex::Real p_im1,
                        amrex::Real p_im2, amrex::Real p_ip1, amrex::Real p_ip2) noexcept
{
    using namespace amrex;
    const amrex::Real dp = (7.0_rt*p_ip1 + 7.0_rt*p_i - p_ip2 - p_im1) / (12.0_rt*dx);
    const amrex::Real dm = (7.0_rt*p_i + 7.0_rt*p_im1 - p_ip1 - p_im2) / (12.0_rt*dx);
    return dp - dm;
}

/** Classic Jiang-Shu flux-form WENO5 on phi VALUES (module_fr_fire_core.F's
 * select_weno5), NOT HJ-WENO5-Z on divided differences. `uf`'s sign selects
 * the upwind stencil side. Verified against the exact WRF source, including
 * that the i+1/2 and i-1/2 faces use different (not simply shifted) beta
 * formulas. */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real select_weno5(amrex::Real dx,
                          amrex::Real p_i, amrex::Real p_im1, amrex::Real p_im2, amrex::Real p_im3,
                          amrex::Real p_ip1, amrex::Real p_ip2, amrex::Real p_ip3,
                          amrex::Real uf) noexcept
{
    using namespace amrex;
    constexpr Real g1 = 1.0_rt/10.0_rt, g2 = 3.0_rt/5.0_rt, g3 = 3.0_rt/10.0_rt, tol = 1.0e-6_rt;

    Real i0, im1, im2, im3, ip1, ip2;
    if (uf >= 0.0_rt) {
        i0 = p_i; im1 = p_im1; im2 = p_im2; im3 = p_im3; ip1 = p_ip1; ip2 = p_ip2;
    } else {
        i0 = p_i; im1 = p_ip1; im2 = p_ip2; im3 = p_ip3; ip1 = p_im1; ip2 = p_im2;
    }

    auto weno5_blend = [=](Real fh_1, Real fh_2, Real fh_3,
                            Real beta1, Real beta2, Real beta3) {
        const Real w1t = g1/((beta1+tol)*(beta1+tol));
        const Real w2t = g2/((beta2+tol)*(beta2+tol));
        const Real w3t = g3/((beta3+tol)*(beta3+tol));
        const Real wsum = w1t + w2t + w3t;
        return (w1t*fh_1 + w2t*fh_2 + w3t*fh_3) / wsum;
    };

    // Face at i+1/2, from (im2,im1,i,ip1,ip2).
    const Real flux_p = weno5_blend(
        (2.0_rt*im2 - 7.0_rt*im1 + 11.0_rt*i0) / 6.0_rt,
        (-1.0_rt*im1 + 5.0_rt*i0 + 2.0_rt*ip1) / 6.0_rt,
        (2.0_rt*i0 + 5.0_rt*ip1 - 1.0_rt*ip2) / 6.0_rt,
        (13.0_rt/12.0_rt)*(im2-2.0_rt*im1+i0)*(im2-2.0_rt*im1+i0) + 0.25_rt*(im2-4.0_rt*im1+3.0_rt*i0)*(im2-4.0_rt*im1+3.0_rt*i0),
        (13.0_rt/12.0_rt)*(im1-2.0_rt*i0+ip1)*(im1-2.0_rt*i0+ip1) + 0.25_rt*(im1-ip1)*(im1-ip1),
        (13.0_rt/12.0_rt)*(i0-2.0_rt*ip1+ip2)*(i0-2.0_rt*ip1+ip2) + 0.25_rt*(3.0_rt*i0-4.0_rt*ip1+ip2)*(3.0_rt*i0-4.0_rt*ip1+ip2));

    // Face at i-1/2, from (im3,im2,im1,i,ip1).
    const Real flux_m = weno5_blend(
        (2.0_rt*im3 - 7.0_rt*im2 + 11.0_rt*im1) / 6.0_rt,
        (-1.0_rt*im2 + 5.0_rt*im1 + 2.0_rt*i0) / 6.0_rt,
        (2.0_rt*im1 + 5.0_rt*i0 - 1.0_rt*ip1) / 6.0_rt,
        (13.0_rt/12.0_rt)*(im3-2.0_rt*im2+im1)*(im3-2.0_rt*im2+im1) + 0.25_rt*(im3-4.0_rt*im2+3.0_rt*im1)*(im3-4.0_rt*im2+3.0_rt*im1),
        (13.0_rt/12.0_rt)*(im2-2.0_rt*im1+i0)*(im2-2.0_rt*im1+i0) + 0.25_rt*(im2-i0)*(im2-i0),
        (13.0_rt/12.0_rt)*(im1-2.0_rt*i0+ip1)*(im1-2.0_rt*i0+ip1) + 0.25_rt*(3.0_rt*im1-4.0_rt*i0+ip1)*(3.0_rt*im1-4.0_rt*i0+ip1));

    return (uf >= 0.0_rt) ? (flux_p - flux_m) / dx : -(flux_p - flux_m) / dx;
}

/** Per-cell RHS L(phi) = S(phi0)*(1-|grad phi|), WRF's fire_upwinding_reinit=4
 * (hybrid WENO5/ENO1) branch, band test WITHOUT abs() -- mirrors WRF
 * exactly. Neighbour reads go through `wall` so a masked (non-burnable)
 * cell's stale value never enters the stencil -- WRF has no analogue to
 * this, it is ERF's own terrain-mask convention layered on top. */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real reinit_rhs_cell(amrex::Array4<amrex::Real const> const& lfn_curr,
                             amrex::Array4<amrex::Real const> const& lfn_s0,
                             const WallStencil& wall,
                             int i, int j, int k,
                             amrex::Real dx, amrex::Real dy,
                             amrex::Real threshold_HLu) noexcept
{
    using namespace amrex;
    auto P = [=](int di, int dj) { return wall.at(lfn_curr, i, j, k, di, dj); };
    const Real p_ij = lfn_curr(i, j, k);

    Real diff2x, diff2y;
    if (p_ij < threshold_HLu) {
        const Real d4x = select_4th(dx, p_ij, P(-1,0), P(-2,0), P(1,0), P(2,0));
        const Real d4y = select_4th(dy, p_ij, P(0,-1), P(0,-2), P(0,1), P(0,2));
        diff2x = select_weno5(dx, p_ij, P(-1,0), P(-2,0), P(-3,0),
                               P(1,0), P(2,0), P(3,0), lfn_s0(i,j,k)*d4x);
        diff2y = select_weno5(dy, p_ij, P(0,-1), P(0,-2), P(0,-3),
                               P(0,1), P(0,2), P(0,3), lfn_s0(i,j,k)*d4y);
    } else {
        const Real diffLx = (p_ij - P(-1,0))/dx, diffRx = (P(1,0) - p_ij)/dx;
        const Real diffLy = (p_ij - P(0,-1))/dy, diffRy = (P(0,1) - p_ij)/dy;
        diff2x = select_eno(diffLx, diffRx);
        diff2y = select_eno(diffLy, diffRy);
    }

    const Real grad = std::sqrt(diff2x*diff2x + diff2y*diff2y);
    return lfn_s0(i,j,k) * (1.0_rt - grad);
}

} // namespace wrf_reinit

namespace jiang_peng {

/**
 * @brief Godunov |grad phi| for the reinit Hamiltonian
 *        phi_tau + S*(|grad phi| - 1) = 0, Jiang & Peng (2000) eq. (3.12).
 *
 * (a)+ = max(a,0), (a)- = -min(a,0). For S>=0 (expanding, phi0>0 side):
 * |grad phi| = sqrt( max((D-x)+,(D+x)-)^2 + max((D-y)+,(D+y)-)^2 ), and the
 * mirror image for S<0. This is the same Osher-Sethian upwind selection
 * ERF's own godunov_norm_grad_phi (ERF_NumericalSchemes.H) uses for the
 * ADVECTION equation's |grad phi|>=0 Hamiltonian; here it is applied to the
 * reinit Hamiltonian instead, whose sign of propagation is S(phi0), not a
 * fixed-sign rate of spread.
 */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real godunov_norm(amrex::Real s, amrex::Real dxm, amrex::Real dxp,
                          amrex::Real dym, amrex::Real dyp) noexcept
{
    using namespace amrex;
    Real gx, gy;
    if (s >= 0.0_rt) {
        gx = amrex::max(-amrex::min(dxp, 0.0_rt), amrex::max(dxm, 0.0_rt));
        gy = amrex::max(-amrex::min(dyp, 0.0_rt), amrex::max(dym, 0.0_rt));
    } else {
        gx = amrex::max(amrex::max(dxp, 0.0_rt), -amrex::min(dxm, 0.0_rt));
        gy = amrex::max(amrex::max(dyp, 0.0_rt), -amrex::min(dym, 0.0_rt));
    }
    return std::sqrt(gx*gx + gy*gy);
}

/**
 * @brief Per-cell RHS L(phi) = -S(phi0)*(|grad phi|_Godunov - 1), Jiang &
 * Peng's reinit scheme.
 *
 * Two structural differences from wrf_reinit::reinit_rhs_cell above: (1)
 * the one-sided derivatives come from ERF's existing HJ-WENO5-Z
 * (one_sided_derivatives/hj_weno5z, the same machinery the ADVECTION path
 * already uses) on DIVIDED DIFFERENCES of phi, not a flux-form WENO5 on
 * phi VALUES -- the "HJ form", appropriate for a Hamilton-Jacobi variable
 * that is not a conserved density; (2) the upwind side is picked by the
 * Godunov/Osher-Sethian rule (sign of S, i.e. of phi0) rather than by a
 * 4th-order-central-difference-based rule. delta ~ dx is the smoothed-sign
 * width (same role as WRF's fixed dx, not scaled by any band). No hybrid
 * WENO5/ENO1 split by band -- HJ-WENO5-Z is used everywhere.
 */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
amrex::Real reinit_rhs_cell(amrex::Array4<amrex::Real const> const& phi_state,
                             amrex::Array4<amrex::Real const> const& phi_in,
                             const WallStencil& wall,
                             int i, int j, int k,
                             amrex::Real dx0, amrex::Real dx1,
                             amrex::Real delta,
                             const LevelSetGradient& grad) noexcept
{
    using namespace amrex;
    Real dxm, dxp, dym, dyp;
    one_sided_derivatives(phi_state, dx0, i, j, k, 1, 0, grad, wall, dxm, dxp);
    one_sided_derivatives(phi_state, dx1, i, j, k, 0, 1, grad, wall, dym, dyp);

    const Real p0 = phi_in(i, j, k);
    const Real s = p0 / std::sqrt(p0*p0 + delta*delta);
    const Real g = godunov_norm(s, dxm, dxp, dym, dyp);
    return -s * (g - 1.0_rt);
}

} // namespace jiang_peng

/**
 * @brief Reinitialize phi via Jiang & Peng's (2000) HJ-WENO5 scheme
 * (SIAM J. Sci. Comput. 21, Example 6, eqs. 3.10-3.12), as an alternative
 * to WRF's ported algorithm above. It fixes the flux-form/HJ-form mismatch (WRF's
 * select_weno5 reconstructs phi VALUES like a conserved quantity; phi is
 * not one) and the Wicker-Skamarock-vs-true-SSP-RK3 mismatch (WS-RK3 is
 * only 2nd-order accurate for this nonlinear RHS), while still using
 * dimensionally-split (independent x/y) one-sided derivatives like every
 * grid-based Eikonal solver here -- so it is NOT expected to remove the
 * splitting-driven directional bias on its own, only the other two.
 *
 * True 3-stage Shu-Osher SSP-RK3 (every stage additive from the previous
 * one, not from a fixed base -- unlike Wicker-Skamarock):
 *   phi1 = phi0 + dtau*L(phi0)
 *   phi2 = 3/4 phi0 + 1/4*(phi1 + dtau*L(phi1))
 *   phi3 = 1/3 phi0 + 2/3*(phi2 + dtau*L(phi2))
 *
 * No subcell fix, no per-iteration clamp (matching JP's own scheme, which
 * has neither) -- but the SAME final min(phi_out, phi_ref) safeguard as
 * reinitialize_phi(), with the same clamp_ref, is applied here too, since
 * production needs "fire area can only increase" regardless of which
 * internal scheme produced the update; JP's own scheme has no clamp at
 * all, so this is a production-integration difference, not part of JP's
 * scheme itself.
 *
 * @param[in,out] phi        Level-set field [m], modified in place.
 * @param[in]     geom       Domain geometry.
 * @param[in]     n_iters    Number of SSP-RK3 pseudo-time steps.
 * @param[in]     dtau       Pseudo-timestep [m]. JP's stability limit is
 *                           dtau <= 0.6*dx (CFL from |dH/dp|<=1); pass a
 *                           value at or below that.
 * @param[in]     mask       Optional non-burnable mask, read only with
 *                           wall_extrap.
 * @param[in]     wall_extrap  Leave mask cells untouched and read
 *                           neighbours through a wall stencil.
 * @param[in]     sign_eps2_override  Term added to phi0^2 in the smoothed
 *                           sign (<= 0: dx^2).
 * @param[in]     scratch    Stage fields allocated once (FireLayer); null
 *                           allocates locally.
 * @param[in]     clamp_ref  Reference of the final min() clamp, on phi's
 *                           BoxArray and DistributionMapping (valid cells
 *                           read): the level set before the advection that
 *                           preceded this call. Null clamps against phi at
 *                           call entry.
 */
inline void reinitialize_phi_jiang_peng(amrex::MultiFab& phi,
                                         const amrex::Geometry& geom,
                                         int n_iters,
                                         amrex::Real dtau,
                                         const amrex::MultiFab* mask = nullptr,
                                         bool wall_extrap = false,
                                         amrex::Real sign_eps2_override = -1.0,
                                         Scratch* scratch = nullptr,
                                         const amrex::MultiFab* clamp_ref = nullptr)
{
    using namespace amrex;
    // GpuArray by value: geom.CellSize() hands back a pointer into host Geometry
    // members, which the device lambdas below cannot dereference.
    const auto dx = geom.CellSizeArray();
    // Jiang & Peng (1997 CAM 97-29 / 2000 SIAM), Example 6: s = phi0/sqrt(phi0^2+delta)
    // with "delta comparable to the spatial step size" -- their delta is the term
    // ADDED to phi0^2 (area-scale, so delta~dx^2 is the only dimensionally consistent
    // reading; that is our default below). sign_eps2_override lets a caller instead
    // test the literal-linear reading delta=dx (i.e. pass dx here, not dx^2), to
    // measure sensitivity to which reading is meant.
    const Real sign_eps2 = (sign_eps2_override > 0.0_rt) ? sign_eps2_override : dx[0]*dx[0];
    const Real delta = std::sqrt(sign_eps2);
    const LevelSetGradient grad{LEVELSET_GRAD_WENO5Z, -1.0, -1.0, 0.0, 0.0};

    Scratch local;
    Scratch& sc = Scratch::select(scratch, local, phi);
    MultiFab& phi_in   = sc.phi_in;
    MultiFab& phi_work = sc.phi0;
    MultiFab& stage1   = sc.stage;
    MultiFab& stage2   = sc.stage2;
    MultiFab::Copy(phi_in, phi, 0, 0, 1, 0);
    MultiFab::Copy(phi_work, phi, 0, 0, 1, 0);

    for (int iter = 0; iter < n_iters; ++iter) {
        fire_fill_boundary(phi_work, geom);

        // Stage 1: phi1 = phi0 + dtau*L(phi0) -> stage1. S(phi_in) uses the
        // field fixed at CALL ENTRY, not phi0/phi_work (which is only fixed
        // per outer iteration), as in WRF's "held fixed across every outer
        // iteration and RK stage" convention.
        for (MFIter mfi(phi_work); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi_work.const_array(mfi);
            auto pin = phi_in.const_array(mfi);
            auto out = stage1.array(mfi);
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = jiang_peng::reinit_rhs_cell(p0, pin, wall, i, j, k, dx[0], dx[1], delta, grad);
                out(i, j, k) = p0(i, j, k) + dtau * L;
            });
        }
        fire_fill_boundary(stage1, geom);

        // Stage 2: phi2 = 3/4 phi0 + 1/4*(phi1 + dtau*L(phi1)) -> stage2
        for (MFIter mfi(phi_work); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi_work.const_array(mfi);
            auto p1 = stage1.const_array(mfi);
            auto pin = phi_in.const_array(mfi);
            auto out = stage2.array(mfi);
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = jiang_peng::reinit_rhs_cell(p1, pin, wall, i, j, k, dx[0], dx[1], delta, grad);
                out(i, j, k) = 0.75_rt * p0(i, j, k) + 0.25_rt * (p1(i, j, k) + dtau * L);
            });
        }
        fire_fill_boundary(stage2, geom);

        // Stage 3: phi3 = 1/3 phi0 + 2/3*(phi2 + dtau*L(phi2)) -> back into phi_work
        for (MFIter mfi(phi_work); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi_work.const_array(mfi);
            auto p2 = stage2.const_array(mfi);
            auto pin = phi_in.const_array(mfi);
            auto out = stage1.array(mfi); // stage1's contents no longer needed
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = jiang_peng::reinit_rhs_cell(p2, pin, wall, i, j, k, dx[0], dx[1], delta, grad);
                out(i, j, k) = (1.0_rt/3.0_rt) * p0(i, j, k) + (2.0_rt/3.0_rt) * (p2(i, j, k) + dtau * L);
            });
        }
        MultiFab::Copy(phi_work, stage1, 0, 0, 1, 0);
    }

    // Same final safeguard as reinitialize_phi() -- see its comment.
    // checked in every build: the clamp kernel reads clamp_ref through phi's MFIter
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(clamp_ref == nullptr || (clamp_ref->boxArray() == phi.boxArray()
                                     && clamp_ref->DistributionMap() == phi.DistributionMap()),
                                     "reinitialize: clamp_ref must share phi's BoxArray and DistributionMapping");
    const MultiFab& clamp_mf = (clamp_ref != nullptr) ? *clamp_ref : phi_in;
    for (MFIter mfi(phi_work); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto out = phi_work.array(mfi);
        auto pin = clamp_mf.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            out(i, j, k) = amrex::min(out(i, j, k), pin(i, j, k));
        });
    }

    MultiFab::Copy(phi, phi_work, 0, 0, 1, 0);
}

/**
 * @brief Reinitialize phi via WRF-Fire's reinit_ls_rk3 algorithm (metric
 * signed distance, no normalized/banded mode).
 *
 * @param[in,out] phi        Level-set field [m], modified in place.
 * @param[in]     geom       Domain geometry.
 * @param[in]     n_outer    Number of outer RK3 pseudo-time steps
 *                           (WRF's fire_lsm_reinit_iter; WRF's own comment:
 *                           "1 iter each time step is enough").
 * @param[in]     dtau       Pseudo-timestep [m]. WRF's own default is
 *                           0.01*dx; pass that explicitly, this function has
 *                           no implicit default (ERF_FireLayer.cpp resolves
 *                           <= 0 to 0.01*dx at the call site).
 * @param[in]     band_m     WENO5/ENO1 band threshold [m] (WRF's
 *                           threshold_HLu = fire_lsm_band_ngp*dx; pass that
 *                           product directly -- this function takes a
 *                           length, not a cell count, matching how
 *                           ERF_FireLayer.cpp already precomputes
 *                           LevelSetGradient::band for the advection path).
 * @param[in]     mask       Optional non-burnable mask, read only with
 *                           wall_extrap.
 * @param[in]     wall_extrap  Leave mask cells untouched and read
 *                           neighbours through a wall stencil.
 * @param[in]     scratch    Stage fields allocated once (FireLayer); null
 *                           allocates locally.
 * @param[in]     clamp_ref  Reference of the final min() clamp, on phi's
 *                           BoxArray and DistributionMapping (valid cells
 *                           read): WRF's lfn_in, the level set before the
 *                           advection that preceded this call. Null clamps
 *                           against phi at call entry.
 */
inline void reinitialize_phi(amrex::MultiFab& phi,
                              const amrex::Geometry& geom,
                              int n_outer,
                              amrex::Real dtau,
                              amrex::Real band_m,
                              const amrex::MultiFab* mask = nullptr,
                              bool wall_extrap = false,
                              Scratch* scratch = nullptr,
                              const amrex::MultiFab* clamp_ref = nullptr)
{
    using namespace amrex;
    // GpuArray by value, as above: the kernels read dx on the device.
    const auto dx = geom.CellSizeArray();
    const Real threshold_HLu = band_m;

    Scratch local;
    Scratch& sc = Scratch::select(scratch, local, phi);
    MultiFab& phi_in = sc.phi_in;
    MultiFab& S      = sc.S;
    MultiFab& phi0   = sc.phi0;
    MultiFab& stage  = sc.stage;
    MultiFab& stage2 = sc.stage2;
    MultiFab::Copy(phi_in, phi, 0, 0, 1, 0); // lfn_in: fixed for the whole call (final clamp reference)

    {
        // S(phi0) computed ONCE from the field at call entry, held fixed
        // across every outer iteration and every RK stage.
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p = phi.const_array(mfi);
            auto s = S.array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const Real p0 = p(i, j, k);
                s(i, j, k) = p0 / std::sqrt(p0*p0 + dx[0]*dx[0]);
            });
        }
        fire_fill_boundary(S, geom);
    }

    MultiFab::Copy(phi0, phi, 0, 0, 1, 0); // lfn_s3, the base each outer iteration's 3 RK stages advance from

    for (int outer = 0; outer < n_outer; ++outer) {
        fire_fill_boundary(phi0, geom);

        // Stage 1: phi1 = phi0 + (dtau/3) L(phi0) -> into `stage`.
        for (MFIter mfi(phi0); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi0.const_array(mfi);
            auto s  = S.const_array(mfi);
            auto out = stage.array(mfi);
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = wrf_reinit::reinit_rhs_cell(p0, s, wall, i, j, k, dx[0], dx[1], threshold_HLu);
                out(i, j, k) = p0(i, j, k) + (dtau/3.0_rt) * L;
            });
        }
        fire_fill_boundary(stage, geom);

        // Stage 2: phi2 = phi0 + (dtau/2) L(phi1) -> into `stage2`.
        for (MFIter mfi(phi0); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi0.const_array(mfi);
            auto p1 = stage.const_array(mfi);
            auto s  = S.const_array(mfi);
            auto out = stage2.array(mfi);
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = wrf_reinit::reinit_rhs_cell(p1, s, wall, i, j, k, dx[0], dx[1], threshold_HLu);
                out(i, j, k) = p0(i, j, k) + (dtau/2.0_rt) * L;
            });
        }
        fire_fill_boundary(stage2, geom);

        // Stage 3: phi3 = phi0 + dtau*L(phi2) -> written into `stage` (its
        // stage-1 contents are no longer needed; does not alias phi0 or
        // stage2, both only read here).
        for (MFIter mfi(phi0); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto p0 = phi0.const_array(mfi);
            auto p2 = stage2.const_array(mfi);
            auto s  = S.const_array(mfi);
            auto out = stage.array(mfi);
            const WallStencil wall = make_wall_stencil(mask, wall_extrap, mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (wall.masked(i, j, k)) { out(i, j, k) = p0(i, j, k); return; }
                const Real L = wrf_reinit::reinit_rhs_cell(p2, s, wall, i, j, k, dx[0], dx[1], threshold_HLu);
                out(i, j, k) = p0(i, j, k) + dtau * L;
            });
        }

        MultiFab::Copy(phi0, stage, 0, 0, 1, 0); // phi3 becomes next outer iteration's base
    }

    // lfn_out = min(lfn_out, lfn_in): reinitialization never lifts phi
    // above the reference, so a cell burned (phi < 0) in the reference stays
    // burned. WRF's lfn_in is the level set at the start of the step, before
    // advection (module_fr_fire_model.F passes lfn; prop_ls_rk3 sets lfn_2 =
    // lfn_out); clamp_ref supplies it. A cell that the advection of this
    // step burned may then be lifted back up to its start-of-step value, as
    // in WRF. Without clamp_ref the reference is the advected field this
    // call started from, which forbids raising phi anywhere.
    // checked in every build: the clamp kernel reads clamp_ref through phi's MFIter
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(clamp_ref == nullptr || (clamp_ref->boxArray() == phi.boxArray()
                                     && clamp_ref->DistributionMap() == phi.DistributionMap()),
                                     "reinitialize: clamp_ref must share phi's BoxArray and DistributionMapping");
    const MultiFab& clamp_mf = (clamp_ref != nullptr) ? *clamp_ref : phi_in;
    for (MFIter mfi(phi0); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto out = phi0.array(mfi);
        auto pin = clamp_mf.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            out(i, j, k) = amrex::min(out(i, j, k), pin(i, j, k));
        });
    }

    MultiFab::Copy(phi, phi0, 0, 0, 1, 0);
}

/**
 * @brief Direct (exact-distance) reinitialization: no pseudo-time PDE.
 *
 * The front is the piecewise-linear phi = 0 polyline (marching squares on the
 * cell-centre values). Every cell within `band_cells` of it is set to the
 * signed distance to the nearest segment, the sign taken from the old phi;
 * farther cells are set to +-band_cells*dx. The field is gathered onto one
 * box (rank 0) and processed there on the host, so it is serial: meant for
 * the fire grid, which is small. The domain is not treated as periodic (a
 * front crossing a periodic edge sees only the segments on its own side).
 *
 * Cells next to the front (a neighbour of the other sign) are left unchanged, so
 * the front is exactly preserved (re-placing it from exact distances moves it
 * O(dx^2 kappa) per call, far more than one step's advance). With `monotone`,
 * a cell that was burned (phi < 0) on entry stays burned; no other clamp.
 * Cells under the non-burnable mask with wall_extrap are left untouched.
 *
 * @param[in,out] phi        Level-set field [m], valid cells modified.
 * @param[in]     geom       Fire-grid geometry (single level).
 * @param[in]     band_cells Half-width of the exact-distance band [cells].
 * @param[in]     mask       Optional non-burnable mask, read only with wall_extrap.
 * @param[in]     wall_extrap  Leave mask cells untouched.
 * @param[in]     monotone   Keep burned cells burned.
 * @param[in]     clamp_ref  If given (phi's BoxArray and DistributionMapping), the result is
 *                           clamped to min(phi, clamp_ref) as in the PDE schemes: the level set
 *                           before the advection, so reinit never raises phi above it.
 */
inline void reinitialize_phi_direct(amrex::MultiFab& phi,
                                     const amrex::Geometry& geom,
                                     amrex::Real band_cells,
                                     const amrex::MultiFab* mask = nullptr,
                                     bool wall_extrap = false,
                                     bool monotone = true,
                                     const amrex::MultiFab* clamp_ref = nullptr)
{
    using namespace amrex;
    const Box dom = geom.Domain();
    const Real dx = geom.CellSize(0), dy = geom.CellSize(1);
    const Real band_m = band_cells * std::min(dx, dy);

    BoxArray ba(dom);
    DistributionMapping dm(ba);
    MultiFab one(ba, dm, 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab mone;
    const bool use_mask = wall_extrap && (mask != nullptr);
    if (use_mask) { mone.define(ba, dm, 1, 0, MFInfo().SetArena(The_Pinned_Arena())); mone.ParallelCopy(*mask, 0, 0, 1); }
    one.ParallelCopy(phi, 0, 0, 1);

    for (MFIter mfi(one); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        Array4<Real> f = one.array(mfi);
        Array4<const Real> mk;
        if (use_mask) { mk = mone.const_array(mfi); }
        const int k = bx.smallEnd(2);
        const int i0 = bx.smallEnd(0), i1 = bx.bigEnd(0), j0 = bx.smallEnd(1), j1 = bx.bigEnd(1);
        const int nx = i1 - i0 + 1, ny = j1 - j0 + 1;
        std::vector<Real> dist(static_cast<std::size_t>(nx) * ny, band_m);
        std::vector<Real> old(static_cast<std::size_t>(nx) * ny);
        auto id = [&](int i, int j) { return static_cast<std::size_t>(j - j0) * nx + (i - i0); };
        for (int j = j0; j <= j1; ++j) { for (int i = i0; i <= i1; ++i) { old[id(i, j)] = f(i, j, k); } }

        // distance from the point of cell (i, j) to segment (a, b), folded into dist over its band
        const int rx = static_cast<int>(std::ceil(band_cells)) + 1;
        auto add_segment = [&](Real ax, Real ay, Real bx_, Real by) {
            const Real abx = bx_ - ax, aby = by - ay, L2 = abx*abx + aby*aby + Real(1.0e-30);
            const int ci0 = std::max(i0, static_cast<int>(std::floor(std::min(ax, bx_) / dx)) - rx);
            const int ci1 = std::min(i1, static_cast<int>(std::floor(std::max(ax, bx_) / dx)) + rx);
            const int cj0 = std::max(j0, static_cast<int>(std::floor(std::min(ay, by) / dy)) - rx);
            const int cj1 = std::min(j1, static_cast<int>(std::floor(std::max(ay, by) / dy)) + rx);
            for (int j = cj0; j <= cj1; ++j) {
                for (int i = ci0; i <= ci1; ++i) {
                    const Real px = (i + Real(0.5)) * dx, py = (j + Real(0.5)) * dy;
                    const Real t = std::min(Real(1), std::max(Real(0), ((px - ax)*abx + (py - ay)*aby) / L2));
                    const Real qx = ax + t*abx - px, qy = ay + t*aby - py;
                    const Real d = std::sqrt(qx*qx + qy*qy);
                    Real& dd = dist[id(i, j)];
                    if (d < dd) { dd = d; }
                }
            }
        };

        // marching squares on the square with corners at cell centres (i, j) .. (i+1, j+1)
        for (int j = j0; j < j1; ++j) {
            for (int i = i0; i < i1; ++i) {
                const Real v[4] = {old[id(i, j)], old[id(i+1, j)], old[id(i+1, j+1)], old[id(i, j+1)]};
                const Real cx[4] = {(i+Real(0.5))*dx, (i+Real(1.5))*dx, (i+Real(1.5))*dx, (i+Real(0.5))*dx};
                const Real cy[4] = {(j+Real(0.5))*dy, (j+Real(0.5))*dy, (j+Real(1.5))*dy, (j+Real(1.5))*dy};
                Real px[4], py[4]; int np = 0;
                for (int e = 0; e < 4; ++e) {            // crossings on edges e -> e+1
                    const int e1 = (e + 1) % 4;
                    if ((v[e] < 0) != (v[e1] < 0)) {
                        const Real t = v[e] / (v[e] - v[e1]);
                        px[np] = cx[e] + t*(cx[e1] - cx[e]); py[np] = cy[e] + t*(cy[e1] - cy[e]); ++np;
                    }
                }
                if (np == 2) { add_segment(px[0], py[0], px[1], py[1]); }
                else if (np == 4) {                      // saddle: pair by the sign of the centre value
                    const bool centre_neg = (v[0] + v[1] + v[2] + v[3]) < 0;
                    const bool c0_neg = v[0] < 0;
                    if (centre_neg == c0_neg) { add_segment(px[0], py[0], px[3], py[3]); add_segment(px[1], py[1], px[2], py[2]); }
                    else                      { add_segment(px[0], py[0], px[1], py[1]); add_segment(px[2], py[2], px[3], py[3]); }
                }
            }
        }

        for (int j = j0; j <= j1; ++j) {
            for (int i = i0; i <= i1; ++i) {
                if (use_mask && mk(i, j, k) > Real(0.5)) { continue; }
                const Real o = old[id(i, j)];
                // Cells with a neighbour of the other sign keep their value, so the front (the
                // marching-squares polyline) is reproduced exactly. Re-placing it from exact
                // distances would move it O(dx^2 kappa) per call, which exceeds a step's advance.
                const bool near = (i > i0 && (old[id(i-1, j)] < 0) != (o < 0)) || (i < i1 && (old[id(i+1, j)] < 0) != (o < 0))
                               || (j > j0 && (old[id(i, j-1)] < 0) != (o < 0)) || (j < j1 && (old[id(i, j+1)] < 0) != (o < 0));
                if (near) { continue; }
                Real d = (o < 0) ? -dist[id(i, j)] : dist[id(i, j)];
                if (monotone && o < 0 && d >= 0) { d = -Real(1.0e-3) * std::min(dx, dy); }
                f(i, j, k) = d;
            }
        }
    }
    phi.ParallelCopy(one, 0, 0, 1);

    if (clamp_ref != nullptr) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(clamp_ref->boxArray() == phi.boxArray()
                                         && clamp_ref->DistributionMap() == phi.DistributionMap(),
                                         "reinitialize_phi_direct: clamp_ref must share phi's BoxArray and DistributionMapping");
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            auto out = phi.array(mfi);
            auto pin = clamp_ref->const_array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                out(i, j, k) = amrex::min(out(i, j, k), pin(i, j, k));
            });
        }
        Gpu::streamSynchronize();
    }
}

} // namespace fire_levelset

#endif
