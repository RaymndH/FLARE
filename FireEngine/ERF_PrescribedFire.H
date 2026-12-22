#ifndef ERF_PRESCRIBED_FIRE_H
#define ERF_PRESCRIBED_FIRE_H

/**
 * @file ERF_PrescribedFire.H
 * @brief Prescribed rate of spread and prescribed surface heat flux, for
 *        verification cases whose answer is known in closed form.
 *
 * erf.fire.ros_model = "prescribed" replaces the fire behaviour model with
 *
 *   R(x, y) = max(min_ros, R_base + g_x (x - x_0) + g_y (y - y_0)),
 *
 * where R_base is erf.fire.prescribed.ros, or the rate listed for the cell's
 * fuel code in erf.fire.prescribed.by_fuel. The rate ignores wind, slope and
 * moisture and has no direction, so the level set solves the eikonal equation
 * |grad T| = 1 / R as posed: the arrival time is the shortest travel time from
 * the ignition, which geometry gives exactly for a constant rate (discs,
 * polygon offsets, paths around obstacles, refraction across a fuel boundary)
 * and in closed form for a linear gradient.
 *
 * erf.fire.prescribed_heat.flux adds a constant sensible heat flux over a disc
 * to fire_heat_flux between start_time and end_time, whatever the fuel and the
 * front are doing. The coupling then carries it into the atmosphere like any
 * fire heat, so a plume from a steady, known heat release can be compared with
 * plume theory.
 *
 * erf.fire.prescribed_heat.shape selects the footprint of that flux:
 *   "disc" (default)  the constant disc above;
 *   "band"            a straight burning band that starts on a line through
 *                     prescribed_heat.origin at start_time and moves along
 *                     prescribed_heat.direction at prescribed_heat.speed
 *                     (prescribed_band_flux_at below);
 *   "file"            gridded flux maps on the fire grid at listed times,
 *                     linearly interpolated in time (FireLayer reads them).
 *
 * Both are off by default and change nothing unless selected.
 */

#include <cmath>
#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Algorithm.H>

/**
 * @brief Prescribed rate of spread at a point
 *
 * @param[in] R_base   Rate at (x0, y0) [m/s]
 * @param[in] gx, gy   Gradient of the rate [1/s]
 * @param[in] x0, y0   Point where the rate is R_base [m]
 * @param[in] min_ros  Floor on the rate [m/s]; the rate is never negative
 * @param[in] x, y     Evaluation point [m]
 * @return Rate of spread [m/s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real prescribed_ros_at(amrex::Real R_base, amrex::Real gx, amrex::Real gy,
                              amrex::Real x0, amrex::Real y0, amrex::Real min_ros,
                              amrex::Real x, amrex::Real y) noexcept
{
    const amrex::Real R     = R_base + gx * (x - x0) + gy * (y - y0);
    const amrex::Real floor = amrex::max(min_ros, amrex::Real(0.0));
    return amrex::max(R, floor);
}

/**
 * @brief Prescribed surface heat flux at a point and time
 *
 * @param[in] flux      Flux inside the disc [W/m2]; <= 0 is off
 * @param[in] cx, cy    Disc centre [m]
 * @param[in] radius    Disc radius [m]
 * @param[in] t_start   Time the flux switches on [s]
 * @param[in] t_end     Time it switches off [s]; negative = never
 * @param[in] x, y      Evaluation point [m]
 * @param[in] t         Time [s]
 * @return Heat flux [W/m2]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real prescribed_heat_flux_at(amrex::Real flux, amrex::Real cx, amrex::Real cy,
                                    amrex::Real radius, amrex::Real t_start, amrex::Real t_end,
                                    amrex::Real x, amrex::Real y, amrex::Real t) noexcept
{
    if (flux <= amrex::Real(0.0) || t < t_start || (t_end >= amrex::Real(0.0) && t >= t_end)) {
        return amrex::Real(0.0);
    }
    const amrex::Real dx = x - cx;
    const amrex::Real dy = y - cy;
    return (dx * dx + dy * dy <= radius * radius) ? flux : amrex::Real(0.0);
}

/**
 * @brief Prescribed heat flux of a straight burning band at a point and time
 *
 * The leading edge starts on the line through (x0, y0) perpendicular to the
 * unit direction (nx, ny) at t_start and moves along (nx, ny) at speed U. Only
 * the half plane ahead of the start line burns, over a strip of length
 * `length` centred on (x0, y0) along the edge. With a the distance of the
 * point ahead of the start line and s = U (t - t_start) - a its distance
 * behind the leading edge, the flux is
 *
 *   flux                                              for 0 <= s <= depth (flaming zone),
 *   flux * tail_ratio * exp(-(s - depth) / tail_len)  for s > depth, if tail_len > 0,
 *   0                                                 otherwise,
 *
 * times min(1, (t - t_start) / ramp) when ramp > 0. Zero before t_start, from
 * t_end on (t_end < 0 = never) and for flux <= 0. Once the band has passed, a
 * point has received flux * (depth + tail_ratio * tail_len) / U [J/m2]
 * (without the ramp).
 *
 * @param[in] flux        Flaming-zone flux [W/m2]
 * @param[in] x0, y0      Point on the start line, centre of the band [m]
 * @param[in] nx, ny      Unit direction the band moves in [-]
 * @param[in] length      Band length along the edge [m]
 * @param[in] depth       Flaming-zone depth behind the edge [m]
 * @param[in] U           Speed of the edge [m/s]
 * @param[in] tail_len    e-folding length of the tail behind the flaming zone [m]; <= 0 off
 * @param[in] tail_ratio  Tail flux at the back of the flaming zone over flux [-]
 * @param[in] ramp        Time over which the flux ramps up from t_start [s]; <= 0 off
 * @param[in] t_start     Time the edge leaves the start line [s]
 * @param[in] t_end       Time the band switches off [s]; negative = never
 * @param[in] x, y        Evaluation point [m]
 * @param[in] t           Time [s]
 * @return Heat flux [W/m2]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real prescribed_band_flux_at(amrex::Real flux, amrex::Real x0, amrex::Real y0,
                                    amrex::Real nx, amrex::Real ny, amrex::Real length,
                                    amrex::Real depth, amrex::Real U,
                                    amrex::Real tail_len, amrex::Real tail_ratio, amrex::Real ramp,
                                    amrex::Real t_start, amrex::Real t_end,
                                    amrex::Real x, amrex::Real y, amrex::Real t) noexcept
{
    const amrex::Real zero(0.0);
    if (flux <= zero || t < t_start || (t_end >= zero && t >= t_end)) { return zero; }
    const amrex::Real rx = x - x0, ry = y - y0;
    const amrex::Real a  = rx * nx + ry * ny;     // distance ahead of the start line
    const amrex::Real b  = -rx * ny + ry * nx;    // distance along the edge from the centre
    if (a < zero || amrex::Real(2.0) * std::abs(b) > length) { return zero; }
    const amrex::Real s = U * (t - t_start) - a;  // distance behind the leading edge
    if (s < zero) { return zero; }
    amrex::Real q = zero;
    if (s <= depth) {
        q = flux;
    } else if (tail_len > zero) {
        q = flux * tail_ratio * std::exp(-(s - depth) / tail_len);
    }
    if (ramp > zero) { q *= amrex::min(amrex::Real(1.0), (t - t_start) / ramp); }
    return q;
}

#endif
