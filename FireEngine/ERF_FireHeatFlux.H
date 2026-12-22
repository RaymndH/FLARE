// Sensible heat flux and fuel consumption for the fire layer.
//
// The heat flux Q [W/m²] per cell is the mean over the step of the
// exponential burnout, dw/dt = -w / tau_res:
//   Q = h_fuel [J/kg] * w_n [kg/m²] * (1 - exp(-dt / tau_res)) / dt
//
// so that the energy handed to the atmosphere over the step, Q dt, is exactly
// the heat of the fuel consumed in it, h (w_n - w_{n+1}). The instantaneous
// power at the start of the step, h w_n / tau_res, used until 2026-10, is
// larger by (dt/tau)/(1 - exp(-dt/tau)): 19 % at tau = 2.75 s and dt = 1 s,
// 13 % for the SFIRE grass burn time at dt = 2 s.
//
// tau_res is the effective cell residence time:
//   tau_res [s] = dx_fire [m] / ROS [m/s]   (time for front to cross one fire cell)
//
// This is preferred over the SAV-based residence time (= 384 / sigma min, Anderson
// 1969 as Rothermel 1983 writes it, with the characteristic sigma of the bed),
// which describes particle burnout time (~seconds for fine fuels) rather than
// the grid-scale burn duration. The SAV-based value is used only as a floor.
//
// Fuel load is depleted each atmospheric timestep using the exact exponential:
//   w_new = w_old * exp(-dt_atm / tau_res)
//
// References:
//   Albini, F.A. (1976). Estimating wildfire behavior and effects.
//     USDA Forest Service General Technical Report INT-30.
//   Rothermel, R.C. (1983). How to predict the spread and intensity of
//     forest and range fires. USDA Forest Service GTR INT-143.
//   Byram, G.M. (1959). Combustion of forest fuels. In: Forest Fire:
//     Control and Use, pp. 61-89.
//
// Unit conventions:
//   fuel loads        — lb/ft²  (as returned by get_anderson_fuel_params())
//   fuel SAV          — ft⁻¹   (as returned by get_anderson_fuel_params())
//   rho_p             — lb/ft³  (as returned by get_anderson_fuel_params())
//   heat_content      — BTU/lb  (as returned by get_anderson_fuel_params())
//   fire_fuel_load    — kg/m²   (stored on fire grid after init conversion)
//   fire_heat_flux    — W/m²    (output field on fire grid)

#ifndef ERF_FIRE_HEAT_FLUX_H
#define ERF_FIRE_HEAT_FLUX_H

#include <AMReX_MultiFab.H>
#include <ERF_Rothermel.H>
#include <ERF_FuelModels.H>
#include <ERF_Constants.H>
#include <cmath>

// Flame residence time of Anderson (1969, Res. Pap. INT-69: 8 min per inch of
// particle diameter) as Rothermel (1983, GTR INT-143, appendix C) writes it,
// t_r = 384 / sigma [min] with sigma in ft^-1, i.e. 23040 / sigma in seconds.
// Until November 2026 the floor was 301 rho_p / sigma [s], which has no source
// and gave 0.42 of this at rho_p = 32 lb/ft^3 (2.75 s against 6.58 s for FM1).
constexpr amrex::Real FIRE_RESIDENCE_S_FT = 384.0 * 60.0;

// Fixed SAV values [ft⁻¹] for 10-hr and 100-hr dead fuel classes
// (Anderson 1982, FBFM13 table standard values).
constexpr amrex::Real FIRE_SIGMA_D10  = 109.0;
constexpr amrex::Real FIRE_SIGMA_D100 =  30.0;

/**
 * @brief Load-weighted surface-area-to-volume ratio of the dead fuel [1/ft].
 *
 * (w_d1 sigma_d1 + w_d10 sigma_d10 + w_d100 sigma_d100) / (w_d1 + w_d10 + w_d100),
 * sigma_d1 when there is no dead load. The moisture of extinction uses it (the
 * residence time took it until November 2026 and now takes characteristic_sav);
 * two of the four call sites used to drop the 10-h and 100-h terms (FM10: 600
 * instead of 636.8 1/ft).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real dead_fuel_weighted_sav (amrex::Real w_d1, amrex::Real w_d10, amrex::Real w_d100,
                                    amrex::Real sigma_d1)
{
    const amrex::Real dead_w = w_d1 + w_d10 + w_d100;
    // floored denominator before the select: a non-burnable slot has zero
    // loads and the unselected 0/0 is speculated under the fpe traps
    const amrex::Real sav = (w_d1*sigma_d1 + w_d10*FIRE_SIGMA_D10 + w_d100*FIRE_SIGMA_D100)
                          / amrex::max(dead_w, amrex::Real(1.0e-10));
    return (dead_w > 1.0e-10) ? sav : sigma_d1;
}

/**
 * @brief Characteristic surface-area-to-volume ratio of the fuel bed [1/ft].
 *
 * The surface-area-weighted mean over every class, sum(w_i sigma_i^2) /
 * sum(w_i sigma_i) (the particle surface area of a class goes as w_i sigma_i /
 * rho_p, rho_p the same for all), the sigma Rothermel (1983, appendix C) puts in
 * the residence time: it returns the times of his Table C-1 (FM1 0.110, FM2
 * 0.138, FM4 0.221, FM10 0.218 min). The load-weighted dead mean
 * (dead_fuel_weighted_sav) over-weights the coarse classes, which carry load but
 * little surface: FM4 954 against 1739 1/ft, FM10 638 against 1765.
 * sigma_d1 when the bed has no load.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real characteristic_sav (const FuelModelParams& fp)
{
    const amrex::Real a1  = fp.w_d1   * fp.sigma_d1;
    const amrex::Real a10 = fp.w_d10  * FIRE_SIGMA_D10;
    const amrex::Real a100= fp.w_d100 * FIRE_SIGMA_D100;
    const amrex::Real alh = fp.w_lh   * fp.sigma_lh;
    const amrex::Real alw = fp.w_lw   * fp.sigma_lw;
    const amrex::Real area = a1 + a10 + a100 + alh + alw;
    const amrex::Real num  = a1 * fp.sigma_d1 + a10 * FIRE_SIGMA_D10 + a100 * FIRE_SIGMA_D100
                           + alh * fp.sigma_lh + alw * fp.sigma_lw;
    // floored denominator before the select (an unselected 0/0 is speculated under the fpe traps)
    const amrex::Real sav = num / amrex::max(area, amrex::Real(1.0e-10));
    return (area > 1.0e-10) ? sav : fp.sigma_d1;
}

/**
 * @brief Flame residence time from the surface-area-to-volume ratio [s].
 *
 * tau [s] = 23040 / sigma [ft⁻¹] (384 / sigma min; Anderson 1969, Rothermel 1983),
 * sigma the characteristic SAV of the bed (characteristic_sav).
 * Used as a floor on the cell-based tau_res and for fallback when ROS ~ 0.
 * Returns a floor of 1.0 s.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_residence_time_s(amrex::Real sigma_ft) noexcept
{
    if (sigma_ft <= 0.0) { return 1.0; }
    amrex::Real tau = FIRE_RESIDENCE_S_FT / sigma_ft;
    return amrex::max(static_cast<amrex::Real>(tau), static_cast<amrex::Real>(1.0));
}

/**
 * @brief Sensible heat flux at one cell over one step [W/m²].
 *
 * Q = fuel_load_remain [kg/m²] * h_fuel [J/kg] * (1 - exp(-dt / tau_res)) / dt
 *
 * The mean power of dw/dt = -w/tau_res over the step, so Q dt equals the
 * heat of the fuel deplete_fuel_load() removes in the same step. Returns 0
 * for unburned cells (phi >= 0) or when fuel is exhausted; with dt <= 0 the
 * instantaneous power h w / tau_res.
 *
 * @param[in] phi                  Level-set value (burned if < 0)
 * @param[in] fuel_load_remain     Remaining fuel load [kg/m²]
 * @param[in] h_fuel_J_per_kg      Heat content [J/kg]
 * @param[in] tau_res_s            Cell residence time [s]
 * @param[in] dt_s                 Step over which the flux is applied [s]
 * @return Heat flux [W/m²], non-negative
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real compute_heat_flux_cell(
    amrex::Real phi,
    amrex::Real fuel_load_remain,
    amrex::Real h_fuel_J_per_kg,
    amrex::Real tau_res_s,
    amrex::Real dt_s) noexcept
{
    if (phi >= 0.0)              return 0.0;
    if (fuel_load_remain <= 0.0) return 0.0;
    if (tau_res_s <= 0.0)        return 0.0;
    // dt floored at 0 in the exponent, and the divide by 1 at dt = 0, before
    // the select: both forms are evaluated (an unselected x/0 or e^{+large}
    // would be speculated, and is evaluated outright at -O0), so a
    // non-positive dt must not reach either as it is. The divisor is chosen
    // between two values, so no step, however small, is floored.
    const amrex::Real dt_pos = amrex::max(dt_s, amrex::Real(0.0));
    const amrex::Real step_mean = -std::expm1(-dt_pos / tau_res_s) / ((dt_pos > 0.0) ? dt_pos : amrex::Real(1.0));
    const amrex::Real rate = (dt_s > 0.0) ? step_mean : amrex::Real(1.0) / tau_res_s;
    return amrex::max(amrex::Real(0.0), fuel_load_remain * h_fuel_J_per_kg * rate);
}

/**
 * @brief Deplete fuel load using the exact exponential solution.
 *
 * w_new = w_old * exp(-dt_fire_s / tau_res_s)
 *
 * Exact solution to dw/dt = -w/tau_res. Unconditionally stable.
 * Only applied when phi < 0 (burned cell).
 *
 * @param[in] phi              Level-set value (burned if < 0)
 * @param[in] fuel_load_remain Current fuel load [kg/m²]
 * @param[in] tau_res_s        Cell residence time [s]
 * @param[in] dt_fire_s        Atmospheric timestep [s]
 * @return Updated fuel load [kg/m²], minimum 0
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real deplete_fuel_load(
    amrex::Real phi,
    amrex::Real fuel_load_remain,
    amrex::Real tau_res_s,
    amrex::Real dt_fire_s) noexcept
{
    if (phi >= 0.0)                            return fuel_load_remain;
    if (tau_res_s <= 0.0 || dt_fire_s <= 0.0) return fuel_load_remain;
    return amrex::max(static_cast<amrex::Real>(0.0), static_cast<amrex::Real>(fuel_load_remain * std::exp(-dt_fire_s / tau_res_s)));
}

/**
 * @brief Fill fire_heat_flux and deplete fire_fuel_load for one atmospheric timestep.
 *
 * For each burned cell (phi < 0), the per-cell residence time is computed as:
 *   tau_cell = max(dx_fire / ros_cell, tau_sav_floor)
 * or, with erf.fire.burnout_model = sfire, the fuel model's burnout e-folding
 * time (WRF-SFIRE burn time / 0.8514) regardless of the rate of spread,
 * where ros_cell is the local ROS from fire_ros (floored at 1e-6 m/s to avoid
 * division by zero). This avoids the global-max-ROS bug where one boundary
 * artifact cell (with spuriously high ROS) would set tau for all burned cells.
 *
 *   Q    = fuel_load * h_fuel * (1 - exp(-dt_atm / tau_cell)) / dt_atm   [W/m²]
 *   w_new = fuel_load * exp(-dt_atm / tau_cell)                           [kg/m²]
 *
 * dt_fire_s corresponds to the full atmospheric dt, not the CFL substep.
 *
 * Phase 10: When fuel_model_mf != nullptr, reads per-cell fuel code and computes
 * per-cell heat content. When nullptr, uses global fp.heat_content.
 *
 * @param[out] fire_heat_flux     Heat flux [W/m²]
 * @param[in,out] fire_fuel_load  Fuel load [kg/m²], modified in-place
 * @param[in] fire_phi            Level-set field
 * @param[in] fire_ros            Rate-of-spread field [m/s]
 * @param[in] fp                  Fuel model parameters (Rothermel units)
 * @param[in] dx_fire             Fire grid cell size [m]
 * @param[in] tau_sav_floor       SAV-based residence time floor [s], from the
 *                                uniform fuel model or erf.fire.tau_residence_s
 * @param[in] tau_from_fuel       Derive the floor per cell from the cell's own
 *                                fuel model instead of tau_sav_floor. Set with
 *                                a per-cell fuel table and no explicit
 *                                erf.fire.tau_residence_s, so a per-fuel run
 *                                does not take a residence time from
 *                                erf.fire.fuel_model_id
 * @param[in] dt_fire_s           Atmospheric timestep [s]
 * @param[in] fuel_model_mf       Optional per-cell fuel model codes (nullptr = uniform)
 * @param[in] tau_burnout_uniform Fuel-model burnout e-folding time [s] replacing the
 *                                residence time when > 0 (erf.fire.burnout_model = sfire,
 *                                uniform fuel)
 * @param[in] d_tau_burnout       Device table of that time by fuel slot (ERF_FuelModels.H) for
 *                                a spatial fuel map; nullptr keeps the residence time
 * @param[in] fuel_set            Fuel model set of the map's codes (ERF_FuelModels.H)
 * @param[in] M_live              Live herbaceous moisture for the Scott-Burgan curing transfer
 * @param[in] fp_tbl              Device fuel properties by slot, so the deck-defined
 *                                models of ERF_CustomFuel.H carry their own heat
 *                                content; nullptr reads the published sets only
 * @param[in] fp_tbl_size         Entries in fp_tbl
 */
inline void fill_fire_heat_flux(
    amrex::MultiFab& fire_heat_flux,
    amrex::MultiFab& fire_fuel_load,
    const amrex::MultiFab& fire_phi,
    const amrex::MultiFab& fire_ros,
    const FuelModelParams& fp,
    amrex::Real dx_fire,
    amrex::Real tau_sav_floor,
    amrex::Real dt_fire_s,
    const amrex::MultiFab* fuel_model_mf = nullptr,
    amrex::Real tau_burnout_uniform = 0.0,
    const amrex::Real* d_tau_burnout = nullptr,
    int fuel_set = 0,
    amrex::Real M_live = -1.0,
    const FuelModelParams* fp_tbl = nullptr,
    int fp_tbl_size = 0,
    bool tau_from_fuel = false)
{
    using namespace amrex;

    // 1 BTU/lb = 2326 J/kg
    // Compute heat content based on whether spatial fuel map is used
    Real h_fuel_J_per_kg;

    if (fuel_model_mf == nullptr) {
        // Uniform fuel: use global parameters
        h_fuel_J_per_kg = fp.heat_content * 2326.0;
    } else {
        h_fuel_J_per_kg = 0.0;  // Will be set per-cell
    }

    for (MFIter mfi(fire_phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();

        auto const phi_arr  = fire_phi.const_array(mfi);
        auto const ros_arr  = fire_ros.const_array(mfi);
        auto Q_arr          = fire_heat_flux.array(mfi);
        auto fuel_arr       = fire_fuel_load.array(mfi);

        if (fuel_model_mf != nullptr) {
            auto const fuel_code_arr = fuel_model_mf->const_array(mfi);

            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(const IntVect& iv) {
                int i = iv[0], j = iv[1], k = iv[2];

                Real phi_val = phi_arr(i, j, k);
                Real w_cur   = fuel_arr(i, j, k);

                // Get per-cell fuel code and look up heat content
                int fuel_code = static_cast<int>(fuel_code_arr(i, j, k) + 0.5_rt);
                FuelModelParams fp_cell = fuel_params_at_code(fuel_code, fuel_set, M_live, fp_tbl, fp_tbl_size);
                Real h_fuel_cell = fp_cell.heat_content * 2326.0_rt;

                // Per-cell residence time: floor ROS at 1e-6 m/s to avoid divide-by-zero;
                // or the fuel model's burnout time when a table is given.
                Real ros_cell  = amrex::max(ros_arr(i, j, k), 1.0e-6_rt);
                // With a per-cell fuel table the residence-time floor is the
                // cell's own, not the uniform model's: a per-fuel run must not
                // take a burn time from erf.fire.fuel_model_id.
                Real tau_floor = tau_sav_floor;
                if (tau_from_fuel) {
                    tau_floor = compute_residence_time_s(characteristic_sav(fp_cell));
                }
                Real tau_cell  = amrex::max(dx_fire / ros_cell, tau_floor);
                if (d_tau_burnout != nullptr) {
                    int slot = fuel_slot(fuel_code);
                    if (slot < 1) slot = 1;   // unknown codes: model 1, as the heat content does
                    tau_cell = d_tau_burnout[slot];
                }

                Q_arr(i, j, k)    = compute_heat_flux_cell(phi_val, w_cur, h_fuel_cell, tau_cell, dt_fire_s);
                fuel_arr(i, j, k) = deplete_fuel_load(phi_val, w_cur, tau_cell, dt_fire_s);
            });
        } else {
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(const IntVect& iv) {
                int i = iv[0], j = iv[1], k = iv[2];

                Real phi_val = phi_arr(i, j, k);
                Real w_cur   = fuel_arr(i, j, k);

                // Per-cell residence time: floor ROS at 1e-6 m/s to avoid divide-by-zero;
                // or the fuel model's burnout time when one is given.
                Real ros_cell  = amrex::max(ros_arr(i, j, k), 1.0e-6_rt);
                Real tau_cell  = (tau_burnout_uniform > 0.0_rt)
                               ? tau_burnout_uniform
                               : amrex::max(dx_fire / ros_cell, tau_sav_floor);

                Q_arr(i, j, k)    = compute_heat_flux_cell(phi_val, w_cur, h_fuel_J_per_kg, tau_cell, dt_fire_s);
                fuel_arr(i, j, k) = deplete_fuel_load(phi_val, w_cur, tau_cell, dt_fire_s);
            });
        }
    }
}

// Compute fire latent heat flux [W/m2] from sensible heat flux and fuel moisture.
//
// WRF-SFIRE's bookkeeping (module_fr_sfire_atm.F): the burn rate Q/h is read as
// a wet-mass rate, of which the share b = M/(1 + M) is fuel water and the rest
// dry fuel yielding f_w = 0.56 kg of water of combustion per kg. The loads the
// fuel models carry are oven-dry, for which the water released per unit dry
// fuel is M + 0.56 and the factor would be (M + 0.56) instead of b + (1 - b)
// 0.56: 0.640 against 0.593 at M = 0.08 (7 %) and 0.860 against 0.662 at
// M = 0.30 (23 %). The SFIRE form is kept for parity with WRF-SFIRE and the
// Community Fire Behavior Model; fire_coupling.rst states the basis.
inline void compute_fire_latent_flux(
    amrex::MultiFab& Q_lat_out,
    const amrex::MultiFab& Q_sfc,
    amrex::Real M_f,
    amrex::Real h_fuel_Jkg,
    amrex::Real live_fraction = 0.0,
    amrex::Real M_live = 0.0)
{
    if (h_fuel_Jkg <= 0.0) {
        Q_lat_out.setVal(0.0);
        return;
    }

    // ERF's latent heat, the one the coupling divides the latent flux by to get
    // the vapour mass, so the fuel water round-trips exactly (WRF-SFIRE's 2.501e6
    // until November 2026 injected 0.04 % more vapour than the fuel held)
    constexpr amrex::Real L_V = L_v;
    amrex::Real bmst = M_f / (1.0 + M_f);
    constexpr amrex::Real f_water = 0.56;
    amrex::Real ratio = L_V / h_fuel_Jkg;

    for (amrex::MFIter mfi(Q_sfc, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& q_sfc_a = Q_sfc.array(mfi);
        auto const& q_lat_a = Q_lat_out.array(mfi);
        auto const& bx = mfi.tilebox();
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(const amrex::IntVect& iv) {
            // Dead share: WRF-SFIRE's water per kg of fuel (bmst + (1 - bmst) 0.56). Live share
            // (erf.fire.latent_live_fraction, 2026-12-11): the live fuel's water per kg DRY fuel,
            // M_live + 0.56, since the heat flux counts dry fuel (heat_content is per dry kg)
            amrex::Real factor = ratio * ((1.0 - live_fraction) * (bmst + (1.0 - bmst) * f_water)
                                          + live_fraction * (M_live + f_water));
            q_lat_a(iv) = factor * q_sfc_a(iv);
        });
    }
}

#endif