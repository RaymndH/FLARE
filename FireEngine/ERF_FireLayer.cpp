#include <ERF_FireLayer.H>
#include "ERF_FireModelSummary.H"
#include <ERF_PrescribedFire.H>
#include <ERF.H>
#include <ERF_SurfaceLayer.H>
#include <ERF_FirePrerequisites.H>
#include <ERF_FireGrid.H>
#include <ERF_FireWindExtract.H>
#include <ERF_FireSurfaceHeight.H>
#include <ERF_TerrainSlope.H>
#include <ERF_HybridRos.H>
#include <ERF_FireTerrainReader.H>
#include <ERF_FireBoundaryGuard.H>
#include <ERF_FireRegionGhostFill.H>
#include <ERF_HostFabView.H>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <ERF_FirePlotfile.H>
#include <limits>
#include <array>
#include <iomanip>

#include <AMReX_Reduce.H>

using namespace amrex;

// Debug diagnostics over the fire grid.
//
// These run as AMReX device reductions rather than host loops: with
// the_arena_is_managed defaulting to false, a MultiFab's data is device-only
// under CUDA and cannot be dereferenced from the host at all.
//
// Namespace scope, not FireLayer members, because nvcc forbids an extended
// __device__ lambda inside a function with private or protected class access.
namespace erf_fire_diag {

struct BurningRosStats {
    amrex::Real max_ros  = 0.0;   ///< Max ROS over burning cells [m/s]
    amrex::Real mean_ros = 0.0;   ///< Mean ROS over burning cells [m/s]
    amrex::Long n_cells  = 0;     ///< Number of burning cells
};

// Masked ROS statistics over burning cells (phi < 0), reduced across ranks.
// With no burning cells anywhere, max and mean are both 0, matching the
// host-loop version this replaces.
BurningRosStats burning_ros_stats (const amrex::MultiFab& ros,
                                   const amrex::MultiFab& phi)
{
    ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Real, Real, unsigned long long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(ros); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const ros_arr = ros.const_array(mfi);
        auto const phi_arr = phi.const_array(mfi);
        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            if (phi_arr(i,j,k,0) < 0.0_rt) {
                const Real r = ros_arr(i,j,k,0);
                return {r, r, 1ull};
            }
            return {0.0_rt, 0.0_rt, 0ull};
        });
    }

    ReduceTuple hv = reduce_data.value(reduce_op);
    Real max_ros = amrex::get<0>(hv);
    Real sum_ros = amrex::get<1>(hv);
    amrex::Long n_cells = static_cast<amrex::Long>(amrex::get<2>(hv));

    ParallelDescriptor::ReduceRealMax(max_ros);
    ParallelDescriptor::ReduceRealSum(sum_ros);
    ParallelDescriptor::ReduceLongSum(n_cells);

    BurningRosStats stats;
    stats.max_ros  = max_ros;
    stats.n_cells  = n_cells;
    // divide by a floored count before the select (0/0 would be speculated)
    stats.mean_ros = (n_cells > 0) ? sum_ros / amrex::max(Real(n_cells), Real(1.0)) : 0.0_rt;
    return stats;
}

// Number of cells with phi < 0, reduced across ranks.
amrex::Long count_burning_cells (const amrex::MultiFab& phi)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<unsigned long long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const phi_arr = phi.const_array(mfi);
        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            return { (phi_arr(i,j,k,0) < 0.0_rt) ? 1ull : 0ull };
        });
    }

    amrex::Long n = static_cast<amrex::Long>(amrex::get<0>(reduce_data.value(reduce_op)));
    ParallelDescriptor::ReduceLongSum(n);
    return n;
}

} // namespace erf_fire_diag

void FireLayer::verify_prerequisites(const ERF& erf, int lev)
{
    verify_native_fire_prerequisites(erf, lev, m_params);
}

void FireLayer::start_run(Real stop_time, int max_step, int steps_per_coarse_step)
{
    // For the reach estimate at ignition
    set_run_end(stop_time, max_step, steps_per_coarse_step);

    // Verify that at least one cell was marked during fire initialization,
    // unless the ignition is deferred or absent on purpose: a perimeter polygon stamped at
    // erf.fire.ignition.polygon_time > 0 (spin-up first) or a timed
    // ignition schedule, either of which legitimately leaves the domain
    // unburned at t = 0.
    // A run driven only by erf.fire.prescribed_heat has no front at
    // all, by design.
    const bool deferred_ignition =
        (m_params.ignition.has_polygon() && m_params.ignition.polygon_time > 0.0)
        || !m_params.ignition.ignition_schedule_file.empty()
        || m_params.ignition.threshold_enable
        || m_params.prescribed_heat.enabled()
        || m_params.replay.enabled();          // the replay sets the front from its arrival times
    if (const MultiFab* phi = get_levelset(); phi && !deferred_ignition) {
        Real phi_min = phi->min(0);
        if (!(phi_min < 0.0_rt)) {
            const Geometry& gf = get_fire_geom();
            std::ostringstream msg;
            msg << "[FIRE] Fire initialization failed: no cells were marked as burned. "
                << "Check ignition parameters (ignition_x, ignition_y, ignition_r";
            for (const auto& f : m_params.ignition.polygon_files) { msg << ", " << f; }
            msg << "): the fire grid "
                << "on level " << m_lev << " covers x " << gf.ProbLo(0) << " to " << gf.ProbHi(0)
                << " m, y " << gf.ProbLo(1) << " to " << gf.ProbHi(1) << " m.";
            amrex::Abort(msg.str());
        }
    }
}

void FireLayer::write_plotfile(const std::string& plotfile_prefix, Real time, int step) const
{
    WriteFirePlotfile(plotfile_prefix, *this, time, step);
}

void FireLayer::initialize(const ERF& erf,
                           int lev,
                           const FireGrid& fg,
                           const SurfaceLayer* surface_layer_ptr,
                           const MultiFab* z_phys_nd_atm)
{
    const FireParams& fire_params = m_params;
    m_lev    = lev;
    m_fg     = fg;
    // PARTIALZ: cells in the level's columns (a refined level may stop below the domain top)
    m_nz = erf.boxArray(lev).minimalBox().bigEnd(2) + 1;

    fire_phi        = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 3);
    fire_wind_ref   = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 0);
    fire_wind_ref_10m = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 0);
    fire_wind_eff   = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 0);
    fire_wind_extract_z = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_slopes     = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 1);
    fire_surface_z  = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_col_ground = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 4, 0);
    fire_curvature  = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_ros        = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_fuel_load  = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_fuel_mc    = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 5, 0);
    fire_mext       = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_heat_flux  = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_spread_vec = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 0);
    fire_arrival_time = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_disp_accum   = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 4, 0);
    fire_surface_temp = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_surface_rh   = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);

    // Phase 5: Heat flux and diagnostics fields
    fire_fireline_intensity = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_heat_release = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_fuel_load_initial = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_flame_length = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    // The level set of the previous subcycle (arrival-time stamp) and the
    // stage fields of the level-set drivers, allocated once.
    if (m_params.propagation_method == "levelset") {
        m_phi_prev = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        m_ls_scratch.define(m_fg.ba, m_fg.dm);
    }

    // Phase 9 diagnostics
    fire_flame_temp = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_crown_fraction_burned = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    if (m_params.compute_flame_tilt) {
        fire_flame_tilt = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    }
    if (m_params.crown.enable) {
        fire_crown_active = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_crown_load = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_crown_ros_active = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_crown_factor = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_crown_factor->setVal(1.0_rt);
        m_crown_surface_ros = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        m_crown_surface_ros_pre_accel = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        m_crown_surface_ros_pre_accel->setVal(0.0_rt);
        m_crown_surface_intensity = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        m_crown_surface_flame_length = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    }

    fire_phi->setVal(1.0);
    fire_spread_vec->setVal(0.0_rt);
    fire_wind_ref->setVal(0.0);
    fire_wind_ref_10m->setVal(0.0);
    fire_wind_eff->setVal(0.0);
    fire_wind_extract_z->setVal(0.0);
    fire_slopes->setVal(0.0);
    fire_curvature->setVal(0.0);
    fire_ros->setVal(0.0);
    // Written by compute_heat_flux_and_diagnostics() from the first step on;
    // the initial plotfile carried whatever the allocator held before that.
    fire_heat_flux->setVal(0.0_rt);
    fire_arrival_time->setVal(-1.0_rt);
    fire_disp_accum->setVal(0.0_rt);
    // component 3, the FARSITE distance clock at a cell's burn, is -1 until
    // the front-cell update stamps it: a spot landing or a scheduled polygon
    // dates its cells without it and the update takes the clock at that time
    fire_disp_accum->setVal(-1.0_rt, 3, 1);
    fire_surface_temp->setVal(0.0);
    fire_surface_rh->setVal(0.0);
    // Rain per fire cell: the atmosphere's rain per column (erf.fire.precip_source =
    // atmosphere) or the uniform rate, kept only when it can wet the dead classes.
    if (m_params.moisture_dynamic &&
        (m_params.precip_source == "atmosphere" || m_params.precip_rate_mm_hr > 0.0_rt)) {
        fire_precip_rate = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_precip_rate->setVal(m_params.precip_source == "atmosphere" ? 0.0_rt : m_params.precip_rate_mm_hr);
    }
    fire_fireline_intensity->setVal(0.0_rt);
    fire_heat_release->setVal(0.0_rt);
    fire_flame_length->setVal(0.0_rt);
    fire_flame_temp->setVal(0.0_rt);
    fire_crown_fraction_burned->setVal(0.0_rt);
    if (fire_flame_tilt) {
        fire_flame_tilt->setVal(0.0_rt);
    }
    if (fire_crown_active) {
        fire_crown_active->setVal(0.0_rt);
    }
    if (fire_crown_load) {
        fire_crown_load->setVal(m_params.crown.canopy_bulk_den * m_params.crown.canopy_depth);
    }
    if (fire_crown_ros_active) {
        fire_crown_ros_active->setVal(0.0_rt);
    }

    // The k = 0 slabs of the level's boxes, for the fields the engine keeps per
    // atmospheric column (the coupler holds the lagged fluxes on the same layout)
    // (with erf.fire.region the fire grid has boxes and owners of its own)
    const BoxArray ba_atm_2d = fire_column_slabs(m_fg);
    const DistributionMapping& dm_atm = m_fg.dm;
    // The roughness of each atmospheric column, from the surface layer
    // (erf.fire.wind_sample_z0_source = surface_layer)
    if (m_params.wind_z0_from_surface_layer) {
        // ERF::InitData_post stops a fire engine run without a surface layer first
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(surface_layer_ptr != nullptr,
            "[FIRE] erf.fire.wind_sample_z0_source = surface_layer needs a surface layer at the"
            " bottom boundary (zlo.type = surface_layer)");
        m_surface_layer = surface_layer_ptr;
        m_geom_atm = erf.Geom(lev);
        // one ghost column for the bilinear stencil, none in z (the seam's layout)
        m_z0_atm  = std::make_unique<MultiFab>(ba_atm_2d, dm_atm, 1, IntVect(1, 1, 0));
        m_z0_fire = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        refresh_column_z0();
    }
    // The surface precipitation accumulation the rain per column is measured from
    // (erf.fire.precip_source = atmosphere): zero at a fresh start, as the scheme's
    // accumulators are; a restart restores it from the checkpoint.
    if (m_params.precip_source == "atmosphere") {
        m_precip_accum_prev = std::make_unique<MultiFab>(ba_atm_2d, dm_atm, 1, 0);
        m_precip_accum_prev->setVal(0.0_rt);
        m_precip_prev_valid = true;
    }

    fire_latent_flux = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_latent_flux->setVal(0.0_rt);

    // Phase 8: Albini spotting diagnostics
    if (m_params.spotting.enable) {
        fire_albini_data = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 4, 0);
        fire_albini_data->setVal(0.0_rt);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Albini spotting enabled: "
                           << "I_B_min=" << m_params.spotting.I_B_min << " kW/m, "
                           << "P_base=" << m_params.spotting.P_base << "\n";
        }
    }

    // Phase 12: Allocate per-cell acceleration state for temporal model.
    // Only allocated when both enable and use_temporal are true.
    // When disabled or size-based, fire_accel_state stays nullptr.
    if (m_params.accel.enable && m_params.accel.use_temporal) {
        fire_accel_state = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 3, 0);
        fire_accel_state->setVal(0.0_rt);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Fire acceleration enabled (temporal model): "
                           << "A_point=" << m_params.accel.A_point << " 1/min, "
                           << "A_line=" << m_params.accel.A_line << " 1/min\n";
        }
    } else if (m_params.accel.enable) {
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Fire acceleration enabled (size-based model): "
                           << "L_acc=" << m_params.accel.L_acc << " m\n";
        }
    }

    // Deck-defined fuel models first: every fuel property read below, the fuel
    // map's own load and the coefficient tables all go through the slot table
    // this builds, so it has to exist before any of them.
    m_custom_fuel.init_from_inputs();
    // The unsheltered WAF, 1.83 / ln((20 + 0.36 h) / (0.13 h)) (Andrews 2012,
    // eq. 1), passes 1 for a bed deeper than 44.4 ft (13.53 m): the midflame
    // wind would exceed the 20 ft wind. A sanity bound, not the formula's
    // range of validity: the run stops above 13.5 m (WAF 0.9992 there).
    // Every tabulated fuel is at most 6 ft deep; a custom depth may reach
    // 50 m (ERF_CustomFuel.cpp).
    if (fire_params.use_waf) {
        constexpr Real waf_max_depth_m = 13.5_rt;
        for (int code = CUSTOM_FUEL_CODE_BASE; code < CUSTOM_FUEL_CODE_BASE + CUSTOM_FUEL_MAX; ++code) {
            if (!m_custom_fuel.has_code(code)) { continue; }
            const Real delta_ft = m_custom_fuel.params(code).delta;
            // 0.1 mm absorbs the m -> ft -> m round trip of a depth given as 13.5
            if (delta_ft * 0.3048_rt > waf_max_depth_m + 1.0e-4_rt) {
                amrex::Abort("[FIRE] erf.fire.custom_fuel." + std::to_string(code) + ".depth_m = "
                             + std::to_string(delta_ft * 0.3048) + " m is above 13.5 m, the deepest bed the"
                             " unsheltered wind adjustment factor takes with erf.fire.use_waf (it reaches 1 at"
                             " 13.53 m): use a depth of at most 13.5 m or erf.fire.use_waf = false");
            }
        }
    }
    m_h_fuel_params = build_fuel_params_slot_table(fire_params.fuel_map.fuel_set_id(),
                                                   fire_params.moisture_live, m_custom_fuel);
    m_d_fuel_params.resize(m_h_fuel_params.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, m_h_fuel_params.begin(), m_h_fuel_params.end(),
                     m_d_fuel_params.begin());
    if (fire_params.fire_debug) { m_custom_fuel.print_summary(); }

    FuelModelParams fp = uniform_fuel_params();
    if (fire_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Uniform fuel model code=" << fire_params.fuel_model_id
                       << " set=" << fire_params.fuel_map.fuel_set << (fire_params.fuel_map.sb40_crosswalk ? " (crosswalk)" : "")
                       << " M_live=" << fire_params.moisture_live
                       << " w_d1=" << fp.w_d1 << " w_d10=" << fp.w_d10 << " w_d100=" << fp.w_d100
                       << " w_lh=" << fp.w_lh << " w_lw=" << fp.w_lw << " sigma_d1=" << fp.sigma_d1
                       << " delta=" << fp.delta << " Mx=" << fp.Mx << " heat=" << fp.heat_content
                       << " (lb/ft2, 1/ft, ft, -, BTU/lb)" << std::endl;
    }
    fire_fuel_load->setVal((fp.w_d1+fp.w_d10+fp.w_d100+fp.w_lh+fp.w_lw)*4.88243);
    m_fuel_load_initial_kg_m2 = (fp.w_d1+fp.w_d10+fp.w_d100+fp.w_lh+fp.w_lw)*4.88243_rt;
    fire_fuel_load_initial->setVal(m_fuel_load_initial_kg_m2);
    m_fuel_bed_depth_ft = fp.delta;
    m_avg_mc[0] = fire_params.moisture_1hr;
    m_avg_mc[1] = fire_params.moisture_10hr;
    m_avg_mc[2] = fire_params.moisture_100hr;
    m_avg_mc[3] = fire_params.moisture_live;
    m_avg_mc[4] = fire_params.moisture_live;

    fire_fuel_mc->setVal(0.0);
    {
        // Locals, not the FireParams reference: a [=] capture of a reference
        // copies the whole struct (strings and vectors) into the kernel.
        const Real m1   = fire_params.moisture_1hr;
        const Real m10  = fire_params.moisture_10hr;
        const Real m100 = fire_params.moisture_100hr;
        const Real mlv  = fire_params.moisture_live;
        for (MFIter mfi(*fire_fuel_mc); mfi.isValid(); ++mfi) {
            Array4<Real> mc = fire_fuel_mc->array(mfi);
            amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (const IntVect& iv) {
                mc(iv,0) = m1;
                mc(iv,1) = m10;
                mc(iv,2) = m100;
                mc(iv,3) = mlv;  // live herbaceous
                mc(iv,4) = mlv;  // live woody
            });
        }
    }

    fire_mext->setVal(compute_moisture_of_extinction(
        dead_fuel_weighted_sav(fp.w_d1, fp.w_d10, fp.w_d100, fp.sigma_d1)));

    compute_terrain_slopes(*fire_slopes, z_phys_nd_atm, erf.Geom(lev), m_fg, m_params.terrain_file_name);

    // Ground elevation of each fire cell's atmospheric column, used as the datum
    // for wind extraction. Always from the atmospheric terrain, even when a finer
    // terrain file supplies the slopes, since the wind profile being interpolated
    // belongs to that column.
    compute_fire_surface_height(*fire_surface_z, z_phys_nd_atm, erf.Geom(lev), m_fg);

    // Grounds of the four columns the bilinear wind stencil blends, so each can
    // be sampled at the same height above its own terrain.
    compute_fire_column_grounds(*fire_col_ground, z_phys_nd_atm, erf.Geom(lev), m_fg);
    fire_fill_boundary(*fire_slopes, m_fg.geom);
    compute_terrain_curvature(*fire_curvature, *fire_slopes, m_fg.geom);

    m_ignition_x = fire_params.ignition_x;
    m_ignition_y = fire_params.ignition_y;
    m_ignition_r = fire_params.ignition_r;

    // The level-set solver needs a true signed distance in metres; the FARSITE
    // path keeps the normalized [-1, 1] indicator convention.
    const bool phi_normalized = (m_params.propagation_method != "levelset");
    initialize_ignition(*fire_phi, m_fg.geom, m_ignition_x, m_ignition_y, m_ignition_r,
                        phi_normalized);
    fire_fill_boundary(*fire_phi, m_fg.geom);

    for (MFIter mfi(*fire_phi); mfi.isValid(); ++mfi) {
        auto phi_arr = fire_phi->const_array(mfi);
        auto at_arr  = fire_arrival_time->array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (const IntVect& iv) {
            if (phi_arr(iv) < 0.0_rt) at_arr(iv) = 0.0_rt;
        });
    }

    // Phase 10: Load spatial fuel map from file when specified.
    // File reading is CPU-only on rank 0; broadcast to all ranks; copy to device.
    if (!m_params.fuel_map.fuel_map_file.empty()) {
        const int fire_nx = m_fg.ba.minimalBox().length(0);
        const int fire_ny = m_fg.ba.minimalBox().length(1);
        std::vector<int> h_fuel_codes;
        int nodata_val = -9999;
        bool ok = false;
        if (m_params.fuel_map.fuel_map_format == "lcp") {
            ok = read_lcp_fuel_map(m_params.fuel_map.fuel_map_file,
                                   fire_nx, fire_ny, h_fuel_codes);
        } else {
            ok = read_ascii_fuel_map(m_params.fuel_map.fuel_map_file,
                                     fire_nx, fire_ny, h_fuel_codes, nodata_val,
                                     m_fg.geom.CellSize(0));
        }
        if (ok && m_params.fuel_map.sb40_crosswalk) {
            // The Community Fire Behavior Model's route for LANDFIRE data: the
            // Scott-Burgan codes become Anderson codes here, non-burnable 0.
            for (auto& c : h_fuel_codes) { c = sb40_to_anderson(c); }
        }
        if (ok) {
            m_d_fuel_codes.resize(h_fuel_codes.size());
            amrex::Gpu::copy(amrex::Gpu::hostToDevice,
                             h_fuel_codes.begin(), h_fuel_codes.end(),
                             m_d_fuel_codes.begin());
            fire_fuel_model = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
            fill_fuel_model_mf(*fire_fuel_model, m_d_fuel_codes.data(),
                               m_fg.geom, fire_nx);
            m_has_spatial_fuel = true;
            // A custom code in the raster with no block in the deck would
            // otherwise fall through to the set's unknown-code default.
            m_custom_fuel.validate_map_codes(*fire_fuel_model,
                                             m_params.fuel_map.nonburnable_codes);
            if (m_params.fuel_map.load_from_map) {
                // Each cell starts with its own model's load rather than the
                // uniform one; non-burnable codes of the Scott-Burgan set carry
                // none, and unknown codes follow the set's fall-through.
                fill_fuel_load_from_map(*fire_fuel_load, *fire_fuel_model,
                                        m_params.fuel_map.fuel_set_id(),
                                        m_params.fuel_map.sb40_active(),
                                        m_params.moisture_live,
                                        fuel_params_table(), fuel_params_table_size());
                // the per-cell initial load the re-entry fraction of the
                // spotting model and the diagnostics difference against
                MultiFab::Copy(*fire_fuel_load_initial, *fire_fuel_load, 0, 0, 1, 0);
                if (m_params.fire_debug) {
                    const Real dA = m_fg.geom.CellSize(0) * m_fg.geom.CellSize(1);
                    amrex::Print() << "[FIRE DEBUG] Fuel load from the map: " << fire_fuel_load->sum(0) * dA
                                   << " kg on the grid\n";
                }
            }
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] Loaded spatial fuel map '"
                               << m_params.fuel_map.fuel_map_file << "': "
                               << fire_nx << "x" << fire_ny << " cells\n";
            }
        } else {
            // Abort, not warn: a run without the map it was given silently
            // spreads with the uniform fuel, and rothermel_per_fuel,
            // load_from_map, nonburnable_codes and the fuel selector of the
            // hybrid model all fall back with it.
            amrex::Abort("[FIRE] erf.fire.fuel_map.file = '" + m_params.fuel_map.fuel_map_file
                         + "' cannot be read (missing, or not an ESRI ASCII / LCP raster)");
        }
    }

    // Phase 10: Apply firebreak barriers after ignition stamp.
    if (!m_params.firebreaks.empty() && fire_phi) {
        apply_firebreaks(*fire_phi, m_params.firebreaks, m_fg.geom);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Applied "
                           << m_params.n_firebreaks << " firebreak(s)\n";
        }
    }

    // Phase 11: Polygon ignition (initial fire perimeters from the vertex files).
    // Applied at t=0 as part of initialization, before the schedule, unless
    // erf.fire.ignition.polygon_time defers it to advance().
    if (m_params.ignition.has_polygon() && m_params.ignition.polygon_time <= 0.0) {
        apply_polygon_ignition(0.0);
    }

    // Fire-history replay: the arrival-time field (and the residual heat target)
    if (m_params.replay.enabled()) { load_replay(); }

    // Phase 11: Load ignition schedule if specified.
    // File reading and broadcast are handled inside load_ignition_schedule().
    if (!m_params.ignition.ignition_schedule_file.empty()) {
        load_ignition_schedule(m_params.ignition.ignition_schedule_file,
                               m_ignition_schedule);
        m_has_schedule = true;
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Loaded ignition schedule: "
                           << m_ignition_schedule.events.size()
                           << " events\n";
        }
    }

    m_fp.phi_threshold      = fire_params.farsite_phi_threshold;
    m_fp.coeff_a            = fire_params.farsite_coeff_a;
    m_fp.coeff_b            = fire_params.farsite_coeff_b;
    m_fp.coeff_c            = fire_params.farsite_coeff_c;
    m_fp.use_anderson_lw    = fire_params.farsite_use_anderson_lw;
    m_fp.gaussian_sigma     = fire_params.farsite_gaussian_sigma;
    m_fp.cfl_fire           = fire_params.farsite_cfl_fire;
    m_fp.front_update       = fire_params.farsite_front_update;
    m_fp.shape              = fire_params.farsite_shape;

    m_rc = rothermel_coefficients(fp, fire_params.moisture_1hr,
                                  fire_params.moisture_10hr,
                                  fire_params.moisture_100hr);

    // Phase 13A: Build the per-fuel wind height table and copy it to device.
    // When use_per_fuel_wind_ht = false, every fuel slot (1..FUEL_SLOT_COUNT-1;
    // slot 0 is the non-burnable slot and stays zero) equals wind_ref_ht (no-op).
    m_use_per_fuel_wind_ht = m_params.use_per_fuel_wind_ht;
    {
        auto h_fcwh = build_fcwh_table(m_params.wind_ref_ht, m_params.use_per_fuel_wind_ht);
        m_d_fcwh.resize(h_fcwh.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_fcwh.begin(), h_fcwh.end(), m_d_fcwh.begin());
        if (m_params.fire_debug && m_params.use_per_fuel_wind_ht) {
            amrex::Print() << "[FIRE DEBUG] Per-fuel wind height enabled. "
                           << "FM1 fcwh=" << h_fcwh[1] << " m, FM4 fcwh=" << h_fcwh[4] << " m\n";
        }
    }
    // The sampling height of every fire cell for the shared wind sampler, once:
    // the fuel map (read above) does not change during the run
    if (m_use_per_fuel_wind_ht && fire_fuel_model) { fill_per_fuel_wind_height(); }

    // Frozen wind: read the GUST field and sample the reference wind once,
    // with the same height inputs as the atmospheric sampler in advance()
    if (!m_params.frozen_wind_file.empty()) {
        m_frozen_wind = std::make_unique<FrozenWind>();
        m_frozen_wind->read(m_params.frozen_wind_file);
        m_frozen_wind_ref   = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 2, 0);
        m_frozen_extract_z  = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        MultiFab gust_ground(m_fg.ba, m_fg.dm, 1, 0);
        const bool per_fuel_ht = m_use_per_fuel_wind_ht && fire_fuel_model;
        m_frozen_wind->sample_reference_wind(*m_frozen_wind_ref, *m_frozen_extract_z, &gust_ground,
                                             m_fg.geom, m_params.sampled_wind_ht(),
                                             per_fuel_ht ? m_wind_ht_cell.get() : nullptr,
                                             m_params.wind_interp,
                                             m_params.wind_sample_ht, m_params.wind_sample_z0,
                                             m_params.wind_below_first_log);
        // GUST's ground against the atmosphere's, like with like: the ground of
        // the GUST column holding each fire cell centre against fire_surface_z,
        // ERF's column ground (information only: the fire keeps the
        // atmosphere's terrain for slope and heights)
        {
            MultiFab w_tmp(m_fg.ba, m_fg.dm, 2, 0), z_tmp(m_fg.ba, m_fg.dm, 1, 0);
            m_frozen_wind->sample_reference_wind(w_tmp, z_tmp, &gust_ground, m_fg.geom,
                                                 m_params.sampled_wind_ht(),
                                                 per_fuel_ht ? m_wind_ht_cell.get() : nullptr,
                                                 /*wind_interp=*/0, m_params.wind_sample_ht,
                                                 m_params.wind_sample_z0, m_params.wind_below_first_log);
        }
        MultiFab::Subtract(gust_ground, *fire_surface_z, 0, 0, 1, 0);
        const Real dground = gust_ground.norminf(0, 0);
        amrex::Print() << "[FIRE] Frozen wind: reference wind on the fire grid u in ["
                       << m_frozen_wind_ref->min(0) << ", " << m_frozen_wind_ref->max(0) << "], v in ["
                       << m_frozen_wind_ref->min(1) << ", " << m_frozen_wind_ref->max(1)
                       << "] m/s; largest |GUST ground - ERF ground| (column under each fire cell) = " << dground << " m\n";
        if (m_params.use_terrain_wind) {
            amrex::Print() << "[FIRE] Frozen wind: note: erf.fire.use_terrain_wind = true scales the frozen wind,"
                              " which already holds GUST's terrain effect\n";
        }
        // Ember spotting in the 3D field: the columns on the host of every
        // rank, read with the reference wind's interpolation inputs
        if (m_params.spotting.enable && m_params.spotting.frozen_drift()) {
            const bool with_w = (m_params.spotting.drift_wind == "frozen_uvw");
            m_frozen_host = std::make_unique<FrozenWindHost>();
            m_frozen_wind->gather_columns(*m_frozen_host, m_fg.geom, with_w);
            m_frozen_drift = std::make_unique<FrozenDrift>();
            m_frozen_drift->cols            = m_frozen_host->view;
            m_frozen_drift->bilinear        = (m_params.wind_interp == 1);
            m_frozen_drift->below_first_log = m_params.wind_below_first_log;
            m_frozen_drift->z0_log          = m_params.wind_sample_z0;
            m_frozen_drift->vertical        = with_w;
            amrex::Print() << "[FIRE] Frozen wind: ember spotting drifts in the 3D GUST field ("
                           << (with_w ? "u, v and w, " : "u and v, ")
                           << static_cast<double>(m_frozen_host->data.size() * sizeof(Real)) / (1024.0 * 1024.0)
                           << " MiB, the columns under the fire region, copied to every rank)\n";
        }
        // so that step-0 output and diagnostics before the first advance() see it
        MultiFab::Copy(*fire_wind_ref, *m_frozen_wind_ref, 0, 0, 2, 0);
        MultiFab::Copy(*fire_wind_extract_z, *m_frozen_extract_z, 0, 0, 1, 0);
    }

    // Phase 13B: Pre-compute alternative ROS model coefficients.
    {
        FuelModelParams fp_ros = uniform_fuel_params();
        if (m_params.uses_model("balbi")) {
            m_bc_default = compute_balbi_params(fp_ros, m_params.balbi,
                                                m_params.moisture_1hr);
            // Build per-fuel Balbi table when spatial fuel map is active
            if (m_has_spatial_fuel) {
                auto h_balbi = build_fuel_balbi_table(m_params.balbi, m_params.moisture_1hr, -1.0, m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                                                      fuel_params_table_host().data());
                m_d_balbi_table.resize(h_balbi.size());
                amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_balbi.begin(),
                                 h_balbi.end(), m_d_balbi_table.begin());
            }
            if (m_params.fire_debug) {
                if (m_params.balbi.formulation == 1) {
                    amrex::Print() << "[FIRE DEBUG] ROS model: Balbi (2020), A_rad="
                                   << m_bc_default.A_rad << ", Rb_coef="
                                   << m_bc_default.Rb_coef << " m/(s K^4), u0_coef="
                                   << m_bc_default.u0_coef << " m/s, s*r00="
                                   << m_bc_default.s_r00 << "\n";
                } else {
                    amrex::Print() << "[FIRE DEBUG] ROS model: Balbi (2009), A_coeff="
                                   << m_bc_default.A_coeff << " m/s, v_b="
                                   << m_bc_default.v_b << " m/s\n";
                }
                if (m_params.balbi.directional) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: direction-dependent ROS on "
                                   << "the level-set path\n";
                }
                if (m_params.balbi.use_surface_temp) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: per-cell ambient temperature "
                                   << "from fire_surface_temp\n";
                }
                if (m_params.balbi.use_cell_moisture) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: per-cell fuel moisture from "
                                   << "the moisture ODE state\n";
                }
                if (m_params.balbi.use_moisture_extinction) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: moisture-of-extinction cutoff "
                                   << "at M_x=" << fp_ros.Mx << "\n";
                }
                if (m_params.balbi.wind_source == 1) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: reference-height wind "
                                   << "(WAF and terrain correction bypassed)\n";
                }
                if (m_params.balbi.heat_flux_coupling) {
                    amrex::Print() << "[FIRE DEBUG] Balbi: heat-flux buoyancy coupling, "
                                   << "k_upward=" << m_params.balbi.k_upward
                                   << ", H_ref=" << m_params.balbi.hf_ref_height << " m\n";
                }
            }
        }
        if (m_params.uses_model("cheney_gould") || m_params.uses_model("grass_simple")) {
            const int cg_model = m_params.uses_model("cheney_gould") ? cheney_gould::model_cg98
                                                                     : cheney_gould::model_grass_simple;
            m_cgc = compute_cheney_gould_params(m_params.cheney_gould, cg_model,
                                                m_params.cheney_gould.pasture,
                                                m_params.cheney_gould.curing_curve);
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] ROS model: "
                               << (cg_model == cheney_gould::model_cg98
                                   ? "Cheney, Gould and Catchpole (1998) grassland" : "grass_simple fit")
                               << ", moisture=" << m_params.cheney_gould.moisture
                               << "%, curing=" << m_params.cheney_gould.curing
                               << ", phi_C=" << m_cgc.phi_C
                               << (cg_model == cheney_gould::model_cg98
                                   ? (m_params.cheney_gould.wind_source == 1 ? ", midflame wind" : ", reference wind brought to 10 m")
                                   : ", midflame wind")
                               << "; head rate at 0 and 18 km/h: " << cheney_gould_ros(0.0_rt, m_cgc)
                               << " " << cheney_gould_ros(5.0_rt, m_cgc) << " m/s\n";
            }
        }
        if (m_params.uses_model("behave")) {
            // Phase 15: Pre-compute BEHAVE multi-class coefficients from the
            // untransferred table; BEHAVE cures the herbaceous load itself.
            FuelModelParams fp_bh = uniform_behave_fuel_params();
            m_bs_default = compute_behave_state(fp_bh,
                                                m_params.moisture_1hr,
                                                m_params.moisture_10hr,
                                                m_params.moisture_100hr,
                                                m_params.moisture_live,
                                                m_params.moisture_live,
                                                m_params.behave.dynamic_transfer_lo,
                                                m_params.behave.dynamic_transfer_hi,
                                                m_params.use_wind_limit,
                                                m_params.wind_limit_mode,
                                                m_params.behave.net_load_mode);
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] ROS model: BEHAVE multi-class Rothermel, "
                               << "R0=" << m_bs_default.r_0 << " m/s, live herbaceous transfer window "
                               << m_params.behave.dynamic_transfer_lo << "-"
                               << m_params.behave.dynamic_transfer_hi << "\n";
            }
        }
        if (m_params.uses_model("fbp")) {
            const auto& fb = m_params.fbp;
            m_fbp.type      = fbp_type_from_name(fb.fuel_type);
            m_fbp.fF        = fbp_ffmc_function(fb.ffmc);
            m_fbp.be        = fbp_buildup_effect(m_fbp.type, fb.bui);
            m_fbp.cf        = (m_fbp.type == FBP_O1A || m_fbp.type == FBP_O1B) ? fbp_curing_factor(fb.curing) : 1.0;
            m_fbp.pc        = fb.pc;
            m_fbp.pdf       = fb.pdf;
            m_fbp.use_slope = fb.use_slope;
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] FBP: fuel type " << fb.fuel_type << " FFMC=" << fb.ffmc
                               << " f(F)=" << m_fbp.fF << " BUI=" << fb.bui << " BE=" << m_fbp.be
                               << " CF=" << m_fbp.cf << " wind_source=" << (fb.wind_source == 1 ? "midflame" : "reference")
                               << " (reference wind at " << m_params.sampled_wind_ht() << " m; the system wants the 10 m wind)"
                               << " ROS at 0 and 20 km/h, flat: " << fbp_ros(m_fbp, 0.0, 0.0) << " " << fbp_ros(m_fbp, 20.0 / 3.6, 0.0) << " m/s\n";
            }
        }
        if (m_params.uses_model("macarthur")) {
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] ROS model: MacArthur (1966) Australian formula\n";
            }
        }
        if (m_params.uses_model("rothermel")) {
            // Rothermel coefficients were initialised above via m_rc.
            if (m_params.fire_debug) {
                amrex::Print() << "[FIRE DEBUG] ROS model: Rothermel (1972)\n";
            }
        }
    }

    // Per-cell Rothermel coefficients on a spatial fuel map (opt-in). Without
    // this the Rothermel kernel spreads with the domain fuel_model_id everywhere.
    if (m_params.rothermel_per_fuel && m_has_spatial_fuel && m_params.uses_model("rothermel")) {
        rebuild_rothermel_table(m_params.moisture_1hr,
                                m_params.moisture_10hr,
                                m_params.moisture_100hr);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Rothermel: per-cell coefficients from the "
                           << "spatial fuel map (" << m_d_rc_table.size() << " codes), "
                           << "isotropic and level-set paths\n";
        }
        // Nothing the Rothermel path consumes is taken from
        // erf.fire.fuel_model_id any more: the rate of spread, the heat flux,
        // the residence time, the fuel load, the wind adjustment factor and the
        // Byram diagnostics all read the cell's own model. What the uniform id
        // still sets on this deck is the load every cell starts at, and only
        // while erf.fire.fuel_map.load_from_map is off.
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] erf.fire.rothermel_per_fuel: rate of spread, heat flux, "
                           << "residence time, fuel load, wind adjustment factor and Byram "
                           << "diagnostics all come from the cell's own fuel model"
                           << (m_params.fuel_map.load_from_map
                               ? "; erf.fire.fuel_model_id does not enter the answer"
                               : "; erf.fire.fuel_map.load_from_map is off, so every cell still "
                                 "starts at the load of erf.fire.fuel_model_id")
                           << "\n";
        }
    }

    // Per-cell BEHAVE states on a spatial fuel map, under the same switch as
    // the Rothermel table. Without this the BEHAVE kernels spread with
    // erf.fire.fuel_model_id on every cell of the map.
    if (m_params.rothermel_per_fuel && m_has_spatial_fuel && m_params.uses_model("behave")) {
        rebuild_behave_table(m_params.moisture_1hr, m_params.moisture_10hr, m_params.moisture_100hr,
                             m_params.moisture_live, m_params.moisture_live);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] BEHAVE: per-cell states from the spatial fuel map ("
                           << m_d_bs_table.size() << " codes), isotropic and level-set paths\n";
        }
    }

    // Hybrid ROS: allocate the per-cell weight and the secondary scratch field,
    // then fill the weight from the selector. The weight is static in step 1
    // (region and fuel selectors), so it is built once here.
    if (m_params.is_hybrid()) {
        fire_ros_weight  = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_ros_scratch = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        fire_ros_scratch->setVal(0.0_rt);
        if (m_params.hybrid.selector == "structure" && !fire_structure_height) {
            load_structure_height(m_params.hybrid.structure_file);
        }
        init_ros_weight();
        if (m_params.fire_debug) { print_hybrid_weight_summary(); }
    }

    // Non-burnable mask: structures, listed fuel codes, masked firebreaks.
    // Built after every ignition source has been stamped so that an ignition
    // overlapping a structure is pushed back out of it, and fuel in mask cells
    // is removed so no heat or intensity can ever come from them.
    if (m_params.structures.enable && !fire_structure_height) {
        load_structure_height(m_params.structures.file);
    }
    if (m_params.exposure.enable && m_params.structures.enable) {
        build_structure_ids();
    }
    build_nonburnable_mask();
    if (fire_nonburnable) {
        enforce_nonburnable_phi();
        for (MFIter mfi(*fire_fuel_load); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto const& fuel = fire_fuel_load->array(mfi);
            auto const& at   = fire_arrival_time->array(mfi);
            auto const& m    = fire_nonburnable->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (m(i, j, k) > 0.5_rt) {
                    fuel(i, j, k) = 0.0_rt;
                    // An ignition stamped over a footprint is pushed back out:
                    // the FARSITE path rebuilds phi from the arrival time.
                    at(i, j, k) = -1.0_rt;
                }
            });
        }
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Non-burnable mask: "
                           << std::lround(fire_nonburnable->sum(0)) << " cells\n";
        }
        // Per-column open fraction and roof height: weights for the coupling
        // with heat_open_fraction and its diagnostics, and for the wind
        // extraction with structures.wind_open_columns.
        if (m_params.structures.enable) {
            build_open_fraction(erf.Geom(lev), ba_atm_2d, dm_atm);
        }
    }

    // Spotting's lofting height needs an Albini (1983) Table 4 fit for every
    // cell that can launch (one with fuel). A map code without one (Anderson 8,
    // a custom code, a crosswalked timber litter) would otherwise stop the run
    // at its first brand from that cell; stop it here instead, naming the code.
    if (m_params.spotting.enable && m_params.spotting.thermal_fuel_model == 0
        && m_params.spotting.fuel_system == "13" && m_has_spatial_fuel && fire_fuel_model) {
        ReduceOps<ReduceOpMax> op;
        ReduceData<int> data(op);
        using RT = typename decltype(data)::Type;
        for (MFIter mfi(*fire_fuel_model); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto const& code = fire_fuel_model->const_array(mfi);
            auto const& load = fire_fuel_load->const_array(mfi);
            op.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> RT {
                const int c = static_cast<int>(code(i, j, k) + 0.5_rt);
                return (load(i, j, k) > 0.0_rt && !albini_has_thermal_fit(c)) ? RT{c} : RT{-1};
            });
        }
        int bad = amrex::get<0>(data.value());
        ParallelDescriptor::ReduceIntMax(bad);
        if (bad >= 0) {
            amrex::Abort("[FIRE] erf.fire.fuel_map.file has fuel code " + std::to_string(bad)
                         + " on cells with fuel, and Albini (1983) Table 4 has no thermal fit for it (it covers"
                           " Anderson models 1-7 and 9-13); spotting needs erf.fire.spotting.thermal_fuel_model");
        }
    }

    // Structure ignition: needs the ids (exposure) and the mask (the wall
    // band), both built above.
    if (m_params.structures.ignition.enable) {
        if (!fire_structure_id || !fire_nonburnable) {
            amrex::Abort("[FIRE] erf.fire.structures.ignition.enable needs the structure ids and the "
                         "non-burnable mask (erf.fire.exposure.enable with erf.fire.structures.enable)");
        }
        m_struct_ign = std::make_unique<StructureIgnition>(m_fg, m_params.structures.ignition,
                                                           m_n_structures, m_params.exposure.ring,
                                                           m_params.fire_debug);
        m_struct_ign->build_footprints(*fire_structure_id);
    }

    // Suppression: its own fields, and a mask for both propagation paths to
    // read even when no static source exists (an all-zero mask changes nothing).
    if (m_params.suppression.enable) {
        m_suppression = std::make_unique<FireSuppression>();
        m_suppression->initialize(m_params.suppression.file, m_params.suppression.poll_interval,
                                  m_params.suppression.log, m_fg.ba, m_fg.dm, m_fg.geom,
                                  m_params.fire_debug);
        if (fire_nonburnable) {
            fire_nonburnable_static = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 3);
            amrex::MultiFab::Copy(*fire_nonburnable_static, *fire_nonburnable, 0, 0, 1, 3);
        } else {
            fire_nonburnable = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 3);
            fire_nonburnable->setVal(0.0_rt);
        }
        if (m_params.propagation_method != "levelset" && m_fp.front_update == farsite_front::legacy) {
            amrex::Print() << "[FIRE] WARNING: suppression with erf.fire.farsite.front_update = legacy "
                           << "is untested; the ros_factor of a drop is applied to fire_ros only\n";
        }
    }

    m_probe_reported.assign(m_params.probes.size() / 2, false);

    // FARSITE/FlamMap gridded winds of the reference wind (ERF_FarsiteWindOutput.H)
    if (m_params.farsite_winds.enabled()) {
        m_farsite_winds = std::make_unique<FarsiteWindWriter>(m_params.farsite_winds, m_fg.geom,
                                                              m_params.sampled_wind_ht());
    }

    amrex::Print() << "[FIRE] FireLayer initialized: C=" << m_fg.C
                   << ", fuel_model=" << fire_params.fuel_model_id
                   << ", grid=" << m_fg.ba.size() << " boxes" << std::endl;
    // every physics choice of the run, once, before the first step and
    // whatever fire_debug says
    print_fire_model_summary(m_params);

    if (m_params.fire_debug) {
        IntVect max_extent = m_fg.geom.Domain().size();
        RealBox prob_domain = m_fg.geom.ProbDomain();
        Real dx_fire = (prob_domain.hi(0)-prob_domain.lo(0))/max_extent[0];
        Real dy_fire = (prob_domain.hi(1)-prob_domain.lo(1))/max_extent[1];
        amrex::Print() << "[FIRE DEBUG] Fire grid: dx=" << dx_fire << " m, dy=" << dy_fire
                       << " m, extent=" << max_extent[0] << "x" << max_extent[1]
                       << ", grid_ratio=" << m_fg.C << std::endl;
        amrex::Print() << "[FIRE DEBUG] Coupling type: " << fire_params.coupling_type
                       << " (passive=" << fire_params.is_passive()
                       << ", lagged=" << fire_params.is_lagged()
                       << ", synchronous=" << fire_params.is_synchronous() << ")" << std::endl;
        amrex::Print() << "[FIRE DEBUG] Fire-atmosphere feedback multiplier: "
                       << fire_params.fire_atm_feedback << std::endl;
        amrex::Print() << "[FIRE DEBUG] Heat flux alfg (e-folding height): "
                       << fire_params.heat_flux_alfg << " m" << std::endl;
        amrex::Print() << "[FIRE DEBUG] Inject latent heat: " << fire_params.inject_latent << std::endl;
    }
}

void FireLayer::advance(const FireForcing& forcing)
{
    // ERF passes the time in double (FireForcing::time); the fire layer keeps it in Real
    const Real time = static_cast<Real>(forcing.time);
    const Real dt   = forcing.dt;
    const MultiFab& xvel      = forcing.xvel;
    const MultiFab& yvel      = forcing.yvel;
    const MultiFab& z_phys_cc = forcing.z_phys_cc;
    const MultiFab& T_atm_k0  = forcing.T_k0;
    const MultiFab& RH_atm_k0 = forcing.RH_k0;
    const MultiFab* precip_accum_k0 = forcing.precip_accum_k0;

    m_current_time = time;
    m_dt_atm       = dt;
    ++m_step;

    if (m_params.fire_debug)
        amrex::Print() << "[FIRE DEBUG] Starting fire advance step with dt=" << dt << std::endl;

    // the height the reference wind is sampled at, shared by the extraction and its debug line
    const Real z_wind = m_params.sampled_wind_ht();
    if (m_frozen_wind) {
        // the frozen GUST wind, sampled once by initialize()
        MultiFab::Copy(*fire_wind_ref, *m_frozen_wind_ref, 0, 0, 2, 0);
        MultiFab::Copy(*fire_wind_extract_z, *m_frozen_extract_z, 0, 0, 1, 0);
    } else if (m_params.prescribed_wind) {
        fire_wind_ref->setVal(m_params.prescribed_wind_x, 0, 1, 0);
        fire_wind_ref->setVal(m_params.prescribed_wind_y, 1, 1, 0);
    } else {
        // The surface layer rewrites its roughness in time over water
        // (Charnock, Donelan, waves), with bulk_coeff fluxes and with land-
        // surface fluxes (Compute_roughness), and a restart restores the value
        // at the checkpoint: copy it every step, so a restarted run and a
        // straight run sample the same z0
        if (m_z0_atm) { refresh_column_z0(); }
        const bool wind_open = m_params.structures.wind_open_columns && m_open_frac_atm && m_roof_h_atm;
        // The per-fuel wind height of every fire cell, when the fuel varies per
        // cell (filled once by initialize(): the fuel map is static)
        const bool per_fuel_ht = m_use_per_fuel_wind_ht && fire_fuel_model;
        fill_fire_wind_from_interpolation(*fire_wind_ref, *fire_wind_extract_z, xvel, yvel, z_phys_cc,
                                          *fire_surface_z, *fire_col_ground,
                                          m_fg, z_wind, m_nz,
                                          per_fuel_ht ? m_wind_ht_cell.get() : nullptr,
                                          m_params.wind_interp,
                                          wind_open ? m_open_frac_atm.get() : nullptr,
                                          wind_open ? m_roof_h_atm.get() : nullptr,
                                          m_params.wind_sample_ht, m_params.wind_sample_z0,
                                          m_params.wind_below_first_log,
                                          m_z0_atm ? m_z0_atm.get() : nullptr);
        // erf.fire.finest_level_coupling: the finer levels' own wind where they cover the fire
        if (forcing.finer_levels && !forcing.finer_levels->empty()) {
            if (wind_open) {
                amrex::Abort("[FIRE] erf.fire.finest_level_coupling does not support"
                             " structures.wind_open_columns yet");
            }
            std::vector<const MultiFab*> level_z0;
            if (m_z0_atm) {
                for (const auto& level : *forcing.finer_levels) { level_z0.push_back(m_surface_layer->get_z0(level.lev)); }
            }
            overlay_finer_level_wind(*fire_wind_ref, *fire_wind_extract_z, *forcing.finer_levels, m_fg, z_wind,
                                     per_fuel_ht ? m_wind_ht_cell.get() : nullptr, m_params.wind_interp,
                                     m_params.wind_sample_ht, m_params.wind_sample_z0,
                                     m_params.wind_below_first_log, level_z0, m_z0_fire.get());
        }
    }
    // the reference wind as extracted this step, before any correction
    if (m_farsite_winds) {
        // synchronous coupling extracts the wind after the dycore, at t + dt
        const Real t_wind = m_params.is_synchronous() ? m_current_time + dt : m_current_time;
        m_farsite_winds->maybe_write(*fire_wind_ref, t_wind, m_step);
    }
    if (m_params.fire_debug) {
        if (m_params.wind_sample_ht > 0.0 && !m_z0_atm) {
            amrex::Print() << "[FIRE DEBUG] Wind sampled at " << m_params.wind_sample_ht
                           << " m above ground, log-law factor to " << z_wind << " m: "
                           << std::log(z_wind / m_params.wind_sample_z0)
                              / std::log(m_params.wind_sample_ht / m_params.wind_sample_z0) << std::endl;
        }
        if (m_z0_atm) {
            amrex::Print() << "[FIRE DEBUG] Column roughness from the surface layer: min="
                           << m_z0_atm->min(0) << " m  max=" << m_z0_atm->max(0) << " m" << std::endl;
        }
        amrex::Print() << "[FIRE DEBUG] Wind extraction completed. Max reference wind: "
                       << fire_wind_ref->max(0) << " m/s" << std::endl;
        amrex::Print() << "[FIRE DEBUG] Wind extraction height range: min="
                           << fire_wind_extract_z->min(0) << " m  max="
                           << fire_wind_extract_z->max(0) << " m" << std::endl;
    }

    MultiFab::Copy(*fire_wind_eff, *fire_wind_ref, 0, 0, 2, 0);

    // FBP, Cheney et al. (1998) and Cruz et al. (2005) are fitted to the 10 m open
    // wind. Until November 2026 they read the reference wind (6.1 m by default) as
    // that wind, 11 % low over z0 = 0.1 m; the neutral log profile of
    // wind_sample_z0 now brings it to 10 m (a no-op at wind_ref_ht = 10). With
    // wind_sample_z0_source = surface_layer the roughness is that of the
    // atmospheric column holding the cell.
    MultiFab::Copy(*fire_wind_ref_10m, *fire_wind_ref, 0, 0, 2, 0);
    if (std::abs(z_wind - 10.0_rt) > 1.0e-6_rt) {
        if (m_z0_fire) {
            for (MFIter mfi(*fire_wind_ref_10m, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto       w10 = fire_wind_ref_10m->array(mfi);
                auto const z0c = m_z0_fire->const_array(mfi);
                ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const Real f = neutral_wind_height_factor(10.0_rt, z_wind, z0c(i, j, k));
                    w10(i, j, k, 0) *= f;
                    w10(i, j, k, 1) *= f;
                });
            }
        } else {
            fire_wind_ref_10m->mult(neutral_wind_height_factor(10.0_rt, z_wind, m_params.wind_sample_z0), 0, 2, 0);
        }
    }

    if (m_params.use_waf) {
        if (m_params.fire_debug)
            amrex::Print() << "[FIRE DEBUG] Applying Wind Adjustment Factor (formula: "
                           << m_params.waf_formula << ")" << std::endl;
        apply_waf_to_wind();
    }

    if (m_params.use_terrain_wind) {
        if (m_params.fire_debug)
            amrex::Print() << "[FIRE DEBUG] Applying the terrain wind factors (ridge, shelter, valley)" << std::endl;
        apply_farsite_terrain_wind(*fire_wind_eff, *fire_slopes, *fire_curvature,
                                   m_params.k_ridge, m_params.k_shelter,
                                   m_params.k_valley, m_params.k_deflect);
    }

    if (m_params.fire_debug)
        amrex::Print() << "[FIRE DEBUG] Effective wind computed. Max effective wind: "
                       << fire_wind_eff->max(0) << " m/s" << std::endl;

    if (m_params.fire_debug)
        amrex::Print() << "[FIRE DEBUG] Updating fuel moisture from atmospheric state" << std::endl;
    advance_fuel_moisture(dt, T_atm_k0, RH_atm_k0, precip_accum_k0);
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Fuel moisture update completed. Max 1-hour moisture: "
                       << fire_fuel_mc->max(0) << std::endl;
        amrex::Print() << "[FIRE DEBUG] Surface temp range: min="
                       << fire_surface_temp->min(0) << " K  max="
                       << fire_surface_temp->max(0) << " K" << std::endl;
        amrex::Print() << "[FIRE DEBUG] Surface RH range:   min="
                       << fire_surface_rh->min(0) << "    max="
                       << fire_surface_rh->max(0) << std::endl;
        if (fire_precip_rate) {
            amrex::Print() << "[FIRE DEBUG] Rain rate (" << m_params.precip_source << "): min="
                           << fire_precip_rate->min(0) << " mm/hr  max="
                           << fire_precip_rate->max(0) << " mm/hr" << std::endl;
        }
    }

    if (m_params.moisture_dynamic) {
        // the domain means once, for every consumer of this step
        update_moisture_means();
        const Real avg1 = m_avg_mc[0], avg10 = m_avg_mc[1], avg100 = m_avg_mc[2];
        FuelModelParams fp_cur = uniform_fuel_params();
        m_rc = rothermel_coefficients(fp_cur, avg1, avg10, avg100);
        if (!m_d_rc_table.empty()) {
            rebuild_rothermel_table(avg1, avg10, avg100);
        }
        rebuild_cell_rothermel_coefficients();
        if (m_params.fire_debug)
            amrex::Print() << "[FIRE DEBUG] Updated Rothermel coefficients with avg moisture: "
                           << "M_1hr=" << avg1 << " M_10hr=" << avg10
                           << " M_100hr=" << avg100 << " R0=" << m_rc.R0 << " m/s"
                           << (m_params.rothermel_cell_moisture ? " (the kernels use each cell's own moisture)" : "")
                           << std::endl;

        // Phase 13B: Moisture coupling for Balbi and Cheney-Gould models
        if (m_params.moisture_dynamic && m_params.uses_model("balbi")) {
            // Recompute Balbi coefficients with updated moisture
            // A_coeff carries the moisture dependence through B*, so both the
            // default coefficients and the per-fuel table have to be rebuilt.
            FuelModelParams fp_balbi = uniform_fuel_params();
            m_bc_default = compute_balbi_params(fp_balbi, m_params.balbi, avg1);
            if (m_has_spatial_fuel) {
                auto h_balbi = build_fuel_balbi_table(m_params.balbi, avg1, -1.0, m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                                                      fuel_params_table_host().data());
                m_d_balbi_table.resize(h_balbi.size());
                amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_balbi.begin(),
                                 h_balbi.end(), m_d_balbi_table.begin());
            }
        }
        if (m_params.moisture_dynamic && (m_params.uses_model("cheney_gould") || m_params.uses_model("grass_simple"))) {
            // Update the grass model with the current 1-hr moisture in percent
            FireParams::CheneyGouldParams cgp_cur = m_params.cheney_gould;
            cgp_cur.moisture = avg1 * 100.0_rt;  // fraction → percent
            m_cgc = compute_cheney_gould_params(cgp_cur, m_cgc.model, m_cgc.pasture,
                                                m_params.cheney_gould.curing_curve);
        }
        // Phase 15: Update BEHAVE state when dynamic moisture is enabled.
        if (m_params.moisture_dynamic && m_params.uses_model("behave")) {
            FuelModelParams fp_bh = uniform_behave_fuel_params();
            // Domain-average live moisture from components 3 and 4; the
            // directional level-set path reads this state. "fixed" passes the
            // held value through, as the per-cell kernel does, so a
            // moisture_live outside [0.30, 2.50] reaches both paths. "legacy"
            // keeps the clamp; its update holds the classes in [0.30, 0.40], so
            // the clamp only catches round-off in the average there.
            Real avg_lh = m_avg_mc[3];
            Real avg_lw = m_avg_mc[4];
            if (m_params.moisture_live_model != "fixed") {
                avg_lh = amrex::max(0.30_rt, amrex::min(avg_lh, 2.50_rt));
                avg_lw = amrex::max(0.30_rt, amrex::min(avg_lw, 2.50_rt));
            }
            m_bs_default = compute_behave_state(fp_bh, avg1, avg10, avg100, avg_lh, avg_lw,
                                                m_params.behave.dynamic_transfer_lo,
                                                m_params.behave.dynamic_transfer_hi,
                                                m_params.use_wind_limit,
                                                m_params.wind_limit_mode,
                                                m_params.behave.net_load_mode);
            // the per-fuel states the level-set path reads, at the same means
            if (!m_d_bs_table.empty()) {
                rebuild_behave_table(avg1, avg10, avg100, avg_lh, avg_lw);
            }
        }
    }

    // Ignition window of this step. m_current_time is the START of the step
    // (ERF passes t_old), so an event is due when its time lies in
    // (start of the previous step, start of this step]. The previous start is
    // kept in m_prev_window_end (checkpointed): reconstructing it as
    // m_current_time - dt uses THIS step's dt and leaves a gap whenever dt
    // shrinks (CFL-limited coupled decks, change_max ramps), silently dropping
    // the events and the timed perimeter that fall into it. The first step of
    // a fresh run takes every event dated at or before its start; a restart
    // from a checkpoint without the window falls back to the dt form.
    const Real window_lo = m_have_prev_window ? m_prev_window_end
                         : ((m_step > 1) ? m_current_time - dt
                                         : -std::numeric_limits<Real>::max());
    const Real window_hi = m_current_time;

    // Observed-perimeter ignition with spin-up: the perimeter files of
    // erf.fire.ignition.polygon_file are stamped on the step whose window
    // contains polygon_time. After a restart past that time the window never
    // contains it, so the perimeter restored from the checkpoint is not
    // stamped again.
    if (m_params.ignition.has_polygon() && !m_polygon_applied && fire_phi
        && m_params.ignition.polygon_time > 0.0
        && m_params.ignition.polygon_time > window_lo
        && m_params.ignition.polygon_time <= window_hi) {
        apply_polygon_ignition(m_params.ignition.polygon_time);
        enforce_nonburnable_phi();
        fire_fill_boundary(*fire_phi, m_fg.geom);
    }

    // Suppression actions for this step: lines, drops, hold test and the
    // burnout ignitions, which enter the schedule applied just below (dated
    // m_current_time, inside this step's window).
    if (m_suppression) {
        apply_suppression();
    }

    // Apply any scheduled ignition events due in this step's window, with the
    // phi convention of the propagation method (signed distance in metres on
    // the level set, the clamped indicator on FARSITE; see initialize()).
    if (m_has_schedule && fire_phi) {
        const bool phi_normalized = (m_params.propagation_method != "levelset");
        const int n_fired = apply_scheduled_ignitions(*fire_phi, m_fg.geom,
                                                      m_ignition_schedule,
                                                      window_hi, window_lo,
                                                      phi_normalized);
        if (n_fired > 0) {
            enforce_nonburnable_phi();
            fire_fill_boundary(*fire_phi, m_fg.geom);
        }
    }
    m_prev_window_end  = m_current_time;
    m_have_prev_window = true;

    // Temperature-threshold ignition: cells whose near-surface air is hotter
    // than erf.fire.ignition.threshold_temp ignite. fire_surface_temp is the
    // k = 0 air temperature (theta times the Exner function) mapped onto the
    // fire grid by advance_fuel_moisture() above, so a coupled run sees the
    // fire's own heating and a one-way run only the initial atmosphere. Stateless: the
    // ignited cells are ordinary burning cells from here on, and the arrival
    // time is set by the propagation step like any other new fire.
    if (m_params.ignition.threshold_enable && fire_phi && fire_surface_temp
        && m_current_time >= m_params.ignition.threshold_start_time) {
        const Real r_ign = (m_params.ignition.threshold_radius > 0.0)
                         ? m_params.ignition.threshold_radius
                         : static_cast<Real>(m_fg.geom.CellSize(0));
        const amrex::Long n_ign = apply_threshold_ignition(*fire_phi, *fire_surface_temp,
                                                    fire_nonburnable.get(), m_fg.geom,
                                                    m_params.ignition.threshold_temp, r_ign,
                                                    m_params.propagation_method != "levelset");
        if (n_ign > 0) {
            enforce_nonburnable_phi();
            fire_fill_boundary(*fire_phi, m_fg.geom);
        }
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Threshold ignition: " << n_ign
                           << " cells ignited above " << m_params.ignition.threshold_temp
                           << " K (max surface temp " << fire_surface_temp->max(0) << " K)\n";
        }
    }

    // Hybrid wind selector: the weight follows the effective wind, so it is
    // rebuilt every fire step; the other selectors are static.
    if (m_params.is_hybrid() && m_params.hybrid.selector == "wind") {
        update_wind_weight();
        if (m_params.fire_debug) { print_hybrid_weight_summary(); }
    }

    // Phase 13B: ROS model dispatch.
    // All models write into fire_ros [m/s].
    // Rothermel is the default (ros_model = "rothermel" or unrecognised string).
    // With ros_model = "hybrid" the primary model writes fire_ros, the
    // secondary writes fire_ros_scratch, and the two are blended per cell with
    // fire_ros_weight (0 = primary, 1 = secondary).
    // Optional per-cell fields for the Balbi kernels. Declared here because the
    // level-set path below reuses them when balbi.directional is set.
    BalbiFieldInputs balbi_in;
    if (m_params.uses_model("balbi")) {
        balbi_in.fuel_model   = m_has_spatial_fuel ? fire_fuel_model.get() : nullptr;
        balbi_in.table        = m_d_balbi_table.empty() ? nullptr : m_d_balbi_table.data();
        balbi_in.table_size   = static_cast<int>(m_d_balbi_table.size());
        balbi_in.fp_table     = fuel_params_table();
        balbi_in.fp_table_size = fuel_params_table_size();
        balbi_in.fp           = uniform_fuel_params();
        balbi_in.fuel_set     = m_params.fuel_map.fuel_set_id();
        balbi_in.M_live       = m_params.moisture_live;
        balbi_in.M_f          = m_params.moisture_1hr;
        balbi_in.surface_temp = fire_surface_temp.get();
        // Per-cell moisture needs the Phase 4 ODE state; without dynamic
        // moisture that field never evolves, so the domain value is used.
        balbi_in.fuel_mc      = m_params.moisture_dynamic ? fire_fuel_mc.get() : nullptr;
        // fire_heat_flux is filled at the end of the step, so this is the
        // previous step's flux: the buoyancy feedback lags the ROS by one
        // fire step.
        balbi_in.heat_flux    = fire_heat_flux.get();

        if (m_params.moisture_dynamic && fire_fuel_mc) {
            balbi_in.M_f = m_avg_mc[0];
        }
        // the domain-mean wind the kernels fall back on, once per step for the
        // wind the model consumes (not two global sums per kernel call)
        {
            const MultiFab& bw = (m_params.balbi.wind_source == 1) ? *fire_wind_ref : *fire_wind_eff;
            const amrex::Long nc = bw.boxArray().numPts();
            balbi_in.ux_mean = (nc > 0) ? bw.sum(0) / Real(nc) : 0.0_rt;
            balbi_in.uy_mean = (nc > 0) ? bw.sum(1) / Real(nc) : 0.0_rt;
        }
    }

    if (m_params.is_hybrid()) {
        fill_ros_for_model(m_params.hybrid.primary,   *fire_ros,         balbi_in);
        fill_ros_for_model(m_params.hybrid.secondary, *fire_ros_scratch, balbi_in);
        // Blend: R = (1 - w) R_primary + w R_secondary. With w = 0 or 1
        // everywhere this reproduces the single-model result exactly.
        blend_ros_fields(*fire_ros, *fire_ros_scratch, *fire_ros_weight);
    } else {
        fill_ros_for_model(m_params.ros_model, *fire_ros, balbi_in);
    }
    zero_ros_in_mask(*fire_ros);
    if (m_params.fire_debug) {
        // Masked ROS diagnostics (only for burning cells where phi < 0)
        const auto ros_stats = erf_fire_diag::burning_ros_stats(*fire_ros, *fire_phi);

        amrex::Print() << "[FIRE DEBUG] Rate-of-spread computed. Max: " << ros_stats.max_ros
                       << " m/s, Mean: " << ros_stats.mean_ros
                       << " m/s" << std::endl;
    }

    // Phase 10: Fuel boundary blending when spatial fuel map is active.
    if (m_has_spatial_fuel &&
        m_params.fuel_map.blending_fraction > 0.0_rt &&
        fire_fuel_model && fire_ros) {
        apply_fuel_boundary_blending(*fire_ros, *fire_fuel_model,
                                      m_params.fuel_map.blending_fraction, m_fg.geom);
    }

    fire_fill_boundary(*fire_phi, m_fg.geom);

    // The reach estimate wants the equilibrium rate, before the acceleration
    // ramp scales it down; taken only on the step that prints it.
    const Real ros_max_equilibrium =
        (m_params.edge_reach_check && !m_edge_reach_checked && fire_ros) ? fire_ros->max(0) : Real(0.0);

    // Phase 12: Apply fire acceleration scaling to ROS.
    // Reduces ROS for small fires not yet at quasi-steady-state.
    // Returns immediately when accel.enable = false (zero cost when disabled).
    // With the size-based or legacy clock the acceleration scales fire_ros
    // but reaches no per-stage path, so the crown factor those paths multiply
    // in has to be formed against the surface rate before the scaling (with
    // the front clock the factor is carried through accel_factor instead).
    const bool accel_non_front = m_params.accel.enable
        && !(m_params.accel.use_temporal && m_params.accel.clock == accel_clock::front && fire_accel_state);
    if (m_params.crown.enable && accel_non_front && m_crown_surface_ros_pre_accel && fire_ros) {
        amrex::MultiFab::Copy(*m_crown_surface_ros_pre_accel, *fire_ros, 0, 0, 1, 0);
    }
    if (m_params.accel.enable && fire_ros && fire_phi) {
        apply_fire_acceleration(*fire_ros, *fire_phi, m_fg.geom,
                                m_params.accel, dt,
                                fire_accel_state.get(),
                                m_params.fire_debug);
    }

    // Phase 9: crown-fire ROS enhancement.
    // Must run before propagation so the front actually advances at the
    // crowning rate; it also latches crown activation for the heat-flux pass.
    apply_crown_fire_ros();

    int n_substeps = 0;

    // With the front acceleration clock, the level-set paths that rebuild the
    // rate inside every RK stage apply the factor fire_ros already carries.
    std::unique_ptr<amrex::MultiFab> accel_factor;
    if (m_params.accel.enable && m_params.accel.use_temporal
        && m_params.accel.clock == accel_clock::front && fire_accel_state) {
        accel_factor = std::make_unique<amrex::MultiFab>(*fire_accel_state, amrex::make_alias, 2, 1);
    }

    // The crown rate, carried into the band the front can reach by
    // apply_crown_fire_ros(), reaches the per-stage paths as the factor
    // R / R_surface they multiply into the rate they rebuild.
    if (fire_crown_factor && m_params.crown.enable) {
        auto combined = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        if (accel_factor) {
            amrex::MultiFab::Copy(*combined, *accel_factor, 0, 0, 1, 0);
        } else {
            combined->setVal(1.0_rt);
        }
        amrex::MultiFab::Multiply(*combined, *fire_crown_factor, 0, 0, 1, 0);
        accel_factor = std::move(combined);
    }

    // A retardant drop with 0 < ros_factor < 1 multiplies the rate the front
    // update receives, after the acceleration ramp and the crown enhancement.
    // The directional level-set paths rebuild the rate inside every RK stage,
    // so the factor is folded into the per-stage scale they take.
    if (m_suppression && m_suppression->factor_active()) {
        amrex::MultiFab::Multiply(*fire_ros, *m_suppression->ros_factor(), 0, 0, 1, 0);
        auto combined = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        if (accel_factor) {
            amrex::MultiFab::Copy(*combined, *accel_factor, 0, 0, 1, 0);
        } else {
            combined->setVal(1.0_rt);
        }
        amrex::MultiFab::Multiply(*combined, *m_suppression->ros_factor(), 0, 0, 1, 0);
        accel_factor = std::move(combined);
    }

    if (m_params.fire_debug && m_params.levelset_ellipse && m_params.propagation_method == "levelset") {
        // Shape of the spread ellipse at the strongest midflame wind on the grid.
        amrex::MultiFab umag(m_fg.ba, m_fg.dm, 1, 0);
        for (amrex::MFIter mfi(umag); mfi.isValid(); ++mfi) {
            auto const& w = fire_wind_eff->const_array(mfi);
            auto const& m = umag.array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                m(i, j, k) = std::sqrt(w(i, j, k, 0) * w(i, j, k, 0) + w(i, j, k, 1) * w(i, j, k, 1));
            });
        }
        const amrex::Real U = umag.max(0);
        const SpreadEllipse e = spread_ellipse(1.0, U, m_params.levelset_ellipse_lw, m_params.levelset_ellipse_lw_max);
        amrex::Print() << "[FIRE DEBUG] Spread ellipse at max midflame wind " << U << " m/s: LB=" << e.LB
                       << " HB=" << e.HB << " flank/head=" << e.a << " back/head=" << (e.b - e.c) << std::endl;
    }

    if (replay_active()) {
        // --- Fire-history replay: the level-set advance is suspended and the
        // front follows the prescribed arrival times (to the end of this step)
        apply_replay(m_current_time + dt, m_current_time);
    } else if (m_params.propagation_method == "levelset") {
        // --- Level-set path ---
        // CFL-based subcycling (same structure as FARSITE)
        amrex::Real time_remaining = dt;
        int n_ls_substeps = 0;
        // FBP on the directional path: a normal that sees the wind but not the
        // opposing slope-equivalent wind runs faster than the vector sum the
        // field holds, so the step is set from the scalar bound (the wind,
        // slopes and state are fixed within the step: one reduction)
        amrex::Real fbp_bound = 0.0_rt;
        if (m_params.directional_ros && m_params.uses_model("fbp")) {
            const MultiFab& fbp_wind = (m_params.fbp.wind_source == 1) ? *fire_wind_eff : *fire_wind_ref_10m;
            fbp_bound = max_fbp_ros_bound(fbp_wind, *fire_slopes, m_fbp);
            // the stages multiply the crown factor into the surface rate
            if (fire_crown_factor && m_params.crown.enable) { fbp_bound *= amrex::max(fire_crown_factor->max(0), 1.0_rt); }
        }
        while (time_remaining > 1.0e-14) {
            amrex::Real max_ros = amrex::max(fire_ros->max(0), fbp_bound);
            // CFL step from a floored rate, computed before the select: before
            // the first cell burns max_ros is 0 and the unselected x/0 would be
            // speculated under amrex.fpe_trap_zero
            const amrex::Real dt_cfl = m_params.levelset_cfl
                * std::min(m_fg.geom.CellSize()[0], m_fg.geom.CellSize()[1])
                / amrex::max(max_ros, amrex::Real(1.0e-10));
            amrex::Real dt_ls   = (max_ros > 1.0e-10) ? dt_cfl : time_remaining;
            dt_ls = std::min(dt_ls, time_remaining);
            AMREX_ASSERT(dt_ls > 0.0 && std::isfinite(dt_ls));

            // With directional spread enabled the ROS is rebuilt from the front
            // normal inside every RK stage, so the front gets head, flank and
            // backing spread from the model rather than a single head-fire
            // magnitude. fire_ros still holds the isotropic head ROS and sets
            // the CFL, which stays conservative since the directional rate never
            // exceeds it.
            const bool hybrid_directional =
                m_params.is_hybrid() &&
                (m_params.directional_ros ||
                 (m_params.balbi.directional && m_params.uses_model("balbi")));
            const bool balbi_directional =
                (m_params.ros_model == "balbi") &&
                (m_params.balbi.directional || m_params.directional_ros);
            const bool generic_directional =
                m_params.directional_ros && !m_params.is_hybrid() &&
                (m_params.ros_model != "balbi") && (m_params.ros_model != "prescribed");
            // Wall extrapolation only means something with a mask.
            // mask_mode "wrf": no wall stencil, no hold; the mask only zeroes the rate
            const bool wrf_mask = (m_params.levelset_mask_mode == "wrf") && (fire_nonburnable != nullptr);
            if (wrf_mask && m_params.directional_ros && !m_params.directional_split_hamiltonian) {
                amrex::Abort("[FIRE] erf.fire.levelset.mask_mode = \"wrf\" with directional_ros needs erf.fire.directional_split_hamiltonian = true");
            }
            const bool wall_extrap = !wrf_mask && m_params.levelset_wall_extrapolate && (fire_nonburnable != nullptr);
            // erf.fire.rothermel_cell_moisture: the Rothermel kernels rebuild
            // their coefficients from each cell's own dead moistures
            const RothermelCellInputs cell_mc = rothermel_cell_inputs();
            // the level set at the start of the subcycle, for the arrival-time
            // stamp interpolated in time and the reinit clamp (reinit_clamp =
            // "step_start")
            amrex::MultiFab::Copy(*m_phi_prev, *fire_phi, 0, 0, 1, 0);
            // One-sided derivatives of the level set: the front band of the
            // hybrid scheme is a number of fire cells, phi is in metres here.
            fire_levelset::LevelSetGradient ls_grad;
            ls_grad.scheme = m_params.levelset_grad_scheme;
            const amrex::Real h_fire = std::min(m_fg.geom.CellSize()[0], m_fg.geom.CellSize()[1]);
            ls_grad.band   = m_params.levelset_weno_band_cells * h_fire;
            // Two-value artificial viscosity: the near-front value inside
            // visc_front_cells, blended to eps_visc over visc_transition_cells.
            ls_grad.eps_visc_front = m_params.levelset_eps_visc_front;
            ls_grad.visc_d0 = m_params.levelset_visc_front_cells * h_fire;
            ls_grad.visc_d1 = ls_grad.visc_d0 + m_params.levelset_visc_transition_cells * h_fire;

            if (hybrid_directional) {
                // Both members are rebuilt along the front normal at every RK
                // stage and blended with the same weight the isotropic path uses.
                HybridDirectionalSpec spec;
                auto set_member = [&](const std::string& name, int& model,
                                      DirectionalRosState& state) {
                    if (name == "balbi") {
                        model = HYBRID_MODEL_BALBI;
                    } else {
                        state = make_directional_state(name);
                        model = state.model;
                    }
                };
                set_member(m_params.hybrid.primary,   spec.primary_model,   spec.primary_state);
                set_member(m_params.hybrid.secondary, spec.secondary_model, spec.secondary_state);
                // a BEHAVE member carries its own table in its state
                const bool hyb_per_fuel = (!m_d_rc_table.empty() || !m_d_bs_table.empty()) && fire_fuel_model;
                const bool hyb_rc = hyb_per_fuel && !m_d_rc_table.empty();
                spec.fuel_model  = hyb_per_fuel ? fire_fuel_model.get() : nullptr;
                spec.rc_tbl      = hyb_rc ? m_d_rc_table.data() : nullptr;
                spec.rc_tbl_size = hyb_rc ? static_cast<int>(m_d_rc_table.size()) : 0;
                spec.fuel_set    = m_params.fuel_map.fuel_set_id();
                spec.wind_eff   = fire_wind_eff.get();
                spec.wind_ref   = fire_wind_ref_10m.get();   // read by FBP and Cheney-Gould only
                spec.cheney_uses_ref = (m_params.cheney_gould.wind_source == 0);
                spec.fbp_uses_ref    = (m_params.fbp.wind_source == 0);
                spec.balbi_wind = (m_params.balbi.wind_source == 1)
                                ? fire_wind_ref.get() : fire_wind_eff.get();
                spec.bc         = &m_bc_default;
                spec.bp         = &m_params.balbi;
                spec.balbi_in   = &balbi_in;
                spec.weight     = fire_ros_weight.get();
                spec.cell_mc    = cell_mc.active() ? &cell_mc : nullptr;
                advect_levelset_hybrid_rk3(*fire_phi, *fire_slopes, m_fg.geom, dt_ls,
                                           m_params.levelset_eps_visc, spec,
                                           fire_nonburnable.get(), wall_extrap,
                                           ls_grad, accel_factor.get(), &m_ls_scratch);
            } else if (balbi_directional) {
                advect_levelset_balbi_rk3(*fire_phi,
                                          (m_params.balbi.wind_source == 1)
                                              ? *fire_wind_ref : *fire_wind_eff,
                                          *fire_slopes,
                                          m_fg.geom, dt_ls,
                                          m_params.levelset_eps_visc,
                                          m_bc_default, m_params.balbi, balbi_in,
                                          fire_nonburnable.get(), wall_extrap,
                                          ls_grad, accel_factor.get(), &m_ls_scratch);
            } else if (generic_directional) {
                const DirectionalRosState dir_state = make_directional_state(m_params.ros_model);
                // FBP and the Cheney-Gould model read the reference-height wind
                // unless told otherwise; every other model takes the midflame wind.
                const bool fbp_ref = ((m_params.ros_model == "fbp") && (m_params.fbp.wind_source == 0))
                                  || ((m_params.ros_model == "cheney_gould") && (m_params.cheney_gould.wind_source == 0));
                // erf.fire.rothermel_per_fuel: the front is advected with the
                // cell's own coefficients, the same table the isotropic
                // compute_ros_field uses. Without this the level-set path
                // propagated with the uniform erf.fire.fuel_model_id however
                // the fuel map varied, while fire_ros still plotted per-cell
                // rates that nothing advected with.
                // BEHAVE's table rides in dir_state (make_directional_state).
                const bool dir_per_fuel = (!m_d_rc_table.empty() || !m_d_bs_table.empty()) && fire_fuel_model;
                const bool dir_rc = dir_per_fuel && !m_d_rc_table.empty();
                if (m_params.directional_split_hamiltonian) {
                    advect_levelset_directional_rk3_split(*fire_phi,
                                                    fbp_ref ? *fire_wind_ref_10m : *fire_wind_eff,
                                                    *fire_slopes, m_fg.geom, dt_ls,
                                                    m_params.levelset_eps_visc,
                                                    dir_state, fire_nonburnable.get(), wall_extrap,
                                                    ls_grad,
                                                    dir_per_fuel ? fire_fuel_model.get() : nullptr,
                                                    dir_rc ? m_d_rc_table.data() : nullptr,
                                                    dir_rc ? static_cast<int>(m_d_rc_table.size()) : 0,
                                                    m_params.fuel_map.fuel_set_id(),
                                                    accel_factor.get(),
                                                    cell_mc.active() ? &cell_mc : nullptr,
                                                    &m_ls_scratch, wrf_mask);
                } else {
                    advect_levelset_directional_rk3(*fire_phi, fbp_ref ? *fire_wind_ref_10m : *fire_wind_eff,
                                                    *fire_slopes, m_fg.geom, dt_ls,
                                                    m_params.levelset_eps_visc,
                                                    dir_state, fire_nonburnable.get(), wall_extrap,
                                                    ls_grad, m_params.directional_shape,
                                                    m_params.directional_ellipse_lw,
                                                    m_params.directional_ellipse_lw_max,
                                                    accel_factor.get(),
                                                    m_params.directional_wind_coupling,
                                                    dir_per_fuel ? fire_fuel_model.get() : nullptr,
                                                    dir_rc ? m_d_rc_table.data() : nullptr,
                                                    dir_rc ? static_cast<int>(m_d_rc_table.size()) : 0,
                                                    m_params.fuel_map.fuel_set_id(),
                                                    cell_mc.active() ? &cell_mc : nullptr,
                                                    &m_ls_scratch);
                }
            } else if (m_params.levelset_ellipse) {
                // Huygens ellipse: the model's rate is the head rate and the
                // normal speed follows the ellipse set by the midflame wind.
                advect_levelset_ellipse_rk3(*fire_phi, *fire_wind_eff, *fire_ros,
                                            *fire_slopes, m_fg.geom, dt_ls,
                                            m_params.levelset_eps_visc,
                                            m_params.levelset_ellipse_lw, m_params.levelset_ellipse_lw_max,
                                            fire_nonburnable.get(), wall_extrap, ls_grad, &m_ls_scratch);
            } else {
                fire_levelset::advect_levelset_weno5z_rk3(*fire_phi, *fire_wind_eff,
                                                *fire_ros, m_fg.geom, dt_ls,
                                                m_params.levelset_eps_visc,
                                                fire_slopes.get(),
                                                fire_nonburnable.get(), wall_extrap,
                                                ls_grad, &m_ls_scratch);
            }
            enforce_nonburnable_phi();
            fire_fill_boundary(*fire_phi, m_fg.geom);

            ++m_levelset_subcycle_count;
            // reinit_iters = 0 skips the call, and with it the final clamp,
            // which under "step_start" would otherwise still cut back every
            // rise of this subcycle's advection (the viscous term raises phi
            // at a burned minimum, for one)
            if (m_params.levelset_reinit_iters > 0 &&
                m_levelset_subcycle_count % m_params.levelset_reinit_every == 0) {
                const bool use_jp = (m_params.levelset_reinit_scheme == "jiang_peng");
                // Default dtau is 0.01*dx for both schemes, matching WRF-Fire's
                // reinit pseudo-timestep (module_fr_fire_core.F), so the two
                // schemes are compared at equal reinit strength.
                amrex::Real dtau = (m_params.levelset_reinit_dtau > 0.0)
                    ? m_params.levelset_reinit_dtau
                    : 0.01 * m_fg.geom.CellSize()[0];
                // The reinit's final min() clamp: "step_start" (default)
                // against the level set at the start of THIS subcycle, as
                // WRF-Fire does (min(reinit(adv(phi_n)), phi_n)): m_phi_prev,
                // copied after this step's ignitions, which are all stamped
                // before the subcycle loop, so the clamp never undoes one.
                // WRF reinitialises every step; with reinit_every > 1 the
                // reference is the start of the last subcycle only, so the
                // reinit may lift phi by at most that subcycle's advance.
                // "post_advection": against the advected field.
                const amrex::MultiFab* clamp_ref =
                    (m_params.levelset_reinit_clamp == "step_start") ? m_phi_prev.get() : nullptr;
                if (use_jp) {
                    fire_levelset::reinitialize_phi_jiang_peng(*fire_phi, m_fg.geom,
                                          m_params.levelset_reinit_iters, dtau,
                                          fire_nonburnable.get(), wall_extrap,
                                          m_params.levelset_reinit_jp_sign_eps2, &m_ls_scratch,
                                          clamp_ref);
                } else {
                    fire_levelset::reinitialize_phi(*fire_phi, m_fg.geom,
                                          m_params.levelset_reinit_iters, dtau,
                                          ls_grad.band,
                                          fire_nonburnable.get(), wall_extrap, &m_ls_scratch,
                                          clamp_ref);
                }
                enforce_nonburnable_phi();
                fire_fill_boundary(*fire_phi, m_fg.geom);
            }

            // Arrival time of the cells that burned in this subcycle: the
            // crossing time interpolated in time from the level set at its
            // start and end (stamping the start dated every cell up to one
            // subcycle early, a -0.2 h/R bias at the default CFL)
            fire_levelset::stamp_arrival_time(*fire_arrival_time, *m_phi_prev, *fire_phi,
                                              m_current_time + (dt - time_remaining), dt_ls);
            time_remaining -= dt_ls;

            // Mirrors the guard the FARSITE path has had all along. Without it a
            // pathological dt_ls turns this into a silent hang, and each pass
            // costs a global fire_ros->max(0) reduction.
            if (++n_ls_substeps > 1000) {
                amrex::Abort("[FIRE] level-set subcycle: too many substeps in one "
                             "atmospheric step; check erf.fire.levelset.cfl");
            }
        }
        // Substeps taken this step, not the run-to-date total that
        // m_levelset_subcycle_count accumulates.
        n_substeps = n_ls_substeps;
    } else {
        // --- Default: FARSITE Lagrangian path (unchanged) ---
        // fire_slopes turns the ROS into a spread rate along the ground: a step
        // of ds up a slope covers ds cos(theta) in map view.
        n_substeps = advance_fire_subcycle(*fire_phi, *fire_spread_vec,
                                          *fire_disp_accum,
                                          *fire_arrival_time,
                                          *fire_wind_eff, *fire_ros,
                                          m_fg.geom, dt,
                                          m_current_time,
                                          m_fp,
                                          fire_slopes.get(), fire_nonburnable.get());
    }

    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Fire front propagation completed with "
                       << n_substeps << " fire subcycles" << std::endl;
        const amrex::Long num_fire_cells = erf_fire_diag::count_burning_cells(*fire_phi);
        amrex::Print() << "[FIRE DEBUG] Number of active fire cells: " << num_fire_cells << std::endl;
    }

    fire_fill_boundary(*fire_phi, m_fg.geom);

    // The fire at the edge of the fire grid: the reach estimate once, the guard
    // band every step (both read the propagated front).
    if (m_params.edge_reach_check && !m_edge_reach_checked) {
        report_edge_reach(ros_max_equilibrium, dt);
    }
    check_edge_guard();

    compute_heat_flux_and_diagnostics(dt);
    if (replay_active() && !m_replay_t.empty()) { add_replay_residual_heat(); }

    // Burning structures: their release joins fire_heat_flux on their
    // footprint cells (and so the atmosphere, through the coupler's flux buffer),
    // their equivalent intensity is handed to the spotting launch below, and
    // their radiant fraction becomes the incident flux on the cells around them.
    if (m_struct_ign) {
        m_struct_ign->apply_heat_sources(m_current_time, *fire_heat_flux, *fire_structure_id);
    }

    // Exposure accumulators: heat load integrates the flux over the
    // atmospheric step (plus the incident radiant flux of burning structures,
    // which is how a burning house loads its neighbours), the peak keeps the
    // largest intensity seen.
    if (fire_heat_load && fire_heat_flux && fire_fireline_intensity) {
        const amrex::MultiFab* rad = m_struct_ign ? m_struct_ign->rad_flux() : nullptr;
        for (MFIter mfi(*fire_heat_load, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            auto const& hl = fire_heat_load->array(mfi);
            auto const& pk = fire_peak_intensity->array(mfi);
            auto const& q  = fire_heat_flux->const_array(mfi);
            auto const& ib = fire_fireline_intensity->const_array(mfi);
            if (rad) {
                auto const& qr = rad->const_array(mfi);
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    hl(i, j, k) += (q(i, j, k) + qr(i, j, k)) * dt;
                    pk(i, j, k)  = amrex::max(pk(i, j, k), ib(i, j, k));
                });
            } else {
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    hl(i, j, k) += q(i, j, k) * dt;
                    pk(i, j, k)  = amrex::max(pk(i, j, k), ib(i, j, k));
                });
            }
        }
    }

    // Phase 8: Albini ember spotting
    // Apply stochastic spotting at the specified interval (fire steps).
    // The brands launch with the cell's own Byram intensity (h w0 R of its
    // fuel), drift on the reference-height wind scaled to their height (or,
    // with spotting.drift_wind = frozen or frozen_uvw, on the 3D GUST wind
    // at their height), and land against the landing cell's own fuel.
    if (m_params.spotting.enable && fire_albini_data && fire_wind_ref) {
        if (m_step % m_params.spotting.spotting_interval == 0) {
            fire_albini_data->setVal(0.0_rt);
            compute_albini_spotting(
                *fire_phi,
                *fire_albini_data,
                *fire_wind_ref,
                *fire_fireline_intensity,
                m_fg.geom,
                m_params.spotting,
                m_step,
                fire_fuel_load.get(),
                fire_fuel_load_initial.get(),
                m_fuel_load_initial_kg_m2,
                m_has_spatial_fuel ? fire_fuel_model.get() : nullptr,
                m_params.spotting.fuel_system,
                m_params.fuel_model_id,
                m_params.sampled_wind_ht(),   // the height the reference wind was sampled at
                m_params.wind_sample_z0,
                m_params.fire_debug,
                fire_surface_z.get(),
                fire_nonburnable.get(),
                fire_ember_landings.get(),
                /*phi_normalized=*/ m_params.propagation_method != "levelset",
                m_struct_ign ? m_struct_ign->launch_intensity() : nullptr,
                m_frozen_drift.get(),
                nullptr, nullptr,
                m_z0_fire ? m_z0_fire.get() : nullptr);   // the column z0 (wind_sample_z0_source)

            // A spot landing lowers phi below zero directly, outside the
            // substep loop that stamps arrival time, so spot-ignited cells kept
            // the -1 sentinel while burning: an isolated spot ahead of the front
            // had no arrival time at all until the main front overran it. Stamp
            // them here with the end of this step. (The level-set subcycles stamp
            // the start of each substep and the FARSITE update the start of the
            // step, so a spot cell carries a time up to one dt later than a cell
            // the front reached in the same step.)
            const amrex::Real t_spot = m_current_time + dt;
            for (amrex::MFIter mfi(*fire_phi); mfi.isValid(); ++mfi) {
                auto p  = fire_phi->const_array(mfi);
                auto at = fire_arrival_time->array(mfi);
                amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (const amrex::IntVect& iv) noexcept {
                    if (p(iv) < 0.0_rt && at(iv) < 0.0_rt) at(iv) = t_spot;
                });
            }
        }
    }

    if (m_params.fire_debug && fire_nonburnable) {
        // Burned cells inside the mask must stay at zero; the regression
        // scripts read this line.
        amrex::MultiFab flag(m_fg.ba, m_fg.dm, 1, 0);
        for (amrex::MFIter mfi(flag); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& f  = flag.array(mfi);
            auto const& m  = fire_nonburnable->const_array(mfi);
            auto const& at = fire_arrival_time->const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                f(i, j, k) = (m(i, j, k) > 0.5_rt && at(i, j, k) >= 0.0_rt) ? 1.0_rt : 0.0_rt;
            });
        }
        amrex::Print() << "[FIRE DEBUG] Non-burnable: mask_cells="
                       << std::lround(fire_nonburnable->sum(0))
                       << " burned_inside=" << std::lround(flag.sum(0)) << "\n";
    }

    if (m_params.fire_debug) {
        amrex::Real phi_min  = fire_phi->min(0, 0);   // nghost=0
        amrex::Real phi_max  = fire_phi->max(0, 0);

        // Masked ROS diagnostics (only for burning cells where phi < 0)
        const auto ros_stats = erf_fire_diag::burning_ros_stats(*fire_ros, *fire_phi);

        amrex::Real ros_max  = ros_stats.max_ros;
        amrex::Real ros_mean = ros_stats.mean_ros;

        amrex::Real Q_max    = fire_heat_flux ? fire_heat_flux->max(0) : 0.0;
        amrex::Real I_B_max  = fire_fireline_intensity ? fire_fireline_intensity->max(0) : 0.0;
        amrex::Real L_max    = fire_flame_length ? fire_flame_length->max(0) : 0.0;
        amrex::Print() << "[FIRE] t=" << m_current_time
                       << "  substeps=" << n_substeps
                       << "  phi_min=" << phi_min
                       << "  phi_max=" << phi_max
                       << "  max_ROS=" << ros_max << " m/s"
                       << "  mean_ROS=" << ros_mean << " m/s"
                       << "  Q_max=" << Q_max << " W/m2"
                       << "  I_B_max=" << I_B_max << " kW/m"
                       << "  L_max=" << L_max << " m\n";
    }

    report_probes();

    // The ignition rule reads the accumulators after this step's update and
    // stamps new ignitions with the end of the step, as the arrival time is.
    if (m_struct_ign) {
        m_struct_ign->update_state(m_current_time + dt, dt, *fire_structure_id, *fire_nonburnable,
                                   *fire_heat_load, *fire_fireline_intensity, *fire_ember_landings);
    }

    if (m_params.exposure.enable && fire_structure_id &&
        (m_step % m_params.exposure.interval == 0)) {
        report_exposure();
    }

    if (m_params.write_fire_stats_csv) {
        static bool csv_header_written = false;
        if (!csv_header_written) {
            write_fire_stats_header(m_params.fire_stats_csv_file);
            csv_header_written = true;
        }
        // row N holds the state at the END of completed step N, i.e. at
        // m_current_time + dt (m_current_time is the step's start time)
        append_fire_stats(*fire_phi, *fire_arrival_time, m_fg.geom,
                         m_step, m_current_time + m_dt_atm, m_params.fire_stats_csv_file,
                         fire_ros.get(), fire_heat_flux.get(), fire_albini_data.get(),
                         m_n_edge_cells, m_edge_contact_time, fire_precip_rate.get(),
                         m_params.propagation_method != "levelset");
    }
}


void FireLayer::report_edge_reach(Real ros_max, Real dt)
{
    // Wait for a burning cell: a scheduled or threshold ignition may come later.
    std::array<Real, 4> dist;
    const amrex::Long n_burning = erf_fire_edge::burning_distance_to_edges(*fire_phi, m_fg.geom, dist);
    if (n_burning == 0) return;
    m_edge_reach_checked = true;

    // Time left in the run: the earlier of stop_time and max_step at this step's dt.
    Real t_left = Real(-1.0);
    if (m_run_stop_time < std::numeric_limits<Real>::max() && m_run_stop_time > m_current_time) {
        t_left = m_run_stop_time - m_current_time;
    }
    if (m_run_max_step > m_step && dt > Real(0.0)) {
        const Real t_steps = Real(m_run_max_step - m_step) * dt;
        t_left = (t_left < Real(0.0)) ? t_steps : std::min(t_left, t_steps);
    }
    const Real reach = (t_left > Real(0.0)) ? ros_max * t_left : Real(-1.0);

    amrex::Print() << "[FIRE] Reach at ignition (t=" << m_current_time << " s): largest rate of spread "
                   << ros_max << " m/s";
    if (reach >= Real(0.0)) {
        amrex::Print() << ", " << t_left << " s left in the run, reach " << reach << " m";
    } else {
        amrex::Print() << ", run length unknown (no stop_time or max_step)";
    }
    amrex::Print() << "\n";

    bool any_periodic_only = true;
    for (int f = 0; f < 4; ++f) {
        if (dist[f] < Real(0.0)) continue;   // periodic edge
        any_periodic_only = false;
        const Real t_edge = (ros_max > Real(0.0))
            ? dist[f] / amrex::max(ros_max, std::numeric_limits<Real>::min()) : Real(-1.0);
        amrex::Print() << "[FIRE]   " << erf_fire_edge::face_name(f) << " edge: " << dist[f] << " m from the burning region";
        if (t_edge >= Real(0.0)) amrex::Print() << ", reached in about " << t_edge << " s at that rate";
        amrex::Print() << "\n";
        if (reach >= Real(0.0) && reach > dist[f]) {
            amrex::Print() << "[FIRE] WARNING: the fire can reach the " << erf_fire_edge::face_name(f)
                           << " edge of the fire grid before the run ends (" << dist[f] << " m at "
                           << ros_max << " m/s, about " << t_edge << " s). Nothing outside the grid burns:"
                           << (m_lev > 0 ? " enlarge the refinement region of level " + std::to_string(m_lev)
                                         : std::string(" enlarge the domain"))
                           << " or move the ignition; erf.fire.boundary_guard_action"
                           << " decides what happens when the fire gets there.\n";
        }
    }
    if (any_periodic_only) {
        amrex::Print() << "[FIRE]   every edge of the fire grid is periodic; the fire wraps around\n";
    }
}

void FireLayer::check_edge_guard()
{
    m_n_edge_cells = 0;
    if (!m_params.guards_edge()) return;
    if (m_fg.geom.isPeriodic(0) && m_fg.geom.isPeriodic(1)) return;   // nothing to guard

    std::array<amrex::Long, 4> touched;
    m_n_edge_cells = erf_fire_edge::count_burning_in_edge_band(*fire_phi, m_fg.geom,
                                                               m_params.boundary_guard_cells, touched);
    if (m_n_edge_cells == 0 || m_edge_contact_time >= Real(0.0)) return;

    // the front entered the band during this step: time at the end of it
    m_edge_contact_time = m_current_time + m_dt_atm;
    std::string faces;
    for (int f = 0; f < 4; ++f) {
        if (touched[f] > 0) { faces += (faces.empty() ? "" : ", ") + std::string(erf_fire_edge::face_name(f)); }
    }
    if (m_params.guard_aborts()) {
        std::ostringstream msg;
        msg << "[FIRE] The fire reached the boundary guard band (" << m_params.boundary_guard_cells
            << " fire cells) at the " << faces << " edge of the fire grid at t = " << m_edge_contact_time
            << " s. Nothing outside the grid burns. Enlarge the "
            << (m_lev > 0 ? "refinement region of level " + std::to_string(m_lev) : std::string("domain"))
            << ", move the ignition, or set"
               " erf.fire.boundary_guard_action = warn to continue with the front clipped at the edge.";
        amrex::Abort(msg.str());
    }
    amrex::Print() << "[FIRE] WARNING: the fire entered the boundary guard band (" << m_params.boundary_guard_cells
                   << " fire cells) at the " << faces << " edge of the fire grid at t = " << m_edge_contact_time
                   << " s with " << m_n_edge_cells << " burning cells in it. The front stops at the edge and"
                   << " nothing outside the grid burns; the contact time is in the statistics CSV"
                   << " (erf.fire.boundary_guard_action = warn).\n";
}

void FireLayer::fill_per_fuel_wind_height()
{
    if (!m_wind_ht_cell) {
        m_wind_ht_cell = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    }
    const Real* d_fcwh = m_d_fcwh.data();
    const int nfuelcats = FUEL_SLOT_COUNT - 1;
    for (MFIter mfi(*m_wind_ht_cell, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& zc = m_wind_ht_cell->array(mfi);
        auto const& fm = fire_fuel_model->const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const int fuel_code = static_cast<int>(fm(i, j, k) + Real(0.5));   // nearest integer, as every reader
            // Table slot of the code (Anderson at its own code, Scott-Burgan
            // above 13), unknown codes taking slot 1, clamped to the table.
            int slot = fuel_slot(fuel_code);
            if (slot < 1) slot = 1;
            slot = amrex::min(slot, nfuelcats);
            zc(i, j, k) = d_fcwh[slot];
        });
    }
}

void FireLayer::apply_waf_to_wind()
{
    // Both formulas are a function of the fuel bed depth alone, so on a spatial
    // fuel map the factor is a field, not a scalar: Anderson 1's 1 ft grass bed
    // gives 0.362 and Anderson 13's 3 ft slash bed 0.459, and the rate of spread
    // carries the difference. Taking the depth from erf.fire.fuel_model_id
    // reduced the whole grid by one factor the raster could not change -- 27 %
    // of the effective wind between those two on the FireCustomFuel mixed map.
    if (m_params.waf_formula != "andrews") {
        amrex::Abort("[FIRE] Unknown waf_formula '" + m_params.waf_formula + "'");
    }
    // The factor turns the 20 ft (6.096 m) open wind into the midflame wind
    // (Albini and Baughman 1979). A reference wind sampled elsewhere (wind_ref_ht =
    // 10 for FBP or Cheney-Gould in a hybrid) is first brought to 20 ft with the
    // neutral log profile; until November 2026 it was used as the 20 ft wind
    // (12 % high at 10 m over z0 = 0.1 m). 6.1 m counts as 20 ft.
    // With wind_sample_z0_source = surface_layer the profile takes the
    // roughness of the atmospheric column holding the cell.
    const Real z_wind = m_params.sampled_wind_ht();
    const bool convert_20ft = (std::abs(z_wind - 6.096_rt) > 0.01_rt);
    const Real to_20ft = convert_20ft
                       ? neutral_wind_height_factor(6.096_rt, z_wind, m_params.wind_sample_z0)
                       : 1.0_rt;
    const bool z0_cols = convert_20ft && m_z0_fire;

    if (!m_has_spatial_fuel || !fire_fuel_model) {
        const Real waf = compute_waf_unsheltered(m_fuel_bed_depth_ft);
        if (!z0_cols) {
            fire_wind_eff->mult(to_20ft * waf, 0, 2, 0);
            return;
        }
        for (MFIter mfi(*fire_wind_eff, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto       wind_arr = fire_wind_eff->array(mfi);
            auto const z0c      = m_z0_fire->const_array(mfi);
            ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const Real f = neutral_wind_height_factor(6.096_rt, z_wind, z0c(i, j, k)) * waf;
                wind_arr(i, j, k, 0) *= f;
                wind_arr(i, j, k, 1) *= f;
            });
        }
        return;
    }

    const int  fuel_set    = m_params.fuel_map.fuel_set_id();
    const Real M_live      = m_params.moisture_live;
    const FuelModelParams* fp_tbl = fuel_params_table();
    const int  fp_tbl_size = fuel_params_table_size();

    for (MFIter mfi(*fire_wind_eff); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto       wind_arr = fire_wind_eff->array(mfi);
        auto const code_arr = fire_fuel_model->const_array(mfi);
        Array4<const Real> z0c;
        if (z0_cols) { z0c = m_z0_fire->const_array(mfi); }

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const int fuel_code = static_cast<int>(code_arr(i, j, k) + 0.5_rt);
            const FuelModelParams fp_cell =
                fuel_params_at_code(fuel_code, fuel_set, M_live, fp_tbl, fp_tbl_size);
            // delta is the bed depth in feet, which is what the formula takes;
            // compute_waf_unsheltered floors it, so a zero-depth entry cannot
            // divide by zero here.
            const Real to_20ft_cell = z0_cols ? neutral_wind_height_factor(6.096_rt, z_wind, z0c(i, j, k))
                                              : to_20ft;
            const Real waf_cell = to_20ft_cell * compute_waf_unsheltered(fp_cell.delta);
            wind_arr(i, j, k, 0) *= waf_cell;
            wind_arr(i, j, k, 1) *= waf_cell;
        });
    }
}

void FireLayer::advance_fuel_moisture(Real dt_s,
                                      const MultiFab& T_atm_k0,
                                      const MultiFab& RH_atm_k0,
                                      const MultiFab* precip_accum_k0)
{
    // Map atmospheric T and RH to fire grid and store persistently.
    // This operation runs every timestep to ensure
    // fire_surface_temp and fire_surface_rh are available for plotfile output.
    fill_fire_from_atm_k0(*fire_surface_temp, T_atm_k0,  m_fg);
    fill_fire_from_atm_k0(*fire_surface_rh,   RH_atm_k0, m_fg);

    if (!m_params.moisture_dynamic) { return; }
    Real dt_hours = dt_s / 3600.0_rt;
    FuelModelParams fp = uniform_fuel_params();
    Real precip_mm_hr = m_params.precip_rate_mm_hr;

    // Rain per fire cell for this step (erf.fire.precip_source). With
    // "atmosphere" the rate of every atmospheric column is the change of its
    // surface precipitation accumulation over the step, mapped onto the fire
    // grid like T and RH: every fire cell takes the value of its column.
    if (fire_precip_rate) {
        if (m_params.precip_source == "atmosphere") {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(precip_accum_k0 != nullptr && m_precip_accum_prev != nullptr,
                "[FIRE] Internal error: erf.fire.precip_source = atmosphere but no surface precipitation "
                "accumulation reached the fire layer");
            MultiFab rate_2d(m_precip_accum_prev->boxArray(), m_precip_accum_prev->DistributionMap(), 1, 0);
            fire_precip_rate_from_accum(rate_2d, *m_precip_accum_prev, *precip_accum_k0, dt_s, m_precip_prev_valid);
            m_precip_prev_valid = true;
            fill_fire_from_atm_k0(*fire_precip_rate, rate_2d, m_fg);
        } else {
            fire_precip_rate->setVal(precip_mm_hr);
        }
    }

    // Stick model: allocate the shells on first use, every shell at the
    // class's current moisture (a restart restores them afterwards, before
    // the first advance, through get_stick_mc_mut()).
    const bool use_stick = (m_params.moisture_model == "stick");
    const int  n_sh      = m_params.stick.n_shells;
    const bool live_fixed = (m_params.moisture_live_model == "fixed");
    if (use_stick && !fire_stick_mc) {
        allocate_stick_mc();
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Fuel moisture stick model: " << n_sh << " shells, radii "
                           << m_params.stick.radius_cm[0] << " " << m_params.stick.radius_cm[1] << " "
                           << m_params.stick.radius_cm[2] << " cm, diffusivities "
                           << stick_diffusivity(m_params.stick.radius_cm[0], FuelMoistureConst::TAU_1HR) << " "
                           << stick_diffusivity(m_params.stick.radius_cm[1], FuelMoistureConst::TAU_10HR) << " "
                           << stick_diffusivity(m_params.stick.radius_cm[2], FuelMoistureConst::TAU_100HR)
                           << " cm2/h (x " << m_params.stick.diffusivity_scale << ")\n";
        }
    }
    const Real r1 = m_params.stick.radius_cm[0], r10 = m_params.stick.radius_cm[1], r100 = m_params.stick.radius_cm[2];
    const Real rain_ms = m_params.stick.rain_surface_moisture, dscale = m_params.stick.diffusivity_scale;
    // Equilibrium moisture curves (erf.fire.emc_model), for both update models
    const int emc_model = (m_params.emc_model == "van_wagner") ? FuelMoistureEMC::VAN_WAGNER : FuelMoistureEMC::LEGACY;

    for (MFIter mfi(*fire_fuel_mc); mfi.isValid(); ++mfi) {
        Array4<Real> mc   = fire_fuel_mc->array(mfi);
        Array4<Real> mext = fire_mext->array(mfi);
        Array4<const Real> T_f  = fire_surface_temp->const_array(mfi);
        Array4<const Real> RH_f = fire_surface_rh->const_array(mfi);
        Array4<Real> st;
        if (use_stick) { st = fire_stick_mc->array(mfi); }
        // The rain of this cell: the per-cell field when there is one, else the
        // uniform rate (zero without a rain source).
        const bool has_pr = (fire_precip_rate != nullptr);
        Array4<const Real> pr;
        if (has_pr) { pr = fire_precip_rate->const_array(mfi); }
        const Real sw_dead = dead_fuel_weighted_sav(fp.w_d1, fp.w_d10, fp.w_d100, fp.sigma_d1);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (const IntVect& iv_f) {
            int i = iv_f[0], j = iv_f[1];
            Real T_C = T_f(i,j,0) - 273.15_rt;
            Real RH  = RH_f(i,j,0) * 100.0_rt;
            const Real precip_cell = has_pr ? pr(i,j,0) : precip_mm_hr;
            if (use_stick) {
                // Radial diffusion per class; the class value is the volume average.
                Real M[FuelStickConst::MAX_SHELLS];
                const Real radii[3] = {r1, r10, r100};
                const Real taus[3]  = {FuelMoistureConst::TAU_1HR, FuelMoistureConst::TAU_10HR, FuelMoistureConst::TAU_100HR};
                for (int c = 0; c < 3; ++c) {
                    for (int n = 0; n < n_sh; ++n) { M[n] = st(i, j, 0, c * n_sh + n); }
                    mc(i, j, 0, c) = stick_advance_class(M, n_sh, radii[c], taus[c], RH, T_C, precip_cell,
                                                         rain_ms, dscale, dt_hours, emc_model);
                    for (int n = 0; n < n_sh; ++n) { st(i, j, 0, c * n_sh + n) = M[n]; }
                }
            } else {
            // Existing 3 dead fuel classes (unchanged)
            mc(i,j,0,0) = advance_fuel_moisture_one_class(mc(i,j,0,0),RH,T_C,precip_cell,dt_hours,FuelMoistureConst::TAU_1HR,emc_model);
            mc(i,j,0,1) = advance_fuel_moisture_one_class(mc(i,j,0,1),RH,T_C,precip_cell,dt_hours,FuelMoistureConst::TAU_10HR,emc_model);
            mc(i,j,0,2) = advance_fuel_moisture_one_class(mc(i,j,0,2),RH,T_C,precip_cell,dt_hours,FuelMoistureConst::TAU_100HR,emc_model);
            }
            // Live herbaceous and live woody moisture (components 3 and 4):
            // held where they are with erf.fire.moisture_live_model = "fixed",
            // otherwise the legacy dead-fuel update (see advance_live_fuel_moisture).
            if (mc.nComp() >= 5) {
                mc(i,j,0,3) = advance_live_fuel_moisture(mc(i,j,0,3),RH,T_C,dt_hours,live_fixed,emc_model);
                mc(i,j,0,4) = advance_live_fuel_moisture(mc(i,j,0,4),RH,T_C,dt_hours,live_fixed,emc_model);
            }
            mext(i,j,0) = compute_moisture_of_extinction(sw_dead);
        });
    }
}

void FireLayer::compute_heat_flux_and_diagnostics(Real dt_fire_s)
{
    FuelModelParams fp = uniform_fuel_params();

    // the residence time takes the characteristic (surface-area-weighted) SAV of
    // Rothermel (1983, appendix C), not the load-weighted dead mean
    Real tau_sav = compute_residence_time_s(characteristic_sav(fp));
    Real tau_sav_floor = (m_params.tau_residence_s > 0.0_rt) ? m_params.tau_residence_s : tau_sav;

    if (m_params.fire_debug) {
        // Masked ROS diagnostics (only for burning cells where phi < 0)
        const auto ros_stats = erf_fire_diag::burning_ros_stats(*fire_ros, *fire_phi);

        const bool tau_per_fuel = m_has_spatial_fuel && !(m_params.tau_residence_s > 0.0_rt);
        amrex::Print() << "[FIRE DEBUG] tau_sav="
                       << (tau_per_fuel ? std::string("per fuel cell") : std::to_string(tau_sav) + " s")
                       << "  (dx_fire=" << m_fg.geom.CellSize(0)
                       << " m, max_ROS=" << ros_stats.max_ros << " m/s)" << std::endl;
    }

    // Fuel-model burnout time (erf.fire.burnout_model = sfire): the table by
    // fuel code is built once, on first use.
    const bool sfire_burnout = (m_params.burnout_model == "sfire");
    if (sfire_burnout && m_d_burnout_tau.empty()) {
        std::vector<Real> h_tau(FUEL_SLOT_COUNT, 0.0_rt);
        for (int slot = 1; slot < FUEL_SLOT_COUNT; ++slot) { h_tau[slot] = burnout_tau_s(fuel_code_from_slot(slot)); }
        m_d_burnout_tau.resize(h_tau.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_tau.begin(), h_tau.end(), m_d_burnout_tau.begin());
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Burnout model sfire: tau by fuel model 1-13 [s]:";
            for (int c = 1; c <= 13; ++c) { amrex::Print() << " " << h_tau[c]; }
            amrex::Print() << " (burn time / " << m_params.burnout_time_to_efold << ")\n";
            amrex::Print() << "[FIRE DEBUG] Burnout model sfire: uniform fuel model " << m_params.fuel_model_id
                           << " tau=" << burnout_tau_s(m_params.fuel_model_id) << " s, w0="
                           << m_fuel_load_initial_kg_m2 << " kg/m2, fresh-cell step-mean heat flux w0 h (1 - e^{-dt/tau}) / dt="
                           << m_fuel_load_initial_kg_m2 * fp.heat_content * 2326.0_rt
                              * (-std::expm1(-dt_fire_s / burnout_tau_s(m_params.fuel_model_id))) / amrex::max(dt_fire_s, 1.0e-30_rt)
                           << " W/m2\n";
        }
    }
    fill_fire_heat_flux(*fire_heat_flux, *fire_fuel_load,
                        *fire_phi, *fire_ros, fp,
                        m_fg.geom.CellSize(0), tau_sav_floor, dt_fire_s,
                        m_has_spatial_fuel ? fire_fuel_model.get() : nullptr,
                        (sfire_burnout && !m_has_spatial_fuel) ? burnout_tau_s(m_params.fuel_model_id) : 0.0_rt,
                        (sfire_burnout && m_has_spatial_fuel) ? m_d_burnout_tau.data() : nullptr,
                        m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                        fuel_params_table(), fuel_params_table_size(),
                        // The floor comes from the cell's own fuel where a map
                        // gives one and the deck did not pin the residence time.
                        m_has_spatial_fuel && !(m_params.tau_residence_s > 0.0_rt));
    add_prescribed_heat_flux();

    const Real h_kJ_per_kg = fp.heat_content * 2.326_rt;
    const Real h_fuel_Jkg = fp.heat_content * 2326.0_rt;

    // Phase 9 (part 2): crown heat release and canopy fuel depletion.
    // The ROS enhancement and the crown-activation latch happen in
    // apply_crown_fire_ros(), before the front is propagated; this pass only
    // consumes what it recorded.
    if (m_params.crown.enable && fire_crown_active && fire_crown_load && fire_crown_ros_active) {
        const Real canopy_depth  = m_params.crown.canopy_depth;
        const Real h_crown_Jkg   = m_params.crown.h_crown_BTU_lb * 2326.0_rt;

        for (MFIter mfi(*fire_ros); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto const crown_active_arr = fire_crown_active->const_array(mfi);
            auto const crown_ros_arr    = fire_crown_ros_active->const_array(mfi);
            auto crown_load_arr = fire_crown_load->array(mfi);
            auto heat_flux_arr  = fire_heat_flux->array(mfi);

            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                if (crown_active_arr(i, j, k) < 0.5_rt) { return; }
                if (crown_load_arr(i, j, k) <= 0.0_rt)  { return; }

                // The canopy load burns out with the e-folding time
                // canopy_depth / R_crown (a depth over a horizontal rate: the
                // time the crown front takes to cross a canopy depth); the
                // step-mean flux, like the surface flux, hands the atmosphere
                // exactly the heat of the load consumed in the step.
                const Real R_active  = crown_ros_arr(i, j, k);
                const Real tau_crown = amrex::max(canopy_depth / amrex::max(R_active, 1.0e-6_rt), 1.0_rt);
                const Real w_crown   = crown_load_arr(i, j, k);
                const Real decay     = std::exp(-dt_fire_s / tau_crown);

                heat_flux_arr(i, j, k) += w_crown * h_crown_Jkg * (1.0_rt - decay) / amrex::max(dt_fire_s, 1.0e-30_rt);
                crown_load_arr(i, j, k) = amrex::max(w_crown * decay, 0.0_rt);
            });
        }
    }

    // The Byram intensity and the flame length that follows it come from the
    // cell's own fuel where the map gives one: the heat content always, and the
    // initial load under erf.fire.fuel_map.load_from_map, which is the load the
    // cell actually started with. These are not diagnostics only -- the
    // intensity launches embers, sets the flame temperature and tilt, and is
    // the surface intensity the crown criterion is tested against.
    fill_fire_diagnostics(*fire_fireline_intensity, *fire_flame_length,
                          *fire_phi, *fire_ros, *fire_fuel_load,
                          m_fuel_load_initial_kg_m2, h_kJ_per_kg,
                          m_has_spatial_fuel ? fire_fuel_model.get() : nullptr,
                          m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                          fuel_params_table(), fuel_params_table_size(),
                          m_params.fuel_map.load_from_map,
                          m_params.fuel_map.sb40_active(),
                          fire_heat_release.get());

    const Real dead_load = fp.w_d1 + fp.w_d10 + fp.w_d100;
    Real M_f = m_params.moisture_1hr;
    if (m_params.moisture_dynamic && fire_fuel_mc) {
        const Real avg1 = m_avg_mc[0], avg10 = m_avg_mc[1], avg100 = m_avg_mc[2];
        M_f = (dead_load > 1.0e-10_rt)
            ? (fp.w_d1 * avg1 + fp.w_d10 * avg10 + fp.w_d100 * avg100)
              / amrex::max(dead_load, std::numeric_limits<Real>::min())
            : avg1;
    }

    if (fire_flame_temp) {
        fill_flame_temperature(*fire_flame_temp, *fire_fireline_intensity, *fire_phi,
                               m_params.flame_temp_method, h_fuel_Jkg, M_f,
                               m_params.flame_temp_T_amb, m_params.fire_debug);
    }

    if (fire_flame_tilt) {
        fill_flame_tilt_angle(*fire_flame_tilt, *fire_fireline_intensity, *fire_wind_eff,
                              m_params.flame_tilt_rho_air, m_params.flame_tilt_T_amb,
                              m_params.fire_debug);
    }
}

void FireLayer::apply_crown_fire_ros()
{
    if (!m_params.crown.enable || !fire_crown_active || !fire_crown_load
        || !fire_crown_ros_active) {
        return;
    }

    if (fire_crown_fraction_burned) {
        fire_crown_fraction_burned->setVal(0.0_rt);
    }

    const FuelModelParams fp = uniform_fuel_params();
    const Real h_kJ_per_kg   = fp.heat_content * 2.326_rt;

    // Surface-only quantities: the crown criterion is driven by the surface
    // fireline intensity, so both are evaluated from fire_ros before this
    // routine overwrites it with the crown-enhanced value (member fields,
    // allocated once rather than on every step).
    MultiFab& surface_ros          = *m_crown_surface_ros;
    MultiFab& surface_intensity    = *m_crown_surface_intensity;
    MultiFab& surface_flame_length = *m_crown_surface_flame_length;
    MultiFab::Copy(surface_ros, *fire_ros, 0, 0, 1, 0);

    fill_fire_diagnostics(surface_intensity, surface_flame_length,
                          *fire_phi, surface_ros, *fire_fuel_load,
                          m_fuel_load_initial_kg_m2, h_kJ_per_kg,
                          m_has_spatial_fuel ? fire_fuel_model.get() : nullptr,
                          m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                          fuel_params_table(), fuel_params_table_size(),
                          m_params.fuel_map.load_from_map,
                          m_params.fuel_map.sb40_active());

    const auto& crown = m_params.crown;
    const Real canopy_base_ht = crown.canopy_base_ht;
    const Real canopy_bulk_den = crown.canopy_bulk_den;
    const Real foliar_moisture = crown.foliar_moisture;
    const Real default_moisture_10hr = m_params.moisture_10hr;
    const Real I_B_crit = van_wagner_critical_intensity(canopy_base_ht, foliar_moisture);
    const Real fixed_u10_ms = (crown.wind_10m_kmh > 0.0_rt)
        ? crown.wind_10m_kmh / 3.6_rt
        : -1.0_rt;
    const int crown_model_id = (crown.ros_model == "rothermel1991") ? 1
        : (crown.ros_model == "van_wagner_proxy") ? 2 : 0;
    const bool use_dynamic_mc = (m_params.moisture_dynamic && fire_fuel_mc != nullptr);
    const bool use_passive_blend = crown.use_passive_blend;
    // With the front acceleration clock the crown rate accelerates with the
    // fire, as the surface rate it is compared with does: Cruz and the Van
    // Wagner proxy take the factor here, Rothermel (1991) scales the surface
    // rate, which already carries it.
    const bool accel_front = m_params.accel.enable && m_params.accel.use_temporal
                          && (m_params.accel.clock == accel_clock::front) && fire_accel_state;

    for (MFIter mfi(*fire_ros); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto const phi_arr = fire_phi->const_array(mfi);
        // Cruz's U_10 is the 10 m open wind: the reference wind brought to 10 m, not
        // the WAF-reduced midflame wind (about 0.4x, which made R_crown 2.3x low),
        // nor the 6.1 m reference wind itself (11 % low, until November 2026).
        auto const wind_arr = fire_wind_ref_10m->const_array(mfi);
        auto const surface_ros_arr = surface_ros.const_array(mfi);
        auto const surface_I_B_arr = surface_intensity.const_array(mfi);
        Array4<const Real> mc_arr;
        if (use_dynamic_mc) {
            mc_arr = fire_fuel_mc->const_array(mfi);
        }
        Array4<const Real> acc_arr;
        if (accel_front) {
            acc_arr = fire_accel_state->const_array(mfi);
        }
        auto ros_arr = fire_ros->array(mfi);
        auto crown_active_arr = fire_crown_active->array(mfi);
        auto crown_ros_arr = fire_crown_ros_active->array(mfi);
        auto crown_frac_arr = fire_crown_fraction_burned->array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (phi_arr(i, j, k) >= 0.0_rt) {
                ros_arr(i, j, k) = surface_ros_arr(i, j, k);
                crown_active_arr(i, j, k) = 0.0_rt;
                crown_ros_arr(i, j, k) = 0.0_rt;
                crown_frac_arr(i, j, k) = 0.0_rt;
                return;
            }

            const Real R_surface = amrex::max(surface_ros_arr(i, j, k), 0.0_rt);
            const Real I_surface = amrex::max(surface_I_B_arr(i, j, k), 0.0_rt);
            const Real U10_ms = (fixed_u10_ms > 0.0_rt)
                ? fixed_u10_ms
                : std::sqrt(wind_arr(i, j, k, 0) * wind_arr(i, j, k, 0)
                          + wind_arr(i, j, k, 1) * wind_arr(i, j, k, 1));
            const Real moisture_10hr = use_dynamic_mc ? mc_arr(i, j, k, 1) : default_moisture_10hr;

            Real R_active = R_surface;
            if (crown_model_id == 1) {
                R_active = compute_rothermel_1991_crown_ros(R_surface);
            } else if (crown_model_id == 2) {
                R_active = compute_van_wagner_proxy_ros(canopy_bulk_den, foliar_moisture);
            } else {
                R_active = cruz_crown_ros(U10_ms, canopy_bulk_den, moisture_10hr);
            }
            if (accel_front && crown_model_id != 1) {
                R_active *= acc_arr(i, j, k, 2);
            }
            R_active = amrex::max(R_active, R_surface);

            const bool crown_now_active = (crown_active_arr(i, j, k) >= 0.5_rt) || (I_surface >= I_B_crit);
            crown_active_arr(i, j, k) = crown_now_active ? 1.0_rt : 0.0_rt;
            crown_ros_arr(i, j, k) = R_active;

            Real R_total = R_surface;
            if (use_passive_blend) {
                R_total = compute_van_wagner_passive_blend(R_surface, R_active, I_surface, I_B_crit);
            } else if (crown_now_active) {
                R_total = R_active;
            }
            ros_arr(i, j, k) = amrex::max(R_total, 0.0_rt);
            crown_frac_arr(i, j, k) = compute_crown_fraction_burned(ros_arr(i, j, k), R_surface, R_active);
        });
    }

    // Carry the crown rate into the unburned band the front can reach, so the
    // level-set paths advance at it (the isotropic level set reads each cell's
    // own rate, the directional paths the factor R / R_surface this writes).
    // the factor's denominator: the surface rate the per-stage paths rebuild,
    // which is the rate before a size-based or legacy-clock acceleration
    const bool accel_non_front = m_params.accel.enable
        && !(m_params.accel.use_temporal && m_params.accel.clock == accel_clock::front && fire_accel_state);
    const MultiFab& factor_surf = (accel_non_front && m_crown_surface_ros_pre_accel) ? *m_crown_surface_ros_pre_accel : surface_ros;
    const amrex::Long n_ext = extend_crown_ros_to_front(*fire_ros, factor_surf, *fire_phi,
                                                        *fire_crown_ros_active, *fire_crown_active,
                                                        m_fg.geom, m_dt_atm, *fire_crown_factor,
                                                        fire_nonburnable.get());
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Crown fire: " << std::lround(fire_crown_active->sum(0))
                       << " crowned cells, crown rate carried into " << n_ext
                       << " unburned cells ahead of them\n";
    }
}

void FireLayer::fill_fluxes(FireFluxes& fluxes)
{
    if (!fire_heat_flux) { return; }

    if (m_params.fire_debug) {
        const amrex::Real dA = m_fg.geom.CellSize(0) * m_fg.geom.CellSize(1);
        amrex::Print() << "[FIRE DEBUG] Updating atmosphere flux buffer for coupling_type="
                       << m_params.coupling_type << ". Current max heat flux: "
                       << fire_heat_flux->max(0) << " W/m2"
                       << " total_power_W=" << fire_heat_flux->sum(0) * dA
                       << " fuel_kg=" << fire_fuel_load->sum(0) * dA << std::endl;
    }

    // Fuel moisture seen by the flux partition and the latent flux: the
    // deck's 1-h value, or the load-weighted mean of the dynamic moisture
    // map. One value for the whole fire grid, as the latent flux has always
    // used, so the two fluxes see the same moisture.
    FuelModelParams fp = uniform_fuel_params();
    const amrex::Real h_fuel_Jkg = fp.heat_content * 2326.0_rt;
    amrex::Real M_f = m_params.moisture_1hr;
    if (m_params.moisture_dynamic && fire_fuel_mc) {
        const amrex::Real avg1 = m_avg_mc[0], avg10 = m_avg_mc[1], avg100 = m_avg_mc[2];
        amrex::Real dead_load = fp.w_d1 + fp.w_d10 + fp.w_d100;
        M_f = (dead_load > 1e-10_rt)
            ? (fp.w_d1*avg1 + fp.w_d10*avg10 + fp.w_d100*avg100)
              / amrex::max(dead_load, std::numeric_limits<amrex::Real>::min())
            : avg1;
    }

    // Sensible flux handed to the atmosphere. With the legacy partition it is
    // the full heat release of the dry fuel on the fire grid; with the CFBM
    // partition (erf.fire.heat_flux_partition = cfbm) it is scaled by the
    // dry-fuel fraction of the wet fuel mass, f_dry = 1 / (1 + M_f), Eq. 4 of
    // Jimenez y Munoz et al. (2026). The fire-grid field itself is left as the
    // unpartitioned release for the diagnostics and the latent flux below.
    const amrex::Real f_dry = m_params.cfbm_partition() ? 1.0_rt / (1.0_rt + M_f) : 1.0_rt;
    m_f_dry_prev = f_dry;   // the smoke emission divides this back out
    if (m_params.cfbm_partition()) {
        if (!m_Q_sens_fire) {
            m_Q_sens_fire = std::make_unique<amrex::MultiFab>(fire_heat_flux->boxArray(),
                                                              fire_heat_flux->DistributionMap(), 1, 0);
        }
        amrex::MultiFab::Copy(*m_Q_sens_fire, *fire_heat_flux, 0, 0, 1, 0);
        m_Q_sens_fire->mult(f_dry, 0, 1, 0);
        fluxes.sensible = m_Q_sens_fire.get();
    } else {
        fluxes.sensible = fire_heat_flux.get();
    }
    if (m_params.fire_debug) {
        // appended by the coupler to its line of the sensible flux, as before the split
        std::ostringstream note;
        note.precision(amrex::OutStream().precision());   // amrex::Print's, as the line had
        note << " (partition=" << m_params.heat_flux_partition
             << ", f_dry_fuel=" << f_dry << ", fuel moisture=" << M_f << ")";
        fluxes.debug_note = note.str();
    } else {
        fluxes.debug_note.clear();
    }

    if (m_params.inject_latent) {
        compute_fire_latent_flux(*fire_latent_flux, *fire_heat_flux, M_f, h_fuel_Jkg,
                                 m_params.latent_live_fraction, m_params.moisture_live);
        fluxes.latent = fire_latent_flux.get();
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Latent heat flux computed. Max latent flux: "
                           << fire_latent_flux->max(0) << " W/m2, fuel moisture: " << M_f << std::endl;
        }
    } else {
        fluxes.latent = nullptr;
    }
}

void FireLayer::apply_polygon_ignition(amrex::Real t_ign)
{
    const amrex::Real R   = m_params.ignition.polygon_interior_ros;
    const bool interior   = (R > 0.0);
    // Cells the polygon newly ignites are those that were unburned before it.
    std::unique_ptr<amrex::MultiFab> phi_before;
    if (interior) {
        phi_before = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
        amrex::MultiFab::Copy(*phi_before, *fire_phi, 0, 0, 1, 0);
    }

    // Every file is one perimeter, stamped with min(phi, new): several files
    // are several fires that merge as they grow (two parallel lines, a set of
    // separate perimeters). Each vertex file is read on rank 0 only and
    // broadcast to all ranks inside read_polygon_vertices() before returning.
    for (const auto& file : m_params.ignition.polygon_files) {
        std::vector<amrex::Real> xs, ys;
        read_polygon_vertices(file, xs, ys);
        // A polyline needs a segment and a polygon an area; with fewer vertices
        // the stamp marks nothing, which a deferred stamp would never report.
        const bool polyline = (m_params.ignition.polygon_type == "polyline");
        const std::size_t n_min = polyline ? 2 : 3;
        if (xs.size() < n_min) {
            amrex::Abort("[FIRE] erf.fire.ignition.polygon_file '" + file + "' has "
                         + std::to_string(xs.size()) + " vertices; a "
                         + m_params.ignition.polygon_type + " needs at least "
                         + std::to_string(n_min));
        }
        if (polyline) {
            init_phi_from_polyline(*fire_phi, m_fg.geom, xs, ys,
                                   m_params.ignition.polyline_width);
        } else {
            init_phi_from_polygon(*fire_phi, m_fg.geom, xs, ys);
        }
    }
    fire_fill_boundary(*fire_phi, m_fg.geom);
    m_polygon_applied = true;

    if (interior) {
        // Interior state of a fire that reached the perimeter at t_ign after
        // spreading outward at R: |phi| is the distance inside the perimeter.
        const amrex::Real tau = (m_params.ignition.polygon_interior_tau > 0.0)
                              ? m_params.ignition.polygon_interior_tau
                              : m_fg.geom.CellSize(0) / R;
        amrex::Real fuel_before = fire_fuel_load->sum(0);
        for (amrex::MFIter mfi(*fire_phi); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& p0   = phi_before->const_array(mfi);
            auto const& p    = fire_phi->const_array(mfi);
            auto const& at   = fire_arrival_time->array(mfi);
            auto const& fuel = fire_fuel_load->array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (p0(i, j, k) >= 0.0_rt && p(i, j, k) < 0.0_rt) {
                    const amrex::Real d = -p(i, j, k);
                    // Arrival times before the simulation start are clamped to
                    // 0: the field's negative values mean "unburned" everywhere
                    // in the fire layer (the -1 sentinel), so a negative arrival
                    // would be overwritten at the first substep. The fuel keeps
                    // the full burnout, which is what the heat release needs.
                    at(i, j, k)   = amrex::max(t_ign - d / R, 0.0_rt);
                    fuel(i, j, k) = fuel(i, j, k) * std::exp(-d / (R * tau));
                }
            });
        }
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Polygon interior state: ros=" << R << " m/s tau=" << tau
                           << " s, fuel load sum " << fuel_before << " -> " << fire_fuel_load->sum(0)
                           << " kg/m2 (cell sum)\n";
        }
    }
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Polygon ignition applied from";
        for (const auto& file : m_params.ignition.polygon_files) { amrex::Print() << " '" << file << "'"; }
        amrex::Print() << " (" << m_params.ignition.polygon_type << ") at t=" << t_ign << " s\n";
    }
}

void FireLayer::load_replay()
{
    const auto& rp = m_params.replay;
    const amrex::Box dom = m_fg.geom.Domain();
    const int nx = dom.length(0), ny = dom.length(1);
    std::vector<float> h(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream f(rp.file, std::ios::binary);
        if (!f) { amrex::Abort("[FIRE] cannot open erf.fire.replay.file '" + rp.file + "'"); }
        int32_t hdr[2] = {0, 0};
        f.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
        if (hdr[0] != nx || hdr[1] != ny) {
            amrex::Abort("[FIRE] replay file '" + rp.file + "' is " + std::to_string(hdr[0]) + " x " + std::to_string(hdr[1])
                         + " but the fire grid is " + std::to_string(nx) + " x " + std::to_string(ny));
        }
        f.read(reinterpret_cast<char*>(h.data()), static_cast<std::streamsize>(h.size() * sizeof(float)));
        if (!f) { amrex::Abort("[FIRE] replay file '" + rp.file + "' is too short"); }
    }
    amrex::ParallelDescriptor::Bcast(h.data(), h.size(), amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::Gpu::DeviceVector<float> d(h.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, h.begin(), h.end(), d.begin());
    const float* dp = d.data();
    m_replay_tign = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    const amrex::IntVect lo = dom.smallEnd();
    for (amrex::MFIter mfi(*m_replay_tign); mfi.isValid(); ++mfi) {
        auto const& T = m_replay_tign->array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const float v = dp[static_cast<std::size_t>(j - lo[1]) * nx + (i - lo[0])];
            T(i, j, k) = (v == v) ? static_cast<amrex::Real>(v) : std::numeric_limits<amrex::Real>::quiet_NaN();
        });
    }
    amrex::Gpu::streamSynchronize();
    std::size_t nburn = 0; float tmin = 1e30f, tmax = -1e30f;
    for (float v : h) { if (v == v) { ++nburn; tmin = std::min(tmin, v); tmax = std::max(tmax, v); } }
    amrex::Print() << "[FIRE] Replay: " << nburn << " cells with an arrival time (" << tmin << " .. " << tmax
                   << " s) of " << h.size() << ", level set suspended until t=" << rp.end_time << " s\n";
    if (!rp.residual_file.empty()) {
        std::vector<amrex::Real> buf;
        if (amrex::ParallelDescriptor::IOProcessor()) {
            std::ifstream f(rp.residual_file);
            if (!f) { amrex::Abort("[FIRE] cannot open erf.fire.replay.residual_file '" + rp.residual_file + "'"); }
            std::string line;
            while (std::getline(f, line)) {
                if (line.empty() || line[0] == '#') { continue; }
                std::istringstream is(line); amrex::Real t, q;
                if (is >> t >> q) { buf.push_back(t); buf.push_back(q); }
            }
        }
        int n = static_cast<int>(buf.size());
        amrex::ParallelDescriptor::Bcast(&n, 1, amrex::ParallelDescriptor::IOProcessorNumber());
        buf.resize(n);
        amrex::ParallelDescriptor::Bcast(buf.data(), n, amrex::ParallelDescriptor::IOProcessorNumber());
        for (int m = 0; m + 1 < n; m += 2) { m_replay_t.push_back(buf[m]); m_replay_q.push_back(buf[m + 1]); }
        amrex::Print() << "[FIRE] Replay residual heat: " << m_replay_t.size() << " target points, tau "
                       << rp.residual_tau << " s\n";
    }
}

void FireLayer::apply_replay(amrex::Real t, amrex::Real t_start)
{
    const amrex::Real v    = m_params.replay.phi_speed;
    const amrex::Real dxf  = m_fg.geom.CellSize(0);
    const amrex::Real cap  = 20.0_rt * dxf;
    // First call of a fresh run: the cells that arrived before the start get the
    // fuel a replay from their arrival would have left (Kochanski et al. 2023 mask
    // the burned interior; this is the same for cells burned long before)
    if (!m_replay_fuel_done) {
        const bool sfire = (m_params.burnout_model == "sfire");
        std::vector<amrex::Real> h_tau(FUEL_SLOT_COUNT, 0.0_rt);
        for (int slot = 1; slot < FUEL_SLOT_COUNT; ++slot) { h_tau[slot] = burnout_tau_s(fuel_code_from_slot(slot)); }
        amrex::Gpu::DeviceVector<amrex::Real> d_tau(h_tau.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_tau.begin(), h_tau.end(), d_tau.begin());
        const amrex::Real* tp = d_tau.data();
        const amrex::Real tau_uni = burnout_tau_s(m_params.fuel_model_id);
        const bool per_cell = m_has_spatial_fuel && fire_fuel_model;
        if (!sfire) { amrex::Print() << "[FIRE] WARNING: replay pre-start depletion uses the sfire burnout table\n"; }
        const amrex::Real before = fire_fuel_load->sum(0);
        for (amrex::MFIter mfi(*fire_fuel_load); mfi.isValid(); ++mfi) {
            auto const& T    = m_replay_tign->const_array(mfi);
            auto const& fuel = fire_fuel_load->array(mfi);
            auto const  code = per_cell ? fire_fuel_model->const_array(mfi) : amrex::Array4<amrex::Real const>();
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const amrex::Real Ti = T(i, j, k);
                if (!(Ti == Ti) || Ti >= t_start) { return; }
                amrex::Real tau = tau_uni;
                if (per_cell) { int sl = fuel_slot(static_cast<int>(code(i, j, k) + 0.5_rt)); if (sl < 1) { sl = 1; } tau = tp[sl]; }
                fuel(i, j, k) *= std::exp(-(t_start - Ti) / amrex::max(tau, 1.0_rt));
            });
        }
        amrex::Gpu::streamSynchronize();
        m_replay_fuel_done = true;
        amrex::Print() << "[FIRE] Replay start t=" << t_start << " s: fuel of the cells burned before it depleted, load sum "
                       << before << " -> " << fire_fuel_load->sum(0) << "\n";
    }
    for (amrex::MFIter mfi(*fire_phi); mfi.isValid(); ++mfi) {
        auto const& T   = m_replay_tign->const_array(mfi);
        auto const& phi = fire_phi->array(mfi);
        auto const& at  = fire_arrival_time->array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const amrex::Real Ti = T(i, j, k);
            if (!(Ti == Ti)) { phi(i, j, k) = cap; return; }
            phi(i, j, k) = amrex::max(-cap, amrex::min(cap, (Ti - t) * v));
            if (Ti <= t && at(i, j, k) < 0.0_rt) { at(i, j, k) = amrex::max(Ti, 0.0_rt); }
        });
    }
    enforce_nonburnable_phi();
    fire_fill_boundary(*fire_phi, m_fg.geom);
}

void FireLayer::add_replay_residual_heat()
{
    const amrex::Real t = m_current_time;
    const auto& tt = m_replay_t; const auto& qq = m_replay_q;
    amrex::Real target = qq.front();
    if (t >= tt.back()) { target = qq.back(); }
    else if (t > tt.front()) {
        std::size_t m = std::upper_bound(tt.begin(), tt.end(), t) - tt.begin();
        const amrex::Real w = (t - tt[m - 1]) / amrex::max(tt[m] - tt[m - 1], 1.0e-30_rt);
        target = qq[m - 1] + w * (qq[m] - qq[m - 1]);
    }
    const amrex::Real area = m_fg.geom.CellSize(0) * m_fg.geom.CellSize(1);
    const amrex::Real fire_total = fire_heat_flux->sum(0) * area;
    const amrex::Real deficit = amrex::max(target - fire_total, 0.0_rt);
    const amrex::Real tau = m_params.replay.residual_tau;
    amrex::Real wsum = 0.0_rt;
    {
        amrex::ReduceOps<amrex::ReduceOpSum> op; amrex::ReduceData<amrex::Real> data(op);
        for (amrex::MFIter mfi(*fire_heat_flux); mfi.isValid(); ++mfi) {
            auto const& T = m_replay_tign->const_array(mfi);
            op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> amrex::GpuTuple<amrex::Real> {
                const amrex::Real Ti = T(i, j, k);
                return (Ti == Ti && Ti <= t) ? std::exp(-(t - Ti) / tau) : 0.0_rt;
            });
        }
        wsum = amrex::get<0>(data.value());
        amrex::ParallelDescriptor::ReduceRealSum(wsum);
    }
    if (deficit > 0.0_rt && wsum > 0.0_rt) {
        const amrex::Real scale = deficit / (wsum * area);
        for (amrex::MFIter mfi(*fire_heat_flux); mfi.isValid(); ++mfi) {
            auto const& T = m_replay_tign->const_array(mfi);
            auto const& q = fire_heat_flux->array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const amrex::Real Ti = T(i, j, k);
                if (Ti == Ti && Ti <= t) { q(i, j, k) += scale * std::exp(-(t - Ti) / tau); }
            });
        }
    }
    if (m_step % 120 == 1) {
        amrex::Print() << "[FIRE] Replay residual heat t=" << t << " s: target " << target / 1e9 << " GW, fire "
                       << fire_total / 1e9 << " GW, added " << deficit / 1e9 << " GW\n";
    }
}

void FireLayer::allocate_stick_mc()
{
    if (fire_stick_mc || !fire_fuel_mc) { return; }
    const int n_sh = m_params.stick.n_shells;
    fire_stick_mc = std::make_unique<MultiFab>(m_fg.ba, m_fg.dm, 3 * n_sh, 0);
    for (MFIter mfi(*fire_stick_mc); mfi.isValid(); ++mfi) {
        Array4<Real> st = fire_stick_mc->array(mfi);
        Array4<const Real> mc0 = fire_fuel_mc->const_array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (const IntVect& iv_f) {
            for (int c = 0; c < 3; ++c) {
                for (int n = 0; n < n_sh; ++n) { st(iv_f[0], iv_f[1], 0, c * n_sh + n) = mc0(iv_f[0], iv_f[1], 0, c); }
            }
        });
    }
}

amrex::Real FireLayer::burnout_tau_s(int fuel_code) const
{
    // WRF-SFIRE / CFBM burn times for the Anderson 13 (Jimenez y Munoz et al. 2026, Table 1)
    static const amrex::Real sfire_burn_time_s[14] = {0.0, 7.0, 7.0, 7.0, 180.0, 100.0, 100.0, 100.0,
                                                      900.0, 900.0, 900.0, 900.0, 900.0, 900.0};
    // A deck-defined model carries its own burn time: sb40_to_anderson() would
    // return the custom code unchanged and it would fall to model 1's 7 s.
    if (m_custom_fuel.has_code(fuel_code)) {
        const amrex::Real t_custom = m_custom_fuel.burnout_time_s(fuel_code);
        if (!(t_custom > 0.0)) {
            amrex::Abort("FLARE custom fuel: erf.fire.burnout_model = sfire needs "
                         "erf.fire.custom_fuel." + std::to_string(fuel_code)
                         + ".burnout_time_s > 0 for the fuel codes the map uses");
        }
        return t_custom / m_params.burnout_time_to_efold;
    }
    // Scott-Burgan codes take the burn time of their crosswalked Anderson model.
    const int a = sb40_to_anderson(fuel_code);
    const int c = (a >= 1 && a <= 13) ? a : 1;
    const amrex::Real burn_time = m_params.burnout_times_s.empty() ? sfire_burn_time_s[c]
                                                                   : m_params.burnout_times_s[c - 1];
    return burn_time / m_params.burnout_time_to_efold;
}

amrex::Real FireLayer::smoke_heat_per_kg() const
{
    amrex::Real h = m_params.smoke_heat_of_comb;
    if (m_params.smoke_heat_from_fuel) {
        const FuelModelParams fp = uniform_fuel_params();
        h = fp.heat_content * 2326.0_rt;    // BTU/lb to J/kg
    }
    return h * m_f_dry_prev;
}

void FireLayer::refresh_column_z0()
{
    const MultiFab* z0 = m_surface_layer->get_z0(m_lev);
    const int k_slab = m_z0_atm->boxArray()[0].smallEnd(2);
    for (int n = 0; n < z0->size(); ++n) {
        const Box& b = z0->boxArray()[n];
        if (b.length(2) != 1 || b.smallEnd(2) != k_slab) {
            amrex::Abort("[FIRE] erf.fire.wind_sample_z0_source = surface_layer needs the surface layer's"
                         " roughness on the k = 0 slabs (planar or terrain-fitted mesh); with EB terrain"
                         " it is 3D: use erf.fire.wind_sample_z0_source = scalar");
        }
    }
    // Every valid cell of the k = 0 slabs is a valid cell of z_0 (the same
    // boxes collapsed to the surface); zero first, so a gap fails the check
    m_z0_atm->setVal(0.0_rt);
    m_z0_atm->ParallelCopy(*z0, 0, 0, 1, 0, 0, m_geom_atm.periodicity());
    fire_fill_boundary(*m_z0_atm, m_geom_atm);
    fill_fire_from_atm_k0(*m_z0_fire, *m_z0_atm, m_fg);

    // The bound erf.fire.wind_sample_z0 meets: positive, and e z0 no higher
    // than the reference-wind height or the 6.096 m of the WAF (applied with
    // or without the WAF, as for the scalar), so every log in a denominator
    // is at least 1 and each factor at most 1 + ln(10 m / reference height).
    // One reduction for both bounds (valid cells only)
    Real z0_ext[2] = {-m_z0_atm->min(0, 0, true), m_z0_atm->max(0, 0, true)};
    ParallelDescriptor::ReduceRealMax(z0_ext, 2);
    const Real z0_min = -z0_ext[0];
    const Real z0_max =  z0_ext[1];
    const Real z_low  = amrex::min(m_params.sampled_wind_ht(), 6.096_rt);
    if (!(z0_min > 0.0_rt) || !(z0_max * std::exp(1.0_rt) <= z_low)) {
        amrex::Abort("[FIRE] erf.fire.wind_sample_z0_source = surface_layer: the surface layer's roughness"
                     " (erf.most.z0, erf.most.roughness_file_name) on the fire grid's level spans "
                     + std::to_string(z0_min) + " to " + std::to_string(z0_max) + " m; every value must be"
                     " positive and at most " + std::to_string(z_low / std::exp(1.0_rt)) + " m (the lower"
                     " of the reference-wind height and 6.096 m, divided by e)");
    }
}

void FireLayer::build_open_fraction(const amrex::Geometry& geom_atm,
                                    const amrex::BoxArray& ba2d,
                                    const amrex::DistributionMapping& dm)
{
    if (!fire_nonburnable || !fire_structure_height) { return; }
    // One ghost cell: the bilinear wind stencil reaches the neighbouring column.
    m_open_frac_atm = std::make_unique<amrex::MultiFab>(ba2d, dm, 1, 1);
    m_roof_h_atm    = std::make_unique<amrex::MultiFab>(ba2d, dm, 1, 1);
    m_open_frac_atm->setVal(1.0_rt);
    m_roof_h_atm->setVal(0.0_rt);

    // Only structure cells count toward the roof height, not fuel-code or
    // firebreak cells of the mask, which have no height.
    amrex::MultiFab smask(m_fg.ba, m_fg.dm, 1, 0);
    amrex::MultiFab sh(m_fg.ba, m_fg.dm, 1, 0);
    const amrex::Real hmin = m_params.structures.min_height;
    for (amrex::MFIter mfi(smask); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto const& m = smask.array(mfi);
        auto const& w = sh.array(mfi);
        auto const& h = fire_structure_height->const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const bool s = h(i, j, k) > hmin;
            m(i, j, k) = s ? 1.0_rt : 0.0_rt;
            w(i, j, k) = s ? h(i, j, k) : 0.0_rt;
        });
    }
    // Area averages onto the atmospheric columns: blocked fraction and
    // (height x indicator), whose ratio is the mean roof height.
    amrex::MultiFab blocked(ba2d, dm, 1, 0), hsum(ba2d, dm, 1, 0);
    coarsen_fire_flux_to_atm(blocked, smask, geom_atm, m_fg);
    coarsen_fire_flux_to_atm(hsum,    sh,    geom_atm, m_fg);
    for (amrex::MFIter mfi(*m_open_frac_atm); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto const& fo = m_open_frac_atm->array(mfi);
        auto const& hr = m_roof_h_atm->array(mfi);
        auto const& b  = blocked.const_array(mfi);
        auto const& hs = hsum.const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const amrex::Real f = amrex::max(0.0_rt, amrex::min(1.0_rt, b(i, j, k)));
            fo(i, j, k) = 1.0_rt - f;
            // f = 0 in every open column: divide by the floored value before the select
            hr(i, j, k) = (f > 1.0e-6_rt) ? hs(i, j, k) / amrex::max(f, 1.0e-6_rt) : 0.0_rt;
        });
    }
    // The bilinear wind stencil reads the column past the edge of the fire
    // region for the outermost fire cells. FillBoundary leaves that ghost
    // column at the setVal defaults (open, no roof) across a non-periodic face
    // and, on a fine level covering part of the domain, at the edge of the
    // region; copy the edge column into it instead (until Nov 2026 only the
    // faces of the domain were filled). Neither field is ever -1.
    fire_fill_region_ghosts(*m_open_frac_atm, geom_atm, -1.0_rt);
    fire_fill_region_ghosts(*m_roof_h_atm, geom_atm, -1.0_rt);
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Open-fraction heat placement: min open fraction "
                       << m_open_frac_atm->min(0) << ", max roof height "
                       << m_roof_h_atm->max(0) << " m\n";
    }
}

// ───────────────────────────────────────────────────────────────────────────
// Rate-of-spread model helpers
// ───────────────────────────────────────────────────────────────────────────

void FireLayer::fill_ros_for_model(const std::string& model,
                                   amrex::MultiFab& out,
                                   const BalbiFieldInputs& balbi_in)
{
    if (model == "balbi") {
        // Balbi normalises the wind by its own vertical velocity scale rather
        // than by a midflame reduction, so balbi.wind_source can bypass the
        // Wind Adjustment Factor and hand it the reference-height wind.
        const amrex::MultiFab& balbi_wind = (m_params.balbi.wind_source == 1)
                                          ? *fire_wind_ref : *fire_wind_eff;
        fill_balbi_ros(out, balbi_wind, *fire_slopes,
                       m_bc_default, m_params.balbi, balbi_in);
    } else if (model == "cheney_gould") {
        // the 1998 model's U10 is the reference-height wind unless told otherwise
        fill_cheney_gould_ros(out, (m_params.cheney_gould.wind_source == 1) ? *fire_wind_eff : *fire_wind_ref_10m, m_cgc);
    } else if (model == "grass_simple") {
        fill_cheney_gould_ros(out, *fire_wind_eff, m_cgc);
    } else if (model == "behave") {
        // Phase 15: BEHAVE multi-class Rothermel model
        FuelModelParams fp_behave = uniform_behave_fuel_params();
        fill_behave_ros(out, *fire_wind_eff, *fire_slopes,
                        fp_behave,
                        m_bs_default,
                        m_params.behave.dynamic_transfer_lo,
                        m_params.behave.dynamic_transfer_hi,
                        m_params.moisture_dynamic ? fire_fuel_mc.get() : nullptr,
                        m_params.moisture_dynamic,
                        m_params.use_wind_limit,
                        m_params.wind_limit_mode,
                        m_params.behave.net_load_mode,
                        // erf.fire.rothermel_per_fuel on a spatial map: the
                        // cell's own fuel (empty tables keep the uniform one)
                        m_d_bs_table.empty() ? nullptr : fire_fuel_model.get(),
                        m_d_bs_table.empty() ? nullptr : m_d_bs_table.data(),
                        m_d_behave_fp.empty() ? nullptr : m_d_behave_fp.data(),
                        static_cast<int>(m_d_bs_table.size()),
                        m_params.fuel_map.fuel_set_id());
    } else if (model == "macarthur") {
        fill_macarthur_ros(out, *fire_wind_eff, m_params.macarthur_ros_max);
    } else if (model == "fbp") {
        fill_fbp_ros(out, (m_params.fbp.wind_source == 1) ? *fire_wind_eff : *fire_wind_ref_10m, *fire_slopes, m_fbp);
    } else if (model == "prescribed") {
        fill_prescribed_ros(out);
    } else {
        // Default: Rothermel (1972). The per-fuel table is empty unless
        // rothermel_per_fuel is set on a spatial fuel map, in which case the
        // overload falls through to the uniform kernel.
        const bool per_fuel = !m_d_rc_table.empty() && fire_fuel_model;
        // the per-cell coefficient field already carries the cell's fuel where
        // rothermel_per_fuel asked for it; the code field only selects the
        // per-fuel table (the directional path makes the same choice)
        const RothermelCellInputs cell_mc = rothermel_cell_inputs();
        compute_ros_field(out, *fire_wind_eff, *fire_slopes, m_rc,
                          per_fuel ? fire_fuel_model.get() : nullptr,
                          per_fuel ? m_d_rc_table.data() : nullptr,
                          per_fuel ? static_cast<int>(m_d_rc_table.size()) : 0,
                          m_params.fuel_map.fuel_set_id(),
                          cell_mc.active() ? &cell_mc : nullptr);
    }
}

void FireLayer::update_moisture_means()
{
    if (!fire_fuel_mc) { return; }
    const amrex::Long nc = fire_fuel_mc->boxArray().numPts();
    if (nc <= 0) { return; }
    const Real defaults[5] = {m_params.moisture_1hr, m_params.moisture_10hr, m_params.moisture_100hr,
                              m_params.moisture_live, m_params.moisture_live};
    for (int c = 0; c < 5; ++c) {
        m_avg_mc[c] = (c < fire_fuel_mc->nComp()) ? fire_fuel_mc->sum(c) / Real(nc) : defaults[c];
    }
    // the dead classes as the Rothermel rebuild always clamped them
    for (int c = 0; c < 3; ++c) { m_avg_mc[c] = amrex::max(0.01_rt, amrex::min(m_avg_mc[c], 0.40_rt)); }
}

RothermelCellInputs FireLayer::rothermel_cell_inputs() const
{
    RothermelCellInputs in;
    if (!(m_params.moisture_dynamic && m_params.rothermel_cell_moisture && fire_rc_cell)) { return in; }
    in.rc_cell = fire_rc_cell.get();
    return in;
}

void FireLayer::rebuild_cell_rothermel_coefficients()
{
    if (!(m_params.moisture_dynamic && m_params.rothermel_cell_moisture && fire_fuel_mc)) { return; }
    if (!m_params.uses_model("rothermel")) { return; }
    if (!fire_rc_cell) {
        fire_rc_cell = std::make_unique<amrex::MultiFab>(fire_fuel_mc->boxArray(), fire_fuel_mc->DistributionMap(),
                                                         ROTHERMEL_RC_NCOMP, 0);
    }
    // the cell's own fuel on a map under rothermel_per_fuel (the uniform
    // fuel everywhere otherwise, as the one-coefficient-set path has it)
    const amrex::MultiFab* codes = (m_params.rothermel_per_fuel && m_has_spatial_fuel) ? fire_fuel_model.get() : nullptr;
    build_cell_rothermel_coefficients(*fire_rc_cell, *fire_fuel_mc, codes,
                                      fuel_params_table(), fuel_params_table_size(),
                                      m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                                      uniform_fuel_params(), m_params.use_wind_limit, m_params.wind_limit_mode,
                                      m_params.use_rothermel_a_formula, m_params.wrf_bmst_compat);
}

void FireLayer::fill_prescribed_ros(amrex::MultiFab& out) const
{
    const auto& pr = m_params.prescribed;
    const int n_pairs = static_cast<int>(pr.by_fuel.size() / 2);
    if (n_pairs > 0 && !fire_fuel_model) {
        amrex::Abort("erf.fire.prescribed.by_fuel needs a spatial fuel map (erf.fire.fuel_map.file)");
    }
    const bool by_code = (n_pairs > 0);

    amrex::Gpu::DeviceVector<amrex::Real> d_pairs(pr.by_fuel.size());
    if (by_code) {
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, pr.by_fuel.begin(), pr.by_fuel.end(), d_pairs.begin());
    }
    const amrex::Real* pairs = d_pairs.data();

    const auto prob_lo = m_fg.geom.ProbLoArray();
    const auto dx      = m_fg.geom.CellSizeArray();
    const amrex::Real R_default = pr.ros;
    const amrex::Real gx = pr.grad_x, gy = pr.grad_y, x0 = pr.x0, y0 = pr.y0, rmin = pr.min_ros;

    for (amrex::MFIter mfi(out); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto const& R = out.array(mfi);
        amrex::Array4<const amrex::Real> fuel;
        if (by_code) { fuel = fire_fuel_model->const_array(mfi); }
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const amrex::Real x = prob_lo[0] + (i + 0.5_rt) * dx[0];
            const amrex::Real y = prob_lo[1] + (j + 0.5_rt) * dx[1];
            amrex::Real base = R_default;
            if (by_code) {
                const int code = static_cast<int>(fuel(i, j, k) + 0.5_rt);   // codes are read to the nearest integer everywhere
                for (int n = 0; n < n_pairs; ++n) {
                    if (static_cast<int>(pairs[2 * n]) == code) { base = pairs[2 * n + 1]; break; }
                }
            }
            R(i, j, k) = prescribed_ros_at(base, gx, gy, x0, y0, rmin, x, y);
        });
    }
    amrex::Gpu::streamSynchronize();
}

void FireLayer::add_prescribed_heat_flux()
{
    const auto& ph = m_params.prescribed_heat;
    if (!ph.enabled() || !fire_heat_flux) { return; }

    const auto prob_lo = m_fg.geom.ProbLoArray();
    const auto dx      = m_fg.geom.CellSizeArray();
    const amrex::Real t = m_current_time;

    // Total prescribed power, logged once a minute of model time (and every step with fire_debug)
    const bool report = m_params.fire_debug || t >= m_ph_next_print;
    const amrex::Real before = report ? fire_heat_flux->sum(0) : 0.0_rt;

    if (ph.shape == "disc") {
        const amrex::Real flux = ph.flux, cx = ph.cx, cy = ph.cy, radius = ph.radius;
        const amrex::Real t0 = ph.start_time, t1 = ph.end_time;
        for (amrex::MFIter mfi(*fire_heat_flux); mfi.isValid(); ++mfi) {
            auto const& q = fire_heat_flux->array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const amrex::Real x = prob_lo[0] + (i + 0.5_rt) * dx[0];
                const amrex::Real y = prob_lo[1] + (j + 0.5_rt) * dx[1];
                q(i, j, k) += prescribed_heat_flux_at(flux, cx, cy, radius, t0, t1, x, y, t);
            });
        }
    } else if (ph.shape == "band") {
        const amrex::Real deg = 3.14159265358979323846_rt / 180.0_rt;
        const amrex::Real nx = std::sin(ph.direction * deg), ny = std::cos(ph.direction * deg);   // compass bearing
        const amrex::Real flux = ph.flux, x0 = ph.x0, y0 = ph.y0, L = ph.length, D = ph.depth, U = ph.speed;
        const amrex::Real tl = ph.tail_length, tr = ph.tail_ratio, ramp = ph.ramp_time;
        const amrex::Real t0 = ph.start_time, t1 = ph.end_time;
        for (amrex::MFIter mfi(*fire_heat_flux); mfi.isValid(); ++mfi) {
            auto const& q = fire_heat_flux->array(mfi);
            amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const amrex::Real x = prob_lo[0] + (i + 0.5_rt) * dx[0];
                const amrex::Real y = prob_lo[1] + (j + 0.5_rt) * dx[1];
                q(i, j, k) += prescribed_band_flux_at(flux, x0, y0, nx, ny, L, D, U, tl, tr, ramp, t0, t1, x, y, t);
            });
        }
    } else {   // file
        if (m_ph_times.empty()) {
            // Header: int32 nx, ny, nt, then float32 times[nt]
            std::vector<float> tv;
            int32_t hdr[3] = {0, 0, 0};
            if (amrex::ParallelDescriptor::IOProcessor()) {
                std::ifstream f(ph.file, std::ios::binary);
                if (!f) { amrex::Abort("[FIRE] cannot open erf.fire.prescribed_heat.file '" + ph.file + "'"); }
                f.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
                if (!f || hdr[2] < 1) { amrex::Abort("[FIRE] prescribed_heat.file '" + ph.file + "': bad header"); }
                tv.resize(hdr[2]);
                f.read(reinterpret_cast<char*>(tv.data()), static_cast<std::streamsize>(tv.size() * sizeof(float)));
                if (!f) { amrex::Abort("[FIRE] prescribed_heat.file '" + ph.file + "' is too short"); }
            }
            amrex::ParallelDescriptor::Bcast(hdr, 3, amrex::ParallelDescriptor::IOProcessorNumber());
            const amrex::Box dom = m_fg.geom.Domain();
            if (hdr[0] != dom.length(0) || hdr[1] != dom.length(1)) {
                amrex::Abort("[FIRE] prescribed_heat.file '" + ph.file + "' is " + std::to_string(hdr[0]) + " x "
                             + std::to_string(hdr[1]) + " but the fire grid is " + std::to_string(dom.length(0))
                             + " x " + std::to_string(dom.length(1)));
            }
            tv.resize(hdr[2]);
            amrex::ParallelDescriptor::Bcast(tv.data(), tv.size(), amrex::ParallelDescriptor::IOProcessorNumber());
            for (std::size_t n = 1; n < tv.size(); ++n) {
                if (!(tv[n] > tv[n - 1])) { amrex::Abort("[FIRE] prescribed_heat.file times must increase"); }
            }
            m_ph_times.assign(tv.begin(), tv.end());
            m_ph_lo = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
            m_ph_hi = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
            amrex::Print() << "[FIRE] Prescribed heat maps: " << tv.size() << " maps of " << hdr[0] << " x " << hdr[1]
                           << " from t=" << tv.front() << " to " << tv.back() << " s, scale " << ph.scale << "\n";
        }
        const int nt = static_cast<int>(m_ph_times.size());
        if (t >= m_ph_times.front() && t <= m_ph_times.back()) {
            int ilo = nt - 1;
            for (int n = 0; n + 1 < nt; ++n) { if (t < m_ph_times[n + 1]) { ilo = n; break; } }
            const int ihi = std::min(ilo + 1, nt - 1);
            if (ilo != m_ph_ilo) {
                if (ilo == m_ph_ihi) { std::swap(m_ph_lo, m_ph_hi); m_ph_ilo = m_ph_ihi; m_ph_ihi = -1; }
                else                 { read_prescribed_heat_map(ilo, *m_ph_lo); m_ph_ilo = ilo; }
            }
            if (ihi != m_ph_ihi) { read_prescribed_heat_map(ihi, *m_ph_hi); m_ph_ihi = ihi; }
            const amrex::Real w = (ihi > ilo) ? (t - m_ph_times[ilo]) / (m_ph_times[ihi] - m_ph_times[ilo]) : 0.0_rt;
            const amrex::Real a = ph.scale * (1.0_rt - w), b = ph.scale * w;
            for (amrex::MFIter mfi(*fire_heat_flux); mfi.isValid(); ++mfi) {
                auto const& q  = fire_heat_flux->array(mfi);
                auto const& ql = m_ph_lo->const_array(mfi);
                auto const& qh = m_ph_hi->const_array(mfi);
                amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    q(i, j, k) += a * ql(i, j, k) + b * qh(i, j, k);
                });
            }
        }
    }

    if (report) {
        const amrex::Real P = (fire_heat_flux->sum(0) - before) * dx[0] * dx[1];
        amrex::Print() << "[FIRE] Prescribed heat (" << ph.shape << ") at t=" << t << " s: " << P / 1.0e9 << " GW\n";
        m_ph_next_print = t + 60.0_rt;
    }
}

void FireLayer::read_prescribed_heat_map(int n, amrex::MultiFab& out) const
{
    const auto& ph = m_params.prescribed_heat;
    const amrex::Box dom = m_fg.geom.Domain();
    const int nx = dom.length(0), ny = dom.length(1), nt = static_cast<int>(m_ph_times.size());
    std::vector<float> h(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream f(ph.file, std::ios::binary);
        if (!f) { amrex::Abort("[FIRE] cannot open erf.fire.prescribed_heat.file '" + ph.file + "'"); }
        const std::streamoff off = static_cast<std::streamoff>(3 * sizeof(int32_t) + nt * sizeof(float))
                                 + static_cast<std::streamoff>(n) * static_cast<std::streamoff>(h.size() * sizeof(float));
        f.seekg(off);
        f.read(reinterpret_cast<char*>(h.data()), static_cast<std::streamsize>(h.size() * sizeof(float)));
        if (!f) { amrex::Abort("[FIRE] prescribed_heat.file '" + ph.file + "' is too short for map " + std::to_string(n)); }
    }
    amrex::ParallelDescriptor::Bcast(h.data(), h.size(), amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::Gpu::DeviceVector<float> d(h.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, h.begin(), h.end(), d.begin());
    const float* dp = d.data();
    const amrex::IntVect lo = dom.smallEnd();
    for (amrex::MFIter mfi(out); mfi.isValid(); ++mfi) {
        auto const& Q = out.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const float v = dp[static_cast<std::size_t>(j - lo[1]) * nx + (i - lo[0])];
            Q(i, j, k) = (v == v) ? static_cast<amrex::Real>(v) : 0.0_rt;
        });
    }
    amrex::Gpu::streamSynchronize();
}

void FireLayer::rebuild_behave_table(amrex::Real m1, amrex::Real m10, amrex::Real m100,
                                     amrex::Real m_lh, amrex::Real m_lw)
{
    // BEHAVE starts from the untransferred fuel parameters (behave_fuel_params):
    // the slot table m_h_fuel_params carries the deck's moisture_live curing
    // transfer for the single-class paths, which BEHAVE would apply twice.
    // Custom slots are the deck entries either way.
    const auto h_fp = build_fuel_params_slot_table(m_params.fuel_map.fuel_set_id(), -1.0_rt, m_custom_fuel);
    if (m_d_behave_fp.empty()) {
        m_d_behave_fp.resize(h_fp.size());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_fp.begin(), h_fp.end(), m_d_behave_fp.begin());
    }
    auto h_table = build_fuel_behave_table(h_fp.data(), m1, m10, m100, m_lh, m_lw,
                                           m_params.behave.dynamic_transfer_lo,
                                           m_params.behave.dynamic_transfer_hi,
                                           m_params.use_wind_limit, m_params.wind_limit_mode,
                                           m_params.behave.net_load_mode);
    m_d_bs_table.resize(h_table.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_table.begin(), h_table.end(), m_d_bs_table.begin());
    amrex::Gpu::streamSynchronize();   // h_fp and h_table go out of scope here
}

void FireLayer::rebuild_rothermel_table(amrex::Real m1, amrex::Real m10, amrex::Real m100)
{
    auto h_table = build_fuel_rothermel_table(m1, m10, m100, m_params.fuel_map.fuel_set_id(), m_params.moisture_live,
                                              m_params.use_wind_limit, fuel_params_table_host().data(),
                                              m_params.wind_limit_mode,
                                              m_params.use_rothermel_a_formula, m_params.wrf_bmst_compat);
    m_d_rc_table.resize(h_table.size());
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, h_table.begin(), h_table.end(),
                     m_d_rc_table.begin());
}

RothermelComputed FireLayer::rothermel_coefficients(const FuelModelParams& fp, amrex::Real m1,
                                                    amrex::Real m10, amrex::Real m100) const
{
    return compute_rothermel_params(fp, m1, m10, m100, m_params.use_wind_limit, m_params.wind_limit_mode,
                                    m_params.use_rothermel_a_formula, m_params.wrf_bmst_compat);
}

void FireLayer::init_ros_weight()
{
    const auto& hy = m_params.hybrid;
    const auto prob_lo = m_fg.geom.ProbLoArray();
    const auto dx      = m_fg.geom.CellSizeArray();

    fire_ros_weight->setVal(0.0_rt);

    if (hy.selector == "region") {
        const amrex::Real x_lo = hy.region_x_lo;
        const amrex::Real y_lo = hy.region_y_lo;
        const amrex::Real x_hi = hy.region_x_hi;
        const amrex::Real y_hi = hy.region_y_hi;
        const amrex::Real bw   = hy.blend_width;
        for (amrex::MFIter mfi(*fire_ros_weight); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& w = fire_ros_weight->array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const amrex::Real x = prob_lo[0] + (i + 0.5_rt) * dx[0];
                const amrex::Real y = prob_lo[1] + (j + 0.5_rt) * dx[1];
                if (bw > 0.0_rt) {
                    // Signed distance into the rectangle (positive inside),
                    // ramped linearly over blend_width centred on the edge.
                    const amrex::Real d = amrex::min(amrex::min(x - x_lo, x_hi - x),
                                                     amrex::min(y - y_lo, y_hi - y));
                    w(i, j, k) = amrex::max(0.0_rt, amrex::min(1.0_rt, 0.5_rt + d / amrex::max(bw, 1.0e-30_rt)));
                } else {
                    w(i, j, k) = (x >= x_lo && x < x_hi && y >= y_lo && y < y_hi) ? 1.0_rt : 0.0_rt;
                }
            });
        }
    } else if (hy.selector == "fuel") {
        if (!fire_fuel_model) {
            amrex::Abort("erf.fire.hybrid.selector = fuel needs a spatial fuel map "
                         "(erf.fire.fuel_map.file)");
        }
        const int n_codes = static_cast<int>(hy.secondary_fuel_codes.size());
        amrex::Gpu::DeviceVector<int> d_codes(n_codes);
        amrex::Gpu::copy(amrex::Gpu::hostToDevice,
                         hy.secondary_fuel_codes.begin(), hy.secondary_fuel_codes.end(),
                         d_codes.begin());
        const int* codes = d_codes.data();
        for (amrex::MFIter mfi(*fire_ros_weight); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& w    = fire_ros_weight->array(mfi);
            auto const& fuel = fire_fuel_model->const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const int code = static_cast<int>(fuel(i, j, k) + 0.5_rt);
                amrex::Real wt = 0.0_rt;
                for (int n = 0; n < n_codes; ++n) {
                    if (codes[n] == code) { wt = 1.0_rt; break; }
                }
                w(i, j, k) = wt;
            });
        }
        // The kernels above read d_codes asynchronously; let them finish
        // before the device vector is freed at scope exit.
        amrex::Gpu::streamSynchronize();
    } else if (hy.selector == "structure") {
        // Cells within structure_distance of a structure cell (height above
        // structure_min_height) take the secondary model; blend_width ramps
        // the weight linearly across that distance instead of stepping.
        const amrex::Real D    = hy.structure_distance;
        const amrex::Real bw   = hy.blend_width;
        const amrex::Real hmin = hy.structure_min_height;
        const amrex::Real search = D + 0.5_rt * bw;
        const int ri = static_cast<int>(std::ceil(search / dx[0]));
        const int rj = static_cast<int>(std::ceil(search / dx[1]));
        const int ng = amrex::max(ri, rj) + 1;

        amrex::MultiFab mask(m_fg.ba, m_fg.dm, 1, ng);
        mask.setVal(0.0_rt);
        for (amrex::MFIter mfi(mask); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& m = mask.array(mfi);
            auto const& h = fire_structure_height->const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                m(i, j, k) = (h(i, j, k) > hmin) ? 1.0_rt : 0.0_rt;
            });
        }
        fire_fill_boundary(mask, m_fg.geom);

        const amrex::Real dxf = dx[0];
        const amrex::Real dyf = dx[1];
        for (amrex::MFIter mfi(*fire_ros_weight); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& w = fire_ros_weight->array(mfi);
            auto const& m = mask.const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                amrex::Real dmin = 1.0e30_rt;
                for (int dj = -rj; dj <= rj; ++dj) {
                    for (int di = -ri; di <= ri; ++di) {
                        if (m(i + di, j + dj, k) > 0.5_rt) {
                            const amrex::Real d = std::sqrt(di * dxf * di * dxf + dj * dyf * dj * dyf);
                            dmin = amrex::min(dmin, d);
                        }
                    }
                }
                if (bw > 0.0_rt) {
                    w(i, j, k) = amrex::max(0.0_rt, amrex::min(1.0_rt, 0.5_rt + (D - dmin) / amrex::max(bw, 1.0e-30_rt)));
                } else {
                    w(i, j, k) = (dmin <= D) ? 1.0_rt : 0.0_rt;
                }
            });
        }
    } else if (hy.selector == "wind") {
        // Rebuilt from the effective wind at every fire step; the wind is not
        // known yet here, so the weight starts at zero.
    } else {
        amrex::Abort("FireLayer::init_ros_weight: unsupported hybrid selector " + hy.selector);
    }
}

void FireLayer::update_wind_weight()
{
    const amrex::Real lo = m_params.hybrid.wind_lo;
    const amrex::Real hi = m_params.hybrid.wind_hi;
    for (amrex::MFIter mfi(*fire_ros_weight); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto const& w    = fire_ros_weight->array(mfi);
        auto const& wind = fire_wind_eff->const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const amrex::Real u = wind(i, j, k, 0);
            const amrex::Real v = wind(i, j, k, 1);
            const amrex::Real U = std::sqrt(u * u + v * v);
            w(i, j, k) = amrex::max(0.0_rt, amrex::min(1.0_rt, (U - lo) / (hi - lo)));
        });
    }
}

void FireLayer::print_hybrid_weight_summary() const
{
    const amrex::Real w_sum = fire_ros_weight->sum(0);
    // Count cells that take mostly the secondary model (weight > 0.5).
    amrex::MultiFab flag(m_fg.ba, m_fg.dm, 1, 0);
    for (amrex::MFIter mfi(flag); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto const& f = flag.array(mfi);
        auto const& w = fire_ros_weight->const_array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            f(i, j, k) = (w(i, j, k) > 0.5_rt) ? 1.0_rt : 0.0_rt;
        });
    }
    const amrex::Long n_half = std::lround(flag.sum(0));
    amrex::Print() << "[FIRE DEBUG] Hybrid ROS: primary=" << m_params.hybrid.primary
                   << " secondary=" << m_params.hybrid.secondary
                   << " selector=" << m_params.hybrid.selector
                   << " weight_sum=" << w_sum
                   << " secondary_cells=" << n_half << "\n";
}

DirectionalRosState FireLayer::make_directional_state(const std::string& model) const
{
    DirectionalRosState st;
    if (model == "behave") {
        st.model = DIRECTIONAL_ROS_BEHAVE;
        st.bs    = m_bs_default;
        // erf.fire.rothermel_per_fuel on a spatial map: the per-cell states
        st.bs_tbl      = m_d_bs_table.empty() ? nullptr : m_d_bs_table.data();
        st.bs_tbl_size = static_cast<int>(m_d_bs_table.size());
    } else if (model == "macarthur") {
        st.model = DIRECTIONAL_ROS_MACARTHUR;
        st.macarthur_ros_max = m_params.macarthur_ros_max;
    } else if (model == "fbp") {
        st.model = DIRECTIONAL_ROS_FBP;
        st.fbp   = m_fbp;
    } else if (model == "cheney_gould" || model == "grass_simple") {
        st.model = DIRECTIONAL_ROS_CHENEY_GOULD;
        // the computed state (model, pasture, moisture, curing, phi_C), so
        // the dynamic 1-h moisture update (which rebuilds m_cgc) reaches the
        // directional path exactly as it reaches the isotropic fill
        st.cgc   = m_cgc;
    } else {
        st.model = DIRECTIONAL_ROS_ROTHERMEL;
        st.rc    = m_rc;
    }
    return st;
}

void FireLayer::report_probes()
{
    const int np = static_cast<int>(m_params.probes.size() / 2);
    if (np == 0 || !fire_arrival_time) { return; }

    const auto prob_lo = m_fg.geom.ProbLoArray();
    const auto dx      = m_fg.geom.CellSizeArray();
    const amrex::Box& domain = m_fg.geom.Domain();

    for (int n = 0; n < np; ++n) {
        if (m_probe_reported[n]) { continue; }
        const amrex::Real x = m_params.probes[2 * n];
        const amrex::Real y = m_params.probes[2 * n + 1];
        const int ip = static_cast<int>(std::floor((x - prob_lo[0]) / dx[0]));
        const int jp = static_cast<int>(std::floor((y - prob_lo[1]) / dx[1]));
        const amrex::IntVect cell(ip, jp, 0);
        if (!domain.contains(cell)) {
            amrex::Print() << "[FIRE PROBE] " << n << " x=" << x << " y=" << y
                           << " is outside the fire domain; ignored\n";
            m_probe_reported[n] = true;
            continue;
        }

        // Arrival time at the probe cell from whichever rank owns it; the
        // field is -1 until the cell burns, and the min over other ranks'
        // sentinel keeps that value.
        amrex::ReduceOps<amrex::ReduceOpMin> reduce_op;
        amrex::ReduceData<amrex::Real> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        for (amrex::MFIter mfi(*fire_arrival_time); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            if (!bx.contains(cell)) { continue; }
            auto const& at = fire_arrival_time->const_array(mfi);
            reduce_op.eval(bx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple {
                    return { (i == ip && j == jp) ? at(i, j, k) : amrex::Real(1.0e30) };
                });
        }
        amrex::Real val = amrex::get<0>(reduce_data.value(reduce_op));
        amrex::ParallelDescriptor::ReduceRealMin(val);

        if (val >= 0.0_rt && val < 1.0e29_rt) {
            amrex::Print() << "[FIRE PROBE] " << n << " x=" << x << " y=" << y
                           << " cell=(" << ip << "," << jp << ")"
                           << " arrival_time_s=" << val << "\n";
            m_probe_reported[n] = true;
        }
    }
}


// ───────────────────────────────────────────────────────────────────────────
// Structure exposure diagnostics
// ───────────────────────────────────────────────────────────────────────────

void FireLayer::build_structure_ids()
{
    const int ring = m_params.exposure.ring;
    fire_structure_id = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, ring);
    fire_structure_id->setVal(0.0_rt);
    m_n_structures = read_structure_ids_nearest_onto_fire_cells(
        *fire_structure_id, m_fg, m_params.structures.file, m_params.structures.min_height);
    if (m_n_structures < 0) {
        amrex::Abort("[FIRE] cannot read structure heightmap '" + m_params.structures.file
                     + "' for the exposure diagnostics");
    }
    fire_fill_boundary(*fire_structure_id, m_fg.geom);
    m_exposure_reported.assign(m_n_structures + 1, 0);

    fire_heat_load      = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_peak_intensity = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_ember_landings = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    fire_heat_load->setVal(0.0_rt);
    fire_peak_intensity->setVal(0.0_rt);
    fire_ember_landings->setVal(0.0_rt);

    amrex::Print() << "[FIRE] Exposure diagnostics: " << m_n_structures
                   << " structures in '" << m_params.structures.file
                   << "', wall band " << ring << " fire cell(s), rows every "
                   << m_params.exposure.interval << " steps to "
                   << m_params.exposure.file << "\n";
}

void FireLayer::report_exposure()
{
    if (!fire_structure_id || m_n_structures <= 0) { return; }
    const int  N    = m_n_structures;
    const int  ring = m_params.exposure.ring;
    const auto prob_lo = m_fg.geom.ProbLoArray();
    const auto dx      = m_fg.geom.CellSizeArray();

    // Per-structure partial sums on this rank, index 0 unused.
    std::vector<amrex::Real> foot(N + 1, 0.0), sx(N + 1, 0.0), sy(N + 1, 0.0),
        hmax(N + 1, 0.0), wall(N + 1, 0.0), wall_burned(N + 1, 0.0),
        tfirst(N + 1, 1.0e30), tlast(N + 1, -1.0), imax(N + 1, 0.0),
        hl_sum(N + 1, 0.0), hl_max(N + 1, 0.0), emb(N + 1, 0.0), rad_max(N + 1, 0.0);
    const amrex::MultiFab* rad = m_struct_ign ? m_struct_ign->rad_flux() : nullptr;

    for (amrex::MFIter mfi(*fire_structure_id); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        const ERFHostFabView id_v((*fire_structure_id)[mfi]);
        const ERFHostFabView mk_v((*fire_nonburnable)[mfi]);
        const ERFHostFabView at_v((*fire_arrival_time)[mfi]);
        const ERFHostFabView hl_v((*fire_heat_load)[mfi]);
        const ERFHostFabView pk_v((*fire_peak_intensity)[mfi]);
        const ERFHostFabView em_v((*fire_ember_landings)[mfi]);
        const ERFHostFabView hh_v((*fire_structure_height)[mfi]);
        auto id = id_v.array();  auto mk = mk_v.array();  auto at = at_v.array();
        auto hl = hl_v.array();  auto pk = pk_v.array();  auto em = em_v.array();
        auto hh = hh_v.array();
        std::unique_ptr<ERFHostFabView> rad_v;
        amrex::Array4<const amrex::Real> rf;
        if (rad) { rad_v = std::make_unique<ERFHostFabView>((*rad)[mfi]); rf = rad_v->array(); }
        amrex::LoopOnCpu(bx, [&](int i, int j, int /*k*/) {
            const int sid = static_cast<int>(id(i, j, 0) + 0.5_rt);
            if (sid > 0) {
                foot[sid] += 1.0;
                sx[sid]   += prob_lo[0] + (i + 0.5_rt) * dx[0];
                sy[sid]   += prob_lo[1] + (j + 0.5_rt) * dx[1];
                hmax[sid]  = std::max(hmax[sid], hh(i, j, 0));
                emb[sid]  += em(i, j, 0);
                return;
            }
            if (mk(i, j, 0) > 0.5_rt) { return; }   // street or firebreak: not a wall cell
            // Distinct structures within the ring of this burnable cell; a
            // cell between two footprints counts for both.
            int seen[8]; int ns = 0;
            for (int dj = -ring; dj <= ring; ++dj) {
                for (int di = -ring; di <= ring; ++di) {
                    const int nid = static_cast<int>(id(i + di, j + dj, 0) + 0.5_rt);
                    if (nid <= 0) { continue; }
                    bool dup = false;
                    for (int n = 0; n < ns; ++n) { if (seen[n] == nid) { dup = true; break; } }
                    if (!dup && ns < 8) { seen[ns++] = nid; }
                }
            }
            for (int n = 0; n < ns; ++n) {
                const int s = seen[n];
                wall[s] += 1.0;
                const amrex::Real t = at(i, j, 0);
                if (t >= 0.0_rt) {
                    wall_burned[s] += 1.0;
                    tfirst[s] = std::min(tfirst[s], t);
                    tlast[s]  = std::max(tlast[s], t);
                }
                imax[s]    = std::max(imax[s], pk(i, j, 0));
                hl_sum[s] += hl(i, j, 0);
                hl_max[s]  = std::max(hl_max[s], hl(i, j, 0));
                if (rad) { rad_max[s] = std::max(rad_max[s], rf(i, j, 0)); }
            }
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(foot.data(),        N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(sx.data(),          N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(sy.data(),          N + 1);
    amrex::ParallelDescriptor::ReduceRealMax(hmax.data(),        N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(wall.data(),        N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(wall_burned.data(), N + 1);
    amrex::ParallelDescriptor::ReduceRealMin(tfirst.data(),      N + 1);
    amrex::ParallelDescriptor::ReduceRealMax(tlast.data(),       N + 1);
    amrex::ParallelDescriptor::ReduceRealMax(imax.data(),        N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(hl_sum.data(),      N + 1);
    amrex::ParallelDescriptor::ReduceRealMax(hl_max.data(),      N + 1);
    amrex::ParallelDescriptor::ReduceRealSum(emb.data(),         N + 1);
    amrex::ParallelDescriptor::ReduceRealMax(rad_max.data(),     N + 1);

    if (!amrex::ParallelDescriptor::IOProcessor()) { return; }

    // Header only when the file does not exist yet (or is empty), so a
    // restarted run appends to the file the first leg wrote.
    bool need_header = true;
    {
        std::ifstream probe(m_params.exposure.file, std::ios::ate);
        if (probe.good() && probe.tellg() > 0) { need_header = false; }
    }
    std::ofstream csv(m_params.exposure.file, std::ios::app);
    if (need_header) {
        csv << "time_s,structure_id,x_m,y_m,height_m,footprint_cells,wall_cells,"
               "wall_burned_frac,t_first_s,t_last_s,residence_s,"
               "peak_intensity_kWm,heat_load_mean_MJm2,heat_load_max_MJm2,embers";
        // The structure ignition columns only when it is on, so the positional
        // readers of the plain exposure CSV keep working.
        if (m_struct_ign) {
            csv << ",state,t_ignition_s,cause,structure_flux_Wm2,incident_flux_max_Wm2";
        }
        csv << "\n";
    }
    int reached = 0;
    amrex::Real i_top = 0.0, hl_top = 0.0;
    for (int s = 1; s <= N; ++s) {
        const bool burned = wall_burned[s] > 0.0;
        const amrex::Real t0  = burned ? tfirst[s] : -1.0;
        const amrex::Real t1  = burned ? tlast[s]  : -1.0;
        const amrex::Real res = burned ? (t1 - t0) : 0.0;
        // floored counts before the selects (a structure with no footprint or
        // wall cell gives 0/0 in the unselected arm, which clang speculates)
        const amrex::Real foot_s = amrex::max(foot[s], amrex::Real(1.0));
        const amrex::Real wall_s = amrex::max(wall[s], amrex::Real(1.0));
        const amrex::Real xc  = (foot[s] > 0.0) ? sx[s] / foot_s : 0.0;
        const amrex::Real yc  = (foot[s] > 0.0) ? sy[s] / foot_s : 0.0;
        const amrex::Real wf  = (wall[s] > 0.0) ? wall_burned[s] / wall_s : 0.0;
        const amrex::Real hlm = (wall[s] > 0.0) ? hl_sum[s] / wall_s * 1.0e-6 : 0.0;
        csv << std::setprecision(10)
            << m_current_time << "," << s << "," << xc << "," << yc << "," << hmax[s] << ","
            << static_cast<long>(foot[s]) << "," << static_cast<long>(wall[s]) << ","
            << wf << "," << t0 << "," << t1 << "," << res << ","
            << imax[s] << "," << hlm << "," << hl_max[s] * 1.0e-6 << ","
            << static_cast<long>(emb[s]);
        if (m_struct_ign) {
            csv << "," << erf_structure_ignition::state_name(m_struct_ign->state_of(s))
                << "," << m_struct_ign->ignition_time(s)
                << "," << erf_structure_ignition::cause_name(m_struct_ign->cause_of(s))
                << "," << m_struct_ign->flux_of(s, m_current_time)
                << "," << rad_max[s];
        }
        csv << "\n";
        if (burned) {
            ++reached;
            i_top  = std::max(i_top,  imax[s]);
            hl_top = std::max(static_cast<amrex::Real>(hl_top), static_cast<amrex::Real>(hl_max[s] * 1.0e-6));
            if (!m_exposure_reported[s]) {
                amrex::Print() << "[FIRE EXPOSURE] structure " << s
                               << " x=" << xc << " y=" << yc
                               << " reached_at_s=" << t0 << "\n";
                m_exposure_reported[s] = 1;
            }
        }
    }
    amrex::Print() << "[FIRE EXPOSURE] t=" << m_current_time
                   << " reached=" << reached << "/" << N
                   << " peak_intensity_kWm=" << i_top
                   << " heat_load_max_MJm2=" << hl_top;
    if (m_struct_ign) {
        amrex::Print() << " burning=" << m_struct_ign->n_burning()
                       << " burned_out=" << m_struct_ign->n_burned_out();
    }
    amrex::Print() << "\n";
}

// ───────────────────────────────────────────────────────────────────────────
// Structures and the non-burnable mask
// ───────────────────────────────────────────────────────────────────────────

void FireLayer::load_structure_height(const std::string& file)
{
    fire_structure_height = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 0);
    if (!read_heightmap_nearest_onto_fire_cells(*fire_structure_height, m_fg, file)) {
        amrex::Abort("[FIRE] cannot read structure heightmap '" + file + "'");
    }
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Structure heightmap '" << file
                       << "' max height " << fire_structure_height->max(0) << " m\n";
    }
}

void FireLayer::build_nonburnable_mask()
{
    const bool from_structures = m_params.structures.enable && fire_structure_height;
    // The Scott-Burgan set makes 0 and 91-99 non-burnable without listing them.
    std::vector<int> nb_codes = m_params.fuel_map.nonburnable_codes;
    if (m_params.fuel_map.sb40_active()) {
        for (int c : {0, 91, 92, 93, 94, 95, 96, 97, 98, 99}) { nb_codes.push_back(c); }
    }
    const bool from_codes      = !nb_codes.empty() && fire_fuel_model;
    const bool from_breaks     = m_params.firebreak_use_mask && !m_params.firebreaks.empty();
    if (!from_structures && !from_codes && !from_breaks) { return; }

    // Three ghost cells, the reach of the HJ-WENO5-Z stencil: with
    // levelset.wall_extrapolate the wall stencil tests the mask at every cell
    // of the stencil, and with one ghost that read ran past the fab.
    fire_nonburnable = std::make_unique<amrex::MultiFab>(m_fg.ba, m_fg.dm, 1, 3);
    fire_nonburnable->setVal(0.0_rt);

    if (from_structures) {
        const amrex::Real hmin = m_params.structures.min_height;
        for (amrex::MFIter mfi(*fire_nonburnable); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& m = fire_nonburnable->array(mfi);
            auto const& h = fire_structure_height->const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (h(i, j, k) > hmin) { m(i, j, k) = 1.0_rt; }
            });
        }
    }
    if (from_codes) {
        const int n_codes = static_cast<int>(nb_codes.size());
        amrex::Gpu::DeviceVector<int> d_codes(n_codes);
        amrex::Gpu::copy(amrex::Gpu::hostToDevice,
                         nb_codes.begin(),
                         nb_codes.end(), d_codes.begin());
        const int* codes = d_codes.data();
        for (amrex::MFIter mfi(*fire_nonburnable); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.validbox();
            auto const& m    = fire_nonburnable->array(mfi);
            auto const& fuel = fire_fuel_model->const_array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const int code = static_cast<int>(fuel(i, j, k) + 0.5_rt);
                for (int n = 0; n < n_codes; ++n) {
                    if (codes[n] == code) { m(i, j, k) = 1.0_rt; break; }
                }
            });
        }
        amrex::Gpu::streamSynchronize();
    }
    if (from_breaks) {
        // The barrier cells from the firebreak shapes, the cell test that
        // apply_firebreaks() stamps the sentinel with. Until 2026-10 they were
        // read back as phi >= half the sentinel, which an unburned level set
        // (the domain diagonal from a front) also passes on a domain wider
        // than 500 km, and which a later ignition stamped over a barrier hid.
        mark_firebreak_cells(*fire_nonburnable, m_params.firebreaks, m_fg.geom, 1.0_rt);
    }
    fire_fill_boundary(*fire_nonburnable, m_fg.geom);
}

void FireLayer::apply_suppression()
{
    if (!m_suppression || !fire_phi || !fire_arrival_time || !fire_nonburnable) { return; }
    m_suppression->update(m_current_time, m_dt_atm, m_step, *fire_phi, *fire_arrival_time,
                          fire_flame_length.get(), m_ignition_schedule, m_has_schedule);
    // The mask both propagation paths read: the static sources OR the suppression cells.
    const bool has_static = (fire_nonburnable_static != nullptr);
    for (amrex::MFIter mfi(*fire_nonburnable, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        auto const& m  = fire_nonburnable->array(mfi);
        auto const& sm = m_suppression->mask()->const_array(mfi);
        amrex::Array4<const amrex::Real> st;
        if (has_static) { st = fire_nonburnable_static->const_array(mfi); }
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const bool on = (sm(i, j, k) > 0.5_rt) || (has_static && st(i, j, k) > 0.5_rt);
            m(i, j, k) = on ? 1.0_rt : 0.0_rt;
        });
    }
    fire_fill_boundary(*fire_nonburnable, m_fg.geom);
    enforce_nonburnable_phi();
    fire_fill_boundary(*fire_phi, m_fg.geom);
    if (m_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Suppression: mask_cells=" << std::lround(m_suppression->mask()->sum(0))
                       << " factor_active=" << (m_suppression->factor_active() ? 1 : 0) << "\n";
    }
}

void FireLayer::enforce_nonburnable_phi()
{
    if (!fire_nonburnable || !fire_phi) { return; }
    if (m_params.levelset_mask_mode == "wrf") { return; }   // WRF-Fire does not hold phi in non-burnable cells
    // Mask cells are only ever clamped at zero, never lifted to a fixed
    // positive level. With a zero rate of spread their level-set value does
    // not evolve during advection, and reinitialisation keeps its sign, so
    // the clamp is a guard against round-off. Holding them at a positive
    // distance instead would break the signed-distance property around the
    // footprint and let its edge act like a front: the masked runs burned
    // more than the unmasked ones when that was tried. On the FARSITE path
    // zero is simply the unburned indicator.
    fire_levelset::hold_phi_in_mask(*fire_phi, fire_nonburnable.get(), 0.0_rt);
}

void FireLayer::zero_ros_in_mask(amrex::MultiFab& ros) const
{
    fire_levelset::zero_ros_in_mask(ros, fire_nonburnable.get());
}
