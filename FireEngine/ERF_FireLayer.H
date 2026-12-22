#ifndef ERF_FIRE_LAYER_H
#define ERF_FIRE_LAYER_H

#include <AMReX_MultiFab.H>
#include <string>
#include <AMReX_Geometry.H>
#include <memory>
#include <vector>
#include <ERF_FireParams.H>
#include <ERF_FireGrid.H>
#include <ERF_FireEngine.H>
#include <ERF_FireWindAdjust.H>
#include <ERF_FireEnginePrerequisites.H>
#include <ERF_Rothermel.H>
#include <ERF_FarsiteEllipse.H>
#include <ERF_FireIgnition.H>
#include <ERF_FuelMoisture.H>
#include <ERF_MoistureExtinction.H>
#include <ERF_FireStatsOutput.H>
#include <ERF_FireHeatFlux.H>
#include <ERF_FireDiagnostics.H>
#include <ERF_FireAtmCoupling.H>
#include <ERF_AlbiniSpotting.H>
#include <ERF_ScottSpottingTable.H>
#include <ERF_CrownFire.H>
#include <ERF_FuelMap.H>
#include <ERF_CustomFuel.H>
#include <ERF_FireBreak.H>
#include <ERF_FuelBlending.H>
#include <ERF_IgnitionSchedule.H>
#include <ERF_PolygonIgnition.H>
#include <ERF_LevelSetEllipse.H>
#include <ERF_FuelModels.H>
#include <ERF_FrozenWind.H>
#include <ERF_FbpModel.H>
#include <ERF_FuelMoistureStick.H>
#include <ERF_FirePrecip.H>
#include <ERF_FireAcceleration.H>
// Phase 13A: Per-fuel wind height
#include <ERF_FuelWindHeight.H>
#include <ERF_StructureIgnition.H>
#include <ERF_FarsiteWindOutput.H>
// Phase 13B: ROS models
#include <ERF_BalbiModel.H>
#include <ERF_DirectionalRos.H>
#include <ERF_CheneyGouldModel.H>
#include <ERF_MacArthurModel.H>
// Phase 15: BEHAVE multi-class Rothermel
#include <ERF_BehaveModel.H>
// Level-set propagation headers
#include <ERF_NumericalSchemes.H>
#include <ERF_Reinitialize.H>
#include <ERF_LevelSetAdvection.H>
// Suppression actions (fire lines, drops, burnout) from a watched file
#include <ERF_FireSuppression.H>

// Forward declarations
class SurfaceLayer;
class ERF;

/**
 * @file ERF_FireLayer.H
 * @brief The native fire engine, FLARE (Fire-Line Advancement and Reaction Engine)
 *
 * The FireLayer class is ERF's own wildfire spread model, the fire engine
 * behind the shared coupling layer (FireCoupler, ERF_FireEngine.H) when
 * erf.fire.engine = flare (the default). It owns all fire-specific data
 * (level-set, wind, ROS, slopes, etc.) and orchestrates the computation
 * pipeline each timestep; the coupler owns what touches the atmosphere.
 *
 * Created with ERF's FireParams in ERF::initializeFire() (from the ERF
 * constructor) if erf.fire.enable = true, handed to the FireCoupler, and set
 * up by FireCoupler::initialize() in ERF::InitData_post().
 */

/**
 * @class FireLayer
 * @brief Manages fire simulation on a 2D level-set grid
 *
 * Maintains all fire-related MultiFabs on the refined fire grid and calls
 * the wind extraction, WAF, terrain, and Rothermel computations each timestep.
 *
 * Multifabs (all on FireGrid, size C*nx × C*ny × 1):
 *
 * | Name           | ncomp | Description                                  |
 * |----------------|-------|----------------------------------------------|
 * | fire_phi       | 1     | Level-set: <0 burned, >0 unburned, ≈0 front  |
 * | fire_wind_ref  | 2     | u,v at FireParams::sampled_wind_ht() above ground, interpolated from the atmospheric columns |
 * | fire_wind_ref_10m | 2  | fire_wind_ref brought to 10 m (neutral log profile): FBP, Cheney-Gould, Cruz |
 * | fire_wind_eff  | 2     | After WAF + terrain corrections              |
 * | fire_slopes    | 2     | dz/dx, dz/dy (static, computed at init)      |
 * | fire_surface_z | 1     | Ground elevation [m] of the atmospheric column |
 * | fire_col_ground| 4     | Ground [m] of the 4 bilinear wind-stencil columns |
 * | fire_curvature | 1     | Terrain curvature (static, at init)          |
 * | fire_ros       | 1     | Rate of spread [m/s]                         |
 * | fire_fuel_load | 1     | Fuel load [kg/m²]                            |
 * | fire_fuel_mc   | 5     | M_1hr, M_10hr, M_100hr, M_lh, M_lw [fraction] |
 * | fire_mext      | 1     | Moisture of extinction [fraction] (Phase 4)  |
 * | fire_heat_flux | 1     | Heat flux [W/m²]                             |
 * | fire_spread_vec| 2     | Scratch for FARSITE spread direction (Phase 3)|
 * | fire_crown_active  | 1 | Crown fire status: 1=active crown, 0=surface fire (Phase 9) |
 * | fire_crown_load    | 1 | Remaining crown fuel load [kg/m²] (Phase 9)                 |
 * | fire_crown_fraction_burned | 1 | Crown fraction burned [0-1] (Phase 9)            |
 * | fire_flame_tilt    | 1 | Flame tilt angle [deg from vertical] (Phase 9)             |
 * | fire_flame_temp    | 1 | Flame temperature [K] (Phase 9)                             |
 *
 * **fire_fuel_mc component layout (Phase 15, 5 components):**
 *   - comp 0: M_1hr      [fraction] — 1-hour dead fuel moisture (single-class path)
 *   - comp 1: M_10hr     [fraction] — 10-hour dead fuel moisture (single-class path)
 *   - comp 2: M_100hr    [fraction] — 100-hour dead fuel moisture (single-class path)
 *   - comp 3: M_lh       [fraction] — Live herbaceous moisture (BEHAVE multi-class path only)
 *   - comp 4: M_lw       [fraction] — Live woody moisture (BEHAVE multi-class path only)
 */
class FireLayer : public FireEngine
{
public:

    /**
     * @brief Constructor
     * @param[in] fire_params  Fire configuration (ERF's, read once at start-up)
     */
    explicit FireLayer(const FireParams& fire_params) : m_params(fire_params) {}

    /** @brief Destructor */
    ~FireLayer() override = default;

    /// erf.fire.engine = flare
    const char* name() const override { return "flare"; }

    /// The native engine's own start-up checks (verify_native_fire_prerequisites).
    void verify_prerequisites(const ERF& erf, int lev) override;

    /**
     * @brief The run's end for the reach estimate, and the check that the
     *        ignition marked a cell unless it is deferred or absent on purpose
     *        (a timed perimeter polygon, an ignition schedule, threshold
     *        ignition, or a prescribed heat flux without a front).
     */
    void start_run(amrex::Real stop_time, int max_step, int steps_per_coarse_step) override;

    /// The native engine's checkpoint (ERF_FireCheckpoint.cpp).
    void write_checkpoint(const std::string& checkpointname) const override;
    /// Restore it on a restart (ERF_FireCheckpoint.cpp); aborts when the checkpoint
    /// holds the fire on another level or region.
    void read_checkpoint(const std::string& restart_chkfile, int search_level, int step) override;
    /// The fire plotfile (WriteFirePlotfile, ERF_FirePlotfile.cpp).
    void write_plotfile(const std::string& plotfile_prefix, amrex::Real time, int step) const override;

    const amrex::MultiFab* level_set() const override { return fire_phi.get(); }
    const amrex::MultiFab* reference_wind() const override { return fire_wind_ref.get(); }
    amrex::Real reference_wind_height() const override { return m_params.sampled_wind_ht(); }
    const amrex::MultiFab* heat_release() const override { return fire_heat_flux.get(); }

    /**
     * @brief Set the native engine up on the fire grid the coupler built.
     *
     * Called from FireCoupler::initialize() in ERF::InitData_post(), after the
     * coupling's and the engine's start-up checks and once the SurfaceLayer is
     * ready. Performs:
     * 1. Allocate all MultiFabs on the fire grid
     * 2. Compute static fields: terrain slopes, curvature, column grounds
     * 3. Initialize fire level-set (ignition circle)
     * 4. Set initial fuel properties (moisture, fuel load)
     *
     * @param[in] erf                ERF instance — used only for public
     *                               AmrCore accessors (boxArray, DistributionMap,
     *                               Geom, finestLevel, refRatio).
     * @param[in] lev                AMR level the fire grid refines
     *                               (fire_anchor_level(): erf.fire.anchor_level,
     *                               the finest level by default).
     * @param[in] fg                 The fire grid (create_fire_grid).
     * @param[in] surface_layer_ptr  Pointer to the bottom SurfaceLayer owned by ERF.
     * @param[in] z_phys_nd_atm      Atmospheric nodal terrain-height MultiFab of
     *                               level lev (z_phys_nd[lev].get());
     *                               nullptr on flat terrain (TerrainType::None).
     */
    void initialize(const ERF&             erf,
                    int                    lev,
                    const FireGrid&        fg,
                    const SurfaceLayer*    surface_layer_ptr,
                    const amrex::MultiFab* z_phys_nd_atm) override;

    /**
     * @brief Advance fire simulation by one atmospheric timestep.
     *
     * Called from FireCoupler::advance() once per step of the level the fire
     * grid refines, after that level's dycore, with forcing.time the START of
     * the step (t_old). The pipeline, in order:
     * 1. wind at sampled_wind_ht() from the atmospheric columns, the WAF and the
     *    terrain corrections (fire_wind_ref -> fire_wind_eff)
     * 2. fuel moisture (time-lag or stick model, rain) when moisture_dynamic
     * 3. per-step coefficient refresh of the ROS models that depend on moisture
     * 4. ignitions due this step: timed perimeter polygon, suppression actions
     *    and their burnout ignitions, the ignition schedule, threshold ignition
     * 5. rate of spread for the selected model (hybrid wind weight first),
     *    non-burnable mask, fuel blending, the edge-reach estimate, acceleration,
     *    crown fire and the suppression rate factor
     * 6. front update: level-set subcycles (with reinitialisation) or FARSITE
     * 7. boundary guard, heat flux and burnout, structure heat sources,
     *    exposure accumulators, spotting, probes, structure ignition, the
     *    exposure and statistics CSV rows
     * The coupler then calls fill_fluxes() for the lagged coupling.
     *
     * @param[in] forcing  The atmospheric state (ERF_FireEngine.H): the wind,
     *                     the cell-centre heights, the air temperature and
     *                     relative humidity at k = 0 and, with
     *                     erf.fire.precip_source = atmosphere, the surface
     *                     precipitation accumulation of every column
     */
    void advance(const FireForcing& forcing) override;

    /**
     * @brief The sensible and latent fluxes of the step just taken.
     *
     * Called from FireCoupler after advance(), when heat or smoke reaches the
     * atmosphere. The sensible flux is fire_heat_flux, scaled by the dry-fuel
     * fraction under erf.fire.heat_flux_partition = cfbm; the latent flux
     * (erf.fire.inject_latent) is computed from the same unpartitioned release.
     */
    void fill_fluxes(FireFluxes& fluxes) override;

    /// erf.fire.precip_source = atmosphere: the rain per column comes from the forcing.
    bool wants_surface_precip() const override { return m_precip_accum_prev != nullptr; }

    /// Open fraction of every atmospheric column (erf.fire.heat_open_fraction), or nullptr.
    const amrex::MultiFab* heat_open_fraction_atm() const override { return m_open_frac_atm.get(); }
    /// Mean roof height of the blocked part of every atmospheric column, or nullptr.
    const amrex::MultiFab* roof_height_atm() const override { return m_roof_h_atm.get(); }

    /**
     * @brief Get heat flux for atmospheric coupling.
     * @return Pointer to fire_heat_flux MultiFab (always allocated).
     */
    const amrex::MultiFab* get_heat_flux() const
    {
        return fire_heat_flux.get();
    }

    /**
     * @brief Get rate-of-spread field for diagnostics.
     * @return Pointer to fire_ros MultiFab [m/s].
     */
    const amrex::MultiFab* get_ros() const
    {
        return fire_ros.get();
    }

    /**
     * @brief Get the hybrid ROS per-cell weight of the secondary model.
     * @return Pointer to fire_ros_weight [0,1], or nullptr unless ros_model = "hybrid".
     */
    const amrex::MultiFab* get_ros_weight() const
    {
        return fire_ros_weight.get();
    }

    /**
     * @brief Get the structure height sampled onto the fire grid.
     * @return Pointer to fire_structure_height [m], or nullptr unless the
     *         hybrid structure selector is active.
     */
    const amrex::MultiFab* get_structure_height() const
    {
        return fire_structure_height.get();
    }

    /**
     * @brief Get the non-burnable mask (1 in structure, listed fuel-code and
     *        masked firebreak cells, 0 elsewhere).
     * @return Pointer to fire_nonburnable, or nullptr when no mask source is on.
     */
    const amrex::MultiFab* get_nonburnable() const
    {
        return fire_nonburnable.get();
    }

    /**
     * @brief Get effective wind field for diagnostics.
     * @return Pointer to fire_wind_eff MultiFab [m/s].
     */
    const amrex::MultiFab* get_wind_eff() const
    {
        return fire_wind_eff.get();
    }

    /**
     * @brief Get level-set field for diagnostics.
     * @return Pointer to fire_phi MultiFab.
     */
    const amrex::MultiFab* get_levelset() const
    {
        return fire_phi.get();
    }

    /**
     * @brief Get mutable level-set field for checkpoint restart.
     * @return Mutable pointer to fire_phi MultiFab.
     */
    amrex::MultiFab* get_levelset_mut()
    {
        return fire_phi.get();
    }

    /**
     * @brief Get fire arrival time field for diagnostics.
     * @return Pointer to fire_arrival_time MultiFab.
     */
    const amrex::MultiFab* get_arrival_time() const
    {
        return fire_arrival_time.get();
    }

    /**
     * @brief Get mutable fire arrival time field for checkpoint restart.
     * @return Mutable pointer to fire_arrival_time MultiFab.
     */
    amrex::MultiFab* get_arrival_time_mut()
    {
        return fire_arrival_time.get();
    }

    /**
     * @brief Get mutable fuel load field for checkpoint restart.
     * @return Mutable pointer to fire_fuel_load MultiFab.
     */
    amrex::MultiFab* get_fuel_load_mut()
    {
        return fire_fuel_load.get();
    }

    /**
     * @brief Get mutable fuel moisture field for checkpoint restart.
     * @return Mutable pointer to fire_fuel_mc MultiFab (5 components).
     */
    amrex::MultiFab* get_fuel_mc_mut()
    {
        return fire_fuel_mc.get();
    }

    /**
     * @brief Get the FARSITE sub-cell displacement accumulator.
     * @return Pointer to fire_disp_accum MultiFab (4 components), or nullptr.
     */
    const amrex::MultiFab* get_disp_accum() const
    {
        return fire_disp_accum.get();
    }

    /**
     * @brief Get mutable displacement accumulator for checkpoint restart.
     * @return Mutable pointer to fire_disp_accum MultiFab.
     */
    amrex::MultiFab* get_disp_accum_mut()
    {
        return fire_disp_accum.get();
    }

    /**
     * @brief Get mutable crown activation state for checkpoint restart.
     * @return Mutable pointer to fire_crown_active MultiFab, or nullptr when
     *         crown fire is disabled.
     */
    amrex::MultiFab* get_crown_active_mut()
    {
        return fire_crown_active.get();
    }

    /**
     * @brief Get mutable remaining crown fuel load for checkpoint restart.
     * @return Mutable pointer to fire_crown_load MultiFab, or nullptr when
     *         crown fire is disabled.
     */
    amrex::MultiFab* get_crown_load_mut()
    {
        return fire_crown_load.get();
    }

    /**
     * @brief Get fire geometry for plotfile output.
     * @return Const reference to the fire grid geometry.
     */
    const amrex::Geometry& get_fire_geom() const
    {
        return m_fg.geom;
    }

    /**
     * @brief Get fire grid refinement factor.
     * @return Fire-to-atmospheric grid ratio.
     */
    int get_grid_ratio() const
    {
       return m_fg.C;
    }

    /**
     * @brief AMR level the fire grid refines (erf.fire.anchor_level, resolved at
     *        initialize). ERF advances the fire, injects its heat and smoke and
     *        checkpoints its state on this level only.
     */
    int level() const { return m_lev; }

    /**
     * @brief Get reference wind field for plotfile output.
     * @return Pointer to fire_wind_ref MultiFab [m/s].
     */
    const amrex::MultiFab* get_wind_ref() const
    {
        return fire_wind_ref.get();
    }

    /**
     * @brief Get wind extraction height for plotfile output.
     * @return Pointer to fire_wind_extract_z MultiFab [m].
     */
    const amrex::MultiFab* get_wind_extract_z() const
    {
        return fire_wind_extract_z.get();
    }

    /**
     * @brief Get terrain slopes for plotfile output.
     * @return Pointer to fire_slopes MultiFab [dz/dx, dz/dy].
     */
    const amrex::MultiFab* get_slopes() const
    {
        return fire_slopes.get();
    }

    /**
     * @brief Get fuel moisture content for plotfile output.
     * @return Pointer to fire_fuel_mc MultiFab [M_1hr, M_10hr, M_100hr, M_lh, M_lw] (5 components).
     */
    const amrex::MultiFab* get_fuel_mc() const
    {
        return fire_fuel_mc.get();
    }

    /**
     * @brief Get fuel load for plotfile output.
     * @return Pointer to fire_fuel_load MultiFab [kg/m²].
     */
    const amrex::MultiFab* get_fuel_load() const
    {
        return fire_fuel_load.get();
    }

    /**
     * @brief Get surface temperature for plotfile output.
     * @return Pointer to fire_surface_temp MultiFab [K].
     */
    const amrex::MultiFab* get_surface_temp() const
    {
        return fire_surface_temp.get();
    }

    /**
     * @brief Get surface relative humidity for plotfile output.
     * @return Pointer to fire_surface_rh MultiFab [0-1].
     */
    const amrex::MultiFab* get_surface_rh() const
    {
        return fire_surface_rh.get();
    }

    /**
     * @brief Rain rate per fire cell [mm/hr] that wets the dead classes this step
     *        (erf.fire.precip_source: the atmosphere's rain per column, or the
     *        uniform erf.fire.precip_rate_mm_hr), for the plotfile field
     *        fire_precip_mm_hr and the statistics CSV.
     * @return Pointer, or nullptr when the dead-fuel moisture is static or no rain
     *         source is configured.
     */
    const amrex::MultiFab* get_precip_rate() const
    {
        return fire_precip_rate.get();
    }

    /// Surface precipitation accumulation [kg/m2] of every column of the fire
    /// grid's level at the end of the previous fire step, the reference the
    /// next step's rate is measured from; null unless erf.fire.precip_source =
    /// atmosphere. Checkpointed as FirePrecipAccumPrev.
    const amrex::MultiFab* get_precip_accum_prev() const
    {
        return m_precip_accum_prev.get();
    }
    /// Mutable access to the snapshot, for checkpoint restart.
    amrex::MultiFab* get_precip_accum_prev_mut() { return m_precip_accum_prev.get(); }
    /// A restart from a checkpoint without the snapshot: the first restarted
    /// step reports no rain and takes the snapshot from its own accumulation.
    void invalidate_precip_accum_prev() { m_precip_prev_valid = false; }

    /**
     * @brief Get fireline intensity for diagnostics and plotfile output.
     * @return Pointer to fire_fireline_intensity MultiFab [kW/m].
     */
    const amrex::MultiFab* get_fireline_intensity() const
    {
        return fire_fireline_intensity.get();
    }

    /**
     * @brief Get flame length for diagnostics and plotfile output.
     * @return Pointer to fire_flame_length MultiFab [m].
     */
    const amrex::MultiFab* get_flame_length() const
    {
        return fire_flame_length.get();
    }


    /**
     * @brief Get flame temperature for diagnostics and plotfile output.
     * @return Pointer to fire_flame_temp MultiFab [K].
     */
    const amrex::MultiFab* get_flame_temp() const
    {
        return fire_flame_temp.get();
    }

    /**
     * @brief Get flame tilt angle for diagnostics and plotfile output.
     * @return Pointer to fire_flame_tilt MultiFab [deg from vertical], or nullptr when disabled.
     */
    const amrex::MultiFab* get_flame_tilt() const
    {
        return fire_flame_tilt.get();
    }

    /**
     * @brief Get crown fire activation field for diagnostics and plotfile output.
     * @return Pointer to fire_crown_active MultiFab, or nullptr when crown fire is disabled.
     */
    const amrex::MultiFab* get_crown_active() const
    {
        return fire_crown_active.get();
    }

    /**
     * @brief Get remaining crown fuel load for diagnostics and plotfile output.
     * @return Pointer to fire_crown_load MultiFab [kg/m²], or nullptr when crown fire is disabled.
     */
    const amrex::MultiFab* get_crown_load() const
    {
        return fire_crown_load.get();
    }

    /**
     * @brief Get crown fraction burned diagnostic for plotfile output.
     * @return Pointer to fire_crown_fraction_burned MultiFab [0-1].
     */
    const amrex::MultiFab* get_crown_fraction_burned() const
    {
        return fire_crown_fraction_burned.get();
    }

    /**
     * @brief Get Albini spotting diagnostics for plotfile output.
     * @return Pointer to fire_albini_data MultiFab (nullptr when spotting disabled).
     */
    const amrex::MultiFab* get_albini_data() const
    {
        return fire_albini_data.get();
    }

    /**
     * @brief Get fire grid reference for plotfile output.
     * @return Const reference to the FireGrid.
     */
    const FireGrid& get_fire_grid() const
    {
        return m_fg;
    }

    amrex::MultiFab* get_heat_flux_mut()  { return fire_heat_flux.get(); }
    /// The previous step's flame length is read by the suppression hold test
    /// before advance() recomputes it, so it is checkpointed with the heat flux.
    amrex::MultiFab* get_flame_length_mut() { return fire_flame_length.get(); }
    amrex::Real get_f_dry_prev() const { return m_f_dry_prev; }
    void set_f_dry_prev(amrex::Real f) { m_f_dry_prev = f; }
    /// The boundary guard (erf.fire.boundary_guard_*): when the fire first
    /// entered the band along a non-periodic edge, -1 until then; checkpointed
    /// so a restart neither repeats the warning nor forgets it fired.
    amrex::Real get_edge_contact_time() const { return m_edge_contact_time; }
    void set_edge_contact_time(amrex::Real t) { m_edge_contact_time = t; }
    /// Lower end of the next step's ignition window (start of the last step
    /// taken); checkpointed so a restart keeps the (prev, current] window.
    bool        have_prev_window() const { return m_have_prev_window; }
    amrex::Real get_prev_window_end() const { return m_prev_window_end; }
    void set_prev_window_end(amrex::Real t) { m_prev_window_end = t; m_have_prev_window = true; }
    /// Whether the reach estimate (erf.fire.edge_reach_check) was printed.
    bool get_edge_reach_checked() const { return m_edge_reach_checked; }
    void set_edge_reach_checked(bool b) { m_edge_reach_checked = b; }
    /// The end of the run as the reach estimate needs it: ERF's stop_time
    /// (numeric_limits max when unset) and max_step (negative when unset), which
    /// counts level-0 steps; the fire takes steps_per_coarse_step steps on its own
    /// level for each of them.
    void set_run_end(amrex::Real stop_time, int max_step, int steps_per_coarse_step)
    {
        m_run_stop_time = stop_time;
        m_run_max_step  = (max_step < 0) ? amrex::Long(-1)
                                         : amrex::Long(max_step) * amrex::Long(steps_per_coarse_step);
    }

    /// Shell moistures of the stick model (3 classes x n_shells), null unless erf.fire.moisture_model = stick.
    const amrex::MultiFab* get_stick_mc() const { return fire_stick_mc.get(); }
    /// Mutable access to the stick state, for checkpoint restart.
    amrex::MultiFab* get_stick_mc_mut() { return fire_stick_mc.get(); }
    /// Allocate the stick shells, every shell at its class's current moisture (no-op if allocated).
    void allocate_stick_mc();

    /**
     * @brief Stamp every perimeter polygon (or polyline) file of
     *        erf.fire.ignition.polygon_file into the level set, each with the
     *        min(phi, new) rule, so several files are several merging fires.
     *
     * Called at initialisation when erf.fire.ignition.polygon_time is 0, or
     * from advance() on the step whose window contains that time. With
     * erf.fire.ignition.polygon_interior_ros > 0 the cells the files
     * newly ignite (the union of their perimeters, unburned before the
     * call) get the interior state of a fire that spread outward at
     * that rate: arrival time t_ign - d / R and fuel reduced by
     * exp(-d / (R tau)) with d the depth inside the union and tau
     * erf.fire.ignition.polygon_interior_tau (dx_fire / R when 0).
     * @param t_ign Time [s] the perimeter is valid at.
     */
    void apply_polygon_ignition(amrex::Real t_ign);
    // Fire-history replay (erf.fire.replay.*), see ERF_FireParams.H
    void load_replay();
    void apply_replay(amrex::Real t, amrex::Real t_start);
    void add_replay_residual_heat();
    bool replay_active() const { return m_replay_tign && m_current_time < m_params.replay.end_time; }

    /**
     * @brief Burnout e-folding time of a fuel model for erf.fire.burnout_model = sfire.
     *
     * WRF-SFIRE's burn time per Anderson model (7, 7, 7, 180, 100, 100, 100,
     * 900, 900, 900, 900, 900, 900 s; Jimenez y Munoz et al. 2026, Table 1),
     * or erf.fire.burnout_times_s, divided by erf.fire.burnout_time_to_efold.
     * @param fuel_code Anderson fuel model 1-13 (others fall back to 1).
     */
    amrex::Real burnout_tau_s(int fuel_code) const;

    /// Device fuel properties by slot, or nullptr before initialize() builds them.
    const FuelModelParams* fuel_params_table () const
    {
        return m_d_fuel_params.empty() ? nullptr : m_d_fuel_params.data();
    }

    /// Entries in fuel_params_table().
    int fuel_params_table_size () const { return static_cast<int>(m_d_fuel_params.size()); }

    /// The same fuel properties on the host, for the coefficient table builders.
    const std::vector<FuelModelParams>& fuel_params_table_host () const { return m_h_fuel_params; }

    /// Parameters of the uniform fuel model, erf.fire.fuel_model_id, under the deck's fuel set.
    FuelModelParams uniform_fuel_params() const
    {
        return fuel_params_with_custom(m_params.fuel_model_id, m_params.fuel_map.fuel_set_id(),
                                       m_params.moisture_live, m_custom_fuel);
    }

    /// The uniform fuel model's parameters for BEHAVE: the table without its curing transfer (behave_fuel_params).
    FuelModelParams uniform_behave_fuel_params() const
    {
        // A deck-defined model has no live herbaceous class to transfer, so the
        // BEHAVE parameters are the entry itself.
        if (m_custom_fuel.has_code(m_params.fuel_model_id)) {
            return m_custom_fuel.params(m_params.fuel_model_id);
        }
        return behave_fuel_params(m_params.fuel_model_id, m_params.fuel_map.fuel_set_id());
    }

    /**
     * @brief Heat per kilogram of fuel that converts the lagged atmospheric
     *        sensible flux back into fuel burnt, for the smoke emission.
     *
     * The fuel model's heat content when erf.fire.smoke_heat_from_fuel is
     * true, otherwise erf.fire.smoke_heat_of_comb, multiplied by the
     * partition factor the buffer was last filled with (1 under the legacy
     * partition, 1 / (1 + M_f) under the CFBM one), so the fuel burnt is
     * recovered from the unpartitioned heat release and the smoke does not
     * change with erf.fire.heat_flux_partition.
     * @return Heat per kilogram of fuel [J/kg] to divide the lagged flux by.
     */
    amrex::Real smoke_heat_per_kg() const override;


    /// Heat-release diagnostic h (w0 - w) R [kW/m], the pre-2026-10 form of the
    /// fireline intensity (ERF_FireDiagnostics.H); always allocated.
    const amrex::MultiFab* get_heat_release() const { return fire_heat_release.get(); }
    /// Initial fuel load per cell [kg/m2]: the uniform load, or each cell's own
    /// model's with erf.fire.fuel_map.load_from_map.
    const amrex::MultiFab* get_fuel_load_initial() const { return fire_fuel_load_initial.get(); }

    /// Already-reported flags of the arrival-time probes and of the structure
    /// exposure (first-arrival lines), carried by the checkpoint so a restart
    /// does not print them again.
    const std::vector<bool>& probe_reported() const { return m_probe_reported; }
    void set_probe_reported(const std::vector<bool>& v)
    {
        if (v.size() != m_probe_reported.size()) {
            amrex::Print() << "[FIRE] Checkpoint lists " << v.size() << " probe flags, this run has "
                           << m_probe_reported.size() << " probes: matched by position\n";
        }
        for (std::size_t n = 0; n < v.size() && n < m_probe_reported.size(); ++n) { m_probe_reported[n] = v[n]; }
    }
    const std::vector<char>& exposure_reported() const { return m_exposure_reported; }
    void set_exposure_reported(const std::vector<char>& v)
    {
        for (std::size_t n = 0; n < v.size() && n < m_exposure_reported.size(); ++n) { m_exposure_reported[n] = v[n]; }
    }

    /// Set the fire step counter, for a restart: the spotting seed and the
    /// interval-based outputs derive from it.
    void set_step(int step) { m_step = step; }
    int  get_step() const { return m_step; }
    /// The level-set subcycle count that schedules the reinitialisation; carried
    /// by the checkpoint so a restart keeps the schedule of the uninterrupted run.
    int  get_levelset_subcycle_count() const { return m_levelset_subcycle_count; }
    void set_levelset_subcycle_count(int n) { m_levelset_subcycle_count = n; }
    /// Fields that carry across steps and are checkpointed alongside the ones
    /// above: the spotting diagnostics (recomputed only every spotting interval),
    /// the temporal acceleration state and the crown ROS carried between steps.
    /// The crown fraction burned is a per-step diagnostic (zeroed and recomputed
    /// every step); it is checkpointed only so the restart plotfile shows it.
    const amrex::MultiFab* get_accel_state() const      { return fire_accel_state.get(); }
    const amrex::MultiFab* get_crown_ros_active() const { return fire_crown_ros_active.get(); }
    amrex::MultiFab* get_albini_data_mut()           { return fire_albini_data.get(); }
    amrex::MultiFab* get_accel_state_mut()           { return fire_accel_state.get(); }
    amrex::MultiFab* get_crown_ros_active_mut()      { return fire_crown_ros_active.get(); }
    amrex::MultiFab* get_crown_fraction_burned_mut() { return fire_crown_fraction_burned.get(); }

    /// Structure id on the fire grid (0 = none); null unless exposure.enable.
    const amrex::MultiFab* get_structure_id() const { return fire_structure_id.get(); }
    /// Accumulated heat load [J/m2]; null unless exposure.enable.
    const amrex::MultiFab* get_heat_load() const { return fire_heat_load.get(); }
    amrex::MultiFab* get_heat_load_mut() { return fire_heat_load.get(); }
    /// Running maximum of the fireline intensity [kW/m]; null unless exposure.enable.
    const amrex::MultiFab* get_peak_intensity() const { return fire_peak_intensity.get(); }
    amrex::MultiFab* get_peak_intensity_mut() { return fire_peak_intensity.get(); }
    /// Embers that landed on each cell of a footprint; null unless exposure.enable.
    const amrex::MultiFab* get_ember_landings() const { return fire_ember_landings.get(); }
    amrex::MultiFab* get_ember_landings_mut() { return fire_ember_landings.get(); }

    /// Structure ignition state field (state, ignition time, time above the
    /// intensity threshold, cause; see erf_structure_ignition::Comp); null
    /// unless erf.fire.structures.ignition.enable.
    const amrex::MultiFab* get_structure_state() const
    {
        return m_struct_ign ? m_struct_ign->state_field() : nullptr;
    }
    amrex::MultiFab* get_structure_state_mut()
    {
        return m_struct_ign ? m_struct_ign->state_field_mut() : nullptr;
    }
    /// Incident radiant flux from burning structures [W/m2]; null unless ignition is on.
    const amrex::MultiFab* get_structure_rad_flux() const
    {
        return m_struct_ign ? m_struct_ign->rad_flux() : nullptr;
    }
    /// The structure ignition module itself, for the diagnostics; null unless on.
    const StructureIgnition* get_structure_ignition() const { return m_struct_ign.get(); }
    /// Rebuild the per-structure ignition state from the restored field (checkpoint restart).
    void restore_structure_ignition_state()
    {
        if (m_struct_ign && fire_structure_id) { m_struct_ign->restore_from_field(*fire_structure_id); }
    }
    /// The suppression actions (erf.fire.suppression.enable); null when off.
    /// The checkpoint delegates to it and the plotfile reads its fields.
    const FireSuppression* get_suppression() const { return m_suppression.get(); }
    FireSuppression*       get_suppression_mut()   { return m_suppression.get(); }

    /**
     * @brief Get fire latent heat flux on fire grid.
     * @return Pointer to fire_latent_flux MultiFab [W/m²].
     */
    const amrex::MultiFab* get_latent_flux() const
    {
        return fire_latent_flux.get();
    }

    /**
     * @brief Get the fire parameters for access to coupling type and other settings.
     * @return Const reference to the FireParams.
     */
    const FireParams& get_params() const { return m_params; }

    /**
     * @brief Get the per-cell fuel model MultiFab (Phase 10).
     * @return Const pointer to fire_fuel_model MultiFab (nullptr if uniform fuel).
     */
    const amrex::MultiFab* get_fuel_model() const { return fire_fuel_model.get(); }

    /**
     * @brief Check if spatial fuel map is active (Phase 10).
     * @return true if per-cell fuel model is loaded and active.
     */
    bool has_spatial_fuel() const { return m_has_spatial_fuel; }

private:

    // Fire grid and geometry
    FireGrid                                 m_fg;

    // Fire state MultiFabs (all on m_fg grid, C*nx × C*ny × 1)
    std::unique_ptr<amrex::MultiFab>         fire_phi;          // Level-set
    std::unique_ptr<amrex::MultiFab>         fire_wind_ref;     // Wind at z_ref
    std::unique_ptr<amrex::MultiFab>         fire_wind_ref_10m; // fire_wind_ref brought to 10 m (neutral log profile): the open wind of FBP, Cheney-Gould 1998 and Cruz 2005
    std::unique_ptr<amrex::MultiFab>         fire_wind_eff;     // Effective wind
    std::unique_ptr<amrex::MultiFab>         fire_wind_extract_z; // Wind extraction height [m] (z_surf + z_ref)
    std::unique_ptr<amrex::MultiFab>         fire_slopes;       // Terrain slopes
    std::unique_ptr<amrex::MultiFab>         fire_surface_z;    // Ground elevation of the atm column
    std::unique_ptr<amrex::MultiFab>         fire_col_ground;   // Ground of the 4 wind-stencil columns
    std::unique_ptr<amrex::MultiFab>         fire_curvature;    // Terrain curvature
    std::unique_ptr<amrex::MultiFab>         fire_ros;          // Rate of spread
    std::unique_ptr<amrex::MultiFab>         fire_fuel_load;    // Fuel load
    std::unique_ptr<amrex::MultiFab>         fire_fuel_mc;      // Fuel moisture (5 comp: 1-h, 10-h, 100-h, live herb, live woody)
    std::unique_ptr<amrex::MultiFab>         fire_stick_mc;     // stick model shells: 3 classes x n_shells [fraction]
    std::unique_ptr<amrex::MultiFab>         fire_mext;         // Moisture of extinction (Phase 4)
    std::unique_ptr<amrex::MultiFab>         fire_heat_flux;    // Heat flux [W/m2] on the fire grid
    std::unique_ptr<amrex::MultiFab>         fire_spread_vec;   // FARSITE scratch
    std::unique_ptr<amrex::MultiFab>         fire_arrival_time; // Fire arrival time [s]
    std::unique_ptr<amrex::MultiFab>         fire_disp_accum;   // Persistent FARSITE accumulator (4 comp): displacement (legacy, 0-1), or head-rate distance, front flag, distance clock and clock at burn (front_cell)
    std::unique_ptr<amrex::MultiFab>         fire_surface_temp; // Surface temperature [K] (Phase 2)
    std::unique_ptr<amrex::MultiFab>         fire_surface_rh;   // Surface relative humidity [0-1] (Phase 2)
    std::unique_ptr<amrex::MultiFab>         fire_precip_rate;  // Rain rate wetting the dead classes [mm/hr]; null without a rain source
    // erf.fire.precip_source = atmosphere: the surface precipitation accumulation
    // [kg/m2] of every column of the fire grid's level (one slab per box of that
    // level) at the end of the previous fire step; the step's rain is the change
    // from it. Fresh start: zero, where every scheme starts its accumulators.
    std::unique_ptr<amrex::MultiFab>         m_precip_accum_prev;
    bool                                     m_precip_prev_valid = true;
    std::unique_ptr<amrex::MultiFab>         fire_fireline_intensity; // Byram fireline intensity h w0 R [kW/m]
    std::unique_ptr<amrex::MultiFab>         fire_heat_release;       // h (w0 - w) R [kW/m], the intensity's pre-2026-10 form
    std::unique_ptr<amrex::MultiFab>         fire_fuel_load_initial;  // Initial fuel load per cell [kg/m2]
    std::unique_ptr<amrex::MultiFab>         fire_flame_length;       // Byram (1959) flame length [m]
    std::unique_ptr<amrex::MultiFab>         fire_flame_tilt;         // Flame tilt angle [deg from vertical] (Phase 9)
    std::unique_ptr<amrex::MultiFab>         fire_flame_temp;         // Flame temperature [K] (Phase 9)

    // Crown fire state: four single-component MultiFabs on the fire grid
    std::unique_ptr<amrex::MultiFab>         fire_crown_active;       // Crown fire status: 1=active, 0=surface (Phase 9)
    std::unique_ptr<amrex::MultiFab>         fire_crown_load;         // Remaining crown fuel load [kg/m²] (Phase 9)
    std::unique_ptr<amrex::MultiFab>         fire_crown_ros_active;   // Active crown ROS [m/s], carried from
                                                                      // apply_crown_fire_ros() to the heat-flux pass
    std::unique_ptr<amrex::MultiFab>         fire_crown_fraction_burned; // Crown fraction burned [0-1] (Phase 9)
    // Crown rate carried into the band the front can reach, as the factor
    // R / R_surface the per-stage level-set paths apply (extend_crown_ros_to_front),
    // and the surface-only scratch fields of apply_crown_fire_ros(), allocated once.
    std::unique_ptr<amrex::MultiFab>         fire_crown_factor;
    std::unique_ptr<amrex::MultiFab>         m_crown_surface_ros;
    /// The surface rate before a size-based or legacy-clock acceleration, the
    /// denominator of the crown factor the per-stage paths multiply in
    std::unique_ptr<amrex::MultiFab>         m_crown_surface_ros_pre_accel;
    std::unique_ptr<amrex::MultiFab>         m_crown_surface_intensity;
    std::unique_ptr<amrex::MultiFab>         m_crown_surface_flame_length;

    // Level set at the start of each subcycle, for the arrival-time stamp
    // interpolated in time (fire_levelset::stamp_arrival_time) and the
    // reference of the reinitialisation's clamp (reinit_clamp = "step_start").
    std::unique_ptr<amrex::MultiFab>         m_phi_prev;
    // Stage fields of the level-set advection and reinitialisation, allocated
    // once rather than on every subcycle.
    fire_levelset::Scratch                   m_ls_scratch;

    // Domain means of the five moisture classes, computed once per step after
    // the moisture update (the Rothermel rebuild, the Balbi and Cheney-Gould
    // states, the latent flux and the flux partition all read them; they were
    // reduced three times per step each).
    amrex::Real                              m_avg_mc[5] = {0.08, 0.08, 0.10, 0.60, 0.60};

    // Phase 8: Albini spotting diagnostics (4 comp, on fire grid)
    // comp 0: lofting height H_z [m], comp 1: brand count,
    // comp 2: max landing dist [m], comp 3: active spot flag
    std::unique_ptr<amrex::MultiFab>         fire_albini_data;

    // Per-cell acceleration state for the temporal model (3 components).
    // comp 0: ROS_current [m/s], comp 1: elapsed_time [s], comp 2: ROS_equilibrium
    // [m/s] with accel.clock = legacy, the ramp factor [0-1] with accel.clock = front.
    // Only allocated when accel.enable = true AND accel.use_temporal = true.
    // nullptr when acceleration is disabled or size-based model is used.
    std::unique_ptr<amrex::MultiFab>  fire_accel_state;

    // Phase 10: Per-cell fuel model (non-null when fuel_map.file is non-empty)
    std::unique_ptr<amrex::MultiFab>         fire_fuel_model;  // integer code stored as Real
    amrex::Gpu::DeviceVector<int>            m_d_fuel_codes;   // device copy of integer codes
    bool                                     m_has_spatial_fuel = false;

    // Multi-ignition schedule runtime state
    IgnitionSchedule  m_ignition_schedule;   // loaded from ignition_schedule_file
    bool              m_has_schedule = false;
    // Start time of the previous fire step: the lower end of this step's
    // ignition window (schedule events and the timed perimeter polygon are
    // due in (m_prev_window_end, m_current_time]). Checkpointed in FireState;
    // without it a restart falls back to m_current_time - dt.
    amrex::Real       m_prev_window_end  = 0.0;
    bool              m_have_prev_window = false;

    // Fire-atmosphere coupling: the sensible flux handed to the coupler under
    // the CFBM partition (fire_heat_flux times the dry-fuel fraction), and the
    // partition factor of the last fluxes handed over, which the smoke divides
    // back out. The coupler owns the lagged fluxes on the atmospheric columns.
    std::unique_ptr<amrex::MultiFab>         m_Q_sens_fire;           // sensible [W/m²], CFBM partition only
    amrex::Real                              m_f_dry_prev = 1.0;      // partition factor of the last fill_fluxes()
    bool                                     m_polygon_applied = false; // the timed perimeter polygon has been stamped
    std::unique_ptr<amrex::MultiFab>         m_replay_tign;           // replay arrival time [s], NaN = not burned in the history
    bool                                     m_replay_fuel_done = false; // pre-start fuel depletion applied (or restored from a checkpoint)
    std::vector<amrex::Real>                 m_replay_t, m_replay_q;  // residual heat target: time [s], total [W]
    // prescribed_heat.shape = file: map times [s], the two maps bracketing the current time and their indices
    std::vector<amrex::Real>                 m_ph_times;
    std::unique_ptr<amrex::MultiFab>         m_ph_lo, m_ph_hi;
    int                                      m_ph_ilo = -1, m_ph_ihi = -1;
    amrex::Real                              m_ph_next_print = -1.0e30;   // next model time to log the prescribed power

    // Open-fraction heat placement (erf.fire.heat_open_fraction): per
    // atmospheric column, the fraction of the footprint not covered by
    // non-burnable structure cells and the mean roof height of those cells,
    // both area-averaged from the fire grid at initialisation.
    std::unique_ptr<amrex::MultiFab>         m_open_frac_atm;         // [0-1]
    std::unique_ptr<amrex::MultiFab>         m_roof_h_atm;            // [m]

    // Roughness per atmospheric column (erf.fire.wind_sample_z0_source =
    // surface_layer): a copy of the surface layer's z_0 of the fire grid's
    // level on the k = 0 slabs, one ghost cell, for the shared wind sampler;
    // and on the fire grid, each cell's column value, for the 10 m and 20 ft
    // conversions. Refreshed every step where the sea roughness varies.
    const SurfaceLayer*                      m_surface_layer = nullptr;
    amrex::Geometry                          m_geom_atm;
    std::unique_ptr<amrex::MultiFab>         m_z0_atm;                // [m]
    std::unique_ptr<amrex::MultiFab>         m_z0_fire;               // [m]

    std::unique_ptr<amrex::MultiFab>         fire_latent_flux;        // latent heat flux on fire grid [W/m²]

    // Precomputed Rothermel coefficients
    RothermelComputed                        m_rc;

    // FARSITE parameters for level-set propagation
    FarsiteParams                            m_fp;

    // Time tracking for fire advancement
    amrex::Real                              m_current_time = 0.0;
    amrex::Real                              m_dt_atm       = 0.0;
    int                                      m_step         = 0;  ///< Simulation step counter
    // The boundary guard and the reach estimate (ERF_FireBoundaryGuard.H).
    amrex::Real                              m_edge_contact_time  = -1.0;  ///< First entry into the guard band [s], -1 if never
    amrex::Long                              m_n_edge_cells       = 0;     ///< Burning cells in the band this step (statistics CSV)
    bool                                     m_edge_reach_checked = false; ///< Reach estimate printed
    amrex::Real                              m_run_stop_time      = -1.0;  ///< From set_run_end
    amrex::Long                              m_run_max_step       = -1;    ///< In steps of the fire's level

    // Level-set propagation tracking
    int                                      m_levelset_subcycle_count = 0;  ///< Counts fire subcycles for reinit scheduling

    // Vertical levels
    int                                      m_nz = 0;
    int                                      m_lev = 0;  ///< AMR level the fire grid refines

    // Fuel bed depth [ft] (fuel-model dependent)
    amrex::Real                              m_fuel_bed_depth_ft = 6.5;

    // Initial fuel load [kg/m²] for diagnostics (Phase 5)
    amrex::Real                              m_fuel_load_initial_kg_m2 = 0.0;

    // Phase 13A: Per-fuel wind height device table
    amrex::Gpu::DeviceVector<amrex::Real>    m_d_fcwh;          // fcwh[0..FUEL_SLOT_COUNT-1], device copy
    amrex::Gpu::DeviceVector<amrex::Real> m_d_burnout_tau;   ///< burnout e-folding time by fuel code (index 1-13) [s], erf.fire.burnout_model = sfire
    bool                                     m_use_per_fuel_wind_ht = false;
    /// Per-fuel wind height [m] of every fire cell, filled once by initialize()
    /// when the per-fuel height is on and the fuel varies per cell (a fuel map)
    std::unique_ptr<amrex::MultiFab>         m_wind_ht_cell;

    // Deck-defined fuel models (erf.fire.custom_fuel.*) and the slot table of
    // fuel properties every ROS model, the heat flux and the fuel load read.
    // Both are built from the inputs, so neither is checkpointed.
    CustomFuelTable                              m_custom_fuel;
    std::vector<FuelModelParams>                 m_h_fuel_params;
    amrex::Gpu::DeviceVector<FuelModelParams>    m_d_fuel_params;

    // Phase 13B: Pre-computed ROS model coefficients (set in initialize, used in advance)
    BalbiComputed                            m_bc_default;      // Balbi global default (uniform fuel)
    CheneyGouldComputed                      m_cgc;             // Cheney-Gould computed params
    FbpComputed         m_fbp;     ///< Canadian FBP state (ros_model = fbp)
    amrex::Gpu::DeviceVector<BalbiComputed>  m_d_balbi_table;   // per-fuel Balbi table (spatial fuel)

    // Per-fuel Rothermel table; empty unless rothermel_per_fuel is set on a
    // spatial fuel map, in which case the Rothermel kernel looks it up per cell.
    amrex::Gpu::DeviceVector<RothermelComputed> m_d_rc_table;

    // Per-fuel BEHAVE tables; empty unless rothermel_per_fuel is set on a
    // spatial fuel map with BEHAVE in use. m_d_behave_fp holds the fuel
    // parameters with the herbaceous load untransferred (BEHAVE cures it
    // itself), which the per-cell moisture kernel starts from; m_d_bs_table
    // the states at the uniform (or domain-mean) moistures.
    amrex::Gpu::DeviceVector<FuelModelParams> m_d_behave_fp;
    amrex::Gpu::DeviceVector<BehaveState>     m_d_bs_table;

    // Hybrid ROS (ros_model = "hybrid"): per-cell weight of the secondary
    // model in [0,1] and the scratch field the secondary model writes into.
    std::unique_ptr<amrex::MultiFab>         fire_ros_weight;
    std::unique_ptr<amrex::MultiFab>         fire_ros_scratch;

    /// Evaluate one named ROS model into `out` (uniform-fuel Balbi inputs in balbi_in).
    void fill_ros_for_model(const std::string& model,
                            amrex::MultiFab& out,
                            const BalbiFieldInputs& balbi_in);

    /// Precomputed coefficients of a named non-Balbi model for the directional path.
    DirectionalRosState make_directional_state(const std::string& model) const;

    // Structure height [m] on the fire grid (structures.enable or the hybrid
    // structure selector).
    std::unique_ptr<amrex::MultiFab>         fire_structure_height;

    // Non-burnable mask on the fire grid, one ghost cell so the level-set
    // stencils and the FARSITE stamp can test neighbours. Null when no source
    // (structures, fuel codes, masked firebreaks) is configured.
    std::unique_ptr<amrex::MultiFab>         fire_nonburnable;

    // Suppression (erf.fire.suppression.enable): the action list and its
    // per-cell fields live in the class; fire_nonburnable becomes the OR of
    // the static mask kept here and the suppression mask, rebuilt every step.
    std::unique_ptr<FireSuppression>         m_suppression;
    std::unique_ptr<amrex::MultiFab>         fire_nonburnable_static;

    // Exposure diagnostics (erf.fire.exposure.enable). The id carries
    // exposure.ring ghost cells so the wall band can be found from any cell;
    // the three accumulators are restart state and are checkpointed.
    std::unique_ptr<amrex::MultiFab>         fire_structure_id;     // 1..N, 0 outside
    std::unique_ptr<amrex::MultiFab>         fire_heat_load;        // sum Q dt [J/m2]
    std::unique_ptr<amrex::MultiFab>         fire_peak_intensity;   // max I_B [kW/m]
    std::unique_ptr<amrex::MultiFab>         fire_ember_landings;   // brands landed on a footprint
    int                                      m_n_structures = 0;
    std::vector<char>                        m_exposure_reported;   // first-arrival line printed

    // Structure ignition and burning (erf.fire.structures.ignition.enable):
    // per-structure state, the burning structures' heat and ember sources and
    // the incident radiant flux on the fire grid (ERF_StructureIgnition.H).
    std::unique_ptr<StructureIgnition>       m_struct_ign;
    /// FARSITE/FlamMap gridded winds (erf.fire.farsite_winds.*); null when off
    std::unique_ptr<FarsiteWindWriter>       m_farsite_winds;
    /// Frozen GUST wind (erf.fire.frozen_wind.file); null when off. The
    /// reference wind and its sampling height are sampled from it once by
    /// initialize() and copied into fire_wind_ref / fire_wind_extract_z every
    /// step instead of sampling the atmosphere.
    std::unique_ptr<FrozenWind>              m_frozen_wind;
    std::unique_ptr<amrex::MultiFab>         m_frozen_wind_ref;
    std::unique_ptr<amrex::MultiFab>         m_frozen_extract_z;
    /// The GUST columns on the host of every rank, and how the brands read
    /// them (erf.fire.spotting.drift_wind = frozen or frozen_uvw); null otherwise
    std::unique_ptr<FrozenWindHost>          m_frozen_host;
    std::unique_ptr<FrozenDrift>             m_frozen_drift;   ///< views m_frozen_host's data: reset it with or before m_frozen_host

    /// Label the footprints of the structure heightmap and allocate the accumulators.
    void build_structure_ids();

    /// Append one line per structure to the exposure CSV and print first arrivals.
    void report_exposure();

    /// Read the structure heightmap onto the fire grid (nearest-cell sampling).
    void load_structure_height(const std::string& file);

    /// Hold phi outside the burned region in mask cells (level-set path).
    void enforce_nonburnable_phi();

    /// Zero the rate of spread in mask cells.
    void zero_ros_in_mask(amrex::MultiFab& ros) const;

    // Arrival-time probes already reported.
    std::vector<bool>                        m_probe_reported;

    /// Rebuild m_d_bs_table at the given moistures (and m_d_behave_fp on the first call).
    void rebuild_behave_table(amrex::Real m1, amrex::Real m10, amrex::Real m100,
                              amrex::Real m_lh, amrex::Real m_lw);

    /// Rebuild m_d_rc_table at the given dead fuel moistures.
    void rebuild_rothermel_table(amrex::Real m1, amrex::Real m10, amrex::Real m100);

    /// Domain means of the moisture classes into m_avg_mc (dead classes clamped
    /// to [0.01, 0.40] as the Rothermel rebuild always clamped them).
    void update_moisture_means();

    /// The per-cell Rothermel coefficients (erf.fire.rothermel_cell_moisture),
    /// inactive (null field) when the option or dynamic moisture is off.
    RothermelCellInputs rothermel_cell_inputs() const;

    /// Rebuild fire_rc_cell from each cell's own dead moistures, once per step
    /// (the cell's fuel code only under rothermel_per_fuel, the uniform fuel otherwise).
    void rebuild_cell_rothermel_coefficients();

    /// Packed per-cell Rothermel coefficients, ROTHERMEL_RC_NCOMP components
    /// (erf.fire.rothermel_cell_moisture with moisture_dynamic; else unset)
    std::unique_ptr<amrex::MultiFab>         fire_rc_cell;
    /// Rothermel coefficients of one fuel at the given dead fuel moistures,
    /// with the deck's coefficient options (use_wind_limit, wind_limit,
    /// reaction_velocity_formula, wrf_bmst_compat). Every m_rc goes through
    /// here, so the start-up and moisture_dynamic paths cannot differ.
    RothermelComputed rothermel_coefficients(const FuelModelParams& fp, amrex::Real m1,
                                             amrex::Real m10, amrex::Real m100) const;

    // Phase 15: BEHAVE pre-computed state (set in initialize from domain-avg moisture,
    // updated in advance when moisture_dynamic = false)
    BehaveState                              m_bs_default;

    // Ignition parameters
    amrex::Real                              m_ignition_x = 0.0;
    amrex::Real                              m_ignition_y = 0.0;
    amrex::Real                              m_ignition_r = 20.0;

    // Configuration
    FireParams                               m_params;  ///< set by the constructor


    /// Reach estimate on the first step with a burning cell: distance to each
    /// non-periodic edge against ros_max times the time left in the run.
    void report_edge_reach(amrex::Real ros_max, amrex::Real dt);
    /// The guard band: count the burning cells within it, warn or abort on the
    /// first contact, keep the count for the statistics CSV.
    void check_edge_guard();

    // nvcc forbids an extended __device__ lambda inside a function with private or
    // protected class access, and every method below launches ParallelFor kernels, so
    // they are public even though only the fire layer calls them.
public:

    /**
     * @brief Apply Wind Adjustment Factor to the effective wind field.
     *
     * Multiplies fire_wind_eff by the per-cell WAF (the uniform fuel's WAF, or
     * the per-cell value on a fuel map) inside a ParallelFor; public for the
     * nvcc rule above. Used inside advance().
     */
    void apply_waf_to_wind();

    /// Fill m_wind_ht_cell with each fire cell's per-fuel wind height (the
    /// slot of its fuel code in m_d_fcwh), for the shared wind sampler; called
    /// once by initialize(). Public for the nvcc rule above.
    void fill_per_fuel_wind_height();

    /// Copy the surface layer's roughness of the fire grid's level into
    /// m_z0_atm (k = 0 slabs, ghosts filled) and m_z0_fire (each fire cell's
    /// column), and abort unless every value is positive and e times it does
    /// not exceed the lower of the reference-wind height and 6.096 m, the
    /// bound erf.fire.wind_sample_z0 meets. Public for the nvcc rule above.
    void refresh_column_z0();

    /// Fill m_open_frac_atm and m_roof_h_atm, on the k = 0 slabs ba_atm_2d of
    /// the fire grid's level, from the mask and structure height.
    void build_open_fraction(const amrex::Geometry& geom_atm,
                             const amrex::BoxArray& ba_atm_2d,
                             const amrex::DistributionMapping& dm_atm);

    /// Rate of spread for ros_model = "prescribed" (ERF_PrescribedFire.H).
    void fill_prescribed_ros(amrex::MultiFab& out) const;

    /// Add erf.fire.prescribed_heat (disc, band or gridded file) to fire_heat_flux.
    void add_prescribed_heat_flux();
    /// shape = file: read map n of prescribed_heat.file into out (IO rank reads, all ranks get it).
    void read_prescribed_heat_map(int n, amrex::MultiFab& out) const;

    /// Fill fire_ros_weight from a static hybrid selector (region, fuel, structure).
    void init_ros_weight();

    /// Rebuild fire_ros_weight from the effective wind speed (selector = wind).
    void update_wind_weight();

    /// Debug line with the weight sum and the count of cells above one half.
    void print_hybrid_weight_summary() const;

    /// Print the arrival time at each erf.fire.probes point the first time it burns.
    void report_probes();

    /// Build fire_nonburnable from structures, fuel codes and firebreaks.
    void build_nonburnable_mask();

    /// Suppression, once per fire step before the front update: apply the
    /// actions, then rebuild fire_nonburnable as static mask OR suppression mask.
    void apply_suppression();

    /**
     * @brief Apply the crown-fire rate-of-spread enhancement to fire_ros.
     *
     * Must be called from advance() BEFORE the front is propagated: the whole
     * point of the enhancement is that the perimeter moves at the crowning rate.
     * It also latches fire_crown_active and records the active crown ROS in
     * fire_crown_ros_active, which compute_heat_flux_and_diagnostics() then uses
     * for the crown heat release and canopy fuel depletion.
     */
    void apply_crown_fire_ros();

    /**
     * @brief Update fire_fuel_mc and fire_mext for one atmospheric timestep.
     *
     * Called from advance() before the ROS dispatch (fill_ros_for_model).
     * Updates the fuel moisture with the time-lag ODEs (or the stick model)
     * and recomputes the moisture of extinction.
     *
     * @param[in] dt_s       Atmospheric timestep [seconds]
     * @param[in] T_atm_k0   Air temperature at k=0 [K]
     * @param[in] RH_atm_k0  Atmospheric relative humidity at k=0 [fraction 0-1]
     * @param[in] precip_accum_k0  Surface precipitation accumulation per column
     *                       [kg/m2]; required with erf.fire.precip_source =
     *                       atmosphere, ignored otherwise
     */
    void advance_fuel_moisture(amrex::Real dt_s,
                               const amrex::MultiFab& T_atm_k0,
                               const amrex::MultiFab& RH_atm_k0,
                               const amrex::MultiFab* precip_accum_k0);

    /**
     * @brief Compute heat flux and deplete fuel load for one atmospheric timestep (Phase 5).
     *
     * Called from advance() after fire_subcycle. Computes:
     * - Sensible heat flux [W/m²] in fire_heat_flux
     * - Fuel load depletion via exponential burnout model
     * - Byram fireline intensity [kW/m] in fire_fireline_intensity
     * - Byram (1959) flame length [m] in fire_flame_length
     *
     * @param[in] dt_fire_s  The atmospheric step [s] (advance() passes dt): the
     *                       burnout and the crown-load depletion are applied
     *                       once per step over the whole step, not per subcycle
     */
    void compute_heat_flux_and_diagnostics(amrex::Real dt_fire_s);

};

#endif