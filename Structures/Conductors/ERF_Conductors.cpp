#include "ERF_Conductors.H"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <map>
#include <sstream>

#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include "ERF_ASCE74.H"
#include "ERF_ActuatorSampling.H"
#include "ERF_ActuatorSpreading.H"
#include "ERF_DiagnosticsLog.H"
#include "ERF_Constants.H"
#include "ERF_EOS.H"
#include "ERF_StructureModel.H"
#include "ERF_ConductorGeometry.H"
#include "ERF_Gusts.H"
#include "ERF_IndexDefines.H"
#include "ERF_LatticeFrame.H"
#include "ERF_MoorDynInputWriter.H"
#include "ERF_MoorDynSystem.H"

using namespace amrex;
using erf_conductors::ConductorInputs;
using erf_conductors::ConductorLine;
using erf_conductors::LineInputs;
using erf_conductors::Transformer;

namespace {
// Whether the anchor level's grids cover each group of points (a line's nodes, or a tower's) with that group's reach (m):
// one points_covered_by call per distinct reach, over the points of every group with it, and on a miss the groups of that
// reach one by one, so that the message names the group. ends[g] is where group g's points end in pos (3 per point);
// returns an empty string, or the first point not covered and its group's name.
std::string first_uncovered (const BoxArray& ba, const Geometry& geom, const std::vector<Real>& pos,
                             const std::vector<std::size_t>& ends, const std::vector<std::string>& names,
                             const std::vector<Real>& reach, erf_actuator::CoverZ z, const erf_actuator::ZBounds* zb)
{
    AMREX_ALWAYS_ASSERT(ends.size() == names.size() && ends.size() == reach.size());
    auto slice = [&] (std::size_t g) {
        const std::size_t first = (g == 0) ? 0 : ends[g - 1];
        return std::vector<Real>(pos.begin() + static_cast<std::ptrdiff_t>(first), pos.begin() + static_cast<std::ptrdiff_t>(ends[g]));
    };
    std::map<Real, std::vector<std::size_t>> by_reach;
    for (std::size_t g = 0; g < ends.size(); ++g) { by_reach[reach[g]].push_back(g); }
    std::string outside;
    for (const auto& [r, groups] : by_reach) {
        std::vector<Real> all;
        for (const std::size_t g : groups) { const std::vector<Real> p = slice(g); all.insert(all.end(), p.begin(), p.end()); }
        if (erf_actuator::points_covered_by(ba, geom, all, r, outside, z, zb)) { continue; }
        for (const std::size_t g : groups) {
            if (!erf_actuator::points_covered_by(ba, geom, slice(g), r, outside, z, zb)) { return outside + ", a node of " + names[g]; }
        }
    }
    return std::string();
}
} // namespace

namespace {
// a tower type's forms, 1 or 0 each: the wind-direction factor, the cross-arm's drag outside the shaft, and the
// generated angles on their principal axes (only a generated frame has them)
std::array<int,3> tower_forms (const erf_towers::TowerType& t)
{
    return {{t.diagonal_wind_factor ? 1 : 0, t.arm_outside_shaft ? 1 : 0, (t.angle_principal_axes && t.frame_panels > 0) ? 1 : 0}};
}

constexpr Real rad2deg = Real(180.0 / 3.14159265358979323846);

// the input key of attachment point k of a line: end_a, end_b or one of its towers (k from 1)
std::string point_key (const LineInputs& s, int k)
{
    const std::string base = "conductors." + s.name;
    if (k == 0) { return base + ".end_a"; }
    if (k == s.num_spans()) { return base + ".end_b"; }
    return base + ".towers (tower " + std::to_string(k) + ")";
}

// the largest utilisation of a tower's members, and the member it is in (0 and 0 without members)
std::pair<Real,int> governing (const std::vector<erf_towers::MemberCheck>& checks)
{
    std::pair<Real,int> g{Real(0.0), 0};
    for (std::size_t m = 0; m < checks.size(); ++m) {
        const Real u = static_cast<Real>(checks[m].utilisation);
        if (m == 0 || u > g.first) { g = {u, checks[m].member}; }
    }
    return g;
}
}

std::unique_ptr<Conductors>
Conductors::create (int max_level)
{
    ConductorInputs in = ConductorInputs::read();
    if (!in.active) { return nullptr; }
    const int anchor = ConductorInputs::resolve_anchor_level(in.anchor_level, max_level);
    const std::string err = ConductorInputs::validate_solver(max_level, anchor);
    if (!err.empty()) { Abort(err); }
    std::string widths;
    if (in.drag_on_flow) {
        // the shared width, then every line and tower type that sets its own
        widths = "epsilon " + std::to_string(in.epsilon) + " cells" +
                 (ConductorInputs::every_width_own(in) ? std::string(", taken by no node") : std::string());
        for (const auto& s : in.lines) {
            if (s.epsilon_given) { widths += "; line " + s.name + " " + std::to_string(s.epsilon); }
        }
        // the types a line's towers are of
        for (const auto& t : in.tower_types) {
            bool used = false;
            for (const auto& s : in.lines) { used = used || in.tower_type(s) == &t; }
            if (t.epsilon_given && used) { widths += "; tower type " + t.name + " " + std::to_string(t.epsilon); }
        }
    }
    Print() << "conductors: " << in.lines.size() << " line(s) on MoorDyn-C " << erf_moordyn::library_version()
            << (erf_moordyn::is_stub() ? " (the bundled stub stands in for MoorDyn)" : "") << ", anchor level " << anchor
            << ", wind " << (in.has_prescribed_velocity ? "prescribed" : "sampled from the flow at the line nodes")
            << ", drag " << (in.drag_on_flow ? "put back into the flow (" + widths + ")" : "not put into the flow") << "\n";
    return std::unique_ptr<Conductors>(new Conductors(std::move(in), anchor));
}

void
Conductors::set_closure (bool keqn_rans, Real Cmu0)
{
    m_keqn = keqn_rans;
    if (!m_in.gusts_on()) { m_closure_set = true; return; }
    if (!keqn_rans) {
        Abort("conductors.gust_type = " + m_in.gust_type + " needs the k-equation RANS (erf.rans_type = kEqn) on the conductors' "
              "anchor level " + std::to_string(m_anchor) + ": the gusts come from its k");
    }
    m_gust_sigma = m_in.has_gust_sigma_factor ? static_cast<double>(m_in.gust_sigma_factor)
                                              : erf_conductors::default_gust_sigma_factor(static_cast<double>(Cmu0));
    m_closure_set = true;
    Print() << "conductors: gusts from the RANS k: sigma_u = " << m_gust_sigma << " sqrt(k)"
            << (m_in.has_gust_sigma_factor ? "" : " (2.5 Cmu0)") << ", peak factor " << m_in.gust_peak_factor
            << ", span length scale " << m_in.gust_span_length_scale << " m; every span's static gust factor in "
            << m_in.diagnostics_dir << "/gusts.csv\n";
}

Conductors::Conductors (ConductorInputs_t in, int anchor)
    : m_in(std::move(in)), m_anchor(anchor)
{
    if (erf_conductors::LineThermal::selected()) {
        std::vector<std::string> names;
        std::vector<double> diameters;
        for (const LineInputs& s : m_in.lines) {
            names.push_back(s.name);
            diameters.push_back(static_cast<double>(s.diameter));
        }
        m_thermal = std::make_unique<erf_conductors::LineThermal>(names, diameters, m_in.diagnostics_dir);
    } else {
        for (const LineInputs& s : m_in.lines) {
            if (ParmParse("conductors." + s.name).contains("max_operating_temperature")) {
                Abort("conductors." + s.name + ".max_operating_temperature needs conductors.thermal_model = ieee738 (the heat "
                      "balance the spans are rated with)");
            }
        }
    }
    if (!m_thermal) {
        // the thermal keys that are set but not read. getEntries does not count as a use, so the parameter table's own
        // report of unused inputs still has them
        std::vector<std::string> prefixes{"conductors.thermal"};
        for (const LineInputs& s : m_in.lines) { prefixes.push_back("conductors." + s.name); }
        for (const std::string& prefix : prefixes) {
            const auto set = ParmParse::getEntries(prefix);
            std::string unused;
            for (const char* key : {"solar_flux", "reference_temperature", "radiative_fraction", "source_height", "absorptivity",
                                    "emissivity", "heat_capacity", "thermal_expansion", "current", "resistance",
                                    "resistance_temperatures"}) {
                if (set.count(prefix + "." + key) > 0) { unused += (unused.empty() ? "" : ", ") + std::string(key); }
            }
            if (!unused.empty()) {
                Print() << "conductors: WARNING not used without conductors.thermal_model = ieee738: " << prefix << "." << unused << "\n";
            }
        }
    }
    if (erf_conductors::TowerThermal::selected() && !m_thermal) {
        Abort("conductors.thermal.towers = true needs conductors.thermal_model = ieee738 (the fire's sources and the air temperature "
              "it heats the towers with)");
    }
    if (!erf_conductors::TowerThermal::selected()) {
        // the towers' settings without the towers' heating are not read
        ParmParse pt("conductors.thermal");
        for (const char* key : {"tower_emissivity", "tower_convection", "tower_reduction_tolerance"}) {
            if (pt.contains(key)) {
                Print() << "conductors: WARNING conductors.thermal." << key << " is not used: conductors.thermal.towers is false\n";
            }
        }
    }
}

void
Conductors::require_anchor_level (int finest_level) const
{
    if (m_anchor > finest_level) {
        Abort("conductors.anchor_level: the lines step on level " + std::to_string(m_anchor) +
              (m_in.anchor_level < 0 ? std::string(" (amr.max_level, since anchor_level is -1)") : std::string()) +
              ", which does not exist now (the finest level is " + std::to_string(finest_level) +
              "); give a level that exists for the whole run, or refine around the lines from the start");
    }
}

void
Conductors::set_ground (const MultiFab* z_phys_nd, const Geometry& geom, const std::string& restart_chkdir)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_ground_set, "Conductors::set_ground: called twice");
    {
        // every node must lie in MoorDyn's fluid: below its free surface and above its bottom
        const std::string err = ConductorInputs::validate_frame(m_in.surface_offset, static_cast<Real>(geom.ProbLo(2)),
                                                                static_cast<Real>(geom.ProbHi(2)));
        if (!err.empty()) { Abort(err); }
    }
    m_ground_set = true;

    // the attachment points must lie inside the domain horizontally: the terrain height is read there
    std::vector<Real> pos;
    for (const LineInputs& s : m_in.lines) {
        for (int k = 0; k <= s.num_spans(); ++k) {
            const auto& e = s.point(k);
            for (int d = 0; d < 2; ++d) {
                if (e[d] < geom.ProbLo(d) || e[d] > geom.ProbHi(d)) {
                    Abort(point_key(s, k) + " at (" + std::to_string(e[0]) + ", " + std::to_string(e[1]) +
                          ") lies outside the domain horizontally");
                }
            }
            pos.insert(pos.end(), {e[0], e[1], e[2]});
        }
    }
    ground_heights(z_phys_nd, geom, pos, m_ground);
    // a line hanging from another line's towers stands its points on those towers: their heights
    // are above the tower's base, so that a cross-arm on sloping ground stays level
    {
        std::vector<std::size_t> first(m_in.lines.size() + 1, 0);
        for (std::size_t i = 0; i < m_in.lines.size(); ++i) { first[i+1] = first[i] + static_cast<std::size_t>(m_in.lines[i].num_spans() + 1); }
        for (std::size_t i = 0; i < m_in.lines.size(); ++i) {
            const LineInputs& s = m_in.lines[i];
            if (s.share_towers.empty()) { continue; }
            std::size_t owner = 0;
            while (owner < m_in.lines.size() && m_in.lines[owner].name != s.share_towers) { ++owner; }
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(owner < m_in.lines.size(),
                                             "Conductors::set_ground: share_towers names no line (validate_shared_towers did not run)");
            for (int k = 1; k < s.num_spans(); ++k) {
                const auto kk = static_cast<std::size_t>(k);
                m_ground[first[i] + kk] = m_ground[first[owner] + kk];
            }
        }
    }
    const Real floor_z = static_cast<Real>(geom.ProbLo(2));
    m_placed = m_in.lines;
    std::size_t ip = 0;
    // a misplaced line is reported after ground.dat is written, so that the placement can be looked at
    std::string misplaced;
    for (LineInputs& s : m_placed) {
        const std::size_t ip0 = ip;
        for (int k = 0; k <= s.num_spans(); ++k, ++ip) {
            auto& e = s.point(k);
            e[2] += m_ground[ip] - floor_z;
            if (e[2] < geom.ProbLo(2) || e[2] > geom.ProbHi(2)) {
                Abort(point_key(s, k) + ": the placed height " + std::to_string(e[2]) +
                      " m (z + the terrain height - geometry.prob_lo[2]) lies outside the domain");
            }
        }
        // every string's bottom above the ground under its tower (z is measured from geometry.prob_lo[2])
        for (int k = 1; s.has_insulators() && k < s.num_spans(); ++k) {
            const Real above = s.point(k)[2] - s.insulator_length - m_ground[ip0 + static_cast<std::size_t>(k)];
            if (!(above > Real(0.0)) && misplaced.empty()) {
                misplaced = point_key(s, k) + ": the insulator string's bottom lies " + std::to_string(-above) + " m below the ground "
                            "(insulator_length " + std::to_string(s.insulator_length) + " m; the tower stands its z less "
                            "geometry.prob_lo[2] above the ground)";
            }
        }
        s.lengths_from_stringing_tension((s.mass_per_length - m_in.air_density * Real(0.25) * Real(3.14159265358979323846) *
                                          s.diameter * s.diameter) * CONST_GRAV);
        const std::string slack = ConductorInputs::validate_slack(s, true);
        if (misplaced.empty()) { misplaced = slack; }
    }
    const std::string on_transformers = place_transformers(z_phys_nd, geom);
    if (misplaced.empty()) { misplaced = on_transformers; }
    if (ParallelDescriptor::IOProcessor()) {
        UtilCreateDirectory(m_in.diagnostics_dir, 0755);
        std::ofstream out(m_in.diagnostics_dir + "/ground.dat", std::ios::trunc);
        out << "line point x y ground z\n" << std::setprecision(10);
        ip = 0;
        for (const LineInputs& s : m_placed) {
            for (int k = 0; k <= s.num_spans(); ++k, ++ip) {
                const auto& e = s.point(k);
                const std::string label = (k == 0) ? "a" : (k == s.num_spans() ? "b" : "t" + std::to_string(k));
                out << s.name << " " << label << " " << e[0] << " " << e[1] << " " << m_ground[ip] << " " << e[2] << "\n";
            }
        }
        // a transformer's row: the centre of its base on the terrain and the height of its top
        for (const Transformer& t : m_transformers) {
            const auto b = t.base();
            out << t.name() << " transformer " << b[0] << " " << b[1] << " " << b[2] << " " << t.box_hi()[2] << "\n";
        }
    }
    ParallelDescriptor::Barrier();
    if (!misplaced.empty()) { Abort(misplaced + " (the placement is in " + m_in.diagnostics_dir + "/ground.dat)"); }
    build_towers();
    build_tower_thermal();
    write_asce74();
    setup_gusts(geom);
    write_seafloors(z_phys_nd, geom);
    place_intensity_points(z_phys_nd, geom);

    if (!restart_chkdir.empty()) {
        const std::string dir = restart_chkdir + "/conductors";
        if (erf_actuator::file_exists_everywhere(dir + "/state")) {
            restore(dir);
            update_ground_under_nodes(z_phys_nd, geom);
            measure_separation();
            measure_transformers();
            return;
        }
        // a checkpoint written without conductors (a precursor, say): the lines start afresh here
        Print() << "conductors: the checkpoint " << restart_chkdir << " holds no conductor state; the lines start at this time\n";
    }
    for (const LineInputs& s : m_placed) {
        const std::string file = m_in.diagnostics_dir + "/" + s.name + ".moordyn.txt";
        m_lines.push_back(std::make_unique<ConductorLine>(s, m_in, CONST_GRAV, file));
        const ConductorLine& c = *m_lines.back();
        // a string the line does not weigh on is pulled up by the spans either side (uplift)
        if (s.has_insulators()) {
            const Real w = (s.mass_per_length - m_in.air_density * Real(0.25) * Real(3.14159265358979323846) * s.diameter * s.diameter) * CONST_GRAV;
            for (int j = 0; j < static_cast<int>(s.towers.size()); ++j) {
                if (m_lines.back()->string_in_uplift(j, w)) {
                    Print() << "conductors." << s.name << ": WARNING the string at tower " << j + 1 << " carries "
                            << m_lines.back()->string_load(j) << " N of the conductor in still air: the spans either side "
                            << "rise away from the tower and pull it up (uplift), and the string flips over the cross-arm; "
                            << "raise that tower or make it a strain tower\n";
                }
            }
        }
        Print() << "conductors." << s.name << ": " << s.num_spans() << " span(s)";
        if (s.has_insulators()) { Print() << ", hanging from insulator strings of " << s.insulator_length << " m at the towers"; }
        else if (!s.towers.empty()) { Print() << ", clamped at the towers"; }
        Print() << ", " << c.num_nodes() << " nodes, MoorDyn input " << file << "\n";
        for (int k = 0; k < s.num_spans(); ++k) {
            const std::string which = (s.num_spans() == 1) ? "" : " span " + std::to_string(k + 1);
            Print() << "  " << s.name << which << ": chord " << s.conductor_chord(k) << " m, length "
                    << s.lengths[static_cast<std::size_t>(k)]
                    << " m, initial sag below the attachment points' chord " << c.mid_sag(k) << " m, end tensions "
                    << c.tension_a(k) << " and " << c.tension_b(k) << " N\n";
            if (!s.has_insulators() && std::abs(s.point(k + 1)[2] - s.point(k)[2]) < Real(1.0e-6) * s.chord(k)) {
                // a level span between fixed points: compare MoorDyn's still-air shape with the elastic catenary
                const Real w = (s.mass_per_length - m_in.air_density * Real(0.25) * Real(3.14159265358979323846) * s.diameter * s.diameter) * CONST_GRAV;
                const erf_conductors::Catenary cat =
                    erf_conductors::elastic_catenary(s.chord(k), s.lengths[static_cast<std::size_t>(k)], w, s.axial_stiffness);
                if (cat.solved) {
                    Print() << "  " << s.name << which << ": elastic catenary sag " << cat.sag << " m, end tension "
                            << cat.end_tension << " N (MoorDyn's differ by " << 100.0 * (c.mid_sag(k) / cat.sag - 1.0) << " % and "
                            << 100.0 * (c.tension_a(k) / cat.end_tension - 1.0) << " %)\n";
                } else {
                    Print() << "  " << s.name << which << ": no elastic catenary at this stiffness (an end strain of 50 % or more)\n";
                }
            }
        }
        add_stats(s);
    }
    add_pair_stats();
    add_transformer_stats();
    add_tower_stats();
    update_ground_under_nodes(z_phys_nd, geom);
    measure_separation();
    measure_transformers();
    for (std::size_t p = 0; p < m_pairs.size(); ++p) {
        const auto& c = m_sep[p];
        Print() << "conductors: " << m_lines[m_pairs[p].first]->name() << " and " << m_lines[m_pairs[p].second]->name()
                << " hang " << c.distance << " m apart at their closest"
                << (c.distance < m_in.flashover_distance ? ", already inside the flashover distance" : "") << "\n";
    }
    for (std::size_t t = 0; t < m_transformers.size(); ++t) {
        const Transformer& tr = m_transformers[t];
        const auto& L = m_tload[t];
        Print() << "conductors." << tr.name() << ": base at " << tr.base()[2] << " m, ends of";
        for (const auto& e : tr.ends()) { Print() << " " << m_lines[e.line]->name() << (e.end == 0 ? ".end_a" : ".end_b"); }
        Print() << "; still-air pull " << L.horizontal_force << " N horizontal, " << L.force[2] << " N vertical, overturning moment "
                << L.overturning_moment << " N m" << (L.over_allowable ? ", already over its allowable" : "")
                << "; closest conductor " << m_tclear[t].distance << " m from the box"
                << (m_tclear[t].distance < m_in.flashover_distance ? ", inside the flashover distance" : "") << "\n";
    }
    if (!m_towers.empty()) {
        load_towers_with_lines();
        Print() << "conductors: " << m_towers.size() << " lattice tower(s) loaded by the wind and the lines:\n";
        for (std::size_t ti = 0; ti < m_towers.size(); ++ti) {
            const auto& t = m_towers[ti];
            const auto L = tower_foundation(ti);
            Print() << "  " << t.name() << " (" << t.type().name << ", cross-arm " << t.arm_height() << " m): still-air line pull "
                    << std::hypot(t.line_force()[0], t.line_force()[1]) << " N horizontal, " << -t.line_force()[2]
                    << " N down; legs " << L.max_compression << " N compression, " << L.max_uplift << " N uplift at most"
                    << (L.over_allowable ? ", already over an allowable" : "") << "\n";
        }
        for (std::size_t t = 0; t < m_towers.size(); ++t) {
            if (const erf_towers::FrameTower* fr = frame_tower(t)) {
                Print() << "  " << m_towers[t].name() << " bends as " << fr->source() << ": " << fr->frame().num_nodes() << " nodes, "
                        << fr->frame().inputs().members.size() << " members, " << fr->frame().num_free_dofs()
                        << " free degrees of freedom, " << fr->mass() << " kg, first natural frequency " << fr->frequency() << " Hz";
                const Real theta = m_towers[t].type().steel_temperature;
                if (theta != Real(20.0)) { Print() << " with its steel at " << theta << " C"; }
                Print() << "; MoorDyn moves its cross-arm as a coupled point\n";
                const auto checks = fr->member_checks(m_towers[t]);
                if (!checks.empty()) {
                    std::size_t worst = 0;
                    int slender = 0, thin = 0;
                    for (std::size_t m = 0; m < checks.size(); ++m) {
                        if (checks[m].utilisation > checks[worst].utilisation) { worst = m; }
                        slender += checks[m].slender ? 1 : 0;
                        thin += checks[m].thin ? 1 : 0;
                    }
                    Print() << "    members (ASCE 10-15, in still air): utilisation " << checks[worst].utilisation << " at most, member "
                            << checks[worst].member << " (" << erf_towers::role_name(checks[worst].role) << "); " << slender
                            << " over their slenderness limit, " << thin << " with w/t over 25 (tower_" << m_towers[t].name()
                            << "_members.csv)\n";
                }
                continue;
            }
            const auto* m = dynamic_cast<const erf_towers::OneModeTower*>(m_models[t].get());
            if (m == nullptr) { continue; }
            Print() << "  " << m_towers[t].name() << " bends at " << m->frequency() << " Hz (" << m_towers[t].type().frequency
                    << " Hz on a rigid foundation): generalized mass " << m->generalized_mass() << " kg, stiffness "
                    << m->stiffness() << " N/m at the cross-arm; MoorDyn moves its cross-arm as a coupled point\n";
        }
        write_member_tables();
    }
    build_capacities();
    build_intensity();
    build_ground_log();
}

void
Conductors::write_asce74 () const
{
    if (!(m_in.asce74_wind > 0.0)) { return; }
    erf_conductors::Exposure e = erf_conductors::Exposure::C;
    if (!m_in.asce74_exposure.empty()) { erf_conductors::parse_exposure(m_in.asce74_exposure, e); }
    const std::string file = m_in.diagnostics_dir + "/asce74.csv";
    Print() << "conductors: ASCE 74 design check for a " << m_in.asce74_wind << " m/s 3-second gust at 10 m, exposure "
            << (e == erf_conductors::Exposure::B ? "B" : "C") << ", in " << file << "\n";
    // every rank computes the rows and makes the same checks; the I/O rank writes them
    std::ostringstream out;
    out << "line,span,height,chord,length,kz,gust_response,pressure,load,weight,swing_deg,sag,blowout,tension\n" << std::setprecision(10);
    for (std::size_t i = 0; i < m_placed.size(); ++i) {
        const LineInputs& s = m_placed[i];
        const double w = static_cast<double>((s.mass_per_length - m_in.air_density * Real(0.25) * Real(3.14159265358979323846) *
                                              s.diameter * s.diameter) * CONST_GRAV);
        for (int k = 0; k < s.num_spans(); ++k) {
            // the chord the conductor's unstretched length spans: between the strings' bottoms at the towers, and its
            // angle to the horizontal
            const double chord = static_cast<double>(s.conductor_chord(k));
            const auto pa = s.conductor_point(k), pb = s.conductor_point(k + 1);
            const double beta = std::asin(static_cast<double>(pb[2] - pa[2]) / chord);
            const double length = static_cast<double>(s.lengths[static_cast<std::size_t>(k)]);
            // the wire's height: the conductor's height above the ground at each end of the span, averaged, and with
            // the effective height a third of its still-air sag (vertical) lower; a span with no still-air shape keeps
            // the attachment height, and the check below then stops on it (the wind's load stretches it further)
            double z = span_height(i, k);
            if (m_in.asce74_wire_height == "effective") {
                const erf_conductors::Catenary still =
                    erf_conductors::elastic_catenary(static_cast<Real>(chord), static_cast<Real>(length),
                                                     static_cast<Real>(w * std::cos(beta)), s.axial_stiffness);
                if (still.solved) { z -= static_cast<double>(still.sag) / std::cos(beta) / 3.0; }
            }
            // the swing about the inclined chord against the weight's part normal to it, or against the whole weight
            const double incline = m_in.asce74_inclined_spans ? beta : 0.0;
            if (!(z > 0.0)) { Abort("conductors." + s.name + ": span " + std::to_string(k + 1) + " is not above the ground"); }
            const auto L = erf_conductors::wire_wind_load(e, static_cast<double>(m_in.asce74_wind), z, chord,
                                                          static_cast<double>(s.diameter), static_cast<double>(s.drag_coefficient), w,
                                                          length, static_cast<double>(s.axial_stiffness),
                                                          static_cast<double>(m_in.air_density), incline);
            if (!L.solved) {
                Abort("conductors." + s.name + ": span " + std::to_string(k + 1) + " has no elastic catenary under the ASCE 74 load "
                      "(axial_stiffness " + std::to_string(s.axial_stiffness) + " N would give an end strain of 50 % or more)");
            }
            out << s.name << "," << k + 1 << "," << z << "," << s.conductor_chord(k) << "," << s.lengths[static_cast<std::size_t>(k)] << ","
                << L.kz << "," << L.gust_response << ","
                << L.pressure << "," << L.load << "," << L.weight << "," << L.swing * 180.0 / 3.14159265358979323846 << ","
                << L.sag << "," << L.blowout << "," << L.tension << "\n";
        }
    }
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream f(file, std::ios::trunc);
    f << out.str();
    if (!f) { Abort("cannot write '" + file + "'"); }
}

void
Conductors::build_towers ()
{
    m_towers.clear();
    m_tower_lines.clear();
    m_line_towers.assign(m_placed.size(), {});
    m_models.clear();
    m_aero = std::make_unique<erf_towers::MemberDrag>(m_in.air_density);
    std::vector<std::size_t> first(m_placed.size() + 1, 0);
    for (std::size_t i = 0; i < m_placed.size(); ++i) { first[i+1] = first[i] + static_cast<std::size_t>(m_placed[i].num_spans() + 1); }
    // the towers of the lines with a tower_type, each line hanging from its own at the centre of the cross-arm
    for (std::size_t line = 0; line < m_placed.size(); ++line) {
        const LineInputs& s = m_placed[line];
        if (s.tower_type.empty()) { continue; }
        const erf_towers::TowerType* type = m_in.tower_type(s);
        AMREX_ALWAYS_ASSERT(type != nullptr);   // checked when the inputs were read
        for (int k = 1; k < s.num_spans(); ++k) {
            // the cross-arm runs across the line: normal to the mean horizontal direction of the spans either side
            const auto& a = s.point(k - 1);
            const auto& p = s.point(k);
            const auto& b = s.point(k + 1);
            Real back[2] = {p[0] - a[0], p[1] - a[1]}, ahead[2] = {b[0] - p[0], b[1] - p[1]};
            const Real nback = std::hypot(back[0], back[1]), nahead = std::hypot(ahead[0], ahead[1]);
            Real along[2] = {back[0] / nback + ahead[0] / nahead, back[1] / nback + ahead[1] / nahead};
            const Real na = std::hypot(along[0], along[1]);
            if (!(na > Real(1.0e-6))) {
                Abort("conductors." + s.name + ".towers: the line turns back on itself at tower " + std::to_string(k) +
                      "; a cross-arm across it is undefined");
            }
            const std::array<Real,3> across{{-along[1] / na, along[0] / na, 0.0}};
            const Real ground = m_ground[first[line] + static_cast<std::size_t>(k)];
            m_towers.emplace_back(s.name + "_t" + std::to_string(k), *type, std::array<Real,3>{{p[0], p[1], ground}},
                                  p[2] - ground, across);
            const std::size_t att = m_towers.back().add_attachment(p);
            m_tower_lines.push_back({{line, k - 1}});
            m_line_towers[line].emplace_back(m_towers.size() - 1, att);
        }
    }
    // the lines hanging from another line's towers, each at its own point on them
    for (std::size_t line = 0; line < m_placed.size(); ++line) {
        const LineInputs& s = m_placed[line];
        if (s.share_towers.empty()) { continue; }
        std::size_t owner = 0;
        while (owner < m_placed.size() && m_placed[owner].name != s.share_towers) { ++owner; }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(owner < m_placed.size() && m_line_towers[owner].size() == s.towers.size(),
                                         "Conductors::build_towers: share_towers owner missing or with another tower count");
        for (int k = 1; k < s.num_spans(); ++k) {
            const std::size_t t = m_line_towers[owner][static_cast<std::size_t>(k - 1)].first;
            erf_towers::Tower& tw = m_towers[t];
            const auto& p = s.point(k);
            const Real off = std::hypot(p[0] - tw.base()[0], p[1] - tw.base()[1]);
            const Real top = tw.arm_height() + tw.type().peak;
            const Real slack = Real(1.0) + Real(1.0e-6);
            if (off > Real(0.5) * tw.type().arm_length * slack || p[2] < tw.base()[2] || p[2] > tw.base()[2] + top * slack) {
                Abort("conductors." + s.name + ".towers (tower " + std::to_string(k) + ", with conductors." + s.name +
                      ".share_towers): the point on tower " + tw.name() + " lies " + std::to_string(off) + " m from the tower's axis and " +
                      std::to_string(p[2] - tw.base()[2]) + " m above its base, off the tower (half the cross-arm " +
                      std::to_string(Real(0.5) * tw.type().arm_length) + " m, the top " + std::to_string(top) + " m)");
            }
            const std::size_t att = tw.add_attachment(p);
            m_tower_lines[t].emplace_back(line, k - 1);
            m_line_towers[line].emplace_back(t, att);
        }
    }
    // the structural models once every line hangs from its towers: a frame model where the type gives a
    // frame file (one frame per type, shared by its towers) or generates one (one per type and cross-arm
    // height to the millimetre, the first such tower's), else one mode where it gives a frequency
    m_frames.clear();
    for (const auto& tw : m_towers) {
        const erf_towers::TowerType& type = tw.type();
        if (!type.has_frame()) {
            m_models.push_back(type.moves() ? std::make_unique<erf_towers::OneModeTower>(tw, CONST_GRAV) : nullptr);
            continue;
        }
        std::ostringstream fkey;
        fkey << type.name;
        if (type.frame_panels > 0) { fkey << " " << std::llround(1000.0 * static_cast<double>(tw.arm_height())); }
        if (m_frames.count(fkey.str()) == 0) { m_frames[fkey.str()] = make_frame(tw); }
        const TowerFrame& tf = m_frames[fkey.str()];
        m_models.push_back(std::make_unique<erf_towers::FrameTower>(tw, tf.frame, CONST_GRAV, tf.designs, tf.source, tf.link_nodes,
                                                                    tf.first_frequency));
    }
    // one attachment per line hanging from a tower, in the same order on the tower and in its model
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const std::size_t n = m_tower_lines[t].size();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_towers[t].attachments().size() == n &&
                                         (!m_models[t] || m_models[t]->num_attachments() == std::max<std::size_t>(n, 1)),
                                         "Conductors::build_towers: a tower's lines, attachments and model attachments differ in number");
    }
    // the lines that step together: those joined by the towers they share
    m_groups.clear();
    std::vector<int> group(m_placed.size(), -1);
    for (std::size_t line = 0; line < m_placed.size(); ++line) {
        if (group[line] >= 0) { continue; }
        group[line] = static_cast<int>(m_groups.size());
        m_groups.push_back({line});
        for (std::size_t g = 0; g < m_groups.back().size(); ++g) {
            for (const auto& ta : m_line_towers[m_groups.back()[g]]) {
                for (const auto& lj : m_tower_lines[ta.first]) {
                    if (group[lj.first] < 0) { group[lj.first] = group[line]; m_groups.back().push_back(lj.first); }
                }
            }
        }
    }
}

Conductors::TowerFrame
Conductors::make_frame (const erf_towers::Tower& tw) const
{
    const erf_towers::TowerType& type = tw.type();
    const std::string key = "conductors." + type.name;
    TowerFrame tf;
    erf_towers::FrameInputs fin;
    std::vector<erf_towers::MemberDesign> designs;
    std::string err;
    std::string written;
    std::vector<int> load_joints;
    if (!type.frame_file.empty()) {
        tf.source = key + ".frame_file = " + type.frame_file;
        err = erf_towers::read_subdyn(type.frame_file, fin);
        if (err.empty() && !type.member_file.empty()) {
            const std::string mkey = key + ".member_file = " + type.member_file;
            err = erf_towers::read_member_designs(type.member_file, designs);
            if (err.empty()) { err = erf_towers::match_designs(fin, designs, type.member_file); }
            if (!err.empty()) { Abort(mkey + ": " + err); }
        }
    } else {
        written = m_in.diagnostics_dir + "/frame_" + tw.name() + ".dat";
        tf.source = "the frame generated for " + key + " (frame_panels = " + std::to_string(type.frame_panels) + ", written to " +
                    written + ")";
        erf_towers::LatticeSpec spec;
        spec.base_width = static_cast<double>(type.base_width);
        spec.top_width = static_cast<double>(type.top_width);
        spec.arm_height = static_cast<double>(tw.arm_height());
        spec.arm_length = static_cast<double>(type.arm_length);
        spec.arm_depth = static_cast<double>(type.arm_face());
        spec.peak = static_cast<double>(type.peak);
        spec.panels = type.frame_panels;
        spec.crossed = (type.bracing != "single");
        spec.principal_axes = type.angle_principal_axes;
        spec.leg_b = static_cast<double>(type.leg_angle[0]);
        spec.leg_t = static_cast<double>(type.leg_angle[1]);
        spec.brace_b = static_cast<double>(type.brace_angle[0]);
        spec.brace_t = static_cast<double>(type.brace_angle[1]);
        spec.yield = static_cast<double>(type.yield());
        err = erf_towers::lattice_frame(spec, fin, designs, &load_joints);
        if (!err.empty()) { err = "tower " + tw.name() + " (cross-arm " + std::to_string(spec.arm_height) + " m): " + err; }
    }
    if (!err.empty()) { Abort(tf.source + ": " + err); }
    if (type.steel_temperature != Real(20.0)) { fin.temperature.assign(fin.members.size(), static_cast<double>(type.steel_temperature)); }
    std::unique_ptr<erf_towers::Frame> frame = erf_towers::Frame::create(fin, err);
    if (!frame) { Abort(tf.source + ": " + err); }
    tf.frame = std::move(frame);
    // a frame from a file: the loads are tied to the joints a leg, a chord or a strut meets, not to the
    // crossings of its diagonals (a generated frame lists its own)
    if (load_joints.empty()) { load_joints = erf_towers::square_joints(fin); }
    for (const int id : load_joints) { tf.link_nodes.push_back(tf.frame->node_of_joint(id)); }
    {
        // the first natural frequency, once for every tower on this frame
        erf_towers::FrameModes modes;
        const std::string merr = erf_towers::frame_modes(*tf.frame, 1, modes);
        if (!merr.empty()) { Abort(tf.source + ": " + merr); }
        tf.first_frequency = modes.frequency[0];
    }
    if (!designs.empty()) { tf.designs = std::make_shared<const std::vector<erf_towers::MemberDesign>>(std::move(designs)); }
    // a generated frame is written out, to read or to run through SubDyn
    if (!written.empty() && ParallelDescriptor::IOProcessor()) {
        std::ostringstream title;
        title << "Lattice tower generated by ERF for " << key << " with its cross-arm at " << tw.arm_height()
              << " m (tower-local axes: x along the line, y along the cross-arm, z up)";
        err = erf_towers::write_subdyn(fin, written, title.str());
        if (!err.empty()) { Abort(tf.source + ": " + err); }
        const std::string mfile = m_in.diagnostics_dir + "/frame_" + tw.name() + "_members.dat";
        if (!erf_towers::write_member_designs(mfile, *tf.designs, "Member design data of " + written)) {
            Abort(tf.source + ": cannot write '" + mfile + "'");
        }
    }
    return tf;
}

Real
Conductors::coverage_reach (const Geometry& geom, Real epsilon) const
{
    // the sampler reads the cells around a point; with drag_on_flow the drag also reaches 3 epsilon dx
    // (the spreading kernel's cut-off), which must stay on the anchor level's grids (in z on a flat, uniform
    // mesh, where a point's cell is its height over dz; elsewhere see points_covered_by's CoverZ)
    const Real cells = std::max(geom.CellSize(0), geom.CellSize(1));
    return m_in.drag_on_flow ? std::max(cells, Real(3.0) * epsilon * static_cast<Real>(geom.CellSize(0))) : cells;
}

std::array<Real,3>
Conductors::arm_displacement (std::size_t t) const
{
    std::array<Real,3> x{{0.0, 0.0, 0.0}};
    if (m_models[t] && m_models[t]->arm_centre_displacement(x)) { return x; }
    return m_towers[t].arm_displacement();
}

const erf_towers::FrameTower*
Conductors::frame_tower (std::size_t t) const
{
    return dynamic_cast<const erf_towers::FrameTower*>(m_models[t].get());
}

erf_towers::FrameTower*
Conductors::frame_tower (std::size_t t)
{
    return dynamic_cast<erf_towers::FrameTower*>(m_models[t].get());
}

void
Conductors::build_tower_thermal ()
{
    m_tower_thermal.reset();
    m_heated.clear();
    m_member_points.clear();
    m_member_axes.clear();
    if (!erf_conductors::TowerThermal::selected()) { return; }
    std::vector<std::string> names;
    std::vector<std::vector<erf_conductors::MemberSection>> sections;
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const erf_towers::FrameTower* fr = frame_tower(t);
        if (fr == nullptr) { continue; }
        const erf_towers::TowerType& type = m_towers[t].type();
        if (type.steel_temperature != Real(20.0)) {
            Abort("conductors." + type.name + ".steel_temperature cannot be set with conductors.thermal.towers = true: the members' "
                  "temperatures follow the fire");
        }
        const erf_towers::FrameInputs& in = fr->frame().inputs();
        std::vector<erf_conductors::MemberSection> sec(in.members.size());
        std::vector<double> pts, axes;
        pts.reserve(9 * in.members.size());
        axes.reserve(9 * in.members.size());
        for (std::size_t m = 0; m < in.members.size(); ++m) {
            std::string err;
            if (!erf_conductors::member_section(in, fr->designs(), m, sec[m], err)) {
                Abort("conductors.thermal.towers: tower " + m_towers[t].name() + " (" + fr->source() + "): " + err);
            }
            // FrameInputs::validate() has checked that every member's joints exist
            const int ia = in.joint_index(in.members[m].joint_a), ib = in.joint_index(in.members[m].joint_b);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ia >= 0 && ib >= 0, "Conductors::build_tower_thermal: a member's joint is missing");
            const auto& ja = in.joints[static_cast<std::size_t>(ia)].x;
            const auto& jb = in.joints[static_cast<std::size_t>(ib)].x;
            const std::array<double,3> a = fr->erf_point(ja), b = fr->erf_point(jb);
            const double L = std::sqrt((b[0]-a[0])*(b[0]-a[0]) + (b[1]-a[1])*(b[1]-a[1]) + (b[2]-a[2])*(b[2]-a[2]));
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(L > 0.0, "Conductors::build_tower_thermal: a member of zero length");
            for (const auto& p : erf_conductors::gauss_points(a, b)) {
                pts.insert(pts.end(), p.begin(), p.end());
                for (std::size_t d = 0; d < 3; ++d) { axes.push_back((b[d] - a[d]) / L); }
            }
        }
        m_heated.push_back(t);
        names.push_back(m_towers[t].name());
        sections.push_back(std::move(sec));
        m_member_points.push_back(std::move(pts));
        m_member_axes.push_back(std::move(axes));
    }
    if (m_heated.empty()) {
        Abort("conductors.thermal.towers = true needs a tower that bends as a frame (conductors.<type>.frame_file or frame_panels)");
    }
    m_tower_thermal = std::make_unique<erf_conductors::TowerThermal>(names, sections, m_in.diagnostics_dir);
}

std::vector<erf_towers::MemberCheck>
Conductors::member_checks (std::size_t t) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(t < m_towers.size(), "Conductors::member_checks: no such tower");
    const erf_towers::FrameTower* fr = frame_tower(t);
    return fr ? fr->member_checks(m_towers[t]) : std::vector<erf_towers::MemberCheck>();
}

void
Conductors::add_tower_stats ()
{
    m_tower_stats.clear();
    m_member_stats.clear();
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const std::string name = "tower_" + m_towers[t].name();
        std::vector<std::string> q{"drag_h", "line_h", "shear", "overturning", "max_compression", "max_uplift", "over_allowable"};
        if (m_towers[t].type().moves()) { q.emplace_back("arm_displacement"); }
        const erf_towers::FrameTower* fr = frame_tower(t);
        const bool checked = fr && fr->has_member_checks();
        if (checked) { q.emplace_back("max_utilisation"); }
        m_tower_stats.emplace_back(name, m_in.diagnostics_dir + "/" + name, q);
        m_member_stats.emplace_back();
        if (checked) {
            // per member: its axial force (tension positive, the larger of its tension and compression) and its utilisation
            std::vector<std::string> mq;
            for (const auto& m : fr->frame().inputs().members) {
                mq.push_back("m" + std::to_string(m.id) + "_axial");
                mq.push_back("m" + std::to_string(m.id) + "_utilisation");
            }
            m_member_stats.back() = std::make_unique<erf_actuator::RunningStats>(name + "_members",
                                                                                 m_in.diagnostics_dir + "/" + name + "_members", mq);
        }
    }
}

void
Conductors::write_member_tables () const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const erf_towers::FrameTower* fr = frame_tower(t);
        if (!fr || !fr->has_member_checks()) { continue; }
        const std::string file = m_in.diagnostics_dir + "/tower_" + m_towers[t].name() + "_members.csv";
        std::ofstream out(file, std::ios::trunc);
        if (!out) { Abort("cannot write '" + file + "'"); }
        out << "member,role,joint_a,joint_b,temperature,length,r,L_r,KL_r,limit,w_t,yield,E,Fa,tension_capacity,compression_capacity,"
               "slender,thin\n" << std::setprecision(10);
        const auto checks = fr->member_checks(m_towers[t]);
        const auto& in = fr->frame().inputs();
        for (std::size_t m = 0; m < checks.size(); ++m) {
            const auto& c = checks[m];
            out << c.member << "," << erf_towers::role_name(c.role) << "," << in.members[m].joint_a << ","
                << in.members[m].joint_b << ","
                << fr->temperature()[m] << "," << c.length << "," << c.r << "," << c.slenderness << "," << c.effective << ","
                << c.limit << ","
                << c.w_t << "," << c.yield << "," << c.E << "," << c.compression_stress << "," << c.tension_capacity << ","
                << c.compression_capacity << "," << (c.slender ? 1 : 0) << "," << (c.thin ? 1 : 0) << "\n";
        }
        if (!out) { Abort("cannot write '" + file + "'"); }
    }
}

void
Conductors::write_tower_frames (double time, bool first) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const erf_towers::FrameTower* fr = frame_tower(t);
        if (!fr) { continue; }
        const erf_towers::Frame& f = fr->frame();
        std::ofstream out;
        if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/tower_" + m_towers[t].name() + "_frame.dat", first)) {
            // the header: the nodes' positions (frame axes, m), then the members checked
            out << "# nodes " << f.num_nodes() << ":";
            for (std::size_t n = 0; n < f.num_nodes(); ++n) {
                const auto& x = f.node_position(n);
                out << " " << x[0] << " " << x[1] << " " << x[2];
            }
            out << "\n# members " << (fr->has_member_checks() ? f.inputs().members.size() : 0) << ":";
            if (fr->has_member_checks()) { for (const auto& m : f.inputs().members) { out << " " << m.id; } }
            out << "\n# time, then dx dy dz per node (m), then the utilisation per member\n";
        }
        out << std::setprecision(10) << time;
        const auto u = fr->node_displacements();
        for (std::size_t n = 0; n < f.num_nodes(); ++n) { out << " " << u[6 * n] << " " << u[6 * n + 1] << " " << u[6 * n + 2]; }
        for (const auto& c : fr->member_checks(m_towers[t])) { out << " " << c.utilisation; }
        out << "\n";
    }
}

std::vector<Real>
Conductors::tower_wind (const MultiFab& U, const MultiFab& V, const MultiFab& W, const MultiFab* z_phys_nd, const Geometry& geom,
                        std::vector<Real>* nodes) const
{
    std::vector<Real> pos;
    // the members' current positions: a moving tower's nodes have left where they stood
    for (const auto& t : m_towers) { for (const auto& n : t.current_nodes()) { pos.insert(pos.end(), {n.pos[0], n.pos[1], n.pos[2]}); } }
    if (nodes != nullptr) { *nodes = pos; }
    std::vector<Real> uvw(pos.size(), 0.0);
    if (m_in.has_prescribed_velocity) {
        for (std::size_t p = 0; p < uvw.size() / 3; ++p) { for (int d = 0; d < 3; ++d) { uvw[3*p+d] = m_in.prescribed_velocity[d]; } }
        return uvw;
    }
    // each tower with the reach of its own type's drag width
    std::vector<std::size_t> ends;
    std::vector<std::string> names;
    std::vector<Real> reach;
    std::size_t end = 0;
    for (const auto& t : m_towers) {
        end += 3 * t.nodes().size();
        ends.push_back(end);
        names.push_back("tower " + t.name());
        reach.push_back(coverage_reach(geom, m_in.tower_epsilon(t.type())));
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(end == pos.size(), "Conductors::tower_wind: one position per tower node");
    const std::string outside = first_uncovered(U.boxArray(), geom, pos, ends, names, reach,
                                                (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Footprint,
                                                nullptr);
    if (!outside.empty()) {
        Abort("conductors: the point " + outside + ", is not covered, with the cells around it, by the grids of the "
              "anchor level " + std::to_string(m_anchor) + "; refine around the whole tower" +
              (m_in.drag_on_flow ? std::string(" (with drag_on_flow, its drag's reach too)")
                                 : std::string(" or lower conductors.anchor_level")));
    }
    erf_actuator::sample_velocity(U, V, W, z_phys_nd, geom, pos, uvw);
    const std::string err = erf_conductors::first_nonfinite(uvw, 3, "the wind (m/s) at tower node");
    if (!err.empty()) { Abort("conductors: " + err + " (nodes of all towers in order); the flow on the anchor level holds NaN or Inf"); }
    return uvw;
}

void
Conductors::load_towers (const std::vector<Real>& wind)
{
    std::size_t off = 0;
    std::size_t total = 0;
    for (const auto& tw : m_towers) { total += 3 * tw.nodes().size(); }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wind.size() == total, "Conductors::load_towers: one wind vector is needed per tower node");
    m_tower_wind.resize(m_towers.size());
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const std::size_t n = 3 * m_towers[t].nodes().size();
        m_tower_wind[t].assign(wind.begin() + static_cast<std::ptrdiff_t>(off), wind.begin() + static_cast<std::ptrdiff_t>(off + n));
        drag_on_tower(t);
        off += n;
    }
    load_towers_with_lines();
}

void
Conductors::drag_on_tower (std::size_t t)
{
    // the wind relative to the members: a tower that stands still has none of its own
    erf_towers::Tower& tw = m_towers[t];
    std::vector<Real> f;
    m_aero->loads(tw.current_nodes(), m_tower_wind[t], tw.node_velocities(), f);
    tw.set_loads(f);
}

erf_towers::FoundationLoad
Conductors::tower_foundation (std::size_t t) const
{
    erf_towers::FoundationLoad L;
    if (m_models[t] && m_models[t]->foundation(m_towers[t], L)) { return L; }
    return m_towers[t].foundation();
}

void
Conductors::move_tower (std::size_t t)
{
    const erf_towers::TowerModel& m = *m_models[t];
    const std::size_t n = m_towers[t].nodes().size();
    std::vector<Real> disp(3 * n), vel(3 * n), inertia(3 * n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto x = m.displacement(i), v = m.velocity(i), f = m.inertial_force(i);
        for (int d = 0; d < 3; ++d) { disp[3*i+d] = x[d]; vel[3*i+d] = v[d]; inertia[3*i+d] = f[d]; }
    }
    m_towers[t].set_motion(disp, vel, inertia);
}

void
Conductors::step_moving_group (const std::vector<std::size_t>& lines, double time, double dt)
{
    // the towers the group's lines hang from
    std::vector<std::size_t> towers;
    for (const std::size_t line : lines) {
        for (const auto& ta : m_line_towers[line]) {
            if (std::find(towers.begin(), towers.end(), ta.first) == towers.end()) { towers.push_back(ta.first); }
        }
    }
    // enough coupling steps for the fastest tower to take coupling_steps_per_period over its period
    double fmax = 0.0;
    for (const std::size_t t : towers) { fmax = std::max(fmax, static_cast<double>(m_models[t]->frequency())); }
    // (and no coupling step, after each of which the capacities are checked, longer than capacity_check_interval)
    const int n = std::max({m_in.substeps, static_cast<int>(std::ceil(dt * fmax * coupling_steps_per_period - 1.0e-9)),
                            m_cap.empty() ? 1 : capacity_check_pieces(dt)});
    const double h = dt / n;
    // the interface: every line's pull on every attachment of the group's towers, in one vector
    std::vector<std::size_t> first(towers.size() + 1, 0);
    for (std::size_t i = 0; i < towers.size(); ++i) { first[i+1] = first[i] + 3 * m_tower_lines[towers[i]].size(); }
    // the pulls where the lines' MoorDyn states stand (mean: their means over the last coupled step)
    auto pulls = [&] (bool mean) {
        std::vector<double> F(first.back());
        for (std::size_t i = 0; i < towers.size(); ++i) {
            const auto& tl = m_tower_lines[towers[i]];
            for (std::size_t a = 0; a < tl.size(); ++a) {
                const auto f = mean ? m_lines[tl[a].first]->mean_tower_force(tl[a].second)
                                    : m_lines[tl[a].first]->tower_force(tl[a].second);
                for (int d = 0; d < 3; ++d) { F[first[i] + 3*a + static_cast<std::size_t>(d)] = static_cast<double>(f[d]); }
            }
        }
        return F;
    };
    for (int k = 0; k < n; ++k) {
        // the state at the start of the coupling step, to which each iteration returns
        std::vector<ConductorLine::State> line_state;
        for (const std::size_t line : lines) { line_state.push_back(m_lines[line]->state()); }
        std::vector<std::vector<double>> tower_state;
        std::vector<std::vector<std::array<Real,3>>> x0;
        for (const std::size_t t : towers) {
            tower_state.push_back(m_models[t]->state());
            std::vector<std::array<Real,3>> x(m_models[t]->num_attachments());
            for (std::size_t a = 0; a < x.size(); ++a) { x[a] = m_models[t]->attachment_displacement(a); }
            x0.push_back(x);
        }
        const std::vector<double> F0 = pulls(false);
        // the towers advance under the lines' mean pull over the coupling step held over it, and
        // MoorDyn moves the lines' points to where the towers have taken them at a constant velocity:
        // the work the towers take from the pulls is then the work the lines give up, so the exchange
        // makes no energy from motions the step does not resolve. The mean pulls are found by fixed-point
        // iteration with Aitken's relaxation from the pulls at the step's start, so that a stiff
        // span (a short, taut one) cannot drive the exchange unstable
        std::vector<double> F = F0, r_prev;
        double omega = coupling_initial_relaxation;
        int it = 0;
        bool converged = false;
        for (; it < coupling_max_iterations; ++it) {
            for (std::size_t i = 0; i < towers.size(); ++i) {
                const std::size_t t = towers[i];
                if (it > 0) { m_models[t]->set_state(tower_state[i]); move_tower(t); }
                // the members' drag in the wind held for the step at the nodes' velocities at its start
                drag_on_tower(t);
                std::vector<std::array<Real,3>> mean(m_tower_lines[t].size());
                for (std::size_t a = 0; a < mean.size(); ++a) {
                    for (int d = 0; d < 3; ++d) { mean[a][d] = static_cast<Real>(F[first[i] + 3*a + static_cast<std::size_t>(d)]); }
                }
                m_models[t]->step_between(static_cast<Real>(h), m_towers[t].loads(), mean, mean);
                move_tower(t);
            }
            for (std::size_t m = 0; m < lines.size(); ++m) {
                const std::size_t line = lines[m];
                if (it > 0) { m_lines[line]->set_state(line_state[m]); }
                const std::size_t nt = m_line_towers[line].size();
                std::vector<Real> start(3 * nt), velocity(3 * nt);
                for (std::size_t j = 0; j < nt; ++j) {
                    const auto [t, att] = m_line_towers[line][j];
                    const std::size_t i = static_cast<std::size_t>(std::find(towers.begin(), towers.end(), t) - towers.begin());
                    const auto x1 = m_models[t]->attachment_displacement(att);
                    for (int d = 0; d < 3; ++d) {
                        start[3*j+d] = x0[i][att][d];
                        velocity[3*j+d] = static_cast<Real>((x1[d] - x0[i][att][d]) / h);
                    }
                }
                m_lines[line]->step_coupled(time + k * h, h, start, velocity);
            }
            const std::vector<double> Fn = pulls(true);
            const std::string err = erf_conductors::coupling_converged(F0, F, Fn, coupling_tolerance, converged);
            if (!err.empty()) {
                Abort("conductors: the coupling of " + m_lines[lines.front()]->name() + " and its towers at t = " +
                      std::to_string(time + k * h) + " s: " + err + " (MoorDyn or a tower model diverged); check "
                      "conductors.moordyn_cfl and the tower types' frequency or frame");
            }
            if (converged) { ++it; break; }
            std::vector<double> r(F.size());
            for (std::size_t c = 0; c < F.size(); ++c) { r[c] = Fn[c] - F[c]; }
            if (!r_prev.empty()) {
                double num = 0.0, den = 0.0;
                for (std::size_t c = 0; c < r.size(); ++c) { num += r_prev[c] * (r[c] - r_prev[c]); den += (r[c] - r_prev[c]) * (r[c] - r_prev[c]); }
                if (den > 0.0) { omega = std::clamp(-omega * num / den, 0.01, 1.0); }
            }
            for (std::size_t c = 0; c < F.size(); ++c) { F[c] += omega * r[c]; }
            r_prev = r;
        }
        m_coupling_iterations = std::max(m_coupling_iterations, it);
        m_coupling_logged_iterations = std::max(m_coupling_logged_iterations, it);
        // each group its own count: a group that converges must not hide one that diverges
        const int limit = std::max(coupling_max_unconverged_in_a_row, 2 * n);
        const bool diverged = erf_conductors::coupling_diverged(converged, m_coupling_unconverged_in_a_row[lines.front()], limit);
        if (!converged) {
            ++m_coupling_unconverged;
            ++m_coupling_logged_unconverged;
            if (!m_coupling_warned) {
                m_coupling_warned = true;
                Print() << "conductors: the coupling of " << m_lines[lines.front()]->name() << " and its towers did not converge in "
                        << coupling_max_iterations << " iterations at t = " << time + k * h << " s; it goes on with the last iterate"
                        << " (coupling.dat counts the coupling steps that do not converge)\n";
            }
            if (diverged) {
                Abort("conductors: the coupling of " + m_lines[lines.front()]->name() + " and its towers did not converge in " +
                      std::to_string(limit) + " coupling steps in a row, up to t = " +
                      std::to_string(time + (k + 1) * h) + " s: the lines and the towers diverge; check conductors.moordyn_cfl, "
                      "the spans' stiffness against the towers' and the tower types' damping");
            }
        }
        for (const std::size_t t : towers) { load_tower_with_lines(t); }
        // the lines and their towers against their capacities at the end of the coupling step; advance() logs
        // the step's first exceedances, every group's, in time order once all groups have stepped
        for (const std::size_t line : lines) { check_line_capacities(line, time + (k + 1) * h, m_step_fresh); }
        for (const std::size_t t : towers) { check_tower_capacities(t, time + (k + 1) * h, m_step_fresh); }
    }
    for (const std::size_t line : lines) { m_lines[line]->check_clock(time + dt); }
}

void
Conductors::load_towers_with_lines ()
{
    for (std::size_t t = 0; t < m_towers.size(); ++t) { load_tower_with_lines(t); }
}

void
Conductors::load_tower_with_lines (std::size_t t)
{
    std::vector<std::array<Real,3>> force, at;
    tower_line_loads(t, force, at);
    m_towers[t].set_line_loads(force, at);
}

void
Conductors::tower_line_loads (std::size_t t, std::vector<std::array<Real,3>>& force, std::vector<std::array<Real,3>>& at) const
{
    // each line where it hangs from the tower, which a moving tower has displaced
    const auto& lines = m_tower_lines[t];
    force.assign(lines.size(), {{0.0, 0.0, 0.0}});
    at.assign(lines.size(), {{0.0, 0.0, 0.0}});
    for (std::size_t a = 0; a < lines.size(); ++a) {
        const auto [line, j] = lines[a];
        force[a] = m_lines[line]->tower_force(j);
        at[a] = m_towers[t].attachments()[a];
        if (m_models[t]) {
            const auto x = m_models[t]->attachment_displacement(a);
            for (int d = 0; d < 3; ++d) { at[a][d] += x[d]; }
        }
    }
}

// Named, not anonymous: on Windows CUDA takes a device lambda only in a function with external linkage
namespace erf_conductors_impl {
// The ground's height (m) at the anchor level's nodes (ii[a], jj[b]) of the k = 0 plane, at h[a * jj.size() + b];
// nodes no grid holds are NaN. Each node has one owner: the box holding the cell (i, j) whose lower corner it is (the
// last node of the domain in x or y, the cell below it), so that boxes sharing a face never write the same point,
// whatever streams their kernels run on. ii and jj increase.
void ground_at_nodes (const MultiFab& z_phys_nd, const Geometry& geom, const std::vector<int>& ii, const std::vector<int>& jj,
                      std::vector<double>& h)
{
    const Box& dom = geom.Domain();
    const int klo = dom.smallEnd(2);
    const int ny = static_cast<int>(jj.size());
    const int np = static_cast<int>(ii.size()) * ny;
    Gpu::DeviceVector<int> d_i(ii.size()), d_j(jj.size());
    Gpu::copy(Gpu::hostToDevice, ii.begin(), ii.end(), d_i.begin());
    Gpu::copy(Gpu::hostToDevice, jj.begin(), jj.end(), d_j.begin());
    Gpu::DeviceVector<Real> d_h(np, 0.0);
    Gpu::DeviceVector<int> d_cnt(np, 0);
    const int* p_i = d_i.data();
    const int* p_j = d_j.data();
    Real* p_h = d_h.data();
    int* p_cnt = d_cnt.data();
    const int ihi = dom.bigEnd(0), jhi = dom.bigEnd(1);
    // the fills above finish before the boxes' kernels start on their own streams
    Gpu::streamSynchronize();
    for (MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        const Box nbx = mfi.validbox();
        if (nbx.smallEnd(2) > klo || nbx.bigEnd(2) < klo) { continue; }
        const Box cbx = amrex::enclosedCells(nbx);
        // the ticks whose owning cell this box holds: a contiguous range of each (they increase)
        auto range = [] (const std::vector<int>& t, int lo, int hi, int last, int& a0, int& a1) {
            // node n is owned by cell min(n, last)
            a0 = static_cast<int>(std::lower_bound(t.begin(), t.end(), lo) - t.begin());
            a1 = (hi >= last) ? static_cast<int>(t.size()) : static_cast<int>(std::upper_bound(t.begin(), t.end(), hi) - t.begin());
        };
        int a0, a1, b0, b1;
        range(ii, cbx.smallEnd(0), cbx.bigEnd(0), ihi, a0, a1);
        range(jj, cbx.smallEnd(1), cbx.bigEnd(1), jhi, b0, b1);
        if (a1 <= a0 || b1 <= b0) { continue; }
        Array4<Real const> const& z = z_phys_nd.const_array(mfi);
        const int nb = b1 - b0;
        ParallelFor((a1 - a0) * nb, [=] AMREX_GPU_DEVICE (int q) noexcept
        {
            const int a = a0 + q / nb, b = b0 + q % nb;
            p_h[a * ny + b] = z(p_i[a], p_j[b], klo);
            p_cnt[a * ny + b] = 1;
        });
    }
    Gpu::streamSynchronize();
    std::vector<Real> hr(np);
    std::vector<int> cnt(np);
    Gpu::copy(Gpu::deviceToHost, d_h.begin(), d_h.end(), hr.begin());
    Gpu::copy(Gpu::deviceToHost, d_cnt.begin(), d_cnt.end(), cnt.begin());
    ParallelDescriptor::ReduceRealSum(hr.data(), np);
    ParallelDescriptor::ReduceIntSum(cnt.data(), np);
    h.assign(static_cast<std::size_t>(np), std::numeric_limits<double>::quiet_NaN());
    for (int p = 0; p < np; ++p) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cnt[p] <= 1, "ground_at_nodes: a terrain node has two owners");
        if (cnt[p] == 1) { h[static_cast<std::size_t>(p)] = static_cast<double>(hr[p]); }
    }
}
} // namespace erf_conductors_impl
using namespace erf_conductors_impl;

void
Conductors::write_seafloors (const MultiFab* z_phys_nd, const Geometry& geom)
{
    if (!m_in.ground_contact) { return; }
    const Box& dom = geom.Domain();
    const auto plo = geom.ProbLoArray();
    const auto dx = geom.CellSizeArray();
    for (const LineInputs& s : m_placed) {
        // the line and one span length (and its string) around it: where a span that lets go of one end can swing.
        // With failure_break more than one release can leave several spans hanging from one support as one
        // conductor: the margin is then the line's whole length
        Real margin = *std::max_element(s.lengths.begin(), s.lengths.end());
        if (m_in.failure_break) { margin = std::accumulate(s.lengths.begin(), s.lengths.end(), Real(0.0)); }
        if (s.has_insulators()) { margin += s.insulator_length; }
        std::array<Real,2> lo{{s.point(0)[0], s.point(0)[1]}}, hi = lo;
        for (int k = 1; k <= s.num_spans(); ++k) {
            for (int d = 0; d < 2; ++d) { lo[d] = std::min(lo[d], s.point(k)[d]); hi[d] = std::max(hi[d], s.point(k)[d]); }
        }
        // the anchor level's node indices covering that, within the domain
        std::array<int,2> nlo, nhi;
        for (int d = 0; d < 2; ++d) {
            nlo[d] = std::clamp(static_cast<int>(std::floor((lo[d] - margin - plo[d]) / dx[d])), dom.smallEnd(d), dom.bigEnd(d) + 1);
            nhi[d] = std::clamp(static_cast<int>(std::ceil((hi[d] + margin - plo[d]) / dx[d])), dom.smallEnd(d), dom.bigEnd(d) + 1);
            if (nhi[d] == nlo[d]) { (nlo[d] > dom.smallEnd(d)) ? --nlo[d] : ++nhi[d]; }   // at least two ticks
        }
        int stride = 1;
        std::vector<int> ii, jj;
        erf_conductors::seafloor_ticks(nlo, nhi, ConductorInputs::max_seafloor_points, ii, jj, stride);
        std::vector<double> x(ii.size()), y(jj.size()), h;
        for (std::size_t a = 0; a < ii.size(); ++a) { x[a] = static_cast<double>(plo[0]) + ii[a] * static_cast<double>(dx[0]); }
        for (std::size_t b = 0; b < jj.size(); ++b) { y[b] = static_cast<double>(plo[1]) + jj[b] * static_cast<double>(dx[1]); }
        // MoorDyn-C reads the ticks as float: at large coordinates (a UTM northing) neighbouring ticks could become equal
        for (const auto* t : {&x, &y}) {
            for (std::size_t a = 0; a + 1 < t->size(); ++a) {
                if (!(static_cast<float>((*t)[a+1]) > static_cast<float>((*t)[a]))) {
                    Abort("conductors." + s.name + ": with ground_contact the seafloor's grid points " + std::to_string((*t)[a]) + " and " +
                          std::to_string((*t)[a+1]) + " m are equal in single precision, as MoorDyn-C reads them: shift geometry.prob_lo "
                          "towards the origin");
                }
            }
        }
        if (m_surface) {
            // the surface ERF gave, bilinear between its nodes, as the clearances are measured
            std::vector<Real> pos, hr;
            for (const double xa : x) { for (const double yb : y) { pos.insert(pos.end(), {static_cast<Real>(xa), static_cast<Real>(yb), Real(0.0)}); } }
            ground_heights(z_phys_nd, geom, pos, hr);
            h.assign(hr.begin(), hr.end());
        } else if (z_phys_nd == nullptr) {
            h.assign(x.size() * y.size(), static_cast<double>(geom.ProbLo(2)));
        } else {
            ground_at_nodes(*z_phys_nd, geom, ii, jj, h);
        }
        double lowest = 0.0;
        const std::size_t missing = erf_conductors::fill_missing_heights(h, lowest);
        if (missing == h.size()) {
            Abort("conductors." + s.name + ": with ground_contact no terrain node under the line lies on the grids of the anchor level " +
                  std::to_string(m_anchor));
        }
        // MoorDyn's contact acts on the node, the conductor's axis: the seafloor is the terrain raised by the
        // conductor's radius, so that its surface rests on the ground and its axis stays above it
        const double radius = 0.5 * static_cast<double>(s.diameter);
        for (double& v : h) { v += radius; }
        const std::string file = erf_conductors::seafloor_file(m_in.diagnostics_dir + "/" + s.name + ".moordyn.txt");
        if (ParallelDescriptor::IOProcessor()) {
            UtilCreateDirectory(m_in.diagnostics_dir, 0755);
            std::ofstream out(file, std::ios::trunc);
            out << erf_conductors::seafloor_text(x, y, h, static_cast<double>(m_in.surface_offset));
            if (!out) { Abort("conductors." + s.name + ": cannot write the seafloor file '" + file + "'"); }
        }
        Print() << "conductors." << s.name << ": the ground under the line, " << x.size() << " x " << y.size() << " terrain nodes of level "
                << m_anchor << (stride > 1 ? " (every " + std::to_string(stride) + "th node)" : std::string()) << " raised by the conductor's radius, "
                << "is MoorDyn's seafloor (" << file << ")";
        if (missing > 0) { Print() << "; " << missing << " node(s) off the level's grids take the lowest height, " << lowest << " m"; }
        Print() << "\n";
    }
}

void
Conductors::build_ground_log ()
{
    m_ground_log = erf_conductors::GroundContactLog();
    m_ground_span.assign(m_lines.size(), {});
    if (!m_in.ground_contact) { return; }
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& c = *m_lines[i];
        for (int k = 0; k < c.num_spans(); ++k) {
            const std::string name = (c.num_spans() == 1) ? c.name() : c.name() + "_span" + std::to_string(k + 1);
            m_ground_span[i].push_back(m_ground_log.add(name, static_cast<int>(c.span_num_nodes(k))));
        }
    }
}

void
Conductors::check_ground (double t)
{
    if (m_ground_log.empty()) { return; }
    int printed = 0, more = 0;
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& c = *m_lines[i];
        for (int k = 0; k < c.num_spans(); ++k) {
            const int on = c.nodes_on_ground(k);
            const std::size_t id = m_ground_span[i][static_cast<std::size_t>(k)];
            if (!m_ground_log.record(id, on, t)) { continue; }
            if (printed < 5) {
                Print() << "conductors: " << m_ground_log.span(id).name << " is on the ground at t = " << std::setprecision(10) << t
                        << " s (" << on << " of its " << m_ground_log.span(id).nodes << " nodes within one diameter of the terrain)\n";
                ++printed;
            } else {
                ++more;
            }
        }
    }
    if (more > 0) { Print() << "conductors: " << more << " more span(s) on the ground at t = " << t << " s (" << m_in.diagnostics_dir << "/ground_contact.csv)\n"; }
}

void
Conductors::build_capacities ()
{
    m_cap = erf_conductors::CapacityMonitor();
    m_cap_span.assign(m_lines.size(), {});
    m_cap_string.assign(m_lines.size(), {});
    m_cap_hardware.assign(m_lines.size(), {});
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const LineInputs& s = m_placed[i];
        const ConductorLine& c = *m_lines[i];
        m_cap_span[i].assign(static_cast<std::size_t>(c.num_spans()), no_component);
        m_cap_string[i].assign(static_cast<std::size_t>(c.num_insulators()), no_component);
        m_cap_hardware[i].assign(static_cast<std::size_t>(c.num_spans() + 1), no_component);
        if (s.rated_breaking_strength > 0.0) {
            for (int k = 0; k < c.num_spans(); ++k) {
                const std::string name = (c.num_spans() == 1) ? s.name : s.name + "_span" + std::to_string(k + 1);
                m_cap_span[i][static_cast<std::size_t>(k)] = m_cap.add(erf_conductors::ComponentKind::Conductor, name);
            }
        }
        if (s.insulator_rated_load > 0.0) {
            for (int j = 0; j < c.num_insulators(); ++j) {
                m_cap_string[i][static_cast<std::size_t>(j)] =
                    m_cap.add(erf_conductors::ComponentKind::Insulator, s.name + "_string" + std::to_string(j + 1));
            }
        }
        if (s.hardware_rated_load > 0.0) {
            for (int a = 0; a <= c.num_spans(); ++a) {
                const std::string where = (a == 0) ? "end_a" : (a == c.num_spans() ? "end_b" : "tower" + std::to_string(a));
                m_cap_hardware[i][static_cast<std::size_t>(a)] =
                    m_cap.add(erf_conductors::ComponentKind::Hardware, s.name + "_" + where);
            }
        }
    }
    m_cap_footing.assign(m_towers.size(), {{no_component, no_component}});
    m_cap_member.assign(m_towers.size(), {});
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        const auto& type = m_towers[t].type();
        const std::string& n = m_towers[t].name();
        if (type.allowable_uplift > 0.0) {
            m_cap_footing[t][0] = m_cap.add(erf_conductors::ComponentKind::FootingUplift, n + "_footing_uplift");
        }
        if (type.allowable_compression > 0.0) {
            m_cap_footing[t][1] = m_cap.add(erf_conductors::ComponentKind::FootingCompression, n + "_footing_compression");
        }
        const erf_towers::FrameTower* fr = frame_tower(t);
        if (fr && fr->has_member_checks()) {
            for (const auto& m : fr->frame().inputs().members) {
                m_cap_member[t].push_back(m_cap.add(erf_conductors::ComponentKind::Member, n + "_m" + std::to_string(m.id)));
            }
        }
    }
    if (m_in.capacity_check_start > Real(0.0) && m_cap.empty()) {
        Abort("conductors.capacity_check_start needs a capacity to check: a line's rated_breaking_strength, "
              "insulator_rated_load or hardware_rated_load, a tower type's allowable_uplift or allowable_compression, "
              "or a frame tower's member design data");
    }
    if (m_in.capacity_check_interval > Real(0.0) && m_cap.empty()) {
        Abort("conductors.capacity_check_interval needs a capacity to check: a line's rated_breaking_strength, "
              "insulator_rated_load or hardware_rated_load, a tower type's allowable_uplift or allowable_compression, "
              "or a frame tower's member design data");
    }
    if (m_in.failure_stop && m_cap.empty()) {
        Abort("conductors.failure_stop = true needs a capacity to check: a line's rated_breaking_strength, "
              "insulator_rated_load or hardware_rated_load, a tower type's allowable_uplift or allowable_compression, "
              "or a frame tower's member design data");
    }
    if (m_in.failure_break) {
        bool any = false;
        for (std::size_t i = 0; i < m_lines.size() && !any; ++i) {
            auto has = [] (const std::vector<std::size_t>& ids) {
                return std::any_of(ids.begin(), ids.end(), [] (std::size_t id) { return id != no_component; });
            };
            any = has(m_cap_span[i]) || has(m_cap_string[i]) || has(m_cap_hardware[i]);
        }
        bool tower_any = false;
        for (std::size_t t = 0; t < m_towers.size() && !tower_any; ++t) {
            tower_any = m_cap_footing[t][0] != no_component || m_cap_footing[t][1] != no_component || !m_cap_member[t].empty();
        }
        if (m_in.tower_release_on() && !tower_any) {
            Abort("conductors.tower_failure = release needs a tower's capacity to check: a tower type's allowable_uplift or "
                  "allowable_compression, or a frame tower's member design data");
        }
        if (!any && !(m_in.tower_release_on() && tower_any)) {
            Abort("conductors.failure_break = true needs a line's capacity to check: a line's rated_breaking_strength, "
                  "insulator_rated_load or hardware_rated_load (a tower's footings and members release nothing without "
                  "conductors.tower_failure = release)");
        }
    }
    if (!m_cap.empty()) {
        Print() << "conductors: " << m_cap.size() << " component(s) checked against their capacities after every coupling step"
                << (m_in.failure_stop ? "; the first exceedance stops the run" : "")
                << (m_in.failure_break ? "; a line's component over its capacity lets go of the line (breaks.dat)" : "")
                << (m_in.tower_release_on() ? "; a tower over a footing's or member's capacity lets go of its lines (tower_failures.dat)" : "")
                << (m_in.capacity_check_start > Real(0.0) ? "; checked from t = " +
                        std::to_string(static_cast<double>(m_in.capacity_check_start)) + " s" : std::string())
                << (m_in.capacity_check_interval > Real(0.0) ? "; checked inside each step, at most " +
                        std::to_string(static_cast<double>(m_in.capacity_check_interval)) + " s apart" : std::string())
                << " (" << m_in.diagnostics_dir << "/capacities.csv, failures.dat)\n";
    }
}

void
Conductors::place_intensity_points (const MultiFab* z_phys_nd, const Geometry& geom)
{
    m_im_place.clear();
    m_im_span.assign(m_placed.size(), {});
    m_im_attach.assign(m_placed.size(), {});
    m_im_tower.clear();
    if (!m_in.intensity_on()) { return; }
    for (std::size_t i = 0; i < m_placed.size(); ++i) {
        const LineInputs& s = m_placed[i];
        const int ns = s.num_spans();
        for (int k = 0; k < ns; ++k) {
            const auto& a = s.point(k);
            const auto& b = s.point(k + 1);
            m_im_span[i].push_back(m_im_place.size());
            m_im_place.push_back({(ns == 1) ? s.name : s.name + "_span" + std::to_string(k + 1),
                                  {{Real(0.5) * (a[0] + b[0]), Real(0.5) * (a[1] + b[1]), Real(0.0)}}});
        }
        for (int a = 0; a <= ns; ++a) {
            const auto& p = s.point(a);
            const std::string where = (a == 0) ? "end_a" : (a == ns ? "end_b" : "tower" + std::to_string(a));
            m_im_attach[i].push_back(m_im_place.size());
            m_im_place.push_back({s.name + "_" + where, {{p[0], p[1], Real(0.0)}}});
        }
    }
    for (const auto& t : m_towers) {
        m_im_tower.push_back(m_im_place.size());
        m_im_place.push_back({"tower_" + t.name(), {{t.base()[0], t.base()[1], Real(0.0)}}});
    }
    // a line named like another's span or attachment, or like a tower's point, would share a point's name
    for (std::size_t p = 0; p < m_im_place.size(); ++p) {
        for (std::size_t q = 0; q < p; ++q) {
            if (m_im_place[p].name == m_im_place[q].name) {
                Abort("conductors.intensity_measure = wind: two intensity points are named '" + m_im_place[p].name + "': rename a "
                      "line in conductors.lines so that its name is not another line's span or attachment (<line>_span<k>, "
                      "<line>_end_a, <line>_end_b, <line>_tower<j>) nor tower_<a tower's name>");
            }
        }
    }
    // each point at intensity_height above the ground under it
    std::vector<Real> pos, h;
    for (const auto& p : m_im_place) { pos.insert(pos.end(), {p.pos[0], p.pos[1], p.pos[2]}); }
    ground_heights(z_phys_nd, geom, pos, h);
    for (std::size_t p = 0; p < m_im_place.size(); ++p) { m_im_place[p].pos[2] = h[p] + m_in.intensity_height; }
}

void
Conductors::build_intensity ()
{
    m_im = erf_conductors::IntensityRecorder();
    if (!m_in.intensity_on()) { return; }
    if (m_cap.empty()) {
        Abort("conductors.intensity_measure = wind needs a capacity to check: a line's rated_breaking_strength, "
              "insulator_rated_load or hardware_rated_load, a tower type's allowable_uplift or allowable_compression, "
              "or a frame tower's member design data");
    }
    const bool with_k = m_keqn && !m_in.has_prescribed_velocity;
    const std::string err = m_im.configure(static_cast<double>(m_in.intensity_height),
                                           static_cast<double>(m_in.intensity_averaging_time), with_k);
    m_im.set_maximum_start(m_in.check_start_time());
    if (!err.empty()) { Abort(err); }
    for (const auto& p : m_im_place) {
        m_im.add_point(p.name, static_cast<double>(p.pos[0]), static_cast<double>(p.pos[1]), static_cast<double>(p.pos[2]));
    }
    m_im.components(m_cap.size());
    auto link = [&] (std::size_t id, std::size_t place) { if (id != no_component) { m_im.link(id, place); } };
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const int ns = m_lines[i]->num_spans();
        for (int k = 0; k < ns; ++k) { link(m_cap_span[i][static_cast<std::size_t>(k)], m_im_span[i][static_cast<std::size_t>(k)]); }
        // string j hangs at attachment j + 1
        for (std::size_t j = 0; j < m_cap_string[i].size(); ++j) { link(m_cap_string[i][j], m_im_attach[i][j + 1]); }
        for (int a = 0; a <= ns; ++a) { link(m_cap_hardware[i][static_cast<std::size_t>(a)], m_im_attach[i][static_cast<std::size_t>(a)]); }
    }
    for (std::size_t t = 0; t < m_towers.size(); ++t) {
        link(m_cap_footing[t][0], m_im_tower[t]);
        link(m_cap_footing[t][1], m_im_tower[t]);
        for (const std::size_t id : m_cap_member[t]) { link(id, m_im_tower[t]); }
    }
    Print() << "conductors: the wind at " << m_in.intensity_height << " m above the ground, averaged over "
            << m_in.intensity_averaging_time << " s, kept at " << m_im.num_points() << " point(s) beside the components' peaks"
            << (with_k ? ", with the RANS k" : "") << " (" << m_in.diagnostics_dir << "/demand_table.csv, intensity.csv)\n";
}

void
Conductors::sample_intensity (double time, double dt, const MultiFab& U, const MultiFab& V, const MultiFab& W,
                              const MultiFab* z_phys_nd, const Geometry& geom, const MultiFab* cons)
{
    if (!m_in.intensity_on()) { return; }
    const std::size_t np = m_im.num_points();
    std::vector<erf_conductors::IntensitySample> s(np);
    if (m_in.has_prescribed_velocity) {
        for (auto& v : s) { v.u = static_cast<double>(m_in.prescribed_velocity[0]); v.v = static_cast<double>(m_in.prescribed_velocity[1]); }
    } else {
        std::vector<Real> pos, uvw;
        for (std::size_t p = 0; p < np; ++p) {
            const auto& q = m_im.point(p);
            pos.insert(pos.end(), {static_cast<Real>(q.x), static_cast<Real>(q.y), static_cast<Real>(q.z)});
        }
        std::string outside;
        if (!erf_actuator::points_covered_by(U.boxArray(), geom, pos, coverage_reach(geom, Real(0.0)), outside,
                                             (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Footprint)) {
            Abort("conductors.intensity_measure = wind: the intensity point " + outside + " (conductors.intensity_height above "
                  "the ground under a span's middle, an attachment or a tower) is not covered, with the cells around it, by the "
                  "grids of the anchor level " + std::to_string(m_anchor) + "; refine down to the ground under the lines or lower "
                  "conductors.anchor_level");
        }
        erf_actuator::sample_velocity(U, V, W, z_phys_nd, geom, pos, uvw);
        std::vector<double> k;
        if (m_im.with_k()) {
            if (cons == nullptr) { Abort("Conductors::sample_intensity: the k-equation RANS's k needs the conserved state"); }
            k = sample_k(pos, *cons, z_phys_nd, geom);
        }
        for (std::size_t p = 0; p < np; ++p) {
            s[p].u = static_cast<double>(uvw[3*p]);
            s[p].v = static_cast<double>(uvw[3*p+1]);
            if (m_im.with_k()) {
                if (std::isnan(k[p])) {
                    Abort("conductors: at the intensity point " + m_im.point(p).name + " the density is not positive or rho k is not finite");
                }
                s[p].k = k[p];
            }
        }
    }
    m_im.sample(s, dt, time + dt);
}

void
Conductors::record_capacity (std::size_t id, double demand, double capacity, double t, std::vector<std::size_t>& fresh)
{
    const auto& c = m_cap.component(id);
    const bool was_seen = c.seen;
    const double before = c.peak_ratio;
    const bool first = m_cap.record(id, demand, capacity, t);
    if (m_in.intensity_on()) {
        if (!was_seen || m_cap.component(id).peak_ratio > before) { m_im.at_peak(id); }
        if (first) { m_im.at_first(id); }
    }
    if (first) { fresh.push_back(id); }
}

void
Conductors::write_intensity () const
{
    if (!m_in.intensity_on() || !ParallelDescriptor::IOProcessor()) { return; }
    m_im.write_demand_table(m_in.diagnostics_dir + "/demand_table.csv", m_cap);
    m_im.write_points(m_in.diagnostics_dir + "/intensity.csv");
}

void
Conductors::check_line_capacities (std::size_t i, double t, std::vector<std::size_t>& fresh)
{
    // (nothing is checked before capacity_check_start: no record, no exceedance, no release)
    if (m_cap.empty() || t < m_in.check_start_time()) { return; }
    const LineInputs& s = m_placed[i];
    const ConductorLine& c = *m_lines[i];
    auto record = [&] (std::size_t id, double demand, double capacity) {
        if (id != no_component) { record_capacity(id, demand, capacity, t, fresh); }
    };
    for (int k = 0; k < c.num_spans(); ++k) {
        record(m_cap_span[i][static_cast<std::size_t>(k)], static_cast<double>(c.max_tension(k)),
               static_cast<double>(s.rated_breaking_strength));
    }
    for (int j = 0; j < c.num_insulators(); ++j) {
        record(m_cap_string[i][static_cast<std::size_t>(j)], static_cast<double>(c.insulator_tension(j)),
               static_cast<double>(s.insulator_rated_load));
    }
    if (s.hardware_rated_load > 0.0) {
        auto mag = [] (const std::array<Real,3>& f) {
            return std::sqrt(static_cast<double>(f[0]) * f[0] + static_cast<double>(f[1]) * f[1] + static_cast<double>(f[2]) * f[2]);
        };
        const int ns = c.num_spans();
        for (int a = 0; a <= ns; ++a) {
            const double demand = (a == 0) ? mag(c.end_force(0)) : (a == ns ? mag(c.end_force(1)) : mag(c.tower_force(a - 1)));
            record(m_cap_hardware[i][static_cast<std::size_t>(a)], demand, static_cast<double>(s.hardware_rated_load));
        }
    }
}

void
Conductors::check_tower_capacities (std::size_t tw, double t, std::vector<std::size_t>& fresh)
{
    if (m_cap.empty() || t < m_in.check_start_time()) { return; }
    auto record = [&] (std::size_t id, double demand, double capacity) {
        if (id != no_component) { record_capacity(id, demand, capacity, t, fresh); }
    };
    const auto& type = m_towers[tw].type();
    if (m_cap_footing[tw][0] != no_component || m_cap_footing[tw][1] != no_component) {
        erf_towers::FoundationLoad L;
        if (m_models[tw]) {
            L = tower_foundation(tw);
        } else {
            // a tower that stands still holds the lines' pull from the step's start: load a copy with their pull now
            erf_towers::Tower copy = m_towers[tw];
            std::vector<std::array<Real,3>> force, at;
            tower_line_loads(tw, force, at);
            copy.set_line_loads(force, at);
            L = copy.foundation();
        }
        record(m_cap_footing[tw][0], static_cast<double>(L.max_uplift), static_cast<double>(type.allowable_uplift));
        record(m_cap_footing[tw][1], static_cast<double>(L.max_compression), static_cast<double>(type.allowable_compression));
    }
    if (!m_cap_member[tw].empty()) {
        const auto checks = member_checks(tw);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(checks.size() == m_cap_member[tw].size(),
                                         "Conductors::check_tower_capacities: one check per member");
        for (std::size_t m = 0; m < checks.size(); ++m) {
            if (!(checks[m].tension_capacity > 0.0 && checks[m].compression_capacity > 0.0)) {
                // EN 1993-1-2 leaves no strength at 1200 C, which the tower inputs refuse; a fire coupling heating the
                // members must decide how such a member is reported before it lets them reach it
                Abort("conductors: member " + std::to_string(checks[m].member) + " of tower " + m_towers[tw].name() +
                      " has no design strength (its steel at 1200 C or above), so its capacity cannot be checked");
            }
            double demand = 0.0, capacity = 0.0;
            erf_conductors::member_demand(checks[m].tension, checks[m].compression, checks[m].tension_capacity,
                                          checks[m].compression_capacity, demand, capacity);
            record(m_cap_member[tw][m], demand, capacity);
        }
    }
}

void
Conductors::report_failures (const std::vector<std::size_t>& fresh)
{
    if ((m_in.failure_stop || m_in.failure_break) && !m_cap.empty()) {
        // every rank steps its own copy of the lines; the I/O rank's decision to stop is everyone's, so that no
        // rank goes on into ERF's next collective while another stops (and with failure_break, so that no rank
        // goes on with a line whole that another released)
        int n = static_cast<int>(fresh.size());
        ParallelDescriptor::Bcast(&n, 1, ParallelDescriptor::IOProcessorNumber());
        if ((n > 0) != !fresh.empty()) {
            Abort("conductors: the ranks disagree on whether a capacity was exceeded at this step (their copies of the "
                  "lines differ)");
        }
    }
    if (fresh.empty()) { return; }
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream out;
        if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/failures.dat", false)) {
            out << erf_conductors::CapacityMonitor::failure_log_header() << "\n";
        }
        for (const std::size_t id : fresh) { out << m_cap.failure_row(id) << "\n"; }
        if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/failures.dat'"); }
        m_cap.write_table(m_in.diagnostics_dir + "/capacities.csv");
    }
    write_intensity();
    // a few lines a step on the console (a frame tower can have dozens of members over their strength at once);
    // failures.dat has every one
    constexpr std::size_t shown = 5;
    for (std::size_t i = 0; i < fresh.size() && i < shown; ++i) {
        const auto& c = m_cap.component(fresh[i]);
        Print() << "conductors: CAPACITY EXCEEDED at t = " << std::setprecision(10) << c.first_time << " s: "
                << erf_conductors::kind_name(c.kind) << " " << c.name << " demand " << c.first_demand << " N > capacity "
                << c.first_capacity << " N (ratio " << c.first_demand / c.first_capacity << ")\n";
    }
    if (fresh.size() > shown) {
        Print() << "conductors: and " << fresh.size() - shown << " more component(s) first over their capacity in this step ("
                << m_in.diagnostics_dir << "/failures.dat)\n";
    }
    if (m_in.failure_stop) {
        // the earliest of this step's exceedances (fresh is in time order): one restored from a checkpoint never stops a run
        const auto& c = m_cap.component(fresh.front());
        ParallelDescriptor::Barrier();
        std::ostringstream msg;
        msg << std::setprecision(10) << "conductors.failure_stop: the first capacity exceedance, " << erf_conductors::kind_name(c.kind)
            << " " << c.name << " at t = " << c.first_time << " s (demand " << c.first_demand << " N, capacity " << c.first_capacity
            << " N); see " << m_in.diagnostics_dir << "/failures.dat";
        Abort(msg.str());
    }
}

int
Conductors::capacity_check_pieces (double dt) const
{
    const double tau = static_cast<double>(m_in.capacity_check_interval);
    if (!(tau > 0.0)) { return 1; }
    // (the slack is a few of Real's roundings of the interval: 0.01 read into a float is a little below 0.01, and a
    // step of 0.25 s is 25 pieces of it, not 26)
    const double n = std::ceil(dt / tau * (1.0 - 4.0 * static_cast<double>(std::numeric_limits<Real>::epsilon())));
    if (!(n <= static_cast<double>(ConductorInputs_t::max_capacity_checks))) {
        std::ostringstream msg;
        msg << std::setprecision(10) << "conductors.capacity_check_interval = " << tau << " s asks for more than "
            << ConductorInputs_t::max_capacity_checks << " capacity checks in a step of " << dt << " s of the lines' level: raise it";
        Abort(msg.str());
    }
    return std::max(1, static_cast<int>(n));
}

void
Conductors::apply_breaks (const std::vector<std::size_t>& fresh, double t)
{
    if (!m_in.failure_break || fresh.empty()) { return; }
    std::vector<std::pair<std::size_t,int>> spans_now;   // the (line, span) released in this call
    const std::size_t before = m_breaks.size();
    const std::size_t towers_before = m_tower_failures.size();
    for (const std::size_t id : fresh) {
        // the line and the place on it the component is; a tower's footing or member is on no line
        std::size_t line = m_lines.size();
        int index = -1;
        for (std::size_t i = 0; i < m_lines.size() && line == m_lines.size(); ++i) {
            for (const auto* ids : {&m_cap_span[i], &m_cap_string[i], &m_cap_hardware[i]}) {
                const auto it = std::find(ids->begin(), ids->end(), id);
                if (it != ids->end()) { line = i; index = static_cast<int>(it - ids->begin()); break; }
            }
        }
        if (line == m_lines.size()) {
            // a footing or a member: with tower_failure = release its tower fails, once, and lets go of every line on it
            if (!m_in.tower_release_on()) { continue; }
            std::size_t tw = m_towers.size();
            for (std::size_t k = 0; k < m_towers.size() && tw == m_towers.size(); ++k) {
                if (m_cap_footing[k][0] == id || m_cap_footing[k][1] == id ||
                    std::find(m_cap_member[k].begin(), m_cap_member[k].end(), id) != m_cap_member[k].end()) { tw = k; }
            }
            if (tw == m_towers.size() || m_tower_failures.failed(m_towers[tw].name())) { continue; }
            const auto& comp = m_cap.component(id);
            int made = 0;
            for (const auto& [li, j] : m_tower_lines[tw]) {
                ConductorLine& c = *m_lines[li];
                erf_conductors::TowerAttachment a;
                a.strings = c.num_insulators() > 0;
                a.num_spans = c.num_spans();
                a.tower = j;
                if (a.strings) {
                    a.string_attached = c.string_attached(j);
                } else {
                    a.before_attached = c.span_end_attached(j, 1);
                    a.after_attached = c.span_end_attached(j + 1, 0);
                }
                // the tensions where the line lets go, read before any of its releases is made
                const std::vector<erf_conductors::LineRelease> rel = erf_conductors::tower_releases(a);
                std::vector<double> tension;
                for (const erf_conductors::LineRelease& r : rel) {
                    tension.push_back(r.kind == erf_conductors::LineRelease::Kind::SpanEnd
                                          ? static_cast<double>(r.end == 0 ? c.tension_a(r.index) : c.tension_b(r.index))
                                          : static_cast<double>(c.insulator_tension(r.index)));
                }
                for (std::size_t q = 0; q < rel.size(); ++q) {
                    const erf_conductors::LineRelease& r = rel[q];
                    if (r.kind == erf_conductors::LineRelease::Kind::SpanEnd) {
                        // a span the tower lets go of is not released again in this step by its own conductor or hardware
                        spans_now.push_back(std::pair<std::size_t,int>{li, r.index});
                        c.release_span_end(r.index, r.end);
                    } else {
                        c.release_string(r.index);
                    }
                    m_breaks.add(erf_conductors::BreakRecord{t, c.name(), r, comp.name, tension[q]});
                    ++made;
                }
            }
            m_tower_failures.add(erf_conductors::TowerFailure{t, m_towers[tw].name(), comp.name, made});
            continue;
        }
        ConductorLine& c = *m_lines[line];
        erf_conductors::LineEnds e;
        e.strings = c.num_insulators() > 0;
        for (int k = 0; k < c.num_spans(); ++k) {
            e.tension_a.push_back(static_cast<double>(c.tension_a(k)));
            e.tension_b.push_back(static_cast<double>(c.tension_b(k)));
            e.attached_a.push_back(c.span_end_attached(k, 0) ? 1 : 0);
            e.attached_b.push_back(c.span_end_attached(k, 1) ? 1 : 0);
        }
        for (int j = 0; j < c.num_insulators(); ++j) { e.string_attached.push_back(c.string_attached(j) ? 1 : 0); }
        const auto& comp = m_cap.component(id);
        const erf_conductors::BreakDecision d = erf_conductors::decide_break(comp.kind, index, e);
        if (!d.any) { continue; }
        const erf_conductors::LineRelease& r = d.release;
        double tension = 0.0;
        if (r.kind == erf_conductors::LineRelease::Kind::SpanEnd) {
            const std::pair<std::size_t,int> span{line, r.index};
            // already released in this step by an earlier exceedance: its tension has not fallen yet
            if (std::find(spans_now.begin(), spans_now.end(), span) != spans_now.end()) { continue; }
            spans_now.push_back(span);
            tension = (r.end == 0) ? e.tension_a[static_cast<std::size_t>(r.index)] : e.tension_b[static_cast<std::size_t>(r.index)];
            c.release_span_end(r.index, r.end);
        } else {
            tension = static_cast<double>(c.insulator_tension(r.index));
            c.release_string(r.index);
        }
        m_breaks.add(erf_conductors::BreakRecord{t, c.name(), r, comp.name, tension});
    }
    {
        // every rank released its own copy of the lines: the I/O rank's releases must be everyone's (their number and
        // an FNV-1a hash of each one's line, kind, index and end), or the ranks would go on with different lines
        std::array<Long,2> mine{{static_cast<Long>(m_breaks.size() - before), 0}};
        std::uint64_t hash = 1469598103934665603ULL;
        for (std::size_t i = before; i < m_breaks.size(); ++i) {
            const auto& b = m_breaks.record(i);
            const std::string key = b.line + " " + b.release.name() + ";";
            for (const char ch : key) { hash = (hash ^ static_cast<unsigned char>(ch)) * 1099511628211ULL; }
        }
        for (std::size_t i = towers_before; i < m_tower_failures.size(); ++i) {
            const std::string key = "tower " + m_tower_failures.record(i).tower + ";";
            for (const char ch : key) { hash = (hash ^ static_cast<unsigned char>(ch)) * 1099511628211ULL; }
        }
        mine[0] += static_cast<Long>(m_tower_failures.size() - towers_before);
        mine[1] = static_cast<Long>(hash & 0x7fffffffffffffffULL);
        std::array<Long,2> theirs = mine;
        ParallelDescriptor::Bcast(theirs.data(), 2, ParallelDescriptor::IOProcessorNumber());
        if (theirs != mine) {
            Abort("conductors.failure_break: the ranks disagree on the releases made at this step (their copies of the lines differ)");
        }
    }
    if (m_tower_failures.size() > towers_before) {
        if (ParallelDescriptor::IOProcessor()) {
            std::ofstream out;
            if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/tower_failures.dat", false)) {
                out << erf_conductors::TowerFailureLog::log_header() << "\n";
            }
            for (std::size_t i = towers_before; i < m_tower_failures.size(); ++i) { out << m_tower_failures.log_row(i) << "\n"; }
            if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/tower_failures.dat'"); }
        }
        for (std::size_t i = towers_before; i < m_tower_failures.size(); ++i) {
            const auto& f = m_tower_failures.record(i);
            Print() << "conductors: TOWER FAILED at t = " << std::setprecision(10) << f.time << " s: " << f.tower << " (" << f.component
                    << " over its capacity) lets go of its lines, " << f.releases << " release(s)\n";
        }
    }
    if (m_breaks.size() == before) { return; }
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream out;
        if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/breaks.dat", false)) {
            out << erf_conductors::BreakLog::log_header() << "\n";
        }
        for (std::size_t i = before; i < m_breaks.size(); ++i) { out << m_breaks.log_row(i) << "\n"; }
        if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/breaks.dat'"); }
    }
    for (std::size_t i = before; i < m_breaks.size(); ++i) {
        const auto& b = m_breaks.record(i);
        Print() << "conductors: LINE RELEASED at t = " << std::setprecision(10) << b.time << " s: " << b.line << " lets go at "
                << b.release.name() << " (" << b.component << " over its capacity; tension there " << b.tension << " N)\n";
    }
}

void
Conductors::write_towers (double time, bool first) const
{
    if (m_towers.empty() || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    const bool header = erf_actuator::open_log(out, m_in.diagnostics_dir + "/towers.dat", first);
    if (header) {
        out << "time";
        for (std::size_t ti = 0; ti < m_towers.size(); ++ti) {
            const auto& t = m_towers[ti];
            const std::string& n = t.name();
            for (const char* c : {"_drag_Fx", "_drag_Fy", "_drag_Fz", "_line_Fx", "_line_Fy", "_line_Fz", "_shear", "_overturning",
                                  "_vertical", "_max_compression", "_max_uplift", "_over"}) { out << " " << n << c; }
            if (t.type().moves()) { out << " " << n << "_arm_dx " << n << "_arm_dy"; }
            if (m_member_stats[ti]) { out << " " << n << "_utilisation " << n << "_member"; }
        }
        out << "\n";
    }
    out << std::setprecision(10) << time;
    for (std::size_t ti = 0; ti < m_towers.size(); ++ti) {
        const auto& t = m_towers[ti];
        const auto D = t.total_force();
        const auto& F = t.line_force();
        const auto L = tower_foundation(ti);
        out << " " << D[0] << " " << D[1] << " " << D[2] << " " << F[0] << " " << F[1] << " " << F[2] << " " << L.shear << " "
            << L.overturning << " " << L.vertical << " " << L.max_compression << " " << L.max_uplift << " " << (L.over_allowable ? 1 : 0);
        if (t.type().moves()) {
            const auto x = arm_displacement(ti);
            out << " " << x[0] << " " << x[1];
        }
        if (m_member_stats[ti]) {
            const auto g = governing(member_checks(ti));
            out << " " << g.first << " " << g.second;
        }
    }
    out << "\n";
}

std::string
Conductors::place_transformers (const MultiFab* z_phys_nd, const Geometry& geom)
{
    if (m_in.transformers.empty()) { return std::string(); }
    std::vector<Real> pos;
    for (const auto& t : m_in.transformers) {
        for (int d = 0; d < 2; ++d) {
            if (t.position[d] < geom.ProbLo(d) || t.position[d] > geom.ProbHi(d)) {
                Abort("conductors." + t.name + ".position (" + std::to_string(t.position[0]) + ", " +
                      std::to_string(t.position[1]) + ") lies outside the domain");
            }
        }
        pos.insert(pos.end(), {t.position[0], t.position[1], Real(0.0)});
    }
    std::vector<Real> h;
    ground_heights(z_phys_nd, geom, pos, h);
    m_transformers.clear();
    for (std::size_t t = 0; t < m_in.transformers.size(); ++t) { m_transformers.emplace_back(m_in.transformers[t], h[t]); }
    return erf_conductors::attach_line_ends(m_transformers, m_placed);
}

void
Conductors::add_transformer_stats ()
{
    m_tstats.clear();
    for (const Transformer& t : m_transformers) {
        const std::string name = "transformer_" + t.name();
        m_tstats.emplace_back(name, m_in.diagnostics_dir + "/" + name,
                              std::vector<std::string>{"horizontal_force", "overturning_moment", "over_allowable", "clearance", "clash"});
    }
}

void
Conductors::measure_transformers ()
{
    m_tload.resize(m_transformers.size());
    m_tclear.resize(m_transformers.size());
    std::vector<std::vector<Real>> paths;
    for (const auto& span : m_lines) { paths.push_back(span->conductor_path()); }
    for (std::size_t t = 0; t < m_transformers.size(); ++t) {
        const Transformer& tr = m_transformers[t];
        std::vector<std::array<Real,3>> at, force;
        for (const auto& e : tr.ends()) {
            const LineInputs& s = m_placed[e.line];
            at.push_back(e.end == 0 ? s.end_a : s.end_b);
            force.push_back(m_lines[e.line]->end_force(e.end));
        }
        m_tload[t] = tr.load(at, force);
        // every conductor, the ones ending on it as well: their ends clear the top by their standoff
        erf_conductors::Closest best;
        for (const auto& P : paths) {
            const erf_conductors::Closest c = erf_conductors::closest_polyline_box(P, tr.box_lo(), tr.box_hi());
            if (c.distance < best.distance) { best = c; }
        }
        m_tclear[t] = best;
    }
}

void
Conductors::write_transformers (double time, bool first) const
{
    if (m_transformers.empty() || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    const bool header = erf_actuator::open_log(out, m_in.diagnostics_dir + "/transformers.dat", first);
    if (header) {
        out << "time";
        for (const Transformer& t : m_transformers) {
            const std::string& n = t.name();
            out << " " << n << "_Fx " << n << "_Fy " << n << "_Fz " << n << "_Fh " << n << "_Mx " << n << "_My " << n << "_Mh "
                << n << "_over " << n << "_clearance " << n << "_clash";
        }
        out << "\n";
    }
    out << std::setprecision(10) << time;
    for (std::size_t t = 0; t < m_transformers.size(); ++t) {
        const auto& L = m_tload[t];
        out << " " << L.force[0] << " " << L.force[1] << " " << L.force[2] << " " << L.horizontal_force << " " << L.moment[0]
            << " " << L.moment[1] << " " << L.overturning_moment << " " << (L.over_allowable ? 1 : 0) << " " << m_tclear[t].distance
            << " " << (m_tclear[t].distance < m_in.flashover_distance ? 1 : 0);
    }
    out << "\n";
}

void
Conductors::add_stats (const LineInputs& s)
{
    std::vector<erf_actuator::RunningStats> st;
    for (int k = 0; k < s.num_spans(); ++k) {
        st.emplace_back(s.span_name(k), s.span_root(k),
                        std::vector<std::string>{"swing_deg", "mid_offset", "tension_a", "tension_b", "max_tension",
                                                 "min_clearance", "drag_normal"});
        // a checkpoint may list drag_y, the ERF-frame y drag, where drag_normal stands: the same quantity (to 1e-6)
        // only for a span along +x, so its statistics continue there and start afresh elsewhere
        st.back().renamed_from("drag_y", "drag_normal", erf_conductors::along_plus_x(s.point(k), s.point(k + 1)));
    }
    if (s.has_insulators()) {
        std::vector<std::string> q;
        for (std::size_t j = 0; j < s.towers.size(); ++j) {
            const std::string t = "t" + std::to_string(j + 1);
            q.insert(q.end(), {t + "_swing_deg", t + "_across_deg", t + "_tension"});
        }
        st.emplace_back(s.name + "_insulators", s.output_root + "_insulators", q);
    }
    m_stats.push_back(std::move(st));
    if (m_in.gusts_on()) {
        std::vector<std::string> q;
        for (int k = 0; k < s.num_spans(); ++k) {
            const std::string sp = "span" + std::to_string(k + 1);
            q.insert(q.end(), {sp + "_wind", sp + "_normal_wind", sp + "_k"});
        }
        m_gust_stats.emplace_back(s.name + "_gusts", s.output_root + "_gusts", q);
    }
}

void
Conductors::add_pair_stats ()
{
    m_pairs.clear();
    m_pair_stats.clear();
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        for (std::size_t j = i + 1; j < m_lines.size(); ++j) {
            m_pairs.emplace_back(i, j);
            const std::string name = "separation_" + m_lines[i]->name() + "-" + m_lines[j]->name();
            m_pair_stats.emplace_back(name, m_in.diagnostics_dir + "/" + name, std::vector<std::string>{"distance", "clash"});
        }
    }
}

void
Conductors::measure_separation ()
{
    m_sep.resize(m_pairs.size());
    std::vector<std::vector<Real>> paths;
    for (const auto& span : m_lines) { paths.push_back(span->conductor_path()); }
    for (std::size_t p = 0; p < m_pairs.size(); ++p) {
        m_sep[p] = erf_conductors::closest_polylines(paths[m_pairs[p].first], paths[m_pairs[p].second]);
    }
}

void
Conductors::write_separation (double time, bool first) const
{
    if (m_pairs.empty() || !ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    const bool header = erf_actuator::open_log(out, m_in.diagnostics_dir + "/separation.dat", first);
    if (header) {
        out << "time";
        for (const auto& pr : m_pairs) {
            const std::string n = m_lines[pr.first]->name() + "-" + m_lines[pr.second]->name();
            out << " " << n << "_distance " << n << "_x " << n << "_y " << n << "_z " << n << "_clash";
        }
        out << "\n";
    }
    out << std::setprecision(10) << time;
    for (const auto& c : m_sep) {
        out << " " << c.distance;
        for (int d = 0; d < 3; ++d) { out << " " << Real(0.5) * (c.a[d] + c.b[d]); }
        out << " " << (c.distance < m_in.flashover_distance ? 1 : 0);
    }
    out << "\n";
}

std::vector<std::string>
Conductors::log_files () const
{
    std::vector<std::string> f;
    for (const LineInputs& s : m_placed) {
        for (int k = 0; k < s.num_spans(); ++k) { f.push_back(s.span_root(k) + ".dat"); }
        f.push_back(s.output_root + "_nodes.dat");
        if (s.has_insulators()) { f.push_back(s.output_root + "_insulators.dat"); }
    }
    f.push_back(m_in.diagnostics_dir + "/total_load.dat");
    f.push_back(m_in.diagnostics_dir + "/separation.dat");
    f.push_back(m_in.diagnostics_dir + "/transformers.dat");
    f.push_back(m_in.diagnostics_dir + "/coupling.dat");
    f.push_back(m_in.diagnostics_dir + "/failures.dat");
    f.push_back(m_in.diagnostics_dir + "/breaks.dat");
    f.push_back(m_in.diagnostics_dir + "/tower_failures.dat");
    if (m_thermal) { f.push_back(m_thermal->log_file()); }
    if (m_thermal && m_thermal->rates()) { f.push_back(m_thermal->rating_log_file()); }
    if (m_tower_thermal) { for (const std::string& t : m_tower_thermal->log_files()) { f.push_back(t); } }
    return f;
}

void
Conductors::restore (const std::string& dir)
{
    // the state file: "step = ", "time = ", "clock_offset = ", "surface_offset = " and "coupling_logged = "
    // (both absent in older checkpoints), one "line <name> <nodes>" record per line, in input order, a
    // "tower_forms_version <v>" marker and one "tower_forms <tower> <d> <a> <p>" record per tower (absent in older
    // checkpoints), and one "geometry" record per line (absent in older checkpoints)
    Vector<char> chars;
    ParallelDescriptor::ReadAndBcastFile(dir + "/state", chars);
    std::istringstream in(std::string(chars.dataPtr(), chars.size()));
    std::string line;
    bool have_step = false, have_time = false, have_t0 = false;
    double saved_offset = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::pair<std::string,unsigned>> saved;
    std::map<std::string,std::array<int,3>> saved_forms;
    bool forms_recorded = false;
    int forms_version = 0;   // 1: the rectangular cross-arm's drag nodes; 2: the tapering face's (arm_outside_shaft)
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        std::string key, eq;
        if (!(ls >> key)) { continue; }
        if (key == "step") {
            if (!(ls >> eq >> m_step) || eq != "=") { Abort("malformed step line in '" + dir + "/state'"); }
            have_step = true;
        } else if (key == "time") {
            if (!(ls >> eq >> m_time) || eq != "=") { Abort("malformed time line in '" + dir + "/state'"); }
            have_time = true;
        } else if (key == "clock_offset") {
            if (!(ls >> eq >> m_t0) || eq != "=") { Abort("malformed clock_offset line in '" + dir + "/state'"); }
            have_t0 = true;
        } else if (key == "surface_offset") {
            if (!(ls >> eq >> saved_offset) || eq != "=") { Abort("malformed surface_offset line in '" + dir + "/state'"); }
        } else if (key == "coupling_logged") {   // absent in older checkpoints: the count starts afresh
            if (!(ls >> eq >> m_coupling_logged_iterations >> m_coupling_logged_unconverged) || eq != "=") {
                Abort("malformed coupling_logged line in '" + dir + "/state'");
            }
        } else if (key == "line" || key == "span") {   // "span" is read as the same record
            std::string name;
            unsigned nodes = 0;
            if (!(ls >> name >> nodes)) { Abort("malformed " + key + " line in '" + dir + "/state'"); }
            saved.emplace_back(name, nodes);
        } else if (key == "tower_forms_version") {   // absent in older checkpoints, which had the earlier forms
            forms_recorded = true;
            if (!(ls >> forms_version) || forms_version < 1) { Abort("malformed tower_forms_version line in '" + dir + "/state'"); }
        } else if (key == "tower_forms") {
            std::string name;
            std::array<int,3> f{{0, 0, 0}};
            if (!(ls >> name >> f[0] >> f[1] >> f[2])) { Abort("malformed tower_forms line in '" + dir + "/state'"); }
            saved_forms[name] = f;
        } else if (key == "geometry") {
            // absent in older checkpoints; the line's nodes restart where they were, so its points and
            // lengths must be those they hung from
            std::string name;
            int spans = 0;
            if (!(ls >> name >> spans) || spans < 1) { Abort("malformed geometry line in '" + dir + "/state'"); }
            std::vector<double> v(static_cast<std::size_t>(3 * (spans + 1) + spans + 1));
            for (auto& x : v) { if (!(ls >> x)) { Abort("malformed geometry line in '" + dir + "/state'"); } }
            for (const LineInputs& s : m_placed) {
                if (s.name != name || s.num_spans() != spans) { continue; }
                std::vector<double> now;
                for (int k = 0; k <= spans; ++k) { for (int d = 0; d < 3; ++d) { now.push_back(static_cast<double>(s.point(k)[d])); } }
                for (const Real L : s.lengths) { now.push_back(static_cast<double>(L)); }
                now.push_back(s.has_insulators() ? static_cast<double>(s.insulator_length) : 0.0);
                for (std::size_t i = 0; i < v.size(); ++i) {
                    // to the precision a Real holds (the checkpoint wrote them in full), with room for a placed
                    // height's terrain and prob_lo terms, which may be far larger than the height itself and be
                    // summed in another order on another build
                    const double tol = 1000.0 * std::numeric_limits<Real>::epsilon() * std::max(1.0, std::abs(v[i]));
                    if (!(std::abs(now[i] - v[i]) <= tol)) {
                        const bool length = i >= static_cast<std::size_t>(3 * (spans + 1));
                        const bool strings = i + 1 == v.size();
                        std::ostringstream was_is;
                        was_is << std::setprecision(17) << v[i] << " and is " << now[i];
                        Abort("the conductor checkpoint '" + dir + "': line " + name + "'s " +
                              (strings ? std::string("insulator_length ")
                                       : (length ? std::string("unstretched length ") : std::string("attachment point coordinate "))) +
                              "was " + was_is.str() + " from the inputs; its nodes restart where they hung, so a restart "
                              "cannot move its points (end_a, end_b, towers), change its lengths (length, stringing_tension, "
                              "insulator_length), or stand them on other ground (the terrain, or another anchor_level's)");
                    }
                }
            }
        }
    }
    if (!have_step || !have_time || !have_t0) {
        Abort("no step count, time or clock offset in the conductor checkpoint '" + dir + "/state'");
    }
    for (const auto& tw : m_towers) {
        const auto it = saved_forms.find(tw.name());
        if (forms_recorded && it == saved_forms.end()) {
            Abort("the conductor checkpoint '" + dir + "' holds no forms of tower " + tw.name() + "; the lines' towers must match "
                  "the run being restarted");
        }
        const std::string err = erf_conductors::tower_forms_mismatch(tw.type().name, forms_recorded,
                                                                      forms_recorded ? it->second : std::array<int,3>{{0, 0, 0}},
                                                                      tower_forms(tw.type()));
        if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "': tower " + tw.name() + ": " + err); }
        // version 1 recorded the outside layout with the rectangular cross-arm; its nodes stood elsewhere with other
        // drag widths, which the checkpoint's sway, statistics and node forces belong to
        if (forms_recorded && forms_version < 2 && tw.type().arm_outside_shaft) {
            Abort("the conductor checkpoint '" + dir + "': tower " + tw.name() + " was written before the cross-arm's face tapered to "
                  "the tips (tower_forms_version 1), with the drag nodes of a rectangular cross-arm; its sway, statistics and node "
                  "forces belong to those nodes, so a restart cannot continue it with conductors." + tw.type().name +
                  ".arm_outside_shaft = true: restart from a checkpoint written by this version, or start afresh");
        }
    }
    {
        const bool moving = std::any_of(m_models.begin(), m_models.end(), [] (const auto& m) { return m != nullptr; });
        const bool motion_saved = erf_actuator::file_exists_everywhere(dir + "/tower_motion");
        const std::string err = erf_conductors::restart_mismatch(motion_saved, moving, saved_offset,
                                                                 static_cast<double>(m_in.surface_offset));
        if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "': " + err); }
    }
    // the moving towers' state first: their lines start with the cross-arms where the towers had taken them
    if (std::any_of(m_models.begin(), m_models.end(), [] (const auto& m) { return m != nullptr; })) {
        // a checkpoint of a run that heated its towers: its frames' saved temperatures are the fire's
        const bool heated = erf_actuator::file_exists_everywhere(dir + "/tower_thermal");
        Vector<char> mchars;
        ParallelDescriptor::ReadAndBcastFile(dir + "/tower_motion", mchars);
        std::istringstream tm(std::string(mchars.dataPtr(), mchars.size()));
        for (std::size_t t = 0; t < m_towers.size(); ++t) {
            if (!m_models[t]) { continue; }
            std::string name;
            std::size_t n = 0;
            if (!(tm >> name >> n) || name != m_towers[t].name()) {
                Abort("the conductor checkpoint '" + dir + "/tower_motion' holds no state for tower " + m_towers[t].name() +
                      "; the lines' tower_type and conductors.tower_types must match the run being restarted");
            }
            std::vector<double> st(n);
            for (auto& v : st) { if (!(tm >> v)) { Abort("the conductor checkpoint '" + dir + "/tower_motion' is truncated"); } }
            // with the towers' heating continuing from a heated checkpoint, the frame's saved temperatures are the fire's,
            // which set_state() heats the frame to; otherwise they must be the inputs' (steel_temperature)
            std::string why = (m_tower_thermal && heated) ? std::string() : m_models[t]->restart_mismatch(st);
            if (!why.empty() && heated && !m_tower_thermal) {
                why += "; the checkpoint's frames were heated by conductors.thermal.towers, so the restart needs "
                       "conductors.thermal.towers = true";
            }
            if (!why.empty()) { Abort("the conductor checkpoint '" + dir + "/tower_motion': tower " + m_towers[t].name() + ": " + why); }
            if (!m_models[t]->set_state(st)) { Abort("the conductor checkpoint '" + dir + "/tower_motion' does not fit tower " + m_towers[t].name()); }
            move_tower(t);
        }
    }
    // the releases made before the checkpoint, which the lines' saved MoorDyn states were written after: each line
    // makes its own again, in order, before it loads its state (whether or not this run has failure_break)
    m_breaks = erf_conductors::BreakLog();
    if (erf_actuator::file_exists_everywhere(dir + "/breaks")) {
        Vector<char> bchars;
        ParallelDescriptor::ReadAndBcastFile(dir + "/breaks", bchars);
        // ReadAndBcastFile ends the buffer with a NUL
        const std::string err = m_breaks.restore(std::string(bchars.dataPtr()));
        if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "/breaks': " + err); }
        // (a release of a line conductors.lines does not list cannot pass: the lines must be the checkpoint's, below)
        if (!m_breaks.empty() && !m_in.ground_contact) {
            Abort("the conductor checkpoint '" + dir + "' holds " + std::to_string(m_breaks.size()) + " release(s) of the lines "
                  "(conductors.failure_break): the restart needs conductors.ground_contact = true, since a released conductor "
                  "lies on or falls to the terrain");
        }
        if (!m_breaks.empty()) {
            Print() << "conductors: the checkpoint holds " << m_breaks.size() << " release(s) of the lines, made again here"
                    << (m_in.failure_break ? "" : " (conductors.failure_break is false in this run: no further ones)") << "\n";
        }
    }
    // the towers that failed before the checkpoint: they do not fail again (their lines' releases are in the log above)
    m_tower_failures = erf_conductors::TowerFailureLog();
    if (erf_actuator::file_exists_everywhere(dir + "/tower_failures")) {
        Vector<char> tchars;
        ParallelDescriptor::ReadAndBcastFile(dir + "/tower_failures", tchars);
        const std::string err = m_tower_failures.restore(std::string(tchars.dataPtr()));
        if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "/tower_failures': " + err); }
        for (std::size_t f = 0; f < m_tower_failures.size(); ++f) {
            const std::string& n = m_tower_failures.record(f).tower;
            if (std::none_of(m_towers.begin(), m_towers.end(), [&n] (const erf_towers::Tower& tw) { return tw.name() == n; })) {
                Abort("the conductor checkpoint '" + dir + "/tower_failures' holds the failure of tower " + n +
                      ", which this run does not have; the lines and their towers must match the run being restarted");
            }
        }
        if (!m_tower_failures.empty()) {
            Print() << "conductors: the checkpoint holds " << m_tower_failures.size() << " failed tower(s)"
                    << (m_in.tower_release_on() ? "" : " (conductors.tower_failure is none in this run: no further ones)") << "\n";
        }
    }
    if (saved.size() != m_placed.size()) {
        Abort("the conductor checkpoint '" + dir + "' holds " + std::to_string(saved.size()) + " line(s) but conductors.lines lists " +
              std::to_string(m_placed.size()) + "; the conductors block must match the run being restarted");
    }
    for (std::size_t i = 0; i < m_placed.size(); ++i) {
        const LineInputs& s = m_placed[i];
        if (saved[i].first != s.name) {
            Abort("the conductor checkpoint '" + dir + "' holds line " + saved[i].first + " where conductors.lines lists " +
                  s.name + "; the conductors block must match the run being restarted");
        }
        if (saved[i].second != static_cast<unsigned>(s.num_line_nodes())) {
            Abort("conductors." + s.name + ": the checkpoint '" + dir + "' holds a line of " + std::to_string(saved[i].second) +
                  " nodes but the inputs give " + std::to_string(s.num_line_nodes()) +
                  " (spans, towers, segments and insulator strings must match the run being restarted)");
        }
        const std::string file = m_in.diagnostics_dir + "/" + s.name + ".moordyn.txt";
        std::vector<Real> moved;
        if (m_in.towers_move(s)) {
            for (std::size_t j = 0; j < s.towers.size(); ++j) {
                const auto [t, att] = m_line_towers[i][j];
                const auto x = m_models[t]->attachment_displacement(att);
                moved.insert(moved.end(), {x[0], x[1], x[2]});
            }
        }
        m_lines.push_back(std::make_unique<ConductorLine>(s, m_in, CONST_GRAV, file, dir + "/" + s.name + ".moordyn", moved,
                                                          m_breaks.releases_of(s.name)));
        m_lines.back()->set_clock_offset(m_t0);
        add_stats(s);
        for (auto& st : m_stats.back()) {
            if (!st.read_state(dir)) {
                Abort("conductors." + s.name + ": the checkpoint '" + dir + "' holds no statistics " + st.name());
            }
        }
        const ConductorLine& c = *m_lines.back();
        Print() << "conductors." << s.name << ": continued from " << dir << " at t = " << m_time << " s (step " << m_step
                << "), mid-span offset " << c.mid_offset() << " m, sag " << c.mid_sag() << " m\n";
    }
    // the gusts are a diagnostic: a checkpoint written without them starts their statistics at the restart
    bool gusts_restored = !m_gust_stats.empty();
    for (auto& st : m_gust_stats) { gusts_restored = st.read_state(dir) && gusts_restored; }
    if (!m_gust_stats.empty() && !gusts_restored) {
        for (std::size_t i = 0; i < m_gust_stats.size(); ++i) {
            m_gust_stats[i] = erf_actuator::RunningStats(m_gust_stats[i].name(), m_placed[i].output_root + "_gusts",
                                                         m_gust_stats[i].quantities());
        }
        Print() << "conductors: the checkpoint '" << dir << "' holds no gust statistics; they start at the restart\n";
    }
    if (!m_gust_z.empty()) {
        // the random gusts' processes; a checkpoint without them, or with other processes (another number, or a line
        // taking another's gusts differently), draws them afresh
        bool ok = false;
        if (erf_actuator::file_exists_everywhere(dir + "/gust_processes")) {
            Vector<char> gchars;
            ParallelDescriptor::ReadAndBcastFile(dir + "/gust_processes", gchars);
            std::istringstream gs(std::string(gchars.dataPtr(), gchars.size()));
            std::string key, setkey;
            std::size_t n = 0;
            int set = 0;
            if ((gs >> key >> n >> setkey >> set) && key == "processes" && setkey == "set" && n == m_gust_z.size()) {
                ok = true;
                for (std::size_t p = 0; p < m_gust_z.size() && ok; ++p) {
                    std::string name;
                    ok = static_cast<bool>(gs >> name >> m_gust_z[p]) && name == m_process_names[p];
                }
                m_gust_z_set = ok && set != 0;
            }
        }
        if (!ok) {
            std::fill(m_gust_z.begin(), m_gust_z.end(), 0.0);
            m_gust_z_set = false;
            Print() << "conductors: the checkpoint '" << dir << "' holds no random gusts for these lines and towers; "
                    << "they are drawn afresh at the restart\n";
        }
    }
    add_pair_stats();
    for (auto& st : m_pair_stats) {
        if (!st.read_state(dir)) { Abort("the conductor checkpoint '" + dir + "' holds no statistics " + st.name()); }
    }
    add_tower_stats();
    for (auto& st : m_tower_stats) {
        if (!st.read_state(dir)) {
            Abort("the conductor checkpoint '" + dir + "' holds no statistics " + st.name() +
                  "; the lines' tower_type and conductors.tower_types must match the run being restarted");
        }
    }
    for (auto& st : m_member_stats) {
        if (st && !st->read_state(dir)) {
            Abort("the conductor checkpoint '" + dir + "' holds no statistics " + st->name() +
                  "; the towers' frames and their member design data must match the run being restarted");
        }
    }
    if (!m_towers.empty()) {
        // the members' last drag, so that the restored drag on the flow is the checkpointed step's
        Vector<char> lchars;
        ParallelDescriptor::ReadAndBcastFile(dir + "/tower_loads", lchars);
        std::istringstream tl(std::string(lchars.dataPtr(), lchars.size()));
        for (auto& t : m_towers) {
            std::vector<Real> f(3 * t.nodes().size());
            for (auto& v : f) {
                double x = 0.0;
                if (!(tl >> x)) { Abort("the conductor checkpoint '" + dir + "/tower_loads' holds too few tower node forces"); }
                v = static_cast<Real>(x);
            }
            t.set_loads(f);
        }
    }
    add_transformer_stats();
    for (auto& st : m_tstats) {
        if (!st.read_state(dir)) {
            Abort("the conductor checkpoint '" + dir + "' holds no statistics " + st.name() +
                  "; the conductors.transformers must match the run being restarted");
        }
    }
    // the capacities' peaks and first exceedances; a checkpoint without them (or a component it does not hold) starts afresh
    build_capacities();
    if (m_cap.empty() && erf_actuator::file_exists_everywhere(dir + "/capacities")) {
        Print() << "conductors: the checkpoint's capacity records are not checked in this run (no capacity is given); "
                << "capacities.csv of the run being restarted is removed\n";
        // the table of the run being restarted is not this run's (its failures.dat is cut at the checkpoint's time below)
        std::error_code ec;
        if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(m_in.diagnostics_dir + "/capacities.csv", ec); }
    }
    if (!m_cap.empty()) {
        if (erf_actuator::file_exists_everywhere(dir + "/capacities")) {
            Vector<char> cchars;
            ParallelDescriptor::ReadAndBcastFile(dir + "/capacities", cchars);
            std::vector<std::string> dropped;
            // ReadAndBcastFile ends the buffer with a NUL
            const std::string err = m_cap.restore(std::string(cchars.dataPtr()), dropped);
            if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "/capacities': " + err); }
            for (const auto& n : dropped) { Print() << "conductors: the checkpoint's capacity record " << n << " is not checked in this run\n"; }
        } else {
            Print() << "conductors: the checkpoint '" << dir << "' holds no capacity records; they start at the restart\n";
        }
        // the table as of the checkpoint, not as the run being restarted left it after it
        if (ParallelDescriptor::IOProcessor()) { m_cap.write_table(m_in.diagnostics_dir + "/capacities.csv"); }
        if (m_in.failure_break) {
            // a release is made at a component's first exceedance only: one over its capacity before the checkpoint
            // that released nothing then (failure_break first set at this restart, or its span let go at its other
            // end in the same step) releases nothing later
            for (const auto& comp : m_cap.components()) {
                const bool on_a_line = comp.kind == erf_conductors::ComponentKind::Conductor ||
                                       comp.kind == erf_conductors::ComponentKind::Insulator ||
                                       comp.kind == erf_conductors::ComponentKind::Hardware;
                bool released = false;
                for (std::size_t b = 0; b < m_breaks.size() && !released; ++b) { released = m_breaks.record(b).component == comp.name; }
                if (on_a_line && comp.exceeded && !released) {
                    Print() << "conductors: " << erf_conductors::kind_name(comp.kind) << " " << comp.name << " first exceeded its capacity at t = "
                            << comp.first_time << " s, before the checkpoint, and released nothing then: conductors.failure_break "
                            << "acts at a first exceedance only, so it releases nothing in this run\n";
                }
            }
            // likewise a tower's footing or member over its capacity before the checkpoint does not fail its tower in this
            // run; another of the tower's components still does at its own first exceedance
            for (std::size_t tw = 0; m_in.tower_release_on() && tw < m_towers.size(); ++tw) {
                if (m_tower_failures.failed(m_towers[tw].name())) { continue; }
                std::vector<std::size_t> ids{m_cap_footing[tw][0], m_cap_footing[tw][1]};
                ids.insert(ids.end(), m_cap_member[tw].begin(), m_cap_member[tw].end());
                for (const std::size_t id : ids) {
                    if (id == no_component || !m_cap.component(id).exceeded) { continue; }
                    const auto& comp = m_cap.component(id);
                    Print() << "conductors: " << erf_conductors::kind_name(comp.kind) << " " << comp.name << " first exceeded its capacity at t = "
                            << comp.first_time << " s, before the checkpoint, without failing tower " << m_towers[tw].name()
                            << ": conductors.tower_failure acts at a first exceedance only, so this component does not fail it in this run\n";
                }
            }
        }
    }
    // the intensity beside the peaks: the averaging window, the run's maxima and the winds kept at the peaks and
    // first exceedances; a checkpoint without them starts afresh at the restart
    build_intensity();
    if (m_in.intensity_on()) {
        if (erf_actuator::file_exists_everywhere(dir + "/intensity")) {
            Vector<char> ichars;
            ParallelDescriptor::ReadAndBcastFile(dir + "/intensity", ichars);
            std::vector<std::string> dropped;
            const std::string err = m_im.restore(std::string(ichars.dataPtr()), m_cap, dropped);
            if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "/intensity': " + err); }
            for (const auto& n : dropped) { Print() << "conductors: the checkpoint's intensity record " << n << " is not kept in this run\n"; }
        } else {
            Print() << "conductors: the checkpoint '" << dir << "' holds no intensity records; the averaged wind and its "
                    << "maxima start at the restart\n";
        }
        write_intensity();
    } else {
        // the run being restarted left its tables: they are not this run's
        if (erf_actuator::file_exists_everywhere(dir + "/intensity")) {
            Print() << "conductors: the checkpoint's intensity records are not kept in this run (conductors.intensity_measure = none); "
                    << "demand_table.csv and intensity.csv of the run being restarted are removed\n";
        }
        if (ParallelDescriptor::IOProcessor()) {
            std::error_code ec;
            std::filesystem::remove(m_in.diagnostics_dir + "/demand_table.csv", ec);
            std::filesystem::remove(m_in.diagnostics_dir + "/intensity.csv", ec);
        }
    }
    // the spans' ground contacts; a checkpoint without them (or a span it does not hold) starts afresh
    build_ground_log();
    if (!m_ground_log.empty()) {
        if (erf_actuator::file_exists_everywhere(dir + "/ground_contact")) {
            Vector<char> gchars;
            ParallelDescriptor::ReadAndBcastFile(dir + "/ground_contact", gchars);
            std::vector<std::string> dropped;
            // ReadAndBcastFile ends the buffer with a NUL
            const std::string err = m_ground_log.restore(std::string(gchars.dataPtr()), dropped);
            if (!err.empty()) { Abort("the conductor checkpoint '" + dir + "/ground_contact': " + err); }
            for (const auto& n : dropped) { Print() << "conductors: the checkpoint's ground-contact record " << n << " is not kept in this run\n"; }
        } else {
            Print() << "conductors: the checkpoint '" << dir << "' holds no ground-contact records; they start at the restart\n";
        }
        if (ParallelDescriptor::IOProcessor()) { m_ground_log.write_table(m_in.diagnostics_dir + "/ground_contact.csv"); }
    } else if (erf_actuator::file_exists_everywhere(dir + "/ground_contact")) {
        Print() << "conductors: WARNING the checkpoint holds ground-contact records, but conductors.ground_contact is false: they are "
                << "not kept, and a span resting on the ground falls through it and stops the run\n";
        // the run being restarted left its table: it is not this run's
        std::error_code ec;
        if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(m_in.diagnostics_dir + "/ground_contact.csv", ec); }
    }
    // the conductors' temperatures and the spans' lengths at them (MoorDyn's saved state does not hold the lengths)
    if (m_thermal) {
        m_thermal->restore(dir, m_lines);
    } else if (erf_actuator::file_exists_everywhere(dir + "/thermal")) {
        Print() << "conductors: the checkpoint's conductor temperatures are not used in this run (no conductors.thermal_model): "
                << "the spans return to their input lengths at the first step, and conductor_temperature.dat of the earlier run is removed\n";
    }
    // the towers' member temperatures (the frames' own came back with tower_motion)
    if (m_tower_thermal) {
        m_tower_thermal->restore(dir);
        // the members' strength checks at the steel's temperatures (the frames came back at those they were built at)
        if (m_tower_thermal->started()) {
            for (std::size_t h = 0; h < m_heated.size(); ++h) { frame_tower(m_heated[h])->set_check_temperature(m_tower_thermal->temperatures(h)); }
        }
    } else if (erf_actuator::file_exists_everywhere(dir + "/tower_thermal")) {
        Print() << "conductors: WARNING the checkpoint's tower steel temperatures are not used in this run (conductors.thermal.towers is "
                << "false): the members stay at their type's steel_temperature\n";
        // the logs of the run being restarted are not this run's
        if (ParallelDescriptor::IOProcessor()) {
            std::error_code ec;
            std::filesystem::remove(m_in.diagnostics_dir + "/tower_temperature.dat", ec);
            for (const auto& tw : m_towers) {
                std::filesystem::remove(m_in.diagnostics_dir + "/tower_" + tw.name() + "_member_temperature.dat", ec);
            }
        }
    }
    // the logs continue from the checkpoint: rows a run wrote after it are dropped
    if (ParallelDescriptor::IOProcessor()) {
        if (!m_thermal) {
            // a restart without the thermal model: no temperatures of the earlier run are left as if they were this run's
            std::error_code ec;
            std::filesystem::remove(m_in.diagnostics_dir + "/conductor_temperature.dat", ec);
        }
        if (!(m_thermal && m_thermal->rates())) {
            // a restart that does not rate its spans: no ratings of the earlier run are left as if they were this run's
            std::error_code ec;
            std::filesystem::remove(m_in.diagnostics_dir + "/conductor_rating.dat", ec);
        }
        for (const std::string& f : log_files()) { erf_conductors::trim_log_after(f, m_time); }
        // the towers' and the gusts' rows carry the time their step starts at: the restarted run writes the row at m_time
        erf_conductors::trim_log_after(m_in.diagnostics_dir + "/towers.dat", m_time, true);
        erf_conductors::trim_log_after(m_in.diagnostics_dir + "/gust_series.dat", m_time, true);
        for (std::size_t t = 0; t < m_towers.size(); ++t) {
            if (frame_tower(t) && m_in.node_output_int > 0) {
                erf_conductors::trim_log_after(m_in.diagnostics_dir + "/tower_" + m_towers[t].name() + "_frame.dat", m_time, true);
            }
        }
    }
    // the release and tower-failure logs as the checkpoint holds them, and the failure log's header: a restart into
    // a new diagnostics directory, or one that first sets an option, then has the same files a run from the start has
    if (ParallelDescriptor::IOProcessor()) {
        if (m_in.failure_break || !m_breaks.empty()) {
            std::ofstream out;
            erf_actuator::open_log(out, m_in.diagnostics_dir + "/breaks.dat", true);
            out << erf_conductors::BreakLog::log_header() << "\n";
            for (std::size_t i = 0; i < m_breaks.size(); ++i) { out << m_breaks.log_row(i) << "\n"; }
            if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/breaks.dat'"); }
        }
        if (m_in.tower_release_on() || !m_tower_failures.empty()) {
            std::ofstream out;
            erf_actuator::open_log(out, m_in.diagnostics_dir + "/tower_failures.dat", true);
            out << erf_conductors::TowerFailureLog::log_header() << "\n";
            for (std::size_t i = 0; i < m_tower_failures.size(); ++i) { out << m_tower_failures.log_row(i) << "\n"; }
            if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/tower_failures.dat'"); }
        }
        if (!m_cap.empty()) {
            // every first exceedance the checkpoint holds, in time order
            std::vector<std::size_t> ids;
            for (std::size_t c = 0; c < m_cap.size(); ++c) { if (m_cap.component(c).exceeded) { ids.push_back(c); } }
            m_cap.order_by_first_time(ids);
            std::ofstream out;
            erf_actuator::open_log(out, m_in.diagnostics_dir + "/failures.dat", true);
            out << erf_conductors::CapacityMonitor::failure_log_header() << "\n";
            for (const std::size_t id : ids) { out << m_cap.failure_row(id) << "\n"; }
            if (!out) { Abort("cannot write '" + m_in.diagnostics_dir + "/failures.dat'"); }
        }
    }
    write_member_tables();
    ParallelDescriptor::Barrier();
    m_restored = true;
}

void
Conductors::write_checkpoint (const std::string& chkdir) const
{
    if (!m_ground_set) { return; }
    const std::string dir = chkdir + "/conductors";
    if (ParallelDescriptor::IOProcessor()) {
        UtilCreateDirectory(dir, 0755);
        std::ofstream out(dir + "/state", std::ios::trunc);
        if (!out) { Abort("cannot write the conductor checkpoint state '" + dir + "/state'"); }
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "step = " << m_step << "\ntime = " << m_time << "\nclock_offset = " << m_t0
            << "\nsurface_offset = " << static_cast<double>(m_in.surface_offset)
            // what coupling.dat's next row counts so far (a restart continues the count)
            << "\ncoupling_logged = " << m_coupling_logged_iterations << " " << m_coupling_logged_unconverged << "\n";
        for (const auto& line : m_lines) { out << "line " << line->name() << " " << line->num_nodes() << "\n"; }
        // each tower's forms, which a restart may not change, after a marker that this checkpoint records them;
        // version 2: the outside layout's nodes stand on the tapering face (version 1: on the rectangle)
        out << "tower_forms_version 2\n";
        for (const auto& tw : m_towers) {
            const auto f = tower_forms(tw.type());
            out << "tower_forms " << tw.name() << " " << f[0] << " " << f[1] << " " << f[2] << "\n";
        }
        // each line's placed attachment points, its spans' unstretched lengths and its strings' length, which a
        // restart may not change
        for (const LineInputs& s : m_placed) {
            out << "geometry " << s.name << " " << s.num_spans();
            for (int k = 0; k <= s.num_spans(); ++k) {
                for (int d = 0; d < 3; ++d) { out << " " << static_cast<double>(s.point(k)[d]); }
            }
            for (const Real L : s.lengths) { out << " " << static_cast<double>(L); }
            out << " " << (s.has_insulators() ? static_cast<double>(s.insulator_length) : 0.0) << "\n";
        }
        // closed before the check, as the files below: a small one is still in the stream's buffer until then
        out.close();
        if (!out) { Abort("cannot write the conductor checkpoint state '" + dir + "/state'"); }
        // every rank holds the same line; one copy of each is saved
        for (const auto& span : m_lines) { span->save(dir + "/" + span->name() + ".moordyn"); }
        if (m_thermal) { m_thermal->write_checkpoint(dir); }
        if (m_tower_thermal) { m_tower_thermal->write_checkpoint(dir); }
        if (!m_cap.empty()) {
            std::ofstream cp(dir + "/capacities", std::ios::trunc);
            cp << m_cap.state();
            cp.close();
            if (!cp) { Abort("cannot write the conductor checkpoint '" + dir + "/capacities'"); }
            // the table as checkpointed, so that a run ending here, off the diagnostics cadence, has its last peaks
            m_cap.write_table(m_in.diagnostics_dir + "/capacities.csv");
            // and the demand table and the intensity points with it, which hold the same peaks
            write_intensity();
        }
        if (m_in.tower_release_on() || !m_tower_failures.empty()) {
            std::ofstream tf(dir + "/tower_failures", std::ios::trunc);
            tf << m_tower_failures.state();
            tf.close();
            if (!tf) { Abort("cannot write the conductor checkpoint '" + dir + "/tower_failures'"); }
        }
        if (m_in.failure_break || !m_breaks.empty()) {
            // the releases, in order: a restart makes them again before it loads the lines' MoorDyn states
            std::ofstream br(dir + "/breaks", std::ios::trunc);
            br << m_breaks.state();
            br.close();
            if (!br) { Abort("cannot write the conductor checkpoint '" + dir + "/breaks'"); }
        }
        if (!m_ground_log.empty()) {
            std::ofstream gc(dir + "/ground_contact", std::ios::trunc);
            gc << m_ground_log.state();
            gc.close();
            if (!gc) { Abort("cannot write the conductor checkpoint '" + dir + "/ground_contact'"); }
            m_ground_log.write_table(m_in.diagnostics_dir + "/ground_contact.csv");
        }
        if (!m_gust_z.empty()) {
            // the random gusts' processes: their number and whether they hold values, then each process's name and value
            std::ofstream gz(dir + "/gust_processes", std::ios::trunc);
            gz << std::setprecision(std::numeric_limits<double>::max_digits10) << "processes " << m_gust_z.size() << " set "
               << (m_gust_z_set ? 1 : 0) << "\n";
            for (std::size_t p = 0; p < m_gust_z.size(); ++p) { gz << m_process_names[p] << " " << m_gust_z[p] << "\n"; }
            gz.close();
            if (!gz) { Abort("cannot write the conductor checkpoint '" + dir + "/gust_processes'"); }
        }
    }
    if (m_in.intensity_on() && ParallelDescriptor::IOProcessor()) {
        std::ofstream im(dir + "/intensity", std::ios::trunc);
        im << m_im.state(m_cap);
        im.close();
        if (!im) { Abort("cannot write the conductor checkpoint '" + dir + "/intensity'"); }
    }
    ParallelDescriptor::Barrier();
    for (const auto& line : m_stats) { for (const auto& st : line) { st.write_state(dir); } }
    for (const auto& st : m_gust_stats) { st.write_state(dir); }
    for (const auto& st : m_pair_stats) { st.write_state(dir); }
    for (const auto& st : m_tstats) { st.write_state(dir); }
    for (const auto& st : m_tower_stats) { st.write_state(dir); }
    for (const auto& st : m_member_stats) { if (st) { st->write_state(dir); } }
    if (!m_towers.empty() && ParallelDescriptor::IOProcessor()) {
        std::ofstream out(dir + "/tower_loads", std::ios::trunc);
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const auto& t : m_towers) { for (const Real v : t.loads()) { out << static_cast<double>(v) << "\n"; } }
        out.close();
        if (!out) { Abort("cannot write the conductor checkpoint '" + dir + "/tower_loads'"); }
        if (std::any_of(m_models.begin(), m_models.end(), [] (const auto& m) { return m != nullptr; })) {
            // each moving tower's name, the size of its state and the state
            std::ofstream mo(dir + "/tower_motion", std::ios::trunc);
            mo << std::setprecision(std::numeric_limits<double>::max_digits10);
            for (std::size_t t = 0; t < m_towers.size(); ++t) {
                if (!m_models[t]) { continue; }
                const auto st = m_models[t]->state();
                mo << m_towers[t].name() << " " << st.size();
                for (const double v : st) { mo << " " << v; }
                mo << "\n";
            }
            mo.close();
            if (!mo) { Abort("cannot write the conductor checkpoint '" + dir + "/tower_motion'"); }
        }
    }
    ParallelDescriptor::Barrier();
}

void
Conductors::restore_sources (int lev, const MultiFab& U, const MultiFab* z_phys_nd, const MultiFab* detJ_cc, const Geometry& geom)
{
    if (lev != m_anchor || !m_restored || !m_in.drag_on_flow) { return; }
    spread_drag(U, z_phys_nd, detJ_cc, geom);
}

void
Conductors::lift_onto_ground (const ConductorLine& span, std::vector<Real>& pos) const
{
    if (!m_in.ground_contact) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(pos.size() >= 3 * static_cast<std::size_t>(span.num_nodes()),
                                     "Conductors::lift_onto_ground: the line's nodes come first in pos");
    const Real r = Real(0.5) * span.inputs().diameter;
    for (unsigned n = 0; n < span.num_nodes(); ++n) {
        // only a node whose axis is under the terrain: one resting on it (its axis a radius above, less the contact's
        // static sink) is sampled where it is, as before
        const Real c = span.clearance(n);
        if (c < Real(0.0)) { pos[3 * static_cast<std::size_t>(n) + 2] += r - c; }
    }
}

void
Conductors::check_nodes_in_domain (const ConductorLine& span, const std::vector<Real>& pos, const Geometry& geom,
                                   bool horizontal_only) const
{
    for (std::size_t p = 0; p < pos.size() / 3; ++p) {
        for (int d = 0; d < (horizontal_only ? 2 : 3); ++d) {
            const bool inside = geom.isPeriodic(d) ||
                                (pos[3*p+d] >= geom.ProbLo(d) && pos[3*p+d] <= geom.ProbHi(d));
            if (!inside) {
                Abort("conductors." + span.name() + ": node " + std::to_string(p) + " at (" + std::to_string(pos[3*p]) + ", " +
                      std::to_string(pos[3*p+1]) + ", " + std::to_string(pos[3*p+2]) + ") m has left the domain");
            }
        }
    }
}

void
Conductors::set_ground_surface (const FArrayBox& surface, const Geometry& geom)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_ground_set, "Conductors::set_ground_surface: call before set_ground");
    m_surface = std::make_unique<FArrayBox>(surface.box(), 1, The_Pinned_Arena());
    // the surface may have just been filled by a kernel (init_terrain_surface): let it finish before the host reads it
    Gpu::streamSynchronize();
    m_surface->template copy<RunOn::Host>(surface, 0, 0, 1);
    m_surface_geom = geom;
}

void
Conductors::ground_heights (const MultiFab* z_phys_nd, const Geometry& geom, const std::vector<Real>& pos, std::vector<Real>& h) const
{
    if (!m_surface) {
        erf_actuator::terrain_heights(z_phys_nd, geom, pos, h);
        return;
    }
    // bilinear between the surface's nodes, the cell's four corners, as on a fitted mesh's bottom
    const Box& b = m_surface->box();
    const int k = b.smallEnd(2);
    const auto plo = m_surface_geom.ProbLoArray();
    const auto dxi = m_surface_geom.InvCellSizeArray();
    const auto s = m_surface->const_array();
    const std::vector<Real> wpos = erf_actuator::wrap_periodic(pos, geom);
    h.resize(pos.size() / 3);
    for (std::size_t p = 0; p < h.size(); ++p) {
        const Real xi = (wpos[3*p] - plo[0]) * dxi[0], yi = (wpos[3*p+1] - plo[1]) * dxi[1];
        const int i = std::clamp(static_cast<int>(std::floor(xi)), b.smallEnd(0), b.bigEnd(0) - 1);
        const int j = std::clamp(static_cast<int>(std::floor(yi)), b.smallEnd(1), b.bigEnd(1) - 1);
        const Real wx = xi - static_cast<Real>(i), wy = yi - static_cast<Real>(j);
        h[p] = (Real(1.0) - wy) * ((Real(1.0) - wx) * s(i, j, k) + wx * s(i+1, j, k)) + wy * ((Real(1.0) - wx) * s(i, j+1, k) + wx * s(i+1, j+1, k));
    }
}

void
Conductors::update_ground_under_nodes (const MultiFab* z_phys_nd, const Geometry& geom)
{
    for (auto& span : m_lines) {
        std::vector<Real> pos = span->node_positions();
        check_nodes_in_domain(*span, pos, geom, true);
        std::vector<Real> h;
        ground_heights(z_phys_nd, geom, pos, h);
        span->set_ground_under_nodes(h);
        // a node the ground's contact let sink for an instant is taken at the terrain's surface: it has not left the domain
        lift_onto_ground(*span, pos);
        check_nodes_in_domain(*span, pos, geom);
    }
}

std::vector<Real>
Conductors::wind_at (const ConductorLine& span,
                     const MultiFab& U, const MultiFab& V, const MultiFab& W,
                     const MultiFab* z_phys_nd, const Geometry& geom, std::vector<Real>* nodes) const
{
    std::vector<Real> uvw(3 * static_cast<std::size_t>(span.num_kinematics_points()), 0.0);
    if (m_in.has_prescribed_velocity) {
        for (std::size_t p = 0; p < uvw.size() / 3; ++p) {
            for (int d = 0; d < 3; ++d) { uvw[3*p+d] = m_in.prescribed_velocity[d]; }
        }
        return uvw;
    }
    // at the line's current position: a blown-out span samples the wind metres away from where it
    // hung. MoorDyn lists the line nodes first, then its point entries (the attachment points, the
    // insulator strings' free lower ends) and one entry at its own origin, far outside ERF's domain;
    // only the line nodes carry a fluid load here, so the flow is sampled at the nodes and the entries
    // after them get zero wind
    const std::vector<Real> kin = span.kinematics_points();
    std::vector<Real> pos(kin.begin(), kin.begin() + 3 * static_cast<std::ptrdiff_t>(span.num_nodes()));
    lift_onto_ground(span, pos);
    check_nodes_in_domain(span, pos, geom);
    // the sampler reads the cells around each point: on a refined anchor level they must be on its grids
    const Real reach = coverage_reach(geom, m_in.line_epsilon(span.inputs()));
    std::string outside;
    if (!erf_actuator::points_covered_by(U.boxArray(), geom, pos, reach, outside,
                                         (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Footprint)) {
        Abort("conductors." + span.name() + ": the point " + outside + " is not covered, with the cells around it, by the "
              "grids of the anchor level " + std::to_string(m_anchor) + "; refine around the whole line" +
              (m_in.drag_on_flow ? std::string(" (with drag_on_flow, its drag's reach too)")
                                 : std::string(" or lower conductors.anchor_level")));
    }
    std::vector<Real> at_nodes;
    erf_actuator::sample_velocity(U, V, W, z_phys_nd, geom, pos, at_nodes);
    std::copy(at_nodes.begin(), at_nodes.end(), uvw.begin());
    if (nodes != nullptr) { *nodes = pos; }
    return uvw;
}

void
Conductors::advance (int lev, double time, double dt,
                     const MultiFab& U, const MultiFab& V, const MultiFab& W,
                     const MultiFab* z_phys_nd, const MultiFab* detJ_cc, const Geometry& geom,
                     const MultiFab* cons, const StructureFire* fire)
{
    if (lev != m_anchor) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt > 0.0 && std::isfinite(dt) && std::isfinite(time),
                                     "Conductors::advance: dt must be positive and finite");
    const bool gusts = m_in.gusts_on();
    const bool gusts_in_wind = m_in.gusts_in_wind();
    if (gusts && !m_closure_set) { Abort("Conductors::advance: gust_type = " + m_in.gust_type + " needs set_closure() first"); }
    if (gusts && cons == nullptr) {
        Abort("Conductors::advance: gust_type = " + m_in.gust_type + " needs the conserved state (rho, rho k)");
    }
    if (!m_ground_set) { set_ground(z_phys_nd, geom); }
    if (m_step == 0 && !m_restored) {
        // the lines' MoorDyn clocks start at zero at this step: at ERF's time zero in a fresh run, at the
        // restart time when a restart creates them afresh (a checkpoint without conductor state)
        m_t0 = time;
        m_time = time;
        for (auto& span : m_lines) { span->set_clock_offset(m_t0); }
    }
    ++m_step;
    const bool first = (m_step == 1);
    const bool write = first || (m_step % m_in.diagnostics_int == 0);
    if (first) {
        write_separation(time, true);
        write_transformers(time, true);
        if (ParallelDescriptor::IOProcessor()) {
            if (!m_cap.empty()) {
                // a fresh run's failure log: the header only, until a component exceeds its capacity
                std::ofstream out;
                if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/failures.dat", true)) {
                    out << erf_conductors::CapacityMonitor::failure_log_header() << "\n";
                }
            } else {
                // a fresh run without capacities: no failure log or table of an earlier run is left as if it were this run's
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/failures.dat", ec);
                std::filesystem::remove(m_in.diagnostics_dir + "/capacities.csv", ec);
            }
            if (m_in.tower_release_on()) {
                std::ofstream out;
                if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/tower_failures.dat", true)) {
                    out << erf_conductors::TowerFailureLog::log_header() << "\n";
                }
            } else {
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/tower_failures.dat", ec);
            }
            if (m_in.failure_break) {
                // a fresh run's release log: the header only, until a line lets go
                std::ofstream out;
                if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/breaks.dat", true)) {
                    out << erf_conductors::BreakLog::log_header() << "\n";
                }
            } else {
                // nor a release log of an earlier run with failure_break
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/breaks.dat", ec);
            }
            if (!m_in.intensity_on()) {
                // nor the demand table and intensity points of an earlier run with the intensity measure
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/demand_table.csv", ec);
                std::filesystem::remove(m_in.diagnostics_dir + "/intensity.csv", ec);
            }
            if (m_ground_log.empty()) {
                // nor a ground-contact table or seafloor files of an earlier run
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/ground_contact.csv", ec);
                for (const LineInputs& pl : m_placed) {
                    std::filesystem::remove(erf_conductors::seafloor_file(m_in.diagnostics_dir + "/" + pl.name + ".moordyn.txt"), ec);
                }
            }
            if (!m_thermal) {
                // likewise the temperature log of an earlier run with the thermal model
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/conductor_temperature.dat", ec);
            }
            if (!(m_thermal && m_thermal->rates())) {
                // and the ratings of an earlier run that rated its spans
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/conductor_rating.dat", ec);
            }
            if (!m_tower_thermal) {
                // and the towers' temperature logs of an earlier run that heated them
                std::error_code ec;
                std::filesystem::remove(m_in.diagnostics_dir + "/tower_temperature.dat", ec);
                for (const auto& tw : m_towers) {
                    std::filesystem::remove(m_in.diagnostics_dir + "/tower_" + tw.name() + "_member_temperature.dat", ec);
                }
            }
        }
    }
    // the flow's wind at the start of the step, where the lines' nodes and the towers' members are, held over the
    // step; with gusts, also the nodes' positions and k there, every line's and tower's in one pass
    const bool sample_gusts_now = gusts && time + dt >= m_in.stats_start;
    const bool need_k = sample_gusts_now || gusts_in_wind;
    std::vector<std::vector<Real>> wind(m_lines.size()), pos(m_lines.size());
    for (std::size_t line = 0; line < m_lines.size(); ++line) {
        wind[line] = wind_at(*m_lines[line], U, V, W, z_phys_nd, geom, need_k ? &pos[line] : nullptr);
    }
    std::vector<Real> twind, tpos;
    if (!m_towers.empty()) { twind = tower_wind(U, V, W, z_phys_nd, geom, gusts_in_wind ? &tpos : nullptr); }
    // the wind at the intensity points, the flow's alone (no gust model's part): the step's loads come from this wind
    sample_intensity(time, dt, U, V, W, z_phys_nd, geom, cons);
    std::vector<double> node_k, tower_k;
    if (need_k) {
        std::vector<Real> all;
        for (const auto& p : pos) { all.insert(all.end(), p.begin(), p.end()); }
        const std::size_t nline = all.size() / 3;
        all.insert(all.end(), tpos.begin(), tpos.end());
        node_k = sample_k(all, *cons, z_phys_nd, geom);
        tower_k.assign(node_k.begin() + static_cast<std::ptrdiff_t>(nline), node_k.end());
        node_k.resize(nline);
        std::size_t n0 = 0;
        for (const auto& line : m_lines) {
            for (unsigned m = 0; m < line->num_nodes(); ++m) {
                if (std::isnan(node_k[n0 + m])) {
                    Abort("conductors." + line->name() + ": at node " + std::to_string(m) +
                          " the density is not positive or rho k is not finite");
                }
            }
            n0 += line->num_nodes();
        }
        // the towers' drag nodes are sampled only when the gusts go into the wind
        n0 = 0;
        for (std::size_t t = 0; t < m_towers.size() && !tower_k.empty(); ++t) {
            for (std::size_t m = 0; m < m_towers[t].nodes().size(); ++m) {
                if (std::isnan(tower_k[n0 + m])) {
                    Abort("conductors: at drag node " + std::to_string(m) + " of tower " + m_towers[t].name() +
                          " the density is not positive or rho k is not finite");
                }
            }
            n0 += m_towers[t].nodes().size();
        }
    }
    // the gust statistics take the flow's wind, before any gust, with the other statistics' gate (the steps that end
    // at or after stats_start); a sample is the state at the step's start and is stamped with its time, as the towers' are
    if (sample_gusts_now) { sample_gusts(time, wind, node_k); }
    if (gusts_in_wind) {
        add_gusts(time, dt, pos, wind, node_k, tpos, twind, tower_k);
        if (first || m_step % m_in.diagnostics_int == 0) { write_gust_series(time, first); }
    }
    if (!m_towers.empty()) {
        // the members' drag from the wind at the start of the step, which the step holds
        load_towers(twind);
        if (first || m_step % m_in.diagnostics_int == 0) { write_towers(time, first); }
        if (m_in.node_output_int > 0 && (first || m_step % m_in.node_output_int == 0)) { write_tower_frames(time, first); }
        // the same gate as the other statistics: the steps that end at or after stats_start
        if (time + dt >= m_in.stats_start) {
            for (std::size_t t = 0; t < m_towers.size(); ++t) {
                const auto D = m_towers[t].total_force();
                const auto& F = m_towers[t].line_force();
                const auto L = tower_foundation(t);
                std::vector<Real> q{std::hypot(D[0], D[1]), std::hypot(F[0], F[1]), L.shear, L.overturning,
                                    L.max_compression, L.max_uplift, L.over_allowable ? Real(1.0) : Real(0.0)};
                if (m_models[t]) {
                    const auto x = arm_displacement(t);
                    q.push_back(std::hypot(x[0], x[1]));
                }
                if (m_member_stats[t]) {
                    const auto checks = member_checks(t);
                    q.push_back(governing(checks).first);
                    std::vector<Real> mq;
                    mq.reserve(2 * checks.size());
                    for (const auto& c : checks) {
                        mq.push_back(static_cast<Real>(c.tension >= c.compression ? c.tension : -c.compression));
                        mq.push_back(static_cast<Real>(c.utilisation));
                    }
                    m_member_stats[t]->accumulate(time, mq);
                    if (write) { m_member_stats[t]->write(); }
                }
                m_tower_stats[t].accumulate(time, q);
                if (write) { m_tower_stats[t].write(); }
            }
        }
    }
    // the conductors' temperatures over the step, and the spans' lengths at them, before the lines step
    if (m_thermal) {
        const bool fresh = !m_thermal->started();
        step_thermal(time, dt, wind, cons, U, z_phys_nd, geom, fire, write);
        if (fresh) { report_first_length_change(time + dt); }
    }
    for (std::size_t line = 0; line < m_lines.size(); ++line) {
        ConductorLine& span = *m_lines[line];
        span.set_wind(wind[line], time + 0.5 * dt);
        if (first) {
            span.write_diagnostics(time, true);
            if (m_in.node_output_int > 0) { span.write_nodes(time, true); }
        }
    }
    // the lines on towers that move step with their towers, those sharing towers together
    m_coupling_iterations = 0;
    m_coupling_unconverged = 0;
    m_step_fresh.clear();
    const int pieces = m_cap.empty() ? 1 : capacity_check_pieces(dt);
    if (pieces == 1) {
        for (const auto& g : m_groups) {
            if (m_lines[g.front()]->towers_move()) {
                step_moving_group(g, time, dt);
            } else {
                for (const std::size_t line : g) { m_lines[line]->step(time, dt); }
            }
        }
    } else {
        // capacity_check_interval: the lines on fixed supports advance together in equal pieces of the step, the wind
        // held, and they and the towers that stand still are checked after each piece (the last one below, with the
        // step's end); the groups on towers that bend take at least as many coupling steps, each of which they check
        for (const auto& g : m_groups) { if (m_lines[g.front()]->towers_move()) { step_moving_group(g, time, dt); } }
        const double h = dt / pieces;
        for (int k = 0; k < pieces; ++k) {
            const double t0 = time + k * h;
            const double t1 = (k == pieces - 1) ? time + dt : time + (k + 1) * h;
            for (const auto& g : m_groups) {
                if (m_lines[g.front()]->towers_move()) { continue; }
                for (const std::size_t line : g) { m_lines[line]->step(t0, t1 - t0); }
            }
            if (k == pieces - 1) { break; }
            for (const auto& g : m_groups) {
                if (m_lines[g.front()]->towers_move()) { continue; }
                for (const std::size_t line : g) { check_line_capacities(line, t1, m_step_fresh); }
            }
            for (std::size_t tw = 0; tw < m_towers.size(); ++tw) { if (!m_models[tw]) { check_tower_capacities(tw, t1, m_step_fresh); } }
        }
    }
    {
        // the lines on fixed supports and the towers that stand still against their capacities at the end of the step
        // (the moving groups' were checked after each of their coupling steps). The step's first exceedances are
        // logged in time order, so that with failure_stop the run stops at the earliest of them whichever group
        // stepped first
        for (const auto& g : m_groups) {
            if (m_lines[g.front()]->towers_move()) { continue; }
            for (const std::size_t line : g) { check_line_capacities(line, time + dt, m_step_fresh); }
        }
        for (std::size_t t = 0; t < m_towers.size(); ++t) { if (!m_models[t]) { check_tower_capacities(t, time + dt, m_step_fresh); } }
        m_cap.order_by_first_time(m_step_fresh);
        report_failures(m_step_fresh);
        // with failure_break the lines let go where a component went over its capacity: free from the next step on
        apply_breaks(m_step_fresh, time + dt);
    }
    m_time = time + dt;
    if (std::any_of(m_models.begin(), m_models.end(), [] (const auto& m) { return m != nullptr; }) &&
        m_step % m_in.diagnostics_int == 0 && ParallelDescriptor::IOProcessor()) {
        // how hard the lines and their moving towers worked to agree over the step
        std::ofstream out;
        if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/coupling.dat", m_step == m_in.diagnostics_int && !m_restored)) {
            out << "time max_iterations unconverged\n";
        }
        out << std::setprecision(10) << time + dt << " " << m_coupling_logged_iterations << " " << m_coupling_logged_unconverged << "\n";
    }
    // the next row counts from here (every rank resets alike: the counts are the same on every rank)
    if (m_step % m_in.diagnostics_int == 0) { m_coupling_logged_iterations = 0; m_coupling_logged_unconverged = 0; }
    // the lines' current positions: their clearance to the terrain, then the outputs and statistics
    update_ground_under_nodes(z_phys_nd, geom);
    check_ground(time + dt);
    if (write && !m_ground_log.empty() && ParallelDescriptor::IOProcessor()) {
        m_ground_log.write_table(m_in.diagnostics_dir + "/ground_contact.csv");
    }
    // the air's drag on the lines and on the towers' members
    m_drag_total = {{0.0, 0.0, 0.0}};
    for (const auto& t : m_towers) {
        const auto F = t.total_force();
        for (int d = 0; d < 3; ++d) { m_drag_total[d] += F[d]; }
    }
    const bool sample = (time + dt >= m_in.stats_start);
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& span = *m_lines[i];
        const auto f = span.total_drag();
        for (int d = 0; d < 3; ++d) { m_drag_total[d] += f[d]; }
        if (m_step % m_in.diagnostics_int == 0) { span.write_diagnostics(time + dt, false); }
        if (m_in.node_output_int > 0 && m_step % m_in.node_output_int == 0) { span.write_nodes(time + dt, false); }
        if (!sample) { continue; }
        for (int k = 0; k < span.num_spans(); ++k) {
            unsigned low = 0;
            const Real cmin = span.min_clearance(low, k);
            // the drag across the span: its horizontal part along z x (the chord's horizontal direction),
            // the y component for a span along +x
            const auto a = m_placed[i].conductor_point(k), b = m_placed[i].conductor_point(k + 1);
            const Real h = std::hypot(b[0] - a[0], b[1] - a[1]);
            const auto D = span.span_drag(k);
            const Real across = (h > Real(0.0)) ? (-(b[1] - a[1]) * D[0] + (b[0] - a[0]) * D[1]) / h : std::hypot(D[0], D[1]);
            m_stats[i][static_cast<std::size_t>(k)].accumulate(time + dt,
                {span.swing_angle(k) * rad2deg, span.mid_offset(k), span.tension_a(k), span.tension_b(k), span.max_tension(k),
                 cmin, across});
        }
        if (span.num_insulators() > 0) {
            std::vector<Real> q;
            for (int j = 0; j < span.num_insulators(); ++j) {
                q.insert(q.end(), {span.insulator_swing(j) * rad2deg, span.insulator_swing_across(j) * rad2deg, span.insulator_tension(j)});
            }
            m_stats[i].back().accumulate(time + dt, q);
        }
        if (write) { for (const auto& st : m_stats[i]) { st.write(); } }
    }
    // how close the lines come to each other
    measure_separation();
    if (m_step % m_in.diagnostics_int == 0) { write_separation(time + dt, false); }
    if (sample) {
        for (std::size_t p = 0; p < m_pairs.size(); ++p) {
            m_pair_stats[p].accumulate(time + dt, {m_sep[p].distance, m_sep[p].distance < m_in.flashover_distance ? Real(1.0) : Real(0.0)});
            if (write) { m_pair_stats[p].write(); }
        }
    }
    // the lines' load on the transformers they end on, and how close any conductor comes to each
    measure_transformers();
    if (m_step % m_in.diagnostics_int == 0) { write_transformers(time + dt, false); }
    if (sample) {
        for (std::size_t t = 0; t < m_transformers.size(); ++t) {
            const auto& L = m_tload[t];
            const Real d = m_tclear[t].distance;
            m_tstats[t].accumulate(time + dt, {L.horizontal_force, L.overturning_moment, L.over_allowable ? Real(1.0) : Real(0.0),
                                               d, d < m_in.flashover_distance ? Real(1.0) : Real(0.0)});
            if (write) { m_tstats[t].write(); }
        }
    }
    // nothing before stats_start: means of no samples would read as calm air (every line is sampled together)
    if (write && !m_gust_stats.empty() && m_gust_stats.front().num_samples() > 0) {
        for (const auto& st : m_gust_stats) { st.write(); }
        write_gusts();
    }
    // the force the lines and the towers' members exert on the air (minus the air's drag on them),
    // spread into the momentum sources ERF adds over this same step (the lines advance before the flow)
    if (m_in.drag_on_flow) { spread_drag(U, z_phys_nd, detJ_cc, geom); }
    if (write) { write_total_load(time + dt, first); }
    if (write && !m_cap.empty() && ParallelDescriptor::IOProcessor()) { m_cap.write_table(m_in.diagnostics_dir + "/capacities.csv"); }
    if (write) { write_intensity(); }
}

std::vector<double>
Conductors::sample_k (const std::vector<Real>& pos, const MultiFab& cons, const MultiFab* z_phys_nd, const Geometry& geom) const
{
    std::vector<Real> rho, rhok;
    erf_actuator::sample_cell_scalar(cons, Rho_comp, z_phys_nd, geom, pos, rho);
    erf_actuator::sample_cell_scalar(cons, RhoKE_comp, z_phys_nd, geom, pos, rhok);
    std::vector<double> k(rho.size());
    for (std::size_t p = 0; p < k.size(); ++p) {
        const double r = static_cast<double>(rho[p]);
        const double rk = static_cast<double>(rhok[p]);
        k[p] = (r > 0.0 && std::isfinite(rk)) ? std::max(rk / r, 0.0) : std::numeric_limits<double>::quiet_NaN();
    }
    return k;
}

void
Conductors::report_first_length_change (double first_check) const
{
    if (!m_thermal->settings().reference_temperature_given) { return; }
    // the lines were made at their input lengths: the first step changes them at once. The span that gains the most
    // tension and the one that lengthens the most
    struct Span { std::size_t line{0}; int k{0}; double strain{0.0}; };
    Span tight, slack;
    double rise = 0.0;
    for (std::size_t i = 0; i < m_placed.size(); ++i) {
        const double EA = static_cast<double>(m_placed[i].axial_stiffness);
        for (int k = 0; k < static_cast<int>(m_placed[i].lengths.size()); ++k) {
            const double e = m_thermal->span_thermal_strain(i, k);
            if (-EA * e > rise) { rise = -EA * e; tight = Span{i, k, e}; }
            if (e > slack.strain) { slack = Span{i, k, e}; }
        }
    }
    auto show = [this] (const Span& s, const char* how) {
        Print() << "conductors: conductors.thermal.reference_temperature " << how << " in the first step, all at once: span " << s.k + 1
                << " of line " << m_placed[s.line].name << " by " << 100.0 * std::abs(s.strain) << " %";
    };
    if (tight.strain < 0.0) {
        show(tight, "shortens spans");
        Print() << ", a pull of up to EA times that, " << rise << " N, before the span moves\n";
    }
    if (slack.strain > 0.0) {
        show(slack, "lengthens spans");
        Print() << ", which lets it drop and then pull hard as it comes taut\n";
    }
    if (m_cap.empty() || (tight.strain == 0.0 && slack.strain == 0.0)) { return; }
    const double start = m_in.check_start_time();
    if (start <= first_check) {
        Print() << "conductors: WARNING this start-up is checked against the capacities and can set their peaks: set "
                << "conductors.capacity_check_start past the time the lines need to settle\n";
    } else {
        Print() << "conductors: the capacities are checked from t = " << start << " s; the lines should have settled by then\n";
    }
}

void
Conductors::step_thermal (double time, double dt, const std::vector<std::vector<Real>>& wind, const MultiFab* cons,
                          const MultiFab& U, const MultiFab* z_phys_nd, const Geometry& geom, const StructureFire* fire,
                          bool write_row)
{
    if (cons == nullptr) {
        Abort("conductors.thermal_model = ieee738 needs the conserved state (rho, rho theta): the air's temperature at the nodes");
    }
    // the air's temperature at every line node and every heated member's Gauss points, from the equation of state (dry air)
    std::vector<Real> all;
    for (const auto& line : m_lines) {
        std::vector<Real> p = line->node_positions();
        lift_onto_ground(*line, p);
        all.insert(all.end(), p.begin(), p.end());
    }
    const std::size_t line_values = all.size() / 3;
    if (m_tower_thermal) {
        std::vector<Real> mp;
        for (const auto& v : m_member_points) { for (const double x : v) { mp.push_back(static_cast<Real>(x)); } }
        // a point below the terrain (a leg on a slope: the frame stands on its flat footing at the tower's centre) takes
        // the air at the terrain; the irradiance keeps the point where it is
        std::vector<Real> gh;
        ground_heights(z_phys_nd, geom, mp, gh);
        for (std::size_t p = 0; p < gh.size(); ++p) { mp[3*p+2] = std::max(mp[3*p+2], gh[p]); }
        // the sampler reads the cells around each point, which must be on the anchor level's grids
        std::string outside;
        const Real reach = std::max(geom.CellSize(0), geom.CellSize(1));
        if (!erf_actuator::points_covered_by(U.boxArray(), geom, mp, reach, outside,
                                             (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Footprint)) {
            Abort("conductors.thermal.towers: the point " + outside + " of a tower member is not covered, with the cells around it, by "
                  "the grids of the anchor level " + std::to_string(m_anchor) + "; refine around the whole tower");
        }
        all.insert(all.end(), mp.begin(), mp.end());
    }
    std::vector<Real> rho, rth;
    erf_actuator::sample_cell_scalar(*cons, Rho_comp, z_phys_nd, geom, all, rho);
    erf_actuator::sample_cell_scalar(*cons, RhoTheta_comp, z_phys_nd, geom, all, rth);
    std::vector<std::vector<double>> T_air(m_lines.size());
    std::size_t n0 = 0;
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const unsigned nn = m_lines[i]->num_nodes();
        T_air[i].resize(nn);
        for (unsigned m = 0; m < nn; ++m) {
            const Real r = rho[n0 + m], rt = rth[n0 + m];
            if (!(r > Real(0.0)) || !(rt > Real(0.0)) || !std::isfinite(rt)) {
                Abort("conductors." + m_lines[i]->name() + ": at node " + std::to_string(m) +
                      " the density or rho theta is not positive and finite, so the air has no temperature");
            }
            T_air[i][m] = static_cast<double>(getTgivenRandRTh(r, rt)) - 273.15;
        }
        n0 += nn;
    }
    // the same at the members' Gauss points, one value per point
    std::vector<double> T_pts(rho.size() - line_values);
    for (std::size_t p = 0; p < T_pts.size(); ++p) {
        const Real r = rho[line_values + p], rt = rth[line_values + p];
        if (!(r > Real(0.0)) || !(rt > Real(0.0)) || !std::isfinite(rt)) {
            Abort("conductors.thermal.towers: at a tower member's point the density or rho theta is not positive and finite, so the "
                  "air has no temperature");
        }
        T_pts[p] = static_cast<double>(getTgivenRandRTh(r, rt)) - 273.15;
    }
    // the fire's burning cells as point sources, at the terrain plus source_height
    std::vector<erf_conductors::FireSource> src;
    double r_min2 = 0.0;
    const bool has_fire = (fire != nullptr && fire->heat_release != nullptr);
    if (has_fire && !m_thermal->settings().radiative_fraction_given) {
        Abort("conductors.thermal.radiative_fraction is needed when the run has a fire (the fraction of its heat release it radiates)");
    }
    if (has_fire && !(m_thermal->settings().cutoff_radius > 0.0)) {
        Abort("conductors.thermal.cutoff_radius is needed (> 0, m) when the run has a fire: only burning cells within it of the "
              "lines are gathered every step");
    }
    // the domain's length where periodic, for the nearest image of a source
    const std::array<double,2> period{{geom.isPeriodic(0) ? static_cast<double>(geom.ProbLength(0)) : 0.0,
                                       geom.isPeriodic(1) ? static_cast<double>(geom.ProbLength(1)) : 0.0}};
    if (has_fire) {
        const auto& s = m_thermal->settings();
        std::array<double,3> lo{{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()}};
        std::array<double,3> hi{{-lo[0], -lo[1], -lo[2]}};
        for (std::size_t p = 0; p < all.size() / 3; ++p) {
            for (int d = 0; d < 3; ++d) {
                lo[static_cast<std::size_t>(d)] = std::min(lo[static_cast<std::size_t>(d)], static_cast<double>(all[3*p+static_cast<std::size_t>(d)]));
                hi[static_cast<std::size_t>(d)] = std::max(hi[static_cast<std::size_t>(d)], static_cast<double>(all[3*p+static_cast<std::size_t>(d)]));
            }
        }
        src = erf_conductors::gather_fire_sources(*fire, lo, hi, s.cutoff_radius, period);
        const double dA = static_cast<double>(fire->geom.CellSize(0)) * static_cast<double>(fire->geom.CellSize(1));
        r_min2 = dA / 3.14159265358979323846;
        if (!src.empty()) {
            std::vector<Real> sp(3 * src.size(), Real(0.0));
            for (std::size_t j = 0; j < src.size(); ++j) {
                sp[3*j] = static_cast<Real>(src[j].x);
                sp[3*j+1] = static_cast<Real>(src[j].y);
            }
            if (z_phys_nd != nullptr && !m_surface) {
                // the terrain under a source is read from the anchor level, which must cover it
                std::string outside;
                if (!erf_actuator::points_covered_by(U.boxArray(), geom, sp, Real(0.0),
                                                     outside, erf_actuator::CoverZ::Footprint)) {
                    Abort("conductors.thermal_model: a burning fire cell lies outside the conductors' anchor level " +
                          std::to_string(m_anchor) + " (" + outside + "), whose terrain gives the fire's height there; refine "
                          "that level over the fire or set conductors.thermal.cutoff_radius to leave far cells out");
                }
            }
            std::vector<Real> h;
            ground_heights(z_phys_nd, geom, sp, h);
            for (std::size_t j = 0; j < src.size(); ++j) { src[j].z = static_cast<double>(h[j]) + s.source_height; }
        }
    }
    m_thermal->advance(time, dt, m_lines, wind, T_air, src, r_min2, period, write_row);
    if (!m_tower_thermal) { return; }
    // each member's air temperature and the fire's irradiance on it: the Gauss means over its three points
    const auto& gw = erf_conductors::gauss_weights();
    std::vector<std::vector<double>> Tm(m_heated.size()), Em(m_heated.size());
    std::vector<erf_towers::FrameTower*> frames(m_heated.size(), nullptr);
    std::size_t q0 = 0;
    for (std::size_t h = 0; h < m_heated.size(); ++h) {
        frames[h] = frame_tower(m_heated[h]);
        const std::vector<double>& pts = m_member_points[h];
        const std::size_t nm = pts.size() / 9;
        const std::vector<double> E = src.empty() ? std::vector<double>(3 * nm, 0.0)
            : erf_conductors::fire_irradiance(pts, m_member_axes[h], src, m_thermal->settings().radiative_fraction,
                                              m_thermal->settings().cutoff_radius, r_min2, period);
        Tm[h].assign(nm, 0.0);
        Em[h].assign(nm, 0.0);
        for (std::size_t m = 0; m < nm; ++m) {
            for (std::size_t k = 0; k < 3; ++k) {
                Tm[h][m] += gw[k] * T_pts[q0 + 3 * m + k];
                Em[h][m] += gw[k] * E[3 * m + k];
            }
        }
        q0 += 3 * nm;
    }
    m_tower_thermal->advance(time, dt, frames, Tm, Em, write_row);
}

void
Conductors::sample_gusts (double t, const std::vector<std::vector<Real>>& uvw, const std::vector<double>& k)
{
    AMREX_ALWAYS_ASSERT(uvw.size() == m_lines.size());
    std::size_t first = 0;   // the line's first node in k
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& line = *m_lines[i];
        const LineInputs& s = m_placed[i];
        std::vector<Real> q;
        q.reserve(3 * static_cast<std::size_t>(s.num_spans()));
        for (int kk = 0; kk < s.num_spans(); ++kk) {
            const auto n = span_normal(i, kk);
            // root-mean-square over the span's nodes: the mean load goes with the mean of the square
            double wind2 = 0.0, normal2 = 0.0, kmean = 0.0;
            const unsigned n0 = line.span_first_node(kk), nn = line.span_num_nodes(kk);
            for (unsigned m = n0; m < n0 + nn; ++m) {
                const double u = static_cast<double>(uvw[i][3*m]), v = static_cast<double>(uvw[i][3*m+1]);
                const double un = u * n[0] + v * n[1];
                wind2 += u * u + v * v;
                normal2 += un * un;
                kmean += k[first + m];
            }
            q.insert(q.end(), {static_cast<Real>(std::sqrt(wind2 / nn)), static_cast<Real>(std::sqrt(normal2 / nn)),
                               static_cast<Real>(kmean / nn)});
        }
        m_gust_stats[i].accumulate(t, q);
        first += line.num_nodes();
    }
}

void
Conductors::setup_gusts (const Geometry& geom)
{
    using erf_conductors::GustType;
    const GustType g = m_in.gust();
    if (g == GustType::Event) {
        constexpr double pi = 3.14159265358979323846;
        const double a = static_cast<double>(m_in.gust_event_direction) * pi / 180.0;
        m_event.time = static_cast<double>(m_in.gust_event_time);
        m_event.speed = static_cast<double>(m_in.gust_event_speed);
        m_event.duration = static_cast<double>(m_in.gust_event_duration);
        m_event.ex = std::cos(a);
        m_event.ey = std::sin(a);
        m_event.x0 = m_in.has_gust_event_origin ? static_cast<double>(m_in.gust_event_origin[0]) : 0.5 * (geom.ProbLo(0) + geom.ProbHi(0));
        m_event.y0 = m_in.has_gust_event_origin ? static_cast<double>(m_in.gust_event_origin[1]) : 0.5 * (geom.ProbLo(1) + geom.ProbHi(1));
        Print() << "conductors: a travelling 1 - cos gust of " << m_in.gust_peak_factor << " sigma_u crosses (" << m_event.x0 << ", "
                << m_event.y0 << ") at t = " << m_event.time << " s, moving at " << m_event.speed << " m/s towards "
                << m_in.gust_event_direction << " degrees from +x and lasting " << m_event.duration << " s at a point; written to "
                << m_in.diagnostics_dir << "/gust_series.dat\n";
    }
    if (g == GustType::Random) {
        // one process per span, numbered line by line; a line that shares another's towers or names it in
        // gust_with takes that line's spans' processes, so that the conductors of a circuit move together; then
        // one per tower
        m_span_process.assign(m_placed.size(), {});
        m_process_span.clear();
        std::vector<std::size_t> owner(m_placed.size());
        for (std::size_t i = 0; i < m_placed.size(); ++i) {
            const std::string& o = m_in.gust_owner(m_placed[i]).name;
            owner[i] = 0;
            while (owner[i] < m_placed.size() && m_placed[owner[i]].name != o) { ++owner[i]; }
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(owner[i] < m_placed.size(), "Conductors::setup_gusts: no line owns a line's gusts");
            if (owner[i] != i) { continue; }
            for (int k = 0; k < m_placed[i].num_spans(); ++k) {
                m_span_process[i].push_back(m_process_span.size());
                m_process_span.emplace_back(i, k);
            }
        }
        for (std::size_t i = 0; i < m_placed.size(); ++i) {
            if (owner[i] == i) { continue; }
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(owner[owner[i]] == owner[i] &&
                                             m_span_process[owner[i]].size() == static_cast<std::size_t>(m_placed[i].num_spans()),
                                             "Conductors::setup_gusts: a line taking another's gusts needs as many spans "
                                             "(validate_settings did not run)");
            m_span_process[i] = m_span_process[owner[i]];
        }
        m_gust_z.assign(m_process_span.size() + m_towers.size(), 0.0);
        m_gust_z_set = false;
        // each process's name, line_span<k> or the tower's, so that a restart takes a process's value only for the
        // same process
        m_process_names.clear();
        for (const auto& [i, k] : m_process_span) { m_process_names.push_back(m_placed[i].name + "_span" + std::to_string(k + 1)); }
        for (const auto& t : m_towers) { m_process_names.push_back(t.name()); }
        Print() << "conductors: random gusts, " << m_process_span.size() << " span process(es) and " << m_towers.size()
                << " tower process(es), seed " << m_in.gust_seed << ", integral length ";
        if (m_in.has_gust_integral_length) { Print() << m_in.gust_integral_length << " m"; }
        else { Print() << "IEC 61400-1's 8.1 Lambda_1 at each height"; }
        Print() << "; written to " << m_in.diagnostics_dir << "/gust_series.dat\n";
    }
}

void
Conductors::add_gusts (double time, double dt, const std::vector<std::vector<Real>>& pos, std::vector<std::vector<Real>>& uvw,
                       const std::vector<double>& k, const std::vector<Real>& tpos, std::vector<Real>& tuvw, const std::vector<double>& tk)
{
    const bool event = (m_in.gust() == erf_conductors::GustType::Event);
    const double c = m_gust_sigma, g = static_cast<double>(m_in.gust_peak_factor);
    const double Ls = static_cast<double>(m_in.gust_span_length_scale);
    // the wind MoorDyn and the towers hold over the step is the wind at its middle
    const double t_mid = time + 0.5 * dt;
    // per line, per span: the mean k and the root-mean-square horizontal wind over its nodes
    std::vector<std::vector<double>> kspan(m_lines.size()), uspan(m_lines.size());
    std::size_t first = 0;
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& line = *m_lines[i];
        for (int s = 0; s < line.num_spans(); ++s) {
            const unsigned n0 = line.span_first_node(s), nn = line.span_num_nodes(s);
            double kk = 0.0, u2 = 0.0;
            for (unsigned m = n0; m < n0 + nn; ++m) {
                const double u = static_cast<double>(uvw[i][3*m]), v = static_cast<double>(uvw[i][3*m+1]);
                kk += k[first + m];
                u2 += u * u + v * v;
            }
            kspan[i].push_back(kk / nn);
            uspan[i].push_back(std::sqrt(u2 / nn));
        }
        first += line.num_nodes();
    }
    // per tower, over its drag nodes weighted by each node's share of the fluctuating load, the face area it stands
    // for (its drag width times its length) times the horizontal wind on it (the drag's fluctuation is 2 q Cf A U u'):
    // the mean k, the root-mean-square horizontal wind and the mean height above the base, which are then the
    // structure's and do not follow the number or the layout of the drag nodes; in still air (no wind on any node)
    // the area alone weights them, which leaves the amplitude defined and the time scale infinite anyway. Also the
    // highest node (whose gust the series logs)
    const std::size_t nt = m_towers.size();
    std::vector<double> ktow(nt, 0.0), utow(nt, 0.0), zmean(nt, 0.0), ztop(nt, 0.0);
    std::vector<std::size_t> top(nt, 0);
    first = 0;
    for (std::size_t t = 0; t < nt; ++t) {
        const auto& nodes = m_towers[t].nodes();
        std::vector<double> area(nodes.size()), speed(nodes.size());
        double load = 0.0, face = 0.0;
        for (std::size_t j = 0; j < nodes.size(); ++j) {
            const double u = static_cast<double>(tuvw[3*(first+j)]), v = static_cast<double>(tuvw[3*(first+j)+1]);
            const double z = static_cast<double>(nodes[j].pos[2] - m_towers[t].base()[2]);
            area[j] = static_cast<double>(nodes[j].drag_width) * static_cast<double>(nodes[j].length);
            speed[j] = std::hypot(u, v);
            load += area[j] * speed[j];
            face += area[j];
            if (j == 0 || z > ztop[t]) { ztop[t] = z; top[t] = j; }
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(face > 0.0, "Conductors::add_gusts: a tower's drag nodes stand for no face area");
        const bool still = !(load > 0.0);
        double u2 = 0.0, sum = 0.0;
        for (std::size_t j = 0; j < nodes.size(); ++j) {
            const double w = still ? area[j] : area[j] * speed[j];
            const double z = static_cast<double>(nodes[j].pos[2] - m_towers[t].base()[2]);
            ktow[t] += w * tk[first + j];
            u2 += w * speed[j] * speed[j];
            zmean[t] += w * z;
            sum += w;
        }
        ktow[t] /= sum;
        utow[t] = std::sqrt(u2 / sum);
        zmean[t] /= sum;
        first += nodes.size();
    }
    if (!event) {
        // step every process by dt, T = L_u / U; the first step that needs them draws them from the stationary law
        const auto seed = static_cast<std::uint64_t>(m_in.gust_seed);
        const auto step = static_cast<std::uint64_t>(m_step);
        auto advance_z = [&] (std::size_t p, double height, double U) {
            const double Lu = m_in.has_gust_integral_length ? static_cast<double>(m_in.gust_integral_length)
                                                            : erf_conductors::gust_integral_length(height);
            const double T = erf_conductors::gust_time_scale(Lu, U);
            const double xi = erf_conductors::gust_normal(seed, static_cast<std::uint64_t>(p), step);
            m_gust_z[p] = m_gust_z_set ? erf_conductors::gust_ou_step(m_gust_z[p], dt, T, xi) : xi;
        };
        for (std::size_t p = 0; p < m_process_span.size(); ++p) {
            const auto [i, s] = m_process_span[p];
            advance_z(p, span_height(i, s), uspan[i][static_cast<std::size_t>(s)]);
        }
        for (std::size_t t = 0; t < nt; ++t) { advance_z(m_process_span.size() + t, zmean[t], utow[t]); }
        m_gust_z_set = true;
    }
    // the unit vector along the mean horizontal wind of the points [n0, n0 + nn) of w (3 components each): a span's,
    // string's or tower's gust acts along it at all its points; zero where that mean wind is zero
    auto direction = [] (const std::vector<Real>& w, std::size_t n0, std::size_t nn) {
        double u = 0.0, v = 0.0;
        for (std::size_t m = n0; m < n0 + nn; ++m) { u += static_cast<double>(w[3*m]); v += static_cast<double>(w[3*m+1]); }
        const double h = std::hypot(u, v);
        return (h > 0.0) ? std::array<double,2>{{u / h, v / h}} : std::array<double,2>{{0.0, 0.0}};
    };
    // add a gust (m/s) along the horizontal direction d to the wind w (3 components) at a point
    auto push = [] (Real* w, double gust, const std::array<double,2>& d) {
        w[0] = static_cast<Real>(static_cast<double>(w[0]) + gust * d[0]);
        w[1] = static_cast<Real>(static_cast<double>(w[1]) + gust * d[1]);
    };
    m_gust_series.clear();
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        const ConductorLine& line = *m_lines[i];
        // each span's amplitude g sigma_u (event) or gust sigma_u sqrt(B) z (random)
        std::vector<double> a(static_cast<std::size_t>(line.num_spans()));
        for (int s = 0; s < line.num_spans(); ++s) {
            const auto ss = static_cast<std::size_t>(s);
            const double sigma = c * std::sqrt(kspan[i][ss]);
            const double chord = static_cast<double>(m_placed[i].conductor_chord(s));
            a[ss] = event ? g * sigma
                          : sigma * std::sqrt(erf_conductors::gust_background_factor(chord, Ls)) * m_gust_z[m_span_process[i][ss]];
        }
        // the gust at node m of the line from the amplitude A: the event's shape there, at the step's middle
        auto gust_at = [&] (unsigned m, double A) {
            if (!event) { return A; }
            const double x = static_cast<double>(pos[i][3*m]), y = static_cast<double>(pos[i][3*m+1]);
            return A * erf_conductors::gust_event_shape(erf_conductors::gust_event_phase(m_event, x, y, t_mid));
        };
        for (int s = 0; s < line.num_spans(); ++s) {
            const unsigned n0 = line.span_first_node(s), nn = line.span_num_nodes(s);
            const double A = a[static_cast<std::size_t>(s)];
            const auto d = direction(uvw[i], n0, nn);
            for (unsigned m = n0; m < n0 + nn; ++m) { push(&uvw[i][3*m], gust_at(m, A), d); }
            m_gust_series.push_back(gust_at(n0 + (nn - 1) / 2, A));
        }
        for (int j = 0; j < line.num_insulators(); ++j) {
            // string j hangs at tower j + 1, between spans j and j + 1
            const auto jj = static_cast<std::size_t>(j);
            const double A = 0.5 * (a[jj] + a[jj + 1]);
            const unsigned n0 = line.string_first_node(j), nn = line.string_num_nodes(j);
            const auto d = direction(uvw[i], n0, nn);
            for (unsigned m = n0; m < n0 + nn; ++m) { push(&uvw[i][3*m], gust_at(m, A), d); }
        }
    }
    first = 0;
    for (std::size_t t = 0; t < nt; ++t) {
        const double sigma = c * std::sqrt(ktow[t]);
        const double A = event ? g * sigma
                               : sigma * std::sqrt(erf_conductors::tower_background_factor(
                                             static_cast<double>(m_towers[t].arm_height() + m_towers[t].type().peak), Ls)) *
                                 m_gust_z[m_process_span.size() + t];
        const auto d = direction(tuvw, first, m_towers[t].nodes().size());
        for (std::size_t j = 0; j < m_towers[t].nodes().size(); ++j) {
            const std::size_t q = 3 * (first + j);
            const double gust = event ? A * erf_conductors::gust_event_shape(erf_conductors::gust_event_phase(
                                                m_event, static_cast<double>(tpos[q]), static_cast<double>(tpos[q+1]), t_mid))
                                      : A;
            push(&tuvw[q], gust, d);
            if (j == top[t]) { m_gust_series.push_back(gust); }
        }
        first += m_towers[t].nodes().size();
    }
}

void
Conductors::write_gust_series (double time, bool first) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    if (erf_actuator::open_log(out, m_in.diagnostics_dir + "/gust_series.dat", first)) {
        out << "time";
        for (const LineInputs& s : m_placed) { for (int k = 0; k < s.num_spans(); ++k) { out << " " << s.span_name(k); } }
        for (const auto& t : m_towers) { out << " " << t.name(); }
        out << "\n";
    }
    out << std::setprecision(10) << time;
    for (const double gust : m_gust_series) { out << " " << gust; }
    out << "\n";
}

std::array<double,2>
Conductors::span_normal (std::size_t i, int k) const
{
    const LineInputs& s = m_placed[i];
    const auto& a = s.conductor_point(k);
    const auto& b = s.conductor_point(k + 1);
    const double dx = static_cast<double>(b[0] - a[0]), dy = static_cast<double>(b[1] - a[1]);
    const double h = std::hypot(dx, dy);
    // validate_settings refuses such a span with a gust_type
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(h > 1.0e-6, "Conductors::span_normal: the span has no horizontal extent");
    return {{-dy / h, dx / h}};
}

double
Conductors::span_height (std::size_t i, int k) const
{
    std::size_t ip = 0;
    for (std::size_t j = 0; j < i; ++j) { ip += static_cast<std::size_t>(m_placed[j].num_spans() + 1); }
    const LineInputs& s = m_placed[i];
    const double za = static_cast<double>(s.conductor_point(k)[2] - m_ground[ip + static_cast<std::size_t>(k)]);
    const double zb = static_cast<double>(s.conductor_point(k + 1)[2] - m_ground[ip + static_cast<std::size_t>(k) + 1]);
    return 0.5 * (za + zb);
}

void
Conductors::write_gusts () const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    const std::string file = m_in.diagnostics_dir + "/gusts.csv";
    std::ofstream out(file, std::ios::trunc);
    if (!out) { Abort("cannot write '" + file + "'"); }
    out << "line,span,height,chord,wind,normal_wind,k,sigma,normal_sigma,intensity,gust_response,gust_wind,mean_load,peak_load,valid\n"
        << std::setprecision(10);
    for (std::size_t i = 0; i < m_placed.size(); ++i) {
        const LineInputs& s = m_placed[i];
        const auto& st = m_gust_stats[i];
        for (int k = 0; k < s.num_spans(); ++k) {
            const std::size_t q = 3 * static_cast<std::size_t>(k);
            const double wind = static_cast<double>(st.mean(q));
            // the normal component's root-mean-square never exceeds the speed's; clip roundoff
            const double normal = std::min(static_cast<double>(st.mean(q + 1)), wind);
            const double kmean = static_cast<double>(st.mean(q + 2));
            const auto G = erf_conductors::span_gust(wind, normal, kmean, static_cast<double>(s.conductor_chord(k)),
                                                     static_cast<double>(s.diameter), static_cast<double>(s.drag_coefficient),
                                                     static_cast<double>(m_in.air_density), m_gust_sigma,
                                                     static_cast<double>(m_in.gust_peak_factor),
                                                     static_cast<double>(m_in.gust_span_length_scale));
            out << s.name << "," << k + 1 << "," << span_height(i, k) << "," << s.conductor_chord(k) << "," << wind << "," << normal << ","
                << kmean << "," << G.sigma << "," << G.normal_sigma << "," << G.intensity << "," << G.gust_response << ","
                << G.gust_wind << "," << G.mean_load << "," << G.peak_load << "," << (G.linear_valid ? 1 : 0) << "\n";
        }
    }
    if (!out) { Abort("cannot write '" + file + "'"); }
}

void
Conductors::spread_drag (const MultiFab& U, const MultiFab* z_phys_nd, const MultiFab* detJ_cc, const Geometry& geom)
{
    const BoxArray ba = amrex::convert(U.boxArray(), IntVect(0,0,0));
    if (!m_src_defined || m_src_x.boxArray() != amrex::convert(ba, IntVect(1,0,0)) || m_src_x.DistributionMap() != U.DistributionMap()) {
        const DistributionMapping& dm = U.DistributionMap();
        m_src_x.define(amrex::convert(ba, IntVect(1,0,0)), dm, 1, 0);
        m_src_y.define(amrex::convert(ba, IntVect(0,1,0)), dm, 1, 0);
        m_src_z.define(amrex::convert(ba, IntVect(0,0,1)), dm, 1, 0);
        m_src_defined = true;
    }
    // the force each node exerts on the air is minus the air's drag on it, spread with the width of its line or its
    // tower's type (m); groups holds where each line's and tower's points end in pos, and its width in cells
    std::vector<Real> pos, force, eps;
    std::vector<std::size_t> ends;
    std::vector<std::string> names;
    std::vector<Real> reach;
    const Real dx = geom.CellSize(0);
    for (const auto& span : m_lines) {
        std::vector<Real> p = span->node_positions();
        lift_onto_ground(*span, p);
        pos.insert(pos.end(), p.begin(), p.end());
        const Real e = m_in.line_epsilon(span->inputs());
        for (unsigned n = 0; n < span->num_nodes(); ++n) {
            const auto f = span->node_drag(n);
            force.insert(force.end(), {-f[0], -f[1], -f[2]});
            eps.push_back(e * dx);
        }
        ends.push_back(pos.size());
        names.push_back("line " + span->name());
        reach.push_back(coverage_reach(geom, e));
    }
    for (const auto& t : m_towers) {
        const auto nodes = t.current_nodes();
        const Real e = m_in.tower_epsilon(t.type());
        for (std::size_t n = 0; n < nodes.size(); ++n) {
            const auto& p = nodes[n].pos;
            pos.insert(pos.end(), {p[0], p[1], p[2]});
            force.insert(force.end(), {-t.loads()[3*n], -t.loads()[3*n+1], -t.loads()[3*n+2]});
            eps.push_back(e * dx);
        }
        ends.push_back(pos.size());
        names.push_back("tower " + t.name());
        reach.push_back(coverage_reach(geom, e));
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(3 * eps.size() == pos.size() && force.size() == pos.size(),
                                     "Conductors::spread_drag: one force and one width per line or tower node");
    // the support: each spread point with its group's reach, for ERF's finer-level check
    m_support.clear();
    m_support.reserve(eps.size());
    {
        std::size_t g = 0;
        for (std::size_t i = 0; i < eps.size(); ++i) {
            while (3 * i >= ends[g]) { ++g; }
            const Real r = reach[g];
            m_support.emplace_back(pos[3*i] - r, pos[3*i+1] - r, pos[3*i+2] - r,
                                   pos[3*i] + r, pos[3*i+1] + r, pos[3*i+2] + r);
        }
    }
    {
        std::string err = erf_conductors::first_nonfinite(force, 3, "the force (N) on the air of spread point");
        if (err.empty()) { err = erf_conductors::first_nonfinite(pos, 3, "the position (m) of spread point"); }
        if (!err.empty()) {
            Abort("conductors.drag_on_flow: " + err + " (the line nodes, then the tower nodes); it is not spread into the flow");
        }
    }
    {
        // the kernel reaches 3 epsilon around each point: on the anchor level's grids, or the force would be
        // renormalised over the faces present (checked here too, since a prescribed wind samples nothing)
        // with z_phys_nd a node's cell is not its height over dz: the grids must then stand over the reach across in
        // every cell the heights within reach may lie in, which the mesh's lowest and highest ground and spacing bound
        erf_actuator::ZBounds zb;
        if (z_phys_nd != nullptr) { zb = erf_actuator::mesh_z_bounds(*z_phys_nd, geom); }
        const std::string outside = first_uncovered(U.boxArray(), geom, pos, ends, names, reach,
                                                    (z_phys_nd == nullptr) ? erf_actuator::CoverZ::Reach : erf_actuator::CoverZ::Column,
                                                    (z_phys_nd == nullptr) ? nullptr : &zb);
        if (!outside.empty()) {
            Abort("conductors.drag_on_flow: the point " + outside + ", is not covered, with its drag's reach of 3 epsilon "
                  "cells of its line or tower type, by the grids of the anchor level " + std::to_string(m_anchor) +
                  "; refine around the lines and towers that far" +
                  ((z_phys_nd == nullptr) ? std::string() : std::string(" (on a terrain-following or stretched mesh, over "
                                                                          "every height the reach may span on the mesh)")));
        }
    }
    erf_actuator::spread_forces(pos, force, eps, z_phys_nd, detJ_cc, geom, m_src_x, m_src_y, m_src_z);
    m_source_integral = {{erf_actuator::integrate_source(0, m_src_x, detJ_cc, geom),
                          erf_actuator::integrate_source(1, m_src_y, detJ_cc, geom),
                          erf_actuator::integrate_source(2, m_src_z, detJ_cc, geom)}};
}

void
Conductors::add_momentum_sources (int lev, MultiFab& xmom_src, MultiFab& ymom_src, MultiFab& zmom_src) const
{
    if (lev != m_anchor || !m_src_defined) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(xmom_src.boxArray() == m_src_x.boxArray() && xmom_src.DistributionMap() == m_src_x.DistributionMap(),
                                     "Conductors: the momentum sources were built on a different grid or distribution than ERF's");
    MultiFab::Add(xmom_src, m_src_x, 0, 0, 1, 0);
    MultiFab::Add(ymom_src, m_src_y, 0, 0, 1, 0);
    MultiFab::Add(zmom_src, m_src_z, 0, 0, 1, 0);
}

void
Conductors::cell_sources (int lev, MultiFab& dst, int comp) const
{
    dst.setVal(0.0, comp, 3, 0);
    if (lev != m_anchor || !m_src_defined) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(amrex::convert(m_src_x.boxArray(), IntVect(0,0,0)) == dst.boxArray() &&
                                     m_src_x.DistributionMap() == dst.DistributionMap(),
                                     "Conductors::cell_sources: the plot grid differs from the grid the sources were spread on");
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto sx = m_src_x.const_array(mfi);
        const auto sy = m_src_y.const_array(mfi);
        const auto sz = m_src_z.const_array(mfi);
        const auto d = dst.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            d(i,j,k,comp)   = Real(0.5) * (sx(i,j,k) + sx(i+1,j,k));
            d(i,j,k,comp+1) = Real(0.5) * (sy(i,j,k) + sy(i,j+1,k));
            d(i,j,k,comp+2) = Real(0.5) * (sz(i,j,k) + sz(i,j,k+1));
        });
    }
}

void
Conductors::write_total_load (double time, bool first) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out;
    const bool header = erf_actuator::open_log(out, m_in.diagnostics_dir + "/total_load.dat", first);
    if (header) { out << "time drag_x drag_y drag_z force_on_air_x force_on_air_y force_on_air_z source_x source_y source_z\n"; }
    // the force the lines and the towers' members put into the air is minus the air's drag on them,
    // and only with drag_on_flow
    const Real on = m_in.drag_on_flow ? Real(-1.0) : Real(0.0);
    out << std::setprecision(10) << time;
    for (int d = 0; d < 3; ++d) { out << " " << m_drag_total[d]; }
    for (int d = 0; d < 3; ++d) { out << " " << on * m_drag_total[d]; }
    for (int d = 0; d < 3; ++d) { out << " " << m_source_integral[d]; }
    out << "\n";
}

namespace erf_conductors {

void trim_log_after (const std::string& fname, double t, bool at_too)
{
    std::ifstream in(fname);
    if (!in) { return; }
    std::vector<std::string> kept;
    std::string line;
    bool dropped = false;
    // the logs print the time to ten significant digits
    const double tol = 1.0e-9 * std::max(1.0, std::abs(t));
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        double row_t = 0.0;
        if ((ls >> row_t) && (row_t > t + tol || (at_too && row_t > t - tol))) { dropped = true; continue; }
        kept.push_back(line);
    }
    in.close();
    if (!dropped) { return; }
    std::ofstream out(fname, std::ios::trunc);
    if (!out) { Abort("cannot rewrite the conductor log '" + fname + "'"); }
    for (const auto& l : kept) { out << l << "\n"; }
}

std::string coupling_converged (const std::vector<double>& F0, const std::vector<double>& F, const std::vector<double>& Fn,
                                double tolerance, bool& converged)
{
    converged = false;
    for (const auto* v : {&F0, &F, &Fn}) {
        const std::string err = first_nonfinite(*v, 3, "the lines' pull (N) on tower attachment");
        if (!err.empty()) { return err; }
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(F.size() == Fn.size(), "coupling_converged: the iterate and the pulls differ in size");
    double scale = 1.0;
    for (const double f : F0) { scale = std::max(scale, std::abs(f)); }
    double rmax = 0.0;
    for (std::size_t c = 0; c < F.size(); ++c) { rmax = std::max(rmax, std::abs(Fn[c] - F[c])); }
    converged = (rmax <= tolerance * scale);
    return std::string();
}

std::string restart_mismatch (bool saved_tower_motion, bool towers_move, double saved_offset, double surface_offset)
{
    if (towers_move && !saved_tower_motion) {
        return "it holds no tower sway, but a tower type of conductors.tower_types moves (a frequency, frame_file or "
               "frame_panels); the tower types must match the run being restarted";
    }
    if (saved_tower_motion && !towers_move) {
        return "it holds tower sway, but no tower type of conductors.tower_types moves (a frequency, frame_file or "
               "frame_panels); the tower types must match the run being restarted";
    }
    if (std::isfinite(saved_offset) && std::abs(saved_offset - surface_offset) > 1.0e-12 * std::max(1.0, std::abs(surface_offset))) {
        return "conductors.surface_offset (" + std::to_string(surface_offset) + " m) differs from the checkpoint's (" +
               std::to_string(saved_offset) + " m), the frame MoorDyn's saved state is in";
    }
    return std::string();
}

std::string tower_forms_mismatch (const std::string& type_name, bool recorded, const std::array<int,3>& saved,
                                  const std::array<int,3>& now)
{
    static const char* keys[3] = {"diagonal_wind_factor", "arm_outside_shaft", "angle_principal_axes"};
    const std::string key = "conductors." + type_name + ".";
    std::string changed, names;
    for (std::size_t i = 0; i < 3; ++i) {
        if (saved[i] == now[i]) { continue; }
        changed += (changed.empty() ? "" : ", ") + key + keys[i] + (now[i] ? " = true" : " = false");
        names += (names.empty() ? "" : ", ") + key + keys[i];
    }
    if (changed.empty()) { return std::string(); }
    if (!recorded) {
        return "it was written before the tower forms were recorded, so with the earlier ones; a restart from it needs them: "
               "set " + names + " to false";
    }
    return "tower type " + type_name + " was written with other forms than the inputs give (" + changed + "); they set the "
           "towers' drag nodes, drag and frame, which the checkpoint's sway, statistics and node forces belong to, so a restart "
           "cannot change them";
}

} // namespace erf_conductors
