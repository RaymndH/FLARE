// The model's span rating against the ampacities a manufacturer prints for 29 bare conductors
// (Structures/Tools/wire_types/wire_types.csv: Prysmian TransPowr ACSR, AAC, AAAC and ACSS catalogs).
//
// TheRatingIsTheCatalogsAmpacity: steady_rating() at 75 C, and at 200 C for ACSS, in the catalogs' weather (25 C air,
//     a 2 ft/s crosswind, 96.0 W/ft^2 of sun, sea level, absorptivity and emissivity 0.5) with the catalogs' diameter
//     and resistances, within the rounding of the printed numbers and 0.1 %.
// ACSSsResistanceAt200CFollowsFrom25And75C: the line through the resistances at 25 and 75 C, which the model
//     extends, gives the catalog's resistance at 200 C within 2.5 % (the largest
//     difference is 2.0 %, Cardinal; the core under three aluminium layers makes the line steeper near 75 C).

#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <ERF_LineThermal.H>

using namespace erf_conductors;

namespace {

constexpr double foot = 0.3048;      // m
constexpr double half_pi = 1.57079632679489661923;

using Row = std::map<std::string, std::string>;

std::vector<std::string> cells (std::string line)
{
    if (!line.empty() && line.back() == '\r') { line.pop_back(); }
    std::vector<std::string> v;
    std::istringstream s(line);
    for (std::string c; std::getline(s, c, ','); ) { v.push_back(c); }
    if (!line.empty() && line.back() == ',') { v.emplace_back(); }
    return v;
}

std::vector<Row> wire_types ()
{
    std::ifstream f(ERF_WIRE_TYPES_CSV);
    std::vector<Row> rows;
    std::string line;
    if (!std::getline(f, line)) { return rows; }
    if (line.rfind("\xEF\xBB\xBF", 0) == 0) { line.erase(0, 3); }     // the mark a spreadsheet's UTF-8 file starts with
    const std::vector<std::string> head = cells(line);
    while (std::getline(f, line)) {
        const std::vector<std::string> v = cells(line);
        if (v.empty()) { continue; }
        EXPECT_EQ(v.size(), head.size()) << line;
        Row r;
        for (std::size_t i = 0; i < head.size() && i < v.size(); ++i) { r[head[i]] = v[i]; }
        rows.push_back(r);
    }
    return rows;
}

double value (const Row& r, const std::string& column) { return std::stod(r.at(column)); }

/** Half a step of the printed ampacity (5 A) and of the printed resistance's last digit, and 0.1 % for the rest [A]. */
double allowed (double amps, const std::string& ohms)
{
    const double digit = std::pow(10.0, -static_cast<double>(ohms.size() - ohms.find('.') - 1));
    return 2.5 + amps * (0.25 * digit / std::stod(ohms) + 0.001);
}

LineThermalProps props (const Row& r)
{
    LineThermalProps p;
    p.diameter = value(r, "diameter_in") * 0.0254;
    p.absorptivity = 0.5;
    p.emissivity = 0.5;
    p.resistance = {{value(r, "resistance_25C_ohm_per_kft") / (1000.0 * foot), value(r, "resistance_75C_ohm_per_kft") / (1000.0 * foot)}};
    p.resistance_temperatures = {{25.0, 75.0}};
    return p;
}

} // namespace

TEST(WireTypes, TheRatingIsTheCatalogsAmpacity)
{
    const std::vector<Row> rows = wire_types();
    ASSERT_GE(rows.size(), 29u) << ERF_WIRE_TYPES_CSV;
    ThermalSettings s;
    s.solar_flux = 96.0 / (foot * foot);
    int hot = 0;
    for (const Row& r : rows) {
        const std::string name = r.at("family") + "/" + r.at("code");
        LineThermalProps p = props(r);
        const double amps = value(r, "ampacity_75C_A");
        EXPECT_NEAR(steady_rating(p, s, 75.0, 25.0, 25.0, 2.0 * foot, half_pi, 0.0), amps,
                    allowed(amps, r.at("resistance_75C_ohm_per_kft"))) << name;
        if (r.at("ampacity_200C_A").empty()) { continue; }
        ++hot;
        p.resistance = {{p.resistance[0], value(r, "resistance_200C_ohm_per_kft") / (1000.0 * foot)}};
        p.resistance_temperatures = {{25.0, 200.0}};
        const double amps_hot = value(r, "ampacity_200C_A");
        EXPECT_NEAR(steady_rating(p, s, 200.0, 25.0, 25.0, 2.0 * foot, half_pi, 0.0), amps_hot,
                    allowed(amps_hot, r.at("resistance_200C_ohm_per_kft"))) << name << " at 200 C";
    }
    EXPECT_GE(hot, 8) << "the ACSS sizes";
}

TEST(WireTypes, ACSSsResistanceAt200CFollowsFrom25And75C)
{
    int n = 0;
    for (const Row& r : wire_types()) {
        if (r.at("resistance_200C_ohm_per_kft").empty()) { continue; }
        ++n;
        const double hot = value(r, "resistance_200C_ohm_per_kft") / (1000.0 * foot);
        EXPECT_NEAR(props(r).resistance_at(200.0), hot, 0.025 * hot) << r.at("code");
    }
    EXPECT_GE(n, 8);
}
