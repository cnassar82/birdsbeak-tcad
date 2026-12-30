// Silicide growth: reaction constants, kinetics and dopant push-out (silicide.hpp).
#include "suprem_core/silicide.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "suprem_core/locate.hpp"

namespace suprem_core {

namespace { constexpr double kB = 8.617333e-5; constexpr int kSteps = 400; }

// Thickness ratios from the molar volumes (Si 12.06, Co 6.62, Ni 6.59 cm^3/mol; CoSi 13.2, CoSi2 23.3,
// NiSi 14.6, NiSi2 23.8).
bool silicide_reaction(int stage, int metal, SilicideReaction &r)
{
    r = SilicideReaction();
    if (stage == 1 && metal == CO) {
        // Activation energy 1.9 eV: Lau, Mayer & Tu, J. Appl. Phys. 49, 4005 (1978).  No prefactor was found
        // in the literature: 1.0 cm^2/s is an estimate that meets the two lower limits known, 25 nm Co fully
        // reacted in 30 min at 450 C (Comrie 2013, > 0.25) and 15 nm in 30 s at 550 C (US 5,780,362, > 0.13).
        r = {CO, COSI, 1.82, 2.02, 1.0, 1.9, 0, 0, "Co", "CoSi"};
        return true;
    }
    if (stage == 2 && metal == CO) {
        // Growth: van Gurp 1975, Appelbaum 1985, Barge 1995.  Nucleation: onset at 520 C (2 C/min) and 560 C
        // (1 C/s) of the same film, Comrie et al., J. Appl. Phys. 113, 234902 (2013): 4.70 eV, 346 s at 520 C.
        r = {COSI, COSI2, 0.901, 1.743, 2.0, 2.30, 4.70, 540.7, "CoSi", "CoSi2"};
        return true;
    }
    if (stage == 1 && metal == NI) {
        // Prefactor fitted at 1.55 eV to real-time RBS at 2 C/min, Demeulemeester et al., J. Appl. Phys. 113,
        // 163504 (2013), 8 nm rms on a 190 nm film (0.015 until 2026-12-30: 17 times too slow).
        r = {NI, NISI, 1.83, 2.22, 0.256, 1.55, 0, 0, "Ni", "NiSi"};
        return true;
    }
    if (stage == 2 && metal == NI) {
        // Growth: Lien, Nicolet & Lau 1984 (evaporated silicon).  Nucleation on crystalline silicon: the
        // transition rises from 700 C at 60 s to 800 C at 1 s (Wong & Chua, MRS Proc., abstract): 3.68 eV.
        r = {NISI, NISI2, 0.824, 1.635, 5.0e-4, 1.65, 3.68, 700, "NiSi", "NiSi2"};
        return true;
    }
    return false;
}

double parabolic_growth(double x0, double x_max, const SilicideReaction &r, double t0_C, double t1_C, double time_s,
                        double f0, double &f_end)
{
    f_end = 1;
    if (x0 >= x_max) { f_end = f0; return x_max; }
    double x2 = x0 * x0;
    const double dt = time_s * (1 - f0) / kSteps;
    for (int i = 0; i < kSteps; ++i) {
        const double f = f0 + (1 - f0) * (i + 0.5) / kSteps, T = 273.15 + t0_C + (t1_C - t0_C) * f;
        const double add = r.K0 * std::exp(-r.Ea / (kB * T)) * dt;
        if (x2 + add >= x_max * x_max) {
            f_end = f0 + (1 - f0) * (i + (x_max * x_max - x2) / add) / kSteps;
            return x_max;
        }
        x2 += add;
    }
    return std::sqrt(x2);
}

double nucleation(double used, const SilicideReaction &r, double t0_C, double t1_C, double time_s, double f0, double &f_nuc)
{
    f_nuc = 1;
    if (used >= 1) { f_nuc = f0; return 1; }
    const double dt = time_s * (1 - f0) / kSteps;
    for (int i = 0; i < kSteps; ++i) {
        const double f = f0 + (1 - f0) * (i + 0.5) / kSteps, T_C = t0_C + (t1_C - t0_C) * f;
        double add;
        if (r.T60_C <= 0) add = T_C >= 350 ? 2 : 0;   // no barrier: amorphous silicon, from about 350 C (Lien 1984)
        else add = dt / 60 * std::exp(-r.Enuc / kB * (1 / (273.15 + T_C) - 1 / (273.15 + r.T60_C)));
        if (used + add >= 1) {
            f_nuc = f0 + (1 - f0) * (i + (add > 1 ? 0 : (1 - used) / add)) / kSteps;
            return 1;
        }
        used += add;
    }
    return used;
}

void conserve_silicide_stack(const Mesh &before, Mesh &after, int from, int to)
{
    auto inventory = [&](const Mesh &m, size_t slot, bool all) {
        double sum = 0;
        for (int t = 0; t < (int)m.triangle.size(); ++t) {
            const int mat = m.material_of(t);
            if (mat != from && mat != to && !(all && (mat == SI || mat == POLY))) continue;
            const double a = std::fabs(orient2(m, t)) / 6;
            for (int k = 0; k < 3; ++k) { const int n = m.node_at(m.triangle[t].v[k], mat); if (n >= 0) sum += a * m.node[n].value[slot]; }
        }
        return sum;
    };
    after.rebuild_index();
    for (size_t s = 0; s < after.species.size(); ++s) {
        const int sp = after.species[s];
        if (!((sp >= 2 && sp <= 5) || (sp >= 20 && sp <= 23))) continue;    // As, P, Sb, B: total and active
        const double in = inventory(after, s, false);
        if (!(in > 0)) continue;
        const double scale = 1 + (inventory(before, s, true) - inventory(after, s, true)) / in;
        if (scale < 0.2 || scale > 5) continue;
        for (Node &nd : after.node) if (nd.material == from || nd.material == to) nd.value[s] *= scale;
    }
}

double silicide_push(const Mesh &before, Mesh &after, const std::vector<int> &silicides, int to, double d_um,
                     const double keep[4], double lambda_um)
{
    auto which = [](int species) {
        switch (species) {
        case 2: case 20: return 0;   // As
        case 3: case 21: return 1;   // P
        case 4: case 22: return 2;   // Sb
        case 5: case 23: return 3;   // B
        default: return -1;
        }
    };
    std::vector<int> slots;
    for (int s = 0; s < (int)before.species.size(); ++s) {
        const int w = which(before.species[s]);
        if (w >= 0 && keep[w] < 0.999) slots.push_back(s);
    }
    if (slots.empty() || !(d_um > 0) || !(lambda_um > 0)) return 0;
    auto is_sil = [&](int m) { return std::find(silicides.begin(), silicides.end(), m) != silicides.end(); };
    auto is_semi = [](int m) { return m == SI || m == POLY; };

    // the front before the step
    struct Seg { Point a, b; int silicide; };
    std::vector<Seg> front;
    double xa = 1e30, xb = -1e30, ya = 1e30, yb = -1e30;
    for (const Triangle &t : before.triangle) {
        if (!is_semi(before.region_material[t.region])) continue;
        for (int j = 0; j < 3; ++j) {
            if (silicides.empty() ? t.nb[j] != EXPOSED : (t.nb[j] < 0 || !is_sil(before.material_of(t.nb[j])))) continue;
            const Point &a = before.point[t.v[(j + 1) % 3]], &b = before.point[t.v[(j + 2) % 3]];
            front.push_back({a, b, silicides.empty() ? (int)GAS : before.material_of(t.nb[j])});
            for (const Point &p : {a, b}) { xa = std::min(xa, p.x); xb = std::max(xb, p.x); ya = std::min(ya, p.y); yb = std::max(yb, p.y); }
        }
    }
    if (front.empty()) return 0;
    const double reach = d_um + 10 * lambda_um;
    auto foot = [&](const Point &p, Point &q, int &silicide) {
        double best = 1e30;
        for (const Seg &s : front) {
            const double ux = s.b.x - s.a.x, uy = s.b.y - s.a.y, l2 = ux * ux + uy * uy;
            const double w = l2 > 0 ? std::clamp(((p.x - s.a.x) * ux + (p.y - s.a.y) * uy) / l2, 0.0, 1.0) : 0;
            const Point c{s.a.x + w * ux, s.a.y + w * uy};
            const double d = std::hypot(p.x - c.x, p.y - c.y);
            if (d < best) { best = d; q = c; silicide = s.silicide; }
        }
        return best;
    };
    const std::map<int, TriangleLocator> locator = [&] {
        std::map<int, TriangleLocator> l;
        for (int m : {SI, POLY})
            for (int rm : before.region_material) if (rm == m) { l.emplace(m, TriangleLocator(before, m)); break; }
        return l;
    }();
    // concentration of the old semiconductor at p, or -1 outside it
    auto old_value = [&](const Point &p, int mat, int slot) {
        auto it = locator.find(mat);
        if (it == locator.end()) return -1.0;
        double b[3];
        const int t = it->second.locate(p, b);
        if (t < 0) return -1.0;
        double v = 0, x = 0, y = 0;
        for (int k = 0; k < 3; ++k) {
            const int pt = before.triangle[t].v[k], n = before.node_at(pt, mat);
            if (n >= 0) v += b[k] * before.node[n].value[slot];
            x += b[k] * before.point[pt].x; y += b[k] * before.point[pt].y;
        }
        return std::hypot(x - p.x, y - p.y) > 1e-6 ? -1.0 : v;   // the locator returns the nearest triangle
    };

    // node volumes per material, for the inventories
    after.rebuild_index();
    std::vector<double> vol(after.node.size(), 0.0);
    for (int t = 0; t < (int)after.triangle.size(); ++t) {
        const double a = std::fabs(orient2(after, t)) / 6;
        for (int k = 0; k < 3; ++k) { const int n = after.node_at(after.triangle[t].v[k], after.material_of(t)); if (n >= 0) vol[n] += a; }
    }
    auto inventory = [&](const Mesh &m, int slot) {
        double sum = 0;
        for (int t = 0; t < (int)m.triangle.size(); ++t) {
            const int mat = m.material_of(t);
            if (!is_semi(mat) && !is_sil(mat) && mat != to) continue;
            const double a = std::fabs(orient2(m, t)) / 6;
            for (int k = 0; k < 3; ++k) { const int n = m.node_at(m.triangle[t].v[k], mat); if (n >= 0) sum += a * m.node[n].value[slot]; }
        }
        return sum;
    };

    struct Change { int node; double d; Point foot; int mat; };
    std::vector<Change> work;
    for (int n = 0; n < (int)after.node.size(); ++n) {
        const Node &nd = after.node[n];
        const bool semi = is_semi(nd.material);
        if (!semi && nd.material != to) continue;
        const Point &p = after.point[nd.point];
        if (p.x < xa - reach || p.x > xb + reach || p.y < ya - reach || p.y > yb + reach) continue;
        Change c; c.node = n;
        int silicide = 0;
        c.d = foot(p, c.foot, silicide);
        if (c.d > reach) continue;
        // on the old front: silicon has nothing ahead of it there, and `to` keeps what it had, unless it is new
        if (c.d < 1e-6 && (semi || silicide == to)) continue;
        c.mat = nd.material;
        if (!semi) {                    // converted silicon only, not the silicide that was there
            c.mat = -1;
            for (int m : {SI, POLY}) if (old_value(p, m, slots[0]) >= 0) { c.mat = m; break; }
            if (c.mat < 0) continue;
        }
        work.push_back(c);
    }
    double pushed = 0;
    for (int slot : slots) {
        const double k = std::max(keep[which(after.species[slot])], 0.0);
        const double had = inventory(before, slot);
        std::vector<double> excess(work.size(), 0.0);
        for (size_t i = 0; i < work.size(); ++i) {
            const Change &c = work[i];
            const Point &p = after.point[after.node[c.node].point];
            const double dd = std::max(c.d, 1e-9), nx = (p.x - c.foot.x) / dd, ny = (p.y - c.foot.y) / dd, end = std::min(c.d, d_um);
            // E: concentration piled up at the front above the old profile
            const int ns = std::max(1, (int)std::ceil(end / 0.00025));
            const double h = end / ns, decay = std::exp(-h / lambda_um);
            double E = 0;
            for (int j = 0; j < ns; ++j) {
                const double s = (j + 0.5) * h, c0 = std::max(0.0, old_value({c.foot.x + nx * s, c.foot.y + ny * s}, c.mat, slot));
                E = E * decay + (1 - k) * (c0 + E) * h / lambda_um;
            }
            const double base = std::max(0.0, old_value(p, c.mat, slot));
            double &v = after.node[c.node].value[slot];
            if (after.node[c.node].material == to) v = k * (base + E);
            else excess[i] = E * std::exp(-std::max(0.0, c.d - d_um) / lambda_um);
        }
        // the dose taken out of the converted layer is what appears ahead of it
        const double missing = had - inventory(after, slot);
        double added = 0;
        for (size_t i = 0; i < work.size(); ++i) added += excess[i] * vol[work[i].node];
        if (!(missing > 0) || !(added > 0)) continue;
        for (size_t i = 0; i < work.size(); ++i) after.node[work[i].node].value[slot] += excess[i] * missing / added;
        if (after.species[slot] < 20) pushed += missing;
    }
    return pushed;
}

}  // namespace suprem_core
