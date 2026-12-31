// Silicide growth: reaction constants, kinetics and dopant push-out (2026-12-30).
#pragma once
#include <vector>

#include "suprem_core/mesh.hpp"

namespace suprem_core {

// One reaction step.  Thicknesses are per unit thickness of `from`:
// 1 from + r_si silicon -> r_to `to`.
struct SilicideReaction {
    int from = 0, to = 0;
    double r_si = 0, r_to = 0;
    double K0 = 0, Ea = 0;           // parabolic growth of `to`: x^2 = K0 exp(-Ea/kT) t (cm^2/s, eV)
    double Enuc = 0;                 // nucleation: incubation time t_inc = t60 exp(Enuc/k (1/T - 1/T60))
    double T60_C = 0;                //   T60_C = temperature at which it takes 60 s (0 = no nucleation barrier)
    const char *from_name = "", *to_name = "";
    // reactions at the silicon (k_si, cm/s) and at the metal (k0 exp(-Ek/kT)) in series with the diffusion:
    // x^2 + 2 b x = K t, b = K supply (1/k_si + 1/k_metal); supply = molecules per cm^3 of `to` over the
    // equilibrium concentration of the diffusing atom.  0: diffusion only.
    double k_si = 0, k0 = 0, Ek = 0, supply = 0;
};
// stage 1: metal -> first silicide; stage 2: first silicide -> disilicide.  False: no such reaction.
bool silicide_reaction(int stage, int metal, SilicideReaction &r);

// Thickness (cm) after the part [f0, 1] of an anneal of time_s with a linear ramp t0_C -> t1_C.  Growth
// stops at x_max; f_end is the fraction of the anneal at which it got there (1 if it did not).
double parabolic_growth(double x0, double x_max, const SilicideReaction &r, double t0_C, double t1_C, double time_s,
                        double f0, double &f_end);
// Incubation used so far (1 = nucleated) after the part [f0, 1]; f_nuc = the fraction at which it nucleated.
double nucleation(double used, const SilicideReaction &r, double t0_C, double t1_C, double time_s, double f0, double &f_nuc);

// Dopant push-out: silicon within d_um of the silicide interface of `before` was converted to
// `to` (mesh `after`).  The front keeps the fraction keep[] of the interface concentration in the
// silicide and pushes the rest ahead of it, spread as exp(-distance / lambda_um).  With no `silicides`
// the front starts at the exposed surface (the first silicide on bare silicon).
// keep[]: As, P, Sb, B; a value >= 1 leaves that dopant alone.  Returns the pushed dose per um (value x um^2),
// summed over the dopants.
double silicide_push(const Mesh &before, Mesh &after, const std::vector<int> &silicides, int to, double d_um,
                     const double keep[4], double lambda_um);

// Restores the dopant dose of silicon, poly and the silicides `from` and `to` after a conversion by
// scaling the concentrations in the silicides.
void conserve_silicide_stack(const Mesh &before, Mesh &after, int from, int to);

}  // namespace suprem_core
