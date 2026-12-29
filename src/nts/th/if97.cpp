// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/if97.hpp"

#include <array>
#include <cmath>
#include <cstdlib>

namespace nts::th::if97 {
namespace {

// One term n * x^i * y^j of a series in two variables. The ideal-gas terms of region 2 depend
// on one variable only: there i is 0 and j is the exponent of tau.
struct Term {
    int i;
    int j;
    double n;
};

// Reducing values of the releases: region 1 p* = 16.53 MPa, T* = 1386 K (Eq. 7);
// region 2 p* = 1 MPa, T* = 540 K (Eq. 15); backward equations p* = 1 MPa, h* = 2500 kJ/kg for
// region 1 (Eq. 11) and h* = 2000 kJ/kg for region 2 (Eqs. 22-24); region 4 T* = 1 K (Eq. 29).
constexpr double region1_pressure_reducing_pa = 16.53e6;
constexpr double region1_temperature_reducing_k = 1386.0;
constexpr double region2_pressure_reducing_pa = 1.0e6;
constexpr double region2_temperature_reducing_k = 540.0;
constexpr double backward_pressure_reducing_pa = 1.0e6;
constexpr double region1_backward_enthalpy_reducing_j_per_kg = 2500.0e3;
constexpr double region2_backward_enthalpy_reducing_j_per_kg = 2000.0e3;

// Lowest pressure of the B2bc boundary (Eqs. 20-21 apply from the saturation point
// T = 554.485 K, p_s = 6.54670 MPa, IF97 Sect. 6.3). Below it, region 2 states with p > 4 MPa
// are all in subregion 2b.
constexpr double b2bc_min_pressure_pa = 6.54670e6;

// IAPWS R7-97(2012) Table 2: coefficients of Eq. (7)
constexpr std::array<Term, 34> region1_gibbs_terms{{
    {.i = 0, .j = -2, .n = 0.14632971213167},
    {.i = 0, .j = -1, .n = -0.84548187169114},
    {.i = 0, .j = 0, .n = -0.37563603672040e1},
    {.i = 0, .j = 1, .n = 0.33855169168385e1},
    {.i = 0, .j = 2, .n = -0.95791963387872},
    {.i = 0, .j = 3, .n = 0.15772038513228},
    {.i = 0, .j = 4, .n = -0.16616417199501e-1},
    {.i = 0, .j = 5, .n = 0.81214629983568e-3},
    {.i = 1, .j = -9, .n = 0.28319080123804e-3},
    {.i = 1, .j = -7, .n = -0.60706301565874e-3},
    {.i = 1, .j = -1, .n = -0.18990068218419e-1},
    {.i = 1, .j = 0, .n = -0.32529748770505e-1},
    {.i = 1, .j = 1, .n = -0.21841717175414e-1},
    {.i = 1, .j = 3, .n = -0.52838357969930e-4},
    {.i = 2, .j = -3, .n = -0.47184321073267e-3},
    {.i = 2, .j = 0, .n = -0.30001780793026e-3},
    {.i = 2, .j = 1, .n = 0.47661393906987e-4},
    {.i = 2, .j = 3, .n = -0.44141845330846e-5},
    {.i = 2, .j = 17, .n = -0.72694996297594e-15},
    {.i = 3, .j = -4, .n = -0.31679644845054e-4},
    {.i = 3, .j = 0, .n = -0.28270797985312e-5},
    {.i = 3, .j = 6, .n = -0.85205128120103e-9},
    {.i = 4, .j = -5, .n = -0.22425281908000e-5},
    {.i = 4, .j = -2, .n = -0.65171222895601e-6},
    {.i = 4, .j = 10, .n = -0.14341729937924e-12},
    {.i = 5, .j = -8, .n = -0.40516996860117e-6},
    {.i = 8, .j = -11, .n = -0.12734301741641e-8},
    {.i = 8, .j = -6, .n = -0.17424871230634e-9},
    {.i = 21, .j = -29, .n = -0.68762131295531e-18},
    {.i = 23, .j = -31, .n = 0.14478307828521e-19},
    {.i = 29, .j = -38, .n = 0.26335781662795e-22},
    {.i = 30, .j = -39, .n = -0.11947622640071e-22},
    {.i = 31, .j = -40, .n = 0.18228094581404e-23},
    {.i = 32, .j = -41, .n = -0.93537087292458e-25},
}};

// IAPWS R7-97(2012) Table 6: coefficients of Eq. (11), region 1 T(p,h)
constexpr std::array<Term, 20> region1_backward_terms{{
    {.i = 0, .j = 0, .n = -0.23872489924521e3},   {.i = 0, .j = 1, .n = 0.40421188637945e3},
    {.i = 0, .j = 2, .n = 0.11349746881718e3},    {.i = 0, .j = 6, .n = -0.58457616048039e1},
    {.i = 0, .j = 22, .n = -0.15285482413140e-3}, {.i = 0, .j = 32, .n = -0.10866707695377e-5},
    {.i = 1, .j = 0, .n = -0.13391744872602e2},   {.i = 1, .j = 1, .n = 0.43211039183559e2},
    {.i = 1, .j = 2, .n = -0.54010067170506e2},   {.i = 1, .j = 3, .n = 0.30535892203916e2},
    {.i = 1, .j = 4, .n = -0.65964749423638e1},   {.i = 1, .j = 10, .n = 0.93965400878363e-2},
    {.i = 1, .j = 32, .n = 0.11573647505340e-6},  {.i = 2, .j = 10, .n = -0.25858641282073e-4},
    {.i = 2, .j = 32, .n = -0.40644363084799e-8}, {.i = 3, .j = 10, .n = 0.66456186191635e-7},
    {.i = 3, .j = 32, .n = 0.80670734103027e-10}, {.i = 4, .j = 32, .n = -0.93477771213947e-12},
    {.i = 5, .j = 32, .n = 0.58265442020601e-14}, {.i = 6, .j = 32, .n = -0.15020185953503e-16},
}};

// IAPWS R7-97(2012) Table 10: coefficients n°_i and exponents J°_i of Eq. (16) (i unused)
constexpr std::array<Term, 9> region2_ideal_terms{{
    {.i = 0, .j = 0, .n = -0.96927686500217e1},
    {.i = 0, .j = 1, .n = 0.10086655968018e2},
    {.i = 0, .j = -5, .n = -0.56087911283020e-2},
    {.i = 0, .j = -4, .n = 0.71452738081455e-1},
    {.i = 0, .j = -3, .n = -0.40710498223928},
    {.i = 0, .j = -2, .n = 0.14240819171444e1},
    {.i = 0, .j = -1, .n = -0.43839511319450e1},
    {.i = 0, .j = 2, .n = -0.28408632460772},
    {.i = 0, .j = 3, .n = 0.21268463753307e-1},
}};

// IAPWS R7-97(2012) Table 11: coefficients of Eq. (17), region 2 residual part
constexpr std::array<Term, 43> region2_residual_terms{{
    {.i = 1, .j = 0, .n = -0.17731742473213e-2},   {.i = 1, .j = 1, .n = -0.17834862292358e-1},
    {.i = 1, .j = 2, .n = -0.45996013696365e-1},   {.i = 1, .j = 3, .n = -0.57581259083432e-1},
    {.i = 1, .j = 6, .n = -0.50325278727930e-1},   {.i = 2, .j = 1, .n = -0.33032641670203e-4},
    {.i = 2, .j = 2, .n = -0.18948987516315e-3},   {.i = 2, .j = 4, .n = -0.39392777243355e-2},
    {.i = 2, .j = 7, .n = -0.43797295650573e-1},   {.i = 2, .j = 36, .n = -0.26674547914087e-4},
    {.i = 3, .j = 0, .n = 0.20481737692309e-7},    {.i = 3, .j = 1, .n = 0.43870667284435e-6},
    {.i = 3, .j = 3, .n = -0.32277677238570e-4},   {.i = 3, .j = 6, .n = -0.15033924542148e-2},
    {.i = 3, .j = 35, .n = -0.40668253562649e-1},  {.i = 4, .j = 1, .n = -0.78847309559367e-9},
    {.i = 4, .j = 2, .n = 0.12790717852285e-7},    {.i = 4, .j = 3, .n = 0.48225372718507e-6},
    {.i = 5, .j = 7, .n = 0.22922076337661e-5},    {.i = 6, .j = 3, .n = -0.16714766451061e-10},
    {.i = 6, .j = 16, .n = -0.21171472321355e-2},  {.i = 6, .j = 35, .n = -0.23895741934104e2},
    {.i = 7, .j = 0, .n = -0.59059564324270e-17},  {.i = 7, .j = 11, .n = -0.12621808899101e-5},
    {.i = 7, .j = 25, .n = -0.38946842435739e-1},  {.i = 8, .j = 8, .n = 0.11256211360459e-10},
    {.i = 8, .j = 36, .n = -0.82311340897998e1},   {.i = 9, .j = 13, .n = 0.19809712802088e-7},
    {.i = 10, .j = 4, .n = 0.10406965210174e-18},  {.i = 10, .j = 10, .n = -0.10234747095929e-12},
    {.i = 10, .j = 14, .n = -0.10018179379511e-8}, {.i = 16, .j = 29, .n = -0.80882908646985e-10},
    {.i = 16, .j = 50, .n = 0.10693031879409},     {.i = 18, .j = 57, .n = -0.33662250574171},
    {.i = 20, .j = 20, .n = 0.89185845355421e-24}, {.i = 20, .j = 35, .n = 0.30629316876232e-12},
    {.i = 20, .j = 48, .n = -0.42002467698208e-5}, {.i = 21, .j = 21, .n = -0.59056029685639e-25},
    {.i = 22, .j = 53, .n = 0.37826947613457e-5},  {.i = 23, .j = 39, .n = -0.12768608934681e-14},
    {.i = 24, .j = 26, .n = 0.73087610595061e-28}, {.i = 24, .j = 40, .n = 0.55414715350778e-16},
    {.i = 24, .j = 58, .n = -0.94369707241210e-6},
}};

// IAPWS R7-97(2012) Table 19: coefficients n1 ... n5 of Eqs. (20) and (21), B2bc boundary
constexpr std::array<double, 5> b2bc_coefficients{{
    0.90584278514723e3,
    -0.67955786399241,
    0.12809002730136e-3,
    0.26526571908428e4,
    0.45257578905948e1,
}};

// IAPWS R7-97(2012) Table 20: coefficients of Eq. (22), region 2a T(p,h)
constexpr std::array<Term, 34> region2a_terms{{
    {.i = 0, .j = 0, .n = 0.10898952318288e4},   {.i = 0, .j = 1, .n = 0.84951654495535e3},
    {.i = 0, .j = 2, .n = -0.10781748091826e3},  {.i = 0, .j = 3, .n = 0.33153654801263e2},
    {.i = 0, .j = 7, .n = -0.74232016790248e1},  {.i = 0, .j = 20, .n = 0.11765048724356e2},
    {.i = 1, .j = 0, .n = 0.18445749355790e1},   {.i = 1, .j = 1, .n = -0.41792700549624e1},
    {.i = 1, .j = 2, .n = 0.62478196935812e1},   {.i = 1, .j = 3, .n = -0.17344563108114e2},
    {.i = 1, .j = 7, .n = -0.20058176862096e3},  {.i = 1, .j = 9, .n = 0.27196065473796e3},
    {.i = 1, .j = 11, .n = -0.45511318285818e3}, {.i = 1, .j = 18, .n = 0.30919688604755e4},
    {.i = 1, .j = 44, .n = 0.25226640357872e6},  {.i = 2, .j = 0, .n = -0.61707422868339e-2},
    {.i = 2, .j = 2, .n = -0.31078046629583},    {.i = 2, .j = 7, .n = 0.11670873077107e2},
    {.i = 2, .j = 36, .n = 0.12812798404046e9},  {.i = 2, .j = 38, .n = -0.98554909623276e9},
    {.i = 2, .j = 40, .n = 0.28224546973002e10}, {.i = 2, .j = 42, .n = -0.35948971410703e10},
    {.i = 2, .j = 44, .n = 0.17227349913197e10}, {.i = 3, .j = 24, .n = -0.13551334240775e5},
    {.i = 3, .j = 44, .n = 0.12848734664650e8},  {.i = 4, .j = 12, .n = 0.13865724283226e1},
    {.i = 4, .j = 32, .n = 0.23598832556514e6},  {.i = 4, .j = 44, .n = -0.13105236545054e8},
    {.i = 5, .j = 32, .n = 0.73999835474766e4},  {.i = 5, .j = 36, .n = -0.55196697030060e6},
    {.i = 5, .j = 42, .n = 0.37154085996233e7},  {.i = 6, .j = 34, .n = 0.19127729239660e5},
    {.i = 6, .j = 44, .n = -0.41535164835634e6}, {.i = 7, .j = 28, .n = -0.62459855192507e2},
}};

// IAPWS R7-97(2012) Table 21: coefficients of Eq. (23), region 2b T(p,h)
constexpr std::array<Term, 38> region2b_terms{{
    {.i = 0, .j = 0, .n = 0.14895041079516e4},    {.i = 0, .j = 1, .n = 0.74307798314034e3},
    {.i = 0, .j = 2, .n = -0.97708318797837e2},   {.i = 0, .j = 12, .n = 0.24742464705674e1},
    {.i = 0, .j = 18, .n = -0.63281320016026},    {.i = 0, .j = 24, .n = 0.11385952129658e1},
    {.i = 0, .j = 28, .n = -0.47811863648625},    {.i = 0, .j = 40, .n = 0.85208123431544e-2},
    {.i = 1, .j = 0, .n = 0.93747147377932},      {.i = 1, .j = 2, .n = 0.33593118604916e1},
    {.i = 1, .j = 6, .n = 0.33809355601454e1},    {.i = 1, .j = 12, .n = 0.16844539671904},
    {.i = 1, .j = 18, .n = 0.73875745236695},     {.i = 1, .j = 24, .n = -0.47128737436186},
    {.i = 1, .j = 28, .n = 0.15020273139707},     {.i = 1, .j = 40, .n = -0.21764114219750e-2},
    {.i = 2, .j = 2, .n = -0.21810755324761e-1},  {.i = 2, .j = 8, .n = -0.10829784403677},
    {.i = 2, .j = 18, .n = -0.46333324635812e-1}, {.i = 2, .j = 40, .n = 0.71280351959551e-4},
    {.i = 3, .j = 1, .n = 0.11032831789999e-3},   {.i = 3, .j = 2, .n = 0.18955248387902e-3},
    {.i = 3, .j = 12, .n = 0.30891541160537e-2},  {.i = 3, .j = 24, .n = 0.13555504554949e-2},
    {.i = 4, .j = 2, .n = 0.28640237477456e-6},   {.i = 4, .j = 12, .n = -0.10779857357512e-4},
    {.i = 4, .j = 18, .n = -0.76462712454814e-4}, {.i = 4, .j = 24, .n = 0.14052392818316e-4},
    {.i = 4, .j = 28, .n = -0.31083814331434e-4}, {.i = 4, .j = 40, .n = -0.10302738212103e-5},
    {.i = 5, .j = 18, .n = 0.28217281635040e-6},  {.i = 5, .j = 24, .n = 0.12704902271945e-5},
    {.i = 5, .j = 40, .n = 0.73803353468292e-7},  {.i = 6, .j = 28, .n = -0.11030139238909e-7},
    {.i = 7, .j = 2, .n = -0.81456365207833e-13}, {.i = 7, .j = 28, .n = -0.25180545682962e-10},
    {.i = 9, .j = 1, .n = -0.17565233969407e-17}, {.i = 9, .j = 40, .n = 0.86934156344163e-14},
}};

// IAPWS R7-97(2012) Table 22: coefficients of Eq. (24), region 2c T(p,h)
constexpr std::array<Term, 23> region2c_terms{{
    {.i = -7, .j = 0, .n = -0.32368398555242e13}, {.i = -7, .j = 4, .n = 0.73263350902181e13},
    {.i = -6, .j = 0, .n = 0.35825089945447e12},  {.i = -6, .j = 2, .n = -0.58340131851590e12},
    {.i = -5, .j = 0, .n = -0.10783068217470e11}, {.i = -5, .j = 2, .n = 0.20825544563171e11},
    {.i = -2, .j = 0, .n = 0.61074783564516e6},   {.i = -2, .j = 1, .n = 0.85977722535580e6},
    {.i = -1, .j = 0, .n = -0.25745723604170e5},  {.i = -1, .j = 2, .n = 0.31081088422714e5},
    {.i = 0, .j = 0, .n = 0.12082315865936e4},    {.i = 0, .j = 1, .n = 0.48219755109255e3},
    {.i = 1, .j = 4, .n = 0.37966001272486e1},    {.i = 1, .j = 8, .n = -0.10842984880077e2},
    {.i = 2, .j = 4, .n = -0.45364172676660e-1},  {.i = 6, .j = 0, .n = 0.14559115658698e-12},
    {.i = 6, .j = 1, .n = 0.11261597407230e-11},  {.i = 6, .j = 4, .n = -0.17804982240686e-10},
    {.i = 6, .j = 10, .n = 0.12324579690832e-6},  {.i = 6, .j = 12, .n = -0.11606921130984e-5},
    {.i = 6, .j = 16, .n = 0.27846367088554e-4},  {.i = 6, .j = 20, .n = -0.59270038474176e-3},
    {.i = 6, .j = 22, .n = 0.12918582991878e-2},
}};

// IAPWS R7-97(2012) Table 34: coefficients n1 ... n10 of Eqs. (29)-(31), region 4
constexpr std::array<double, 10> saturation_coefficients{{
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
}};

// x^n for an integer n by repeated multiplication; a negative n divides by x^(-n). Callers
// only evaluate negative powers of bases that are not zero in the region ranges.
double ipow(double x, int n) {
    double result = 1.0;
    for (int k = 0; k < std::abs(n); ++k) {
        result *= x;
    }
    return n < 0 ? 1.0 / result : result;
}

// k-th derivative (k = 0, 1, 2) of x^n: n (n-1) ... (n-k+1) x^(n-k). A zero factor returns zero
// without evaluating the power, so a zero base is never divided by when its factor vanishes.
double dpow(double x, int n, int k) {
    double factor = 1.0;
    for (int m = 0; m < k; ++m) {
        factor *= static_cast<double>(n - m);
    }
    if (factor == 0.0) {
        return 0.0;
    }
    return factor * ipow(x, n - k);
}

// Dimensionless Gibbs energy and its derivatives: gamma_pi = d gamma / d pi, gamma_pitau =
// d^2 gamma / (d pi d tau), and so on.
struct Gibbs {
    double gamma = 0.0;
    double gamma_pi = 0.0;
    double gamma_pipi = 0.0;
    double gamma_tau = 0.0;
    double gamma_tautau = 0.0;
    double gamma_pitau = 0.0;
};

Gibbs add(const Gibbs& a, const Gibbs& b) {
    return Gibbs{
        .gamma = a.gamma + b.gamma,
        .gamma_pi = a.gamma_pi + b.gamma_pi,
        .gamma_pipi = a.gamma_pipi + b.gamma_pipi,
        .gamma_tau = a.gamma_tau + b.gamma_tau,
        .gamma_tautau = a.gamma_tautau + b.gamma_tautau,
        .gamma_pitau = a.gamma_pitau + b.gamma_pitau,
    };
}

// Region 1 Gibbs energy gamma(pi, tau) of Eq. (7) with the derivatives of Table 4. The series
// variables are a = 7.1 - pi and b = tau - 1.222, so d/dpi = -d/da.
// IAPWS R7-97(2012) Eq. (7); TM §16.1
Gibbs region1_gibbs(double pi, double tau) {
    const double a = 7.1 - pi;
    const double b = tau - 1.222;
    Gibbs g;
    for (const Term& t : region1_gibbs_terms) {
        const double a0 = dpow(a, t.i, 0);
        const double a1 = dpow(a, t.i, 1);
        const double a2 = dpow(a, t.i, 2);
        const double b0 = dpow(b, t.j, 0);
        const double b1 = dpow(b, t.j, 1);
        const double b2 = dpow(b, t.j, 2);
        g.gamma += t.n * a0 * b0;
        g.gamma_pi -= t.n * a1 * b0;
        g.gamma_pipi += t.n * a2 * b0;
        g.gamma_tau += t.n * a0 * b1;
        g.gamma_tautau += t.n * a0 * b2;
        g.gamma_pitau -= t.n * a1 * b1;
    }
    return g;
}

// Region 2 ideal-gas part gamma°(pi, tau) of Eq. (16) with Table 10.
// IAPWS R7-97(2012) Eq. (16); TM §16.1
Gibbs region2_ideal(double pi, double tau) {
    Gibbs g;
    g.gamma = std::log(pi);
    g.gamma_pi = 1.0 / pi;
    g.gamma_pipi = -1.0 / (pi * pi);
    for (const Term& t : region2_ideal_terms) {
        g.gamma += t.n * dpow(tau, t.j, 0);
        g.gamma_tau += t.n * dpow(tau, t.j, 1);
        g.gamma_tautau += t.n * dpow(tau, t.j, 2);
    }
    return g;
}

// Region 2 residual part gamma^r(pi, tau) of Eq. (17) with Table 11, variables pi and
// x = tau - 0.5.
// IAPWS R7-97(2012) Eq. (17); TM §16.1
Gibbs region2_residual(double pi, double tau) {
    const double x = tau - 0.5;
    Gibbs g;
    for (const Term& t : region2_residual_terms) {
        const double p0 = dpow(pi, t.i, 0);
        const double p1 = dpow(pi, t.i, 1);
        const double p2 = dpow(pi, t.i, 2);
        const double x0 = dpow(x, t.j, 0);
        const double x1 = dpow(x, t.j, 1);
        const double x2 = dpow(x, t.j, 2);
        g.gamma += t.n * p0 * x0;
        g.gamma_pi += t.n * p1 * x0;
        g.gamma_pipi += t.n * p2 * x0;
        g.gamma_tau += t.n * p0 * x1;
        g.gamma_tautau += t.n * p0 * x2;
        g.gamma_pitau += t.n * p1 * x1;
    }
    return g;
}

// Assembles the output state from the thermodynamic properties; density is 1/v.
ThermodynamicState make_state(double p, double t, double v, double h, double u, double s, double cp,
                              double cv, double w_squared, double drho_dp) {
    ThermodynamicState state;
    state.pressure_pa = p;
    state.temperature_k = t;
    state.specific_volume_m3_per_kg = v;
    state.density_kg_per_m3 = 1.0 / v;
    state.enthalpy_j_per_kg = h;
    state.internal_energy_j_per_kg = u;
    state.entropy_j_per_kg_k = s;
    state.cp_j_per_kg_k = cp;
    state.cv_j_per_kg_k = cv;
    state.speed_of_sound_m_per_s = std::sqrt(w_squared);
    state.drho_dp_kg_per_m3_pa = drho_dp;
    return state;
}

} // namespace

// Region 1 properties at (p, T) from the Gibbs energy of Eq. (7); relations of Table 3.
// IAPWS R7-97(2012) Eq. (7), Table 3, Table 4; TM §16.1
ThermodynamicState region1(double pressure_pa, double temperature_k) {
    const double r = specific_gas_constant_j_per_kg_k;
    const double pi = pressure_pa / region1_pressure_reducing_pa;
    const double tau = region1_temperature_reducing_k / temperature_k;
    const Gibbs g = region1_gibbs(pi, tau);
    const double rt = r * temperature_k;

    const double v = rt / pressure_pa * pi * g.gamma_pi;
    const double h = rt * tau * g.gamma_tau;
    const double u = rt * ((tau * g.gamma_tau) - (pi * g.gamma_pi));
    const double s = r * ((tau * g.gamma_tau) - g.gamma);
    const double cp = -r * tau * tau * g.gamma_tautau;
    const double dgp = g.gamma_pi - (tau * g.gamma_pitau);
    const double cv = r * ((-tau * tau * g.gamma_tautau) + (dgp * dgp / g.gamma_pipi));
    const double w_squared =
        rt * g.gamma_pi * g.gamma_pi / ((dgp * dgp / (tau * tau * g.gamma_tautau)) - g.gamma_pipi);
    const double drho_dp = -g.gamma_pipi / (rt * g.gamma_pi * g.gamma_pi);
    return make_state(pressure_pa, temperature_k, v, h, u, s, cp, cv, w_squared, drho_dp);
}

// Region 2 properties at (p, T) from the Gibbs energy of Eqs. (15)-(17); relations of Table 12.
// IAPWS R7-97(2012) Eqs. (15)-(17), Table 12; TM §16.1
ThermodynamicState region2(double pressure_pa, double temperature_k) {
    const double r = specific_gas_constant_j_per_kg_k;
    const double pi = pressure_pa / region2_pressure_reducing_pa;
    const double tau = region2_temperature_reducing_k / temperature_k;
    const Gibbs residual = region2_residual(pi, tau);
    const Gibbs g = add(region2_ideal(pi, tau), residual);
    const double rt = r * temperature_k;

    const double v = rt / pressure_pa * pi * g.gamma_pi;
    const double h = rt * tau * g.gamma_tau;
    const double u = rt * ((tau * g.gamma_tau) - (pi * g.gamma_pi));
    const double s = r * ((tau * g.gamma_tau) - g.gamma);
    const double cp = -r * tau * tau * g.gamma_tautau;
    const double rp = residual.gamma_pi;
    const double numerator_cv = 1.0 + (pi * rp) - (tau * pi * residual.gamma_pitau);
    const double cv = r * ((-tau * tau * g.gamma_tautau) -
                           (numerator_cv * numerator_cv / (1.0 - (pi * pi * residual.gamma_pipi))));
    const double w_squared = rt * (1.0 + (2.0 * pi * rp) + (pi * pi * rp * rp)) /
                             ((1.0 - (pi * pi * residual.gamma_pipi)) +
                              (numerator_cv * numerator_cv / (tau * tau * g.gamma_tautau)));
    const double drho_dp = -g.gamma_pipi / (rt * g.gamma_pi * g.gamma_pi);
    return make_state(pressure_pa, temperature_k, v, h, u, s, cp, cv, w_squared, drho_dp);
}

// Region 1 temperature from (p, h): backward equation T(p,h), Eq. (11) with Table 6.
// IAPWS R7-97(2012) Eq. (11); TM §16.1
double region1_temperature_k(double pressure_pa, double enthalpy_j_per_kg) {
    const double pi = pressure_pa / backward_pressure_reducing_pa;
    const double eta = enthalpy_j_per_kg / region1_backward_enthalpy_reducing_j_per_kg;
    double t = 0.0;
    for (const Term& term : region1_backward_terms) {
        t += term.n * ipow(pi, term.i) * ipow(eta + 1.0, term.j);
    }
    return t;
}

// B2bc boundary pressure from enthalpy: Eq. (20) with Table 19.
// IAPWS R7-97(2012) Eq. (20), Table 19; TM §16.1
double b2bc_pressure_pa(double enthalpy_j_per_kg) {
    const double eta = enthalpy_j_per_kg / 1000.0;
    const double pi =
        b2bc_coefficients[0] + (b2bc_coefficients[1] * eta) + (b2bc_coefficients[2] * eta * eta);
    return pi * backward_pressure_reducing_pa;
}

// B2bc boundary enthalpy from pressure: Eq. (21) with Table 19, valid for 6.5467 MPa <= p <=
// 100 MPa (the square root is undefined below n5 MPa).
// IAPWS R7-97(2012) Eq. (21), Table 19; TM §16.1
double b2bc_enthalpy_j_per_kg(double pressure_pa) {
    const double pi = pressure_pa / backward_pressure_reducing_pa;
    const double eta =
        b2bc_coefficients[3] + std::sqrt((pi - b2bc_coefficients[4]) / b2bc_coefficients[2]);
    return eta * 1000.0;
}

// Region 2 temperature from (p, h): backward equations of subregions 2a, 2b and 2c, Eqs. (22)-(24).
// Subregion 2a is p <= 4 MPa; for 4 MPa < p < 6.5467 MPa all superheated states are in 2b;
// above that, 2b lies on the high-enthalpy side of the B2bc boundary (Eqs. 20-21), 2c below.
// IAPWS R7-97(2012) Eqs. (22)-(24), Tables 20-22; TM §16.1
double region2_temperature_k(double pressure_pa, double enthalpy_j_per_kg) {
    const double pi = pressure_pa / backward_pressure_reducing_pa;
    const double eta = enthalpy_j_per_kg / region2_backward_enthalpy_reducing_j_per_kg;
    double t = 0.0;
    if (pressure_pa <= 4.0e6) {
        for (const Term& term : region2a_terms) {
            t += term.n * ipow(pi, term.i) * ipow(eta - 2.1, term.j);
        }
    } else if (pressure_pa < b2bc_min_pressure_pa ||
               enthalpy_j_per_kg >= b2bc_enthalpy_j_per_kg(pressure_pa)) {
        for (const Term& term : region2b_terms) {
            t += term.n * ipow(pi - 2.0, term.i) * ipow(eta - 2.6, term.j);
        }
    } else {
        for (const Term& term : region2c_terms) {
            t += term.n * ipow(pi + 25.0, term.i) * ipow(eta - 1.8, term.j);
        }
    }
    return t;
}

// Saturation pressure from temperature: Eqs. (29b) and (30) with Table 34.
// IAPWS R7-97(2012) Eqs. (29), (30), Table 34; TM §16.1
double saturation_pressure_pa(double temperature_k) {
    const double& n1 = saturation_coefficients[0];
    const double& n2 = saturation_coefficients[1];
    const double& n3 = saturation_coefficients[2];
    const double& n4 = saturation_coefficients[3];
    const double& n5 = saturation_coefficients[4];
    const double& n6 = saturation_coefficients[5];
    const double& n7 = saturation_coefficients[6];
    const double& n8 = saturation_coefficients[7];
    const double& n9 = saturation_coefficients[8];
    const double& n10 = saturation_coefficients[9];

    const double theta = temperature_k + (n9 / (temperature_k - n10));
    const double a = (theta * theta) + (n1 * theta) + n2;
    const double b = (n3 * theta * theta) + (n4 * theta) + n5;
    const double c = (n6 * theta * theta) + (n7 * theta) + n8;
    const double x = 2.0 * c / (-b + std::sqrt((b * b) - (4.0 * a * c)));
    return ipow(x, 4) * 1.0e6;
}

// Saturation temperature from pressure: Eqs. (29a) and (31) with Table 34.
// IAPWS R7-97(2012) Eqs. (29), (31), Table 34; TM §16.1
double saturation_temperature_k(double pressure_pa) {
    const double& n1 = saturation_coefficients[0];
    const double& n2 = saturation_coefficients[1];
    const double& n3 = saturation_coefficients[2];
    const double& n4 = saturation_coefficients[3];
    const double& n5 = saturation_coefficients[4];
    const double& n6 = saturation_coefficients[5];
    const double& n7 = saturation_coefficients[6];
    const double& n8 = saturation_coefficients[7];
    const double& n9 = saturation_coefficients[8];
    const double& n10 = saturation_coefficients[9];

    const double beta = std::sqrt(std::sqrt(pressure_pa / 1.0e6));
    const double e = (beta * beta) + (n3 * beta) + n6;
    const double f = (n1 * beta * beta) + (n4 * beta) + n7;
    const double g = (n2 * beta * beta) + (n5 * beta) + n8;
    const double d = 2.0 * g / (-f - std::sqrt((f * f) - (4.0 * e * g)));
    const double x = n10 + d;
    return (x - std::sqrt((x * x) - (4.0 * (n9 + (n10 * d))))) / 2.0;
}

} // namespace nts::th::if97
