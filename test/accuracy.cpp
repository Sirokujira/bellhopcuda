/*
bellhopcxx / bellhopcuda - C++/CUDA port of BELLHOP(3D) underwater acoustics simulator
Copyright (C) 2021-2023 The Regents of the University of California
Marine Physical Lab at Scripps Oceanography, c/o Jules Jaffe, jjaffe@ucsd.edu
Based on BELLHOP / BELLHOP3D, which is Copyright (C) 1983-2022 Michael B. Porter

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
this program. If not, see <https://www.gnu.org/licenses/>.
*/

// Checks the field without needing the Fortran version (or its results):
// - It must be close to the exact solution, which is known for constant sound speed over
//   a flat bottom and in a wedge.
// - At a receiver, it must not depend on which other receivers there are.
// - It must not change if x and y are swapped.
// Fails if the library was built with BHC_MATCH_FORTRAN.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>

#include "testlib.hpp"

using Cpx = std::complex<double>;

const double Pi         = 3.14159265358979323846;
const double DegToRad   = Pi / 180;
const double SoundSpeed = 1500; // default
const double Depth      = 5000; // default

// With single precision, the steps near the boundaries are less precise (see
// INFINITESIMAL_STEP_SIZE), so the positions of the rays are wrong by up to 1 m.
const bool Single = sizeof(real) == sizeof(float);

struct Vec {
    double x, y, z;
};
struct Image {
    Vec x;
    double sign;
};
/// The source is at x = y = 0
struct Case {
    double freq, sourceDepth;
    std::vector<double> ranges, bearings, depths; // of the receivers, in m and degrees
};

/// Field of a point source, or of a line source (as normalized by BELLHOP)
static Cpx ExactField(
    const std::vector<Image> &images, const Vec &x, double freq, bool line)
{
    Cpx sum = 0;
    for(const Image &im : images) {
        double dx = x.x - im.x.x, dy = x.y - im.x.y, dz = x.z - im.x.z;
        double d = std::sqrt(dx * dx + dy * dy + dz * dz);
        sum += im.sign * std::polar(1.0, -2 * Pi * freq / SoundSpeed * d)
            / (line ? std::sqrt(d / (16 * Pi)) : d);
    }
    return sum;
}

/// Images of the source in the surface (vacuum) and a flat rigid bottom
static std::vector<Image> FlatImages(double sourceDepth)
{
    std::vector<Image> images;
    for(int m = -200; m <= 200; ++m) {
        double sign = (m % 2 == 0) ? 1 : -1;
        images.push_back({{0, 0, 2 * m * Depth + sourceDepth}, sign});
        images.push_back({{0, 0, 2 * m * Depth - sourceDepth}, -sign});
    }
    return images;
}

/// Wedge of 30 degrees between the surface and the bottom, which are both vacuum
const int WedgeN      = 6;
const double WedgeTan = std::tan(Pi / WedgeN);

/// Images of the source, dir is the direction to the apex (along x or y)
static std::vector<Image> WedgeImages(double sourceDepth, double apexRange, Vec dir)
{
    std::vector<Image> images;
    double r = std::hypot(apexRange, sourceDepth);
    double a = std::atan2(sourceDepth, apexRange);
    for(int m = 0; m < WedgeN; ++m) {
        for(int sign = 1; sign >= -1; sign -= 2) {
            double angle = 2 * m * Pi / WedgeN + sign * a;
            double x     = apexRange - r * std::cos(angle);
            images.push_back({{x * dir.x, x * dir.y, r * std::sin(angle)}, (double)sign});
        }
    }
    return images;
}

static std::vector<double> Range(double first, double step, int n)
{
    std::vector<double> v(n);
    for(int i = 0; i < n; ++i) v[i] = first + step * i;
    return v;
}

template<typename REAL> static void Copy(const std::vector<double> &from, REAL *to)
{
    for(size_t i = 0; i < from.size(); ++i) to[i] = (REAL)from[i];
}

template<bool O3D> static void SetPositions(bhc::bhcParams<O3D> &params, const Case &c)
{
    params.freqinfo->freq0 = (real)c.freq;
    extsetup_sz(params, 1);
    params.Pos->Sz[0] = (float)c.sourceDepth;
    extsetup_rcvrranges(params, (int32_t)c.ranges.size());
    Copy(c.ranges, params.Pos->Rr);
    params.Pos->RrInKm = false;
    extsetup_rcvrdepths(params, (int32_t)c.depths.size());
    Copy(c.depths, params.Pos->Rz);
    if constexpr(O3D) {
        extsetup_rcvrbearings(params, (int32_t)c.bearings.size());
        Copy(c.bearings, params.Pos->theta);
    }
}

/// nAlpha elevation angles up to +/- maxAlpha, nBeta bearings up to +/- maxBeta (only
/// used for 3D)
template<bool O3D> static void SetBeams(
    bhc::bhcParams<O3D> &params, char type, int32_t nAlpha, double maxAlpha,
    int32_t nBeta, double maxBeta, double boxRange)
{
    params.Beam->RunType[1] = type;
    params.Beam->Type[1]    = 'M'; // only for Cerveny beams: minimum width at rLoop
    params.Beam->rLoop      = (real)(boxRange / 1000);
    extsetup_rayelevations(params, nAlpha);
    Fill(
        params.Angles->alpha.angles, nAlpha, (real)-maxAlpha,
        (real)(2 * maxAlpha / (nAlpha - 1)));
    params.Angles->alpha.inDegrees = true;
    params.Beam->Box.x             = (real)boxRange;
    if constexpr(O3D) {
        extsetup_raybearings(params, nBeta);
        Fill(
            params.Angles->beta.angles, nBeta, (real)-maxBeta,
            (real)(2 * maxBeta / (nBeta - 1)));
        params.Angles->beta.inDegrees = true;
        params.Beam->Box.y            = (real)boxRange;
        params.Beam->Box.z            = (real)(1.1 * Depth);
    } else {
        params.Beam->Box.y = (real)(1.1 * Depth);
    }
    params.Beam->rangeInKm = false;
}

/// Nodes of the bathymetry along x (and y), and its depth as a function of x and y
template<bool O3D> static void SetBathymetry(
    bhc::bhcParams<O3D> &params, const std::vector<double> &x,
    [[maybe_unused]] const std::vector<double> &y,
    const std::function<double(double, double)> &depth)
{
    if constexpr(O3D) {
        bhc::extsetup_bathymetry(params, {(int32_t)x.size(), (int32_t)y.size()}, 0);
        for(size_t i = 0; i < x.size() * y.size(); ++i) {
            double xi = x[i / y.size()], yi = y[i % y.size()];
            params.bdinfo->bot.bd[i].x = bhc::vec3(xi, yi, depth(xi, yi));
        }
    } else {
        bhc::extsetup_bathymetry(params, (int32_t)x.size(), 0);
        for(size_t i = 0; i < x.size(); ++i) {
            params.bdinfo->bot.bd[i].x = bhc::vec2(x[i], depth(x[i], 0));
        }
    }
    params.bdinfo->bot.rangeInKm = false;
}

template<bool O3D, bool R3D> static std::string Name(const std::string &test, char type)
{
    return test + (R3D ? " 3D " : O3D ? " Nx2D " : " 2D ") + type;
}

/// Checks the rms error of the complex field, relative to its rms value
template<bool O3D, bool R3D> static void CheckExact(
    const std::string &name, double tolerance, const Case &c,
    const std::vector<Image> &images, bool line, const std::function<bool(Vec)> &inside,
    const Setup<O3D> &setup)
{
    Result res = Run<O3D, R3D>(nullptr, setup, nullptr);
    // BELLHOP inverts the sign in these cases
    const double sign = (!R3D && !line) ? -1 : 1;
    double diff = 0, sum = 0;
    size_t i = 0;
    for(double bearing : c.bearings) {
        for(double z : c.depths) {
            for(double r : c.ranges) {
                Vec
                    x{r * std::cos(bearing * DegToRad), r * std::sin(bearing * DegToRad),
                      z};
                bhc::cpxf f = res.ok ? res.field[i++] : bhc::cpxf(NAN);
                if(!std::isfinite(f.real()) || !std::isfinite(f.imag())) diff = INFINITY;
                if(!inside(x)) continue;
                Cpx exact = sign * ExactField(images, x, c.freq, line);
                diff += std::norm(Cpx(f.real(), f.imag()) - exact);
                sum += std::norm(exact);
            }
        }
    }
    double error = std::sqrt(diff / sum);
    if(Single) tolerance += 0.015;
    char what[100];
    std::snprintf(
        what, sizeof(what), "error %.2f%%, allowed %.2f%%", 100 * error, 100 * tolerance);
    Check(error <= tolerance, name, what);
}

/// Checks the largest difference between two runs, relative to the largest value
static void CheckSame(
    const std::string &name, const Result &a, const Result &b, double tolerance)
{
    double diff = Difference(a, b);
    if(Single) tolerance += 0.003;
    char what[100];
    std::snprintf(what, sizeof(what), "difference %.1e, allowed %.1e", diff, tolerance);
    Check(diff <= tolerance, name, what);
}

template<bool O3D, bool R3D> static void TestFlat(char type, double tolerance)
{
    Case c{10, 1500, Range(500, 500, 50), {0}, Range(250, 250, 19)};
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>("flat", type), tolerance, c, FlatImages(c.sourceDepth), false,
        [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 401, 89.5, 41, 20, 26000);
        });
}

/// Receivers closer than the first step of the rays, and beams in all directions
static void TestNearSource3D(char type, double tolerance)
{
    Case c{10, 1500, Range(40, 40, 10), {0, 100}, {700, 1400, 1490, 1510, 1700, 2500}};
    CheckExact<true, true>(
        Name<true, true>("near source", type), tolerance, c, FlatImages(c.sourceDepth),
        false, [](Vec) { return true; },
        [&](bhc::bhcParams<true> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 401, 89.5, 73, 180, 26000);
        });
}

/// Many rays travel up the slope and come back. The bathymetry has nodes at the ranges
/// of the receivers, so ray steps end exactly at the receivers. One of the receivers is
/// at the source.
static void TestWedge2D(char type, double tolerance)
{
    const double apex = 3000;
    Case c{50, 250, Range(-2000, 100, 49), {0}, {40, 150, 250, 600}};
    std::vector<double> nodes = Range(-5500, 100, 85);
    nodes.insert(nodes.end(), {apex - 1, 5500});
    CheckExact<false, false>(
        Name<false, false>("wedge", type), tolerance, c,
        WedgeImages(c.sourceDepth, apex, {1, 0, 0}), true,
        // The exact solution is infinite at the source
        [&](Vec x) { return x.z < (apex - x.x) * WedgeTan && std::abs(x.x) > 150; },
        [&](bhc::bhcParams<false> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 1801, 180, 0, 0, 5000);
            params.Beam->RunType[3] = 'X'; // line source
            params.Bdry->Bot.hs.bc  = 'V';
            SetBathymetry<false>(params, nodes, {}, [&](double x, double) {
                return std::max(apex - x, 1.0) * WedgeTan;
            });
        });
}

/// Rays which don't travel straight up the slope turn sideways, and some pass the source
/// when they come back
static void TestWedge3D(char type, double tolerance)
{
    const double apex = -1000, end = 7500;
    Case c{50, 200, Range(50, 50, 60), Range(-150, 30, 12), {150}};
    CheckExact<true, true>(
        Name<true, true>("wedge", type), tolerance, c,
        WedgeImages(c.sourceDepth, -apex, {0, -1, 0}), false,
        [&](Vec x) { return x.z < (x.y - apex) * WedgeTan; },
        [&](bhc::bhcParams<true> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 241, 88, 361, 180, 7000);
            params.Bdry->Bot.hs.bc = 'V';
            SetBathymetry<true>(params, {-end, end}, {apex, end}, [&](double, double y) {
                return (y - apex) * WedgeTan;
            });
        });
}

/// The field at a receiver must not depend on which other receivers there are
template<bool O3D, bool R3D> static void TestReceivers(char type)
{
    Case c{50, 1500, Range(0, 500, 21), {10, 200}, {500, 1500, 3000}};
    if(!O3D) c.bearings = {0};
    auto run = [&](const std::vector<double> &ranges) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                Case part   = c;
                part.ranges = ranges;
                SetPositions(params, part);
                SetBeams(params, type, 121, 70, 25, 180, 11000);
                // Rough bottom, rays may travel back. This is only supported by the
                // geometric beams, so it is less rough for the others.
                double height = std::strchr("CRS", type) == nullptr ? 400 : 20;
                SetBathymetry<O3D>(
                    params, Range(-12000, 1500, 17), {-12000, 12000},
                    [=](double x, double) { return 4500 + height * std::sin(x * x); });
            },
            nullptr);
    };
    Result all = run(c.ranges);
    std::vector<std::vector<size_t>> parts{{7}, {1, 2, 5, 6, 12, 13, 14, 20}};
    for(const std::vector<size_t> &part : parts) {
        std::vector<double> ranges;
        for(size_t ir : part) ranges.push_back(c.ranges[ir]);
        Result expected, res = run(ranges);
        expected.ok = all.ok;
        for(size_t i = 0; all.ok && i < c.bearings.size() * c.depths.size(); ++i) {
            for(size_t ir : part) {
                expected.field.push_back(all.field[i * c.ranges.size() + ir]);
            }
        }
        CheckSame(
            Name<O3D, R3D>("receivers", type) + ", " + std::to_string(part.size())
                + " of the ranges",
            expected, res, 1e-5);
    }
}

/// The maximum step size must not matter if the rays are straight
template<bool O3D, bool R3D> static void TestStepSize(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {0}, Range(500, 500, 9)};
    auto run = [&](double deltas) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 201, 70, 41, 20, 11000);
                params.Beam->deltas = (real)deltas;
            },
            nullptr);
    };
    CheckSame(Name<O3D, R3D>("step size", type), run(100), run(3000), 2e-3);
}

/// Curvilinear bottom which only changes along x, or only along y
static void TestSwappedXY(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {20, 70}, Range(500, 500, 8)};
    auto run = [&](bool alongY) {
        return Run<true, false>(
            nullptr,
            [&](bhc::bhcParams<true> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 201, 70, 2, 90, 11000);
                std::vector<double> nodes = Range(-12000, 1500, 17);
                SetBathymetry<true>(params, nodes, nodes, [&](double x, double y) {
                    return 4500 + 400 * std::sin((alongY ? y : x) / 2000);
                });
                params.bdinfo->bot.type[0] = 'C';
            },
            nullptr);
    };
    Result alongX = run(false), alongY = run(true);
    if(alongY.ok) {
        size_t half = alongY.field.size() / 2; // swap the bearings
        std::rotate(
            alongY.field.begin(), alongY.field.begin() + half, alongY.field.end());
    }
    CheckSame(Name<true, false>("swapped x and y", type), alongX, alongY, 1e-4);
}

/// A curvilinear bottom without any curvature must be the same as a flat one
template<bool O3D, bool R3D> static void TestFlatCurvilinear(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {0}, Range(500, 500, 8)};
    auto run = [&](bool curvilinear) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 201, 70, 5, 20, 11000);
                std::vector<double> nodes{-12000, 12000};
                SetBathymetry<O3D>(params, nodes, nodes, [](double, double) {
                    return Depth;
                });
                if(curvilinear) params.bdinfo->bot.type[0] = 'C';
            },
            nullptr);
    };
    CheckSame(Name<O3D, R3D>("flat curvilinear", type), run(false), run(true), 1e-5);
}

int main()
{
    std::cout << std::unitbuf;

    // The allowed errors are a little larger than those of the current version. They are
    // mainly due to the beam widths and the number of beams.
    TestFlat<false, false>('G', 0.13);
    TestFlat<false, false>('B', 0.14);
    TestFlat<false, false>('g', 0.01);
    TestFlat<false, false>('b', 0.04);
    TestFlat<false, false>('C', 0.35);
    TestFlat<false, false>('R', 0.13);
    TestFlat<true, false>('G', 0.13);
    TestFlat<true, false>('B', 0.14);
    TestFlat<true, false>('g', 0.01);
    TestFlat<true, false>('b', 0.04);
    TestFlat<true, false>('C', 0.35);
    TestFlat<true, false>('R', 0.13);
    TestFlat<true, true>('G', 0.13);
    TestFlat<true, true>('B', 0.15);
    TestFlat<true, true>('g', 0.015);
    TestFlat<true, true>('b', 0.07);
    TestWedge2D('G', 0.09);
    TestWedge2D('B', 0.14);
    TestWedge2D('g', 0.002);
    TestWedge2D('b', 0.04);
    TestNearSource3D('G', 0.02);
    TestNearSource3D('B', 0.03);
    TestNearSource3D('g', 0.01);
    TestNearSource3D('b', 0.025);
    TestWedge3D('G', 0.09);
    TestWedge3D('B', 0.08);
    TestWedge3D('g', 0.08);
    TestWedge3D('b', 0.065);

    // Not for the other types: the widths of Gaussian beams in 2D depend on the travel
    // time at the end of the step, and S assumes that all steps have the maximum size.
    for(char type : {'G', 'g', 'C', 'R'}) {
        TestStepSize<false, false>(type);
        TestStepSize<true, false>(type);
    }
    for(char type : {'G', 'g', 'B', 'b'}) TestStepSize<true, true>(type);

    for(char type : {'G', 'B', 'g', 'b', 'C', 'R', 'S'}) {
        TestReceivers<false, false>(type);
        TestReceivers<true, false>(type);
        if(std::strchr("CRS", type) == nullptr) TestReceivers<true, true>(type);
    }
    for(char type : {'G', 'B', 'g', 'b'}) {
        TestSwappedXY(type);
        TestFlatCurvilinear<false, false>(type);
        TestFlatCurvilinear<true, false>(type);
        TestFlatCurvilinear<true, true>(type);
    }

    return Finish();
}
