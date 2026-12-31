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
//   a flat bottom and in a wedge, also with attenuation and a solid bottom.
// - At a receiver, it must not depend on which other receivers there are.
// - It must not change if x and y are swapped.
// - It must be the sum of the arrivals.
// - Each path from a source to a receiver must have the right number of eigenrays.
// Also, the size of the beams must match the distance between neighboring rays, and a
// parabola must reflect the rays from its focus in the same direction.
// Fails if the library was built with BHC_MATCH_FORTRAN.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <map>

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

/// As a function of the position
using Field = std::function<Cpx(const Vec &)>;

/// Field of a point source, or of a line source (as normalized by BELLHOP)
static Cpx ExactField(
    const std::vector<Image> &images, const Vec &x, double freq, bool line = false)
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

/// Nodes of the surface or bottom along x (and y), and its depth as a function of x and y
template<bool O3D> static void SetBoundary(
    bhc::bhcParams<O3D> &params, bool top, const std::vector<double> &x,
    [[maybe_unused]] const std::vector<double> &y,
    const std::function<double(double, double)> &depth)
{
    bhc::IORI2<O3D> n;
    if constexpr(O3D) {
        n = {(int32_t)x.size(), (int32_t)y.size()};
    } else {
        n = (int32_t)x.size();
    }
    if(top) {
        bhc::extsetup_altimetry(params, n);
    } else {
        bhc::extsetup_bathymetry(params, n, 0);
    }
    auto &boundary = top ? params.bdinfo->top : params.bdinfo->bot;
    if constexpr(O3D) {
        for(size_t i = 0; i < x.size() * y.size(); ++i) {
            double xi = x[i / y.size()], yi = y[i % y.size()];
            boundary.bd[i].x = bhc::vec3(xi, yi, depth(xi, yi));
        }
    } else {
        for(size_t i = 0; i < x.size(); ++i) {
            boundary.bd[i].x = bhc::vec2(x[i], depth(x[i], 0));
        }
    }
    boundary.rangeInKm = false;
}

/// Same properties as the water, so there is no reflection
template<bool O3D> static void SetNonReflecting(
    const bhc::bhcParams<O3D> &params, bhc::HSInfo &hs)
{
    hs.bc     = 'A';
    hs.alphaR = params.ssp->alphaR[0];
    hs.rho    = params.ssp->rho[0];
}

template<bool O3D> static void SetBathymetry(
    bhc::bhcParams<O3D> &params, const std::vector<double> &x,
    const std::vector<double> &y, const std::function<double(double, double)> &depth)
{
    SetBoundary(params, false, x, y, depth);
}

template<bool O3D, bool R3D> static std::string Name(
    const std::string &test, char type = '\0')
{
    std::string name = test + (R3D ? " 3D" : O3D ? " Nx2D" : " 2D");
    return type == '\0' ? name : name + " " + type;
}

/// Checks the rms error of the complex field, relative to its rms value
template<bool O3D, bool R3D> static void CheckExact(
    const std::string &name, double tolerance, const Case &c, const Field &exactField,
    bool line, const std::function<bool(Vec)> &inside, const Setup<O3D> &setup)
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
                Cpx exact = sign * exactField(x);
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

/// Same, for the field of a source with these images
template<bool O3D, bool R3D> static void CheckExact(
    const std::string &name, double tolerance, const Case &c,
    const std::vector<Image> &images, bool line, const std::function<bool(Vec)> &inside,
    const Setup<O3D> &setup)
{
    CheckExact<O3D, R3D>(
        name, tolerance, c,
        [&](const Vec &x) { return ExactField(images, x, c.freq, line); }, line, inside,
        setup);
}

/// Checks the rms error of the amplitude of an incoherent or semi-coherent run, relative
/// to its rms value. intensity is a function of the range and depth.
template<bool O3D, bool R3D> static void CheckIntensity(
    const std::string &name, double tolerance, const Case &c,
    const std::function<double(double, double)> &intensity, const Setup<O3D> &setup,
    char runType = 'I')
{
    Result res = Run<O3D, R3D>(
        nullptr,
        [&](bhc::bhcParams<O3D> &params) {
            setup(params);
            params.Beam->RunType[0] = runType;
        },
        nullptr);
    double diff = res.ok ? 0 : INFINITY, sum = 0;
    size_t i = 0;
    for(double z : c.depths) {
        for(double r : c.ranges) {
            double p = res.ok ? std::abs(res.field[i++].real()) : 0;
            diff += std::pow(p - std::sqrt(intensity(r, z)), 2);
            sum += intensity(r, z);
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
    // Rounding errors change the field by up to 1.6 %. How much of this cancels out here
    // depends on the compiler, e.g. on whether it uses FMA instructions.
    if(Single) tolerance += 0.01;
    char what[100];
    std::snprintf(what, sizeof(what), "difference %.1e, allowed %.1e", diff, tolerance);
    Check(diff <= tolerance, name, what);
}

/// nImage is the number of images of each beam, only for Cerveny beams, and so is width
template<bool O3D, bool R3D> static void TestFlat(
    char type, double tolerance, int32_t nImage = 1, char width = 'M')
{
    Case c{10, 1500, Range(500, 500, 50), {0}, Range(250, 250, 19)};
    std::string name = Name<O3D, R3D>("flat", type);
    if(nImage > 1) name += ", " + std::to_string(nImage) + " images";
    if(width != 'M') name += std::string(", width ") + width;
    CheckExact<O3D, R3D>(
        name, tolerance, c, FlatImages(c.sourceDepth), false, [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 401, 89.5, 41, 20, 26000);
            params.Beam->Nimage  = nImage;
            params.Beam->Type[1] = width;
        });
}

/// Sound speed as a function of the depth, given at many depths, as type N doesn't
/// interpolate it linearly. For types Q and H, it is also given at several ranges. None
/// of the depths is that of the source, where horizontal rays would need shorter steps.
template<bool O3D> static void SetSoundSpeed(
    bhc::bhcParams<O3D> &params, char type, const std::function<double(double)> &speed)
{
    const std::vector<double> z = Range(0, Depth / 99, 100), x{-20000, 3000, 20000};
    const int32_t nz = (int32_t)z.size(), nx = (int32_t)x.size();
    if constexpr(O3D) {
        if(type == 'H') {
            bhc::extsetup_ssp_hexahedral(params, nx, nx, nz);
            Copy(x, params.ssp->Seg.x);
            Copy(x, params.ssp->Seg.y);
            Copy(z, params.ssp->Seg.z);
            for(int32_t i = 0; i < nx * nx * nz; ++i) {
                params.ssp->cMat[i] = (real)speed(z[i % nz]);
            }
        }
    } else if(type == 'Q') {
        bhc::extsetup_ssp_quad(params, nz, nx);
        Copy(x, params.ssp->Seg.r);
        Copy(z, params.ssp->z);
        for(int32_t i = 0; i < nz * nx; ++i) {
            params.ssp->cMat[i] = (real)speed(z[i / nx]);
        }
    }
    if(std::strchr("HQ", type) == nullptr) {
        params.ssp->Type = type;
        params.ssp->NPts = nz;
        Copy(z, params.ssp->z);
        for(int32_t i = 0; i < nz; ++i) {
            params.ssp->alphaR[i] = (real)speed(z[i]);
            params.ssp->betaR[i] = params.ssp->alphaI[i] = params.ssp->betaI[i] = 0;
            params.ssp->rho[i]                                                  = 1;
        }
    }
    params.ssp->rangeInKm     = false;
    params.ssp->dirty         = true;
    params.Bdry->Bot.hs.Depth = (real)Depth;
}

/// The sound speed is a linear function of the depth, and there are no reflections. The
/// rays are circles, and many of them turn around at some depth.
template<bool O3D, bool R3D> static void TestGradient(
    char type, double tolerance, char width = 'M', char sspType = 'C')
{
    Case c{50, 1500, Range(500, 500, 20), {0}, Range(250, 250, 19)};
    for(double gradient : {0.05, -0.05}) {
        auto speed = [&](double z) { return SoundSpeed + gradient * z; };
        std::string name
            = Name<O3D, R3D>(gradient > 0 ? "gradient +" : "gradient -", type);
        if(width != 'M') name += std::string(", width ") + width;
        if(sspType != 'C') name += std::string(", sound speed ") + sspType;
        CheckExact<O3D, R3D>(
            name, tolerance, c,
            [&](const Vec &x) {
                const double g = std::abs(gradient), dz = x.z - c.sourceDepth;
                const double c2 = speed(c.sourceDepth) * speed(x.z);
                const double gt = std::acosh(
                    1 + g * g * (x.x * x.x + x.y * x.y + dz * dz) / (2 * c2));
                return std::polar(
                    g / (std::sqrt(c2) * std::sinh(gt)), -2 * Pi * c.freq * gt / g);
            },
            false, [](Vec) { return true; },
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 1601, 89, 41, 10, 11000);
                params.Beam->Type[1] = width;
                params.Beam->deltas  = 100;
                SetSoundSpeed(params, sspType, speed);
                SetNonReflecting(params, params.Bdry->Top.hs);
                SetNonReflecting(params, params.Bdry->Bot.hs);
                params.Bdry->Bot.hs.alphaR = (real)speed(Depth);
            });
    }
}

/// The sound speed is a linear function of all coordinates. The boundaries absorb
/// everything.
template<bool O3D, bool R3D> static void TestHorizontalGradient(
    char type, const Vec &gradient, double bearing, double tolerance)
{
    Case c{50, 2500, Range(500, 500, 20), {bearing}, Range(500, 500, 9)};
    const Vec &g   = gradient;
    const double G = std::sqrt(g.x * g.x + g.y * g.y + g.z * g.z);
    auto speed     = [&](double x, double y, double z) {
        return SoundSpeed + g.x * x + g.y * y + g.z * (z - c.sourceDepth);
    };
    char name[100];
    std::snprintf(
        name, sizeof(name), "gradient (%g, %g, %g), bearing %g,", g.x, g.y, g.z, bearing);
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>(name, type), tolerance, c,
        [&](const Vec &x) {
            const double dz = x.z - c.sourceDepth, r2 = x.x * x.x + x.y * x.y;
            const double d2 = r2 + dz * dz, r = std::sqrt(r2);
            const double c2 = SoundSpeed * speed(x.x, x.y, x.z);
            const double gt = std::acosh(1 + G * G * d2 / (2 * c2));
            double amp      = G / (std::sqrt(c2) * std::sinh(gt));
            if(!R3D) {
                // Here, the sound speed depends on the range instead of x and y, so the
                // rays only diverge sideways in proportion to the range. This is the
                // direction of the ray at the source.
                const double f    = d2 / (2 * SoundSpeed);
                const double tr   = r + f * (g.x * x.x + g.y * x.y) / r;
                const double tz   = dz + f * g.z;
                const double cosA = tr / std::hypot(tr, tz);
                amp *= std::sqrt(cosA / (r * amp) * std::sqrt(c2) / SoundSpeed);
            }
            return std::polar(amp, -2 * Pi * c.freq * gt / G);
        },
        false, [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, R3D ? 401 : 1601, 85, 41, 10, 11000);
            params.Beam->deltas = 100;
            const std::vector<double> x{-12000, -3100, 2700, 12000},
                z            = Range(0, 1250, 5);
            const int32_t nx = (int32_t)x.size(), nz = (int32_t)z.size();
            if constexpr(O3D) {
                bhc::extsetup_ssp_hexahedral(params, nx, nx, nz);
                Copy(x, params.ssp->Seg.x);
                Copy(x, params.ssp->Seg.y);
                Copy(z, params.ssp->Seg.z);
                for(int32_t i = 0; i < nx * nx * nz; ++i) {
                    params.ssp->cMat[i] = (real)
                        speed(x[i / nz / nx], x[i / nz % nx], z[i % nz]);
                }
            } else {
                bhc::extsetup_ssp_quad(params, nz, nx);
                Copy(x, params.ssp->Seg.r);
                Copy(z, params.ssp->z);
                for(int32_t i = 0; i < nz * nx; ++i) {
                    params.ssp->cMat[i] = (real)speed(x[i % nx], 0, z[i / nx]);
                }
            }
            params.ssp->rangeInKm     = false;
            params.ssp->dirty         = true;
            params.Bdry->Bot.hs.Depth = (real)Depth;
            bhc::extsetup_trc(params, 2);
            bhc::extsetup_brc(params, 2);
            for(auto *coefs : {&params.refl->top, &params.refl->bot}) {
                coefs->r[0]      = {0, 0, 0};
                coefs->r[1]      = {90, 0, 0};
                coefs->inDegrees = true;
            }
        });
}

/// The intensities of all paths are summed up. The result must not depend on how much the
/// beams overlap.
template<bool O3D, bool R3D> static void TestIncoherent(
    char type, double tolerance, char width = 'M')
{
    std::string name = Name<O3D, R3D>("incoherent", type);
    if(width != 'M') name += std::string(", width ") + width;
    Case c{10, 1500, Range(500, 500, 50), {0}, Range(250, 250, 19)};
    CheckIntensity<O3D, R3D>(
        name, tolerance, c,
        [&](double r, double z) {
            double sum = 0;
            for(const Image &im : FlatImages(c.sourceDepth)) {
                sum += 1 / (r * r + (z - im.x.z) * (z - im.x.z));
            }
            return sum;
        },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 401, 89.5, 21, 10, 26000);
            params.Beam->Type[1] = width;
        });
}

/// Volume attenuation in dB per km, for the frequency in kHz, temperature in degrees C,
/// salinity, and depth in m (Francois and Garrison, JASA 72(6), 1982)
static double FrancoisGarrison(double f, double T, double S, double pH, double D)
{
    double c  = 1412 + 3.21 * T + 1.19 * S + 0.0167 * D;
    double f1 = 2.8 * std::sqrt(S / 35) * std::pow(10, 4 - 1245 / (273 + T));
    double f2 = 8.17 * std::pow(10, 8 - 1990 / (273 + T)) / (1 + 0.0018 * (S - 35));
    double boricAcid = 8.86 / c * std::pow(10, 0.78 * pH - 5) * f1 * f * f
        / (f * f + f1 * f1);
    double magnesiumSulfate = 21.44 * S / c * (1 + 0.025 * T)
        * (1 - 1.37e-4 * D + 6.2e-9 * D * D) * f2 * f * f / (f * f + f2 * f2);
    double water = (4.937e-4 - 2.59e-5 * T + 9.11e-7 * T * T - 1.5e-8 * T * T * T)
        * (1 - 3.83e-5 * D + 4.9e-10 * D * D) * f * f;
    return boricAcid + magnesiumSulfate + water;
}

/// Attenuation in the water, given as this value in these units, plus the volume
/// attenuation of the second letter. Together, they must be dbPerKm.
template<bool O3D, bool R3D> static void TestAttenuation(
    const std::string &units, double value, double dbPerKm, char sspType = 'C')
{
    Case c{10000, 1500, Range(500, 500, 16), {0}, Range(500, 500, 9)};
    std::string name = Name<O3D, R3D>("attenuation") + " " + units;
    if(sspType != 'C') name += std::string(", sound speed ") + sspType;
    CheckIntensity<O3D, R3D>(
        name, 0.003, c,
        [&](double r, double z) {
            double d2 = r * r + (z - c.sourceDepth) * (z - c.sourceDepth);
            return std::pow(10, -dbPerKm * std::sqrt(d2) / 1000 / 10) / d2;
        },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, 'G', 401, 85, 21, 10, 11000);
            SetNonReflecting(params, params.Bdry->Top.hs);
            SetNonReflecting(params, params.Bdry->Bot.hs);
            if(sspType != 'C') {
                SetSoundSpeed(params, sspType, [](double) { return SoundSpeed; });
            }
            params.ssp->AttenUnit[0] = units[0];
            params.ssp->AttenUnit[1] = units[1];
            for(int32_t i = 0; i < params.ssp->NPts; ++i) {
                params.ssp->alphaI[i] = (real)value;
            }
            params.ssp->dirty        = true;
            params.atten->t          = 4;
            params.atten->Salinity   = 30;
            params.atten->pH         = (real)7.7;
            params.atten->z_bar      = 2000;
            params.atten->NBioLayers = 2;
            params.atten->bio[0]     = {0, (real)Depth, 9000, 3, (real)0.1};
            params.atten->bio[1] = {(real)(2 * Depth), (real)(3 * Depth), 10000, 5, 1};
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

/// Several sources, only for 3D and Nx2D
struct Sources {
    std::vector<double> x, y, z;
};

static void SetSources(bhc::bhcParams<true> &params, const Sources &s)
{
    extsetup_sxsy(params, (int32_t)s.x.size(), (int32_t)s.y.size());
    Copy(s.x, params.Pos->Sx);
    Copy(s.y, params.Pos->Sy);
    params.Pos->SxSyInKm = false;
    extsetup_sz(params, (int32_t)s.z.size());
    Copy(s.z, params.Pos->Sz);
}

/// Sources at different distances from the apex of the wedge. The receivers are relative
/// to the source.
static void TestWedgeSources(char type, double tolerance)
{
    const double apex = -1500, end = 8500;
    const Sources sources{{-400, 700}, {-500, 0, 300}, {150, 250}};
    Case c{50, 0, Range(50, 50, 40), Range(-150, 60, 6), {100, 200}};
    Result res = Run<true, true>(
        nullptr,
        [&](bhc::bhcParams<true> &params) {
            SetPositions(params, c);
            SetSources(params, sources);
            SetBeams(params, type, 121, 88, 181, 180, 5000);
            params.Bdry->Bot.hs.bc = 'V';
            SetBathymetry<true>(params, {-end, end}, {apex, end}, [&](double, double y) {
                return (y - apex) * WedgeTan;
            });
        },
        nullptr);
    double error = 0; // the largest one of all sources
    size_t i     = 0;
    for(double sz : sources.z) {
        for(size_t isx = 0; isx < sources.x.size(); ++isx) {
            for(double sy : sources.y) {
                std::vector<Image> images = WedgeImages(sz, sy - apex, {0, -1, 0});
                double diff = 0, sum = 0;
                for(double bearing : c.bearings) {
                    for(double z : c.depths) {
                        for(double r : c.ranges) {
                            Vec
                                x{r * std::cos(bearing * DegToRad),
                                  r * std::sin(bearing * DegToRad), z};
                            bhc::cpxf f = res.ok ? res.field[i++] : bhc::cpxf(NAN);
                            if(z >= (sy + x.y - apex) * WedgeTan) continue;
                            Cpx exact = ExactField(images, x, c.freq);
                            diff += std::norm(Cpx(f.real(), f.imag()) - exact);
                            sum += std::norm(exact);
                        }
                    }
                }
                double e = std::sqrt(diff / sum);
                if(!(e <= error)) error = e; // also if it is NaN
            }
        }
    }
    if(Single) tolerance += 0.015;
    char what[100];
    std::snprintf(
        what, sizeof(what), "error %.2f%%, allowed %.2f%%", 100 * error, 100 * tolerance);
    Check(error <= tolerance, Name<true, true>("wedge, 12 sources", type), what);
}

/// The results for several sources must be the same as if there is only one at a time
template<bool R3D> static void TestSources(char type)
{
    const Sources sources{{-1400, 800, 2300}, {-700, 1200}, {500, 1600}};
    Case c{50, 0, Range(500, 500, 12), {10, 130, 200}, {500, 1500, 3000}};
    auto run = [&](const Sources &s) {
        return Run<true, R3D>(
            nullptr,
            [&](bhc::bhcParams<true> &params) {
                SetPositions(params, c);
                SetSources(params, s);
                SetBeams(params, type, 61, 70, 25, 180, 11000);
                // Less rough for Cerveny beams, see TestReceivers
                const double height       = std::strchr("CR", type) == nullptr ? 300 : 20;
                std::vector<double> nodes = Range(-13500, 1500, 19);
                SetBathymetry<true>(params, nodes, nodes, [=](double x, double y) {
                    return 4500 + height * std::sin(x / 2000 + y / 3000);
                });
                // The sound speed also depends on the position
                const std::vector<double> x{-14000, -3000, 1000, 5000, 14000};
                const std::vector<double> y{-14000, -1000, 2000, 14000};
                const std::vector<double> z{0, 1500, 2500, Depth};
                bhc::extsetup_ssp_hexahedral(
                    params, (int32_t)x.size(), (int32_t)y.size(), (int32_t)z.size());
                Copy(x, params.ssp->Seg.x);
                Copy(y, params.ssp->Seg.y);
                Copy(z, params.ssp->Seg.z);
                for(size_t i = 0; i < x.size() * y.size() * z.size(); ++i) {
                    params.ssp->cMat[i] = (real)(SoundSpeed + 10 * std::sin(1.7 * i));
                }
                params.ssp->rangeInKm     = false;
                params.ssp->dirty         = true;
                params.Bdry->Bot.hs.Depth = (real)Depth;
            },
            nullptr);
    };
    Result all = run(sources), single;
    single.ok  = all.ok;
    for(double z : sources.z) {
        for(double x : sources.x) {
            for(double y : sources.y) {
                Result res = run({{x}, {y}, {z}});
                single.ok  = single.ok && res.ok;
                single.field
                    .insert(single.field.end(), res.field.begin(), res.field.end());
            }
        }
    }
    CheckSame(Name<true, R3D>("sources", type), single, all, 1e-6);
}

/// The source is above the diagonal of a cell of the bathymetry, which is the edge
/// between two triangles. The bottom is a valley along this diagonal, so the field must
/// be the same on both sides.
template<bool R3D> static void TestSourceAboveEdge(char type)
{
    for(double position : {0, 1000}) { // at a node, and inside a cell
        Case c{50, 900, Range(500, 500, 12), {20, 70, 200, 250}, {200, 500, 800}};
        Result a = Run<true, R3D>(
            nullptr,
            [&](bhc::bhcParams<true> &params) {
                SetPositions(params, c);
                SetSources(params, {{position}, {position}, {c.sourceDepth}});
                // No beams exactly along the edges, see TestSwappedXY
                SetBeams(params, type, 201, 70, 72, 177.5, 11000);
                const std::vector<double> nodes = Range(-12000, 3000, 9);
                SetBathymetry<true>(params, nodes, nodes, [](double x, double y) {
                    return 1000 + 0.1 * std::abs(x - y);
                });
            },
            nullptr);
        Result b       = a; // swap the bearings
        const size_t n = c.ranges.size() * c.depths.size();
        for(size_t i = 0; i < b.field.size(); i += 2 * n) {
            std::rotate(&b.field[i], &b.field[i + n], b.field.data() + i + 2 * n);
        }
        CheckSame(
            Name<true, R3D>("source above edge", type)
                + (position == 0 ? ", node" : ", cell"),
            a, b, 1e-4);
    }
}

struct Solid {
    const char *name;
    double cp, cs;                     // speeds of the compressional and shear waves
    double attenuationP, attenuationS; // in dB per wavelength
    double rho;
};

/// Reflection coefficient for a plane wave, for the time dependence exp(+i omega t).
/// (Brekhovskikh & Lysanov, Fundamentals of Ocean Acoustics)
/// kx, kzWater: wavenumbers along and normal to the boundary, relative to the one in the
/// water
static Cpx ReflectionCoefficient(const Solid &solid, double rhoWater, Cpx kx, Cpx kzWater)
{
    auto wavenumber = [&](double speed, double attenuation) {
        const double dbPerNeper = 20 / std::log(10);
        return SoundSpeed / speed * Cpx(1, -attenuation / (2 * Pi * dbPerNeper));
    };
    auto impedance = [&](Cpx k) {
        Cpx kz = std::sqrt(k * k - kx * kx);
        if(kz.imag() > 0) kz = -kz; // the wave must decay with the depth
        return solid.rho / kz;
    };
    Cpx kp = wavenumber(solid.cp, solid.attenuationP), z = impedance(kp);
    if(solid.cs > 0) {
        Cpx ks = wavenumber(solid.cs, solid.attenuationS);
        // Cosine of twice the grazing angle of the shear wave
        Cpx cos2 = 2.0 * kx * kx / (ks * ks) - 1.0;
        z        = z * cos2 * cos2 + impedance(ks) * (1.0 - cos2 * cos2);
    }
    const Cpx zWater = rhoWater / kzWater;
    return (z - zWater) / (z + zWater);
}

/// Same, as a function of the grazing angle
static Cpx ReflectionCoefficient(const Solid &solid, double rhoWater, double angle)
{
    return ReflectionCoefficient(solid, rhoWater, std::cos(angle), std::sin(angle));
}

/// Direct path of a source whose amplitude depends on the angle. Outside the angles of
/// the pattern, it has the level of the first or last angle.
template<bool O3D, bool R3D> static void TestPattern(
    const std::string &shape, const std::vector<double> &angles,
    const std::vector<double> &levels, bool inDB)
{
    Case c{10, 1500, Range(500, 500, 30), {0}, Range(250, 250, 19)};
    const size_t n = angles.size();
    auto amplitude = [&](double angle) {
        std::vector<double> a = levels;
        for(double &x : a) {
            if(inDB) x = std::pow(10, x / 20);
        }
        if(angle <= angles[0]) return a[0];
        for(size_t i = 1; i < n; ++i) {
            if(angle > angles[i]) continue;
            double s = (angle - angles[i - 1]) / (angles[i] - angles[i - 1]);
            return (1 - s) * a[i - 1] + s * a[i];
        }
        return a[n - 1];
    };
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>("source pattern") + " " + shape, 0.03, c,
        [&](const Vec &x) {
            const double angle = std::atan2(x.z - c.sourceDepth, std::hypot(x.x, x.y));
            return amplitude(angle / DegToRad)
                * ExactField({{{0, 0, c.sourceDepth}, 1}}, x, c.freq);
        },
        false, [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, 'G', 401, 89.5, 41, 20, 26000);
            bhc::extsetup_sbp(params, (int32_t)n);
            for(size_t i = 0; i < n; ++i) {
                params.sbp->SrcBmPat[2 * i]     = (real)angles[i];
                params.sbp->SrcBmPat[2 * i + 1] = (real)levels[i];
            }
            params.sbp->SBPIndB = inDB;
            SetNonReflecting(params, params.Bdry->Top.hs);
            SetNonReflecting(params, params.Bdry->Bot.hs);
        });
}

template<bool O3D, bool R3D> static void TestPattern()
{
    TestPattern<O3D, R3D>(
        "all angles", {-180, -30, 0, 30, 180}, {-3, 0, -12, 0, 3}, true);
    TestPattern<O3D, R3D>("narrow maximum", {-20, 0, 20}, {0.1, 1, 0.1}, false);
    TestPattern<O3D, R3D>("narrow minimum", {-20, 0, 20}, {0, -20, 0}, true);
}

/// In semi-coherent runs, each path contains the interference pattern of the source and
/// its image above the surface, but the intensities of the paths are added.
template<bool O3D, bool R3D> static void TestSemiCoherent(char type)
{
    Case c{10, 60, Range(500, 500, 30), {0}, Range(250, 250, 19)};
    const double k = 2 * Pi * c.freq / SoundSpeed;
    CheckIntensity<O3D, R3D>(
        Name<O3D, R3D>("semi-coherent", type), 0.03, c,
        [&](double r, double z) {
            double sum = 0;
            for(const Image &image : FlatImages(c.sourceDepth)) {
                const double dz = z - image.x.z, distance = std::hypot(r, dz);
                sum += 2
                    * std::pow(std::sin(k * c.sourceDepth * dz / distance) / distance, 2);
            }
            return sum;
        },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 401, 89.5, 41, 20, 26000);
        },
        'S');
}

/// Direct path, and one reflection at a solid halfspace below or above the water. Its
/// boundary is flat, but the normals are calculated differently if it is curvilinear. The
/// reflection coefficients may also be given as a table.
template<bool O3D, bool R3D> static void TestHalfspace(
    const Solid &solid, bool top, bool curvilinear, bool table = false)
{
    const double height = 1000, rhoWater = 1.1;
    Case
        c{50,
          top ? height : Depth - height,
          Range(500, 250, 31),
          {0},
          Range(top ? 250 : Depth - 2000, 250, 8)};
    const Image direct{{0, 0, c.sourceDepth}, 1};
    const Image reflected{{0, 0, top ? -height : Depth + height}, 1};
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>("reflection") + (top ? " below " : " above ") + solid.name
            + (curvilinear ? ", curvilinear" : "") + (table ? ", table" : ""),
        0.01, c,
        [&](const Vec &x) {
            double angle
                = std::atan2(std::abs(x.z - reflected.x.z), std::hypot(x.x, x.y));
            return ExactField({direct}, x, c.freq)
                + ReflectionCoefficient(solid, rhoWater, angle)
                * ExactField({reflected}, x, c.freq);
        },
        false, [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, 'G', 401, 85, 41, 20, 11000);
            for(int32_t i = 0; i < params.ssp->NPts; ++i) {
                params.ssp->rho[i] = (real)rhoWater;
            }
            params.ssp->dirty = true;
            if(curvilinear) {
                const std::vector<double> nodes{-12000, 12000};
                SetBoundary<O3D>(params, top, nodes, nodes, [=](double, double) {
                    return top ? 0 : Depth;
                });
                (top ? params.bdinfo->top : params.bdinfo->bot).type[0] = 'C';
            }
            SetNonReflecting(params, params.Bdry->Top.hs);
            SetNonReflecting(params, params.Bdry->Bot.hs);
            if(table) {
                const int32_t n = 901;
                if(top) {
                    bhc::extsetup_trc(params, n);
                } else {
                    bhc::extsetup_brc(params, n);
                }
                auto &coefs = top ? params.refl->top : params.refl->bot;
                double last = 0;
                for(int32_t i = 0; i < n; ++i) {
                    const double angle = std::max(90.0 * i / (n - 1), 1e-6);
                    Cpx r = ReflectionCoefficient(solid, rhoWater, angle * DegToRad);
                    double phase = std::arg(r) / DegToRad;
                    if(i > 0) phase = last + std::remainder(phase - last, 360);
                    last       = phase;
                    coefs.r[i] = {(real)angle, (real)std::abs(r), (real)phase};
                }
                coefs.inDegrees = true;
                return;
            }
            bhc::HSInfo &hs = top ? params.Bdry->Top.hs : params.Bdry->Bot.hs;
            hs.alphaR       = (real)solid.cp;
            hs.betaR        = (real)solid.cs;
            hs.alphaI       = (real)solid.attenuationP;
            hs.betaI        = (real)solid.attenuationS;
            hs.rho          = (real)solid.rho;
        });
}

/// The boundary consists of sand and basalt, and the rays hit both close to the edge
/// between them. In 3D and Nx2D, the edge may also be parallel to the x axis.
template<bool O3D, bool R3D> static void TestTwoMaterials(
    bool top, bool curvilinear, bool alongY = false)
{
    const Solid sand{"sand", 1700, 0, 0.5, 0, 1.9};
    const Solid basalt{"basalt", 5250, 2500, 0.1, 0.2, 2.7};
    const double height = 1000, edge = 4000, zb = top ? 0 : Depth,
                 bearing = alongY ? 90 : 0;
    Case
        c{50,
          top ? height : Depth - height,
          Range(500, 250, 31),
          {bearing},
          Range(top ? 250 : Depth - 2000, 250, 8)};
    const Image direct{{0, 0, c.sourceDepth}, 1};
    const Image reflected{{0, 0, top ? -height : Depth + height}, 1};
    // Range where the ray to x is reflected
    auto reflection = [=](const Vec &x) {
        return std::hypot(x.x, x.y) * height / (height + std::abs(x.z - zb));
    };
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>("two materials") + (top ? ", top" : ", bottom")
            + (curvilinear ? ", curvilinear" : "") + (alongY ? ", along y" : ""),
        0.005, c,
        [&](const Vec &x) {
            double angle
                = std::atan2(std::abs(x.z - reflected.x.z), std::hypot(x.x, x.y));
            return ExactField({direct}, x, c.freq)
                + ReflectionCoefficient(reflection(x) < edge ? sand : basalt, 1, angle)
                * ExactField({reflected}, x, c.freq);
        },
        false, [&](const Vec &x) { return std::abs(reflection(x) - edge) > 200; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, 'G', 401, 85, 41, 20, 11000);
            SetNonReflecting(params, params.Bdry->Top.hs);
            SetNonReflecting(params, params.Bdry->Bot.hs);
            std::vector<double> x{-12000, 0, edge, 12000}, y{-12000, 12000};
            if(alongY) std::swap(x, y);
            SetBoundary<O3D>(params, top, x, y, [=](double, double) { return zb; });
            auto setProperties = [](bhc::HSInfo &hs, const Solid &solid) {
                hs.alphaR = (real)solid.cp;
                hs.betaR  = (real)solid.cs;
                hs.alphaI = (real)solid.attenuationP;
                hs.betaI  = (real)solid.attenuationS;
                hs.rho    = (real)solid.rho;
            };
            auto &boundary   = top ? params.bdinfo->top : params.bdinfo->bot;
            boundary.type[0] = curvilinear ? 'C' : (O3D ? 'R' : 'L');
            boundary.type[1] = 'L';
            if constexpr(O3D) {
                for(int32_t i = 0; i < params.Angles->beta.n; ++i) {
                    params.Angles->beta.angles[i] += (real)bearing;
                }
                bhc::extsetup_bathymetry(params, boundary.NPts, 2);
                for(size_t i = 0; i < x.size() * y.size(); ++i) {
                    double xi = x[i / y.size()], yi = y[i % y.size()];
                    boundary.bd[i].x        = bhc::vec3(xi, yi, zb);
                    boundary.bd[i].Province = (alongY ? yi : xi) < edge ? 1 : 2;
                }
                setProperties(boundary.BotProv[0], sand);
                setProperties(boundary.BotProv[1], basalt);
            } else {
                for(size_t i = 0; i < x.size(); ++i) {
                    setProperties(boundary.bd[i].hs, x[i] < edge ? sand : basalt);
                }
            }
            boundary.rangeInKm = false;
        });
}

/// Field of a line source which is reflected at a solid halfspace, relative to the field
/// of its image. This is the sum of plane waves, which are reflected with their own
/// reflection coefficients. x: distance along the boundary, h: sum of the distances from
/// the boundary
static Cpx ReflectedSpectrum(
    const Solid &solid, double rhoWater, double freq, double x, double h)
{
    const double k = 2 * Pi * freq / SoundSpeed;
    // The path avoids the singularities at the critical angles, and the waves decay at
    // its ends
    const double offset = std::min(0.05, 3 / (k * x)), end = 1 + 30 / (k * h);
    const int32_t n = (int32_t)(40 * (k * (x + h) * end / (2 * Pi) + 50));
    Cpx reflected = 0, image = 0;
    for(int32_t i = 0; i <= n; ++i) {
        const double q = end * (2.0 * i / n - 1), t = std::tanh(q / 0.1);
        const Cpx kx(q, offset * t), step(1, offset * (1 - t * t) / 0.1);
        Cpx kz = std::sqrt(1.0 - kx * kx);
        if(kz.imag() > 0) kz = -kz;
        const Cpx wave = std::exp(Cpx(0, -k) * (kx * x + kz * h)) / kz * step;
        reflected += wave * ReflectionCoefficient(solid, rhoWater, kx, kz);
        image += wave;
    }
    return reflected / image;
}

/// Beams which are displaced along the boundary when they are reflected at a halfspace
/// below or above the water. Without this, the errors are 4 to 8 times the allowed ones.
template<bool O3D, bool R3D> static void TestDisplacement(
    const Solid &solid, bool top, double slope, char type)
{
    const double rhoWater = 1.4, height = 200, sine = std::sin(slope * DegToRad),
                 cosine = std::cos(slope * DegToRad);
    // The water is at 0 <= z <= Depth close to the source, and the boundary passes
    // through the origin or (0, Depth)
    const double zb = top ? 0 : Depth, down = top ? -1 : 1;
    Case c{50, zb - down * height, Range(2000, 100, 21), {0}, {}};
    if(slope == 0) {
        c.depths = Range(top ? 100 : Depth - 250, 50, 4);
    } else {
        c.depths = Range(Depth - 650, 50, 4);
    }
    // A sloping bottom is a cone in 2D, unless this is a line source
    const bool line = !R3D && slope != 0;
    // Distance from the boundary and along it
    auto distance = [&](const Vec &x) {
        return down * ((zb - x.z) * cosine - x.x * sine);
    };
    auto along = [&](const Vec &x) { return x.x * cosine - (x.z - zb) * sine; };
    const Vec source{0, 0, c.sourceDepth};
    const double d = distance(source);
    const Image direct{source, 1};
    const Image image{{2 * down * d * sine, 0, c.sourceDepth + 2 * down * d * cosine}, 1};
    char name[100];
    std::snprintf(
        name, sizeof(name), "displacement %s %s, slope %.0f", top ? "below" : "above",
        solid.name, slope);
    CheckExact<O3D, R3D>(
        Name<O3D, R3D>(name, type), 0.005, c,
        [&](const Vec &x) {
            return ExactField({direct}, x, c.freq, line)
                + ReflectedSpectrum(
                      solid, rhoWater, c.freq, along(x) - along(source), distance(x) + d)
                * ExactField({image}, x, c.freq, line);
        },
        line, [](Vec) { return true; },
        [&](bhc::bhcParams<O3D> &params) {
            SetPositions(params, c);
            SetBeams(params, type, 801, 40, 41, 20, 5000);
            params.Beam->deltas = 50;
            if(line) params.Beam->RunType[3] = 'X';
            for(int32_t i = 0; i < params.ssp->NPts; ++i) {
                params.ssp->rho[i] = (real)rhoWater;
            }
            params.ssp->dirty = true;
            if(slope != 0) {
                const std::vector<double> nodes{-6000, 6000};
                SetBathymetry(params, nodes, nodes, [&](double x, double) {
                    return Depth - x * sine / cosine;
                });
                params.Bdry->Bot.hs.Depth = (real)(2 * Depth);
            }
            SetNonReflecting(params, params.Bdry->Top.hs);
            SetNonReflecting(params, params.Bdry->Bot.hs);
            bhc::HSInfo &hs         = top ? params.Bdry->Top.hs : params.Bdry->Bot.hs;
            hs.alphaR               = (real)solid.cp;
            hs.betaR                = (real)solid.cs;
            hs.alphaI               = (real)solid.attenuationP;
            hs.betaI                = (real)solid.attenuationS;
            hs.rho                  = (real)solid.rho;
            params.Beam->RunType[6] = params.Beam->Type[3] = 'S';
        });
}

/// The vertical and horizontal components of Cerveny beams are the derivatives of the
/// pressure. This includes the surface image of the beams.
template<bool O3D, bool R3D> static void TestComponents()
{
    Case c{50, 1000, Range(2000, 700, 10), {0}, {5, 20, 50, 100, 1000, 2000}};
    std::vector<Image> images{{{0, 0, c.sourceDepth}, 1}, {{0, 0, -c.sourceDepth}, -1}};
    for(char component : {'V', 'H'}) {
        CheckExact<O3D, R3D>(
            Name<O3D, R3D>("component", component), 0.005, c,
            [&](const Vec &x) {
                const double d = 0.01;
                Vec a = x, b = x;
                (component == 'V' ? a.z : a.x) -= d;
                (component == 'V' ? b.z : b.x) += d;
                // Without the change of the cylindrical spreading
                Cpx pa = ExactField(images, a, c.freq) * std::sqrt(a.x / x.x);
                Cpx pb = ExactField(images, b, c.freq) * std::sqrt(b.x / x.x);
                return (pb - pa) / (2 * d);
            },
            false, [](Vec) { return true; },
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, 'R', 401, 80, 2, 1, 11000);
                SetNonReflecting(params, params.Bdry->Bot.hs);
                params.Beam->Component = component;
                params.Beam->Nimage    = 2;
            });
    }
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
                // Rough bottom, rays may travel back. This is not supported by Cerveny
                // beams, so it is less rough for them.
                double height = std::strchr("CR", type) == nullptr ? 400 : 20;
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
template<bool O3D, bool R3D> static void TestStepSize(char type, char width = 'M')
{
    std::string name = Name<O3D, R3D>("step size", type);
    if(width != 'M') name += std::string(", width ") + width;
    Case c{50, 1500, Range(500, 500, 20), {0}, Range(500, 500, 9)};
    auto run = [&](double deltas) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 201, 70, 41, 20, 11000);
                params.Beam->Type[1] = width;
                params.Beam->deltas  = (real)deltas;
            },
            nullptr);
    };
    CheckSame(name, run(100), run(3000), 2e-3);
}

/// Same, but a concave part of the surface focuses the rays. If the focus is in the
/// middle of a step, the phase must still be right behind it. There must be no receiver
/// at the focus (x = 3100, z = 1500), as rounding errors are large there. The remaining
/// difference is at the edges of the beams.
template<bool O3D, bool R3D> static void TestFocus(char type)
{
    Case c{50, 1500, Range(2500, 100, 50), {0}, Range(550, 100, 40)};
    auto run = [&](double deltas) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 101, 60, 5, 20, 11000);
                params.Beam->deltas       = (real)deltas;
                std::vector<double> nodes = Range(900, 50, 27);
                nodes.insert(nodes.begin(), -12000);
                nodes.push_back(12000);
                SetBoundary<O3D>(
                    params, true, nodes, {-12000, 12000}, [](double x, double) {
                        bool flat = x < 900 || x > 2200;
                        return flat ? 114 : 100 + 14 * std::cos((x - 900) / 650 * Pi);
                    });
                params.bdinfo->top.type[0] = 'C';
                // Only the direct and surface paths
                SetNonReflecting(params, params.Bdry->Bot.hs);
            },
            nullptr);
    };
    CheckSame(Name<O3D, R3D>("focus", type), run(50), run(3000), 3e-3);
}

/// The receivers of an irregular grid are pairs of ranges and depths, in any order of the
/// depths. The field there must be the same as in a rectilinear grid.
template<bool O3D, bool R3D> static void TestIrregularGrid(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {10, 200}, Range(500, 500, 8)};
    if(!O3D) c.bearings = {0};
    auto depth = [](size_t ir) { return ir * 5 % 8; };
    auto run   = [&](bool irregular) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                Case grid = c;
                if(irregular) {
                    params.Beam->RunType[4] = 'I';
                    grid.depths.clear();
                    for(size_t ir = 0; ir < c.ranges.size(); ++ir) {
                        grid.depths.push_back(c.depths[depth(ir)]);
                    }
                }
                SetPositions(params, grid);
                SetBeams(params, type, 121, 70, 25, 180, 11000);
            },
            nullptr);
    };
    Result all  = run(false), expected;
    expected.ok = all.ok;
    for(size_t i = 0; all.ok && i < c.bearings.size(); ++i) {
        for(size_t ir = 0; ir < c.ranges.size(); ++ir) {
            size_t iz = i * c.depths.size() + depth(ir);
            expected.field.push_back(all.field[iz * c.ranges.size() + ir]);
        }
    }
    CheckSame(Name<O3D, R3D>("irregular grid", type), expected, run(true), 1e-5);
}

/// If there is only one ray, the beam has no width
template<bool O3D, bool R3D> static void TestSingleRay(char type)
{
    Case c{50, 1000, Range(1000, 1000, 5), {0}, Range(500, 500, 9)};
    bool ok = true;
    for(char runType : {'C', 'I', 'S'}) {
        Result res = Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 2, 10, 2, 1, 11000);
                extsetup_rayelevations(params, 1);
                params.Angles->alpha.angles[0] = 10;
                params.Beam->RunType[0]        = runType;
            },
            nullptr);
        ok = ok && res.ok;
        for(const bhc::cpxf &p : res.field) ok = ok && p.real() == 0 && p.imag() == 0;
    }
    Check(ok, Name<O3D, R3D>("single ray", type), "field is zero");
}

/// The arrivals must add up to the field, and none of them may be negligible
template<bool O3D, bool R3D> static void TestArrivals(char type)
{
    Case c{50, 1500, Range(250, 500, 20), {10, 200}, Range(500, 500, 9)};
    if(!O3D) { // also behind the source
        c.bearings = {0};
        c.ranges   = Range(-4750, 500, 20);
    }
    auto setup = [&](bhc::bhcParams<O3D> &params) {
        SetPositions(params, c);
        SetBeams(params, type, 121, O3D ? 70 : 180, 25, 180, 11000);
        // Rays in directions without sound must not become arrivals
        const std::vector<double> pattern{-180, 1, 30, 1, 40, 0, 60, 0, 70, 1, 180, 1};
        bhc::extsetup_sbp(params, (int32_t)pattern.size() / 2);
        Copy(pattern, params.sbp->SrcBmPat);
        params.sbp->SBPIndB = false;
    };
    Result field = Run<O3D, R3D>(nullptr, setup, nullptr), sum;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 100000000;
    bhc::setup(init, params, outputs);
    setup(params);
    params.Beam->RunType[0]     = 'A';
    sum.ok                      = bhc::run(params, outputs);
    const bhc::ArrInfo *arrinfo = outputs.arrinfo;
    const double omega          = 2 * Pi * c.freq;
    bool valid                  = true;
    for(size_t i = 0; sum.ok && i < field.field.size(); ++i) {
        Cpx p = 0;
        for(int32_t j = 0; j < arrinfo->NArr[i]; ++j) {
            const bhc::Arrival &arr = arrinfo->Arr[i * arrinfo->MaxNArr + j];
            valid                   = valid && arr.a > 1e-12;
            p += arr.a * std::exp(omega * arr.delay.imag())
                * std::polar(1.0, arr.Phase - omega * arr.delay.real());
        }
        if(!R3D) p = -p; // see CheckExact
        sum.field.push_back(bhc::cpxf((float)p.real(), (float)p.imag()));
    }
    bhc::finalize(params, outputs);
    std::string name = Name<O3D, R3D>("arrivals", type);
    Check(sum.ok && valid, name, "no negligible amplitudes");
    // The largest value is close to the source
    CheckSame(name, field, sum, 1e-3);
}

/// Each arrival in a flat ocean belongs to an image of the source. The bearings are
/// between two beams, also where the angles jump from 180 to -180 degrees.
template<bool O3D, bool R3D> static void TestArrivalPaths(char type)
{
    Case c{10, 1500, Range(1000, 1500, 5), {88, 178, 182}, {500, 2200}};
    if(!O3D) c.bearings = {0};
    const double maxAngle = 70, betaStep = 5;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 100000000;
    bool ok           = bhc::setup(init, params, outputs);
    if(ok) {
        SetPositions(params, c);
        SetBeams(params, type, 281, maxAngle, 73, 36 * betaStep, 11000);
        params.Beam->RunType[0] = 'A';
        ok                      = bhc::run(params, outputs);
    }

    int32_t missing      = 0; // paths without arrivals
    double timeError     = 0; // of the mean of the arrivals of each path, in s
    double ampError      = 0; // of the sum of the arrivals of each path, relative
    double declError     = 0; // of the mean of the arrivals of each path, in degrees
    double azimError     = 0; // of any arrival, in degrees
    size_t iReceiver     = 0;
    const auto *arrivals = outputs.arrinfo;
    for(double bearing : c.bearings) {
        for(double z : c.depths) {
            for(double r : c.ranges) {
                if(!ok) break;
                const bhc::Arrival *arr = &arrivals->Arr[iReceiver * arrivals->MaxNArr];
                const int32_t n         = arrivals->NArr[iReceiver++];
                for(int32_t i = 0; i < n; ++i) {
                    if(!O3D) break;
                    for(float angle : {arr[i].SrcAzimAngle, arr[i].RcvrAzimAngle}) {
                        double e  = std::abs(std::remainder(angle - bearing, 360));
                        azimError = std::max(azimError, e);
                    }
                }
                for(int32_t bounces = 0; bounces < 4; ++bounces) {
                    for(bool down : {false, true}) { // first direction
                        if(bounces == 0 && down != (z > c.sourceDepth)) continue;
                        double image = c.sourceDepth;
                        bool atBot   = down;
                        for(int32_t i = 0; i < bounces; ++i) {
                            image = (atBot ? 2 * Depth : 0) - image;
                            atBot = !atBot;
                        }
                        const double distance = std::hypot(r, z - image);
                        const double angle    = std::atan2(z - image, r) / DegToRad;
                        if(std::abs(angle) > maxAngle - 2) continue;
                        const int32_t top = (bounces + (down ? 0 : 1)) / 2;
                        double sum = 0, time = 0, source = 0, receiver = 0;
                        for(int32_t i = 0; i < n; ++i) {
                            if(arr[i].NTopBnc != top || arr[i].NBotBnc != bounces - top
                               || (arr[i].SrcDeclAngle > 0) != down) {
                                continue;
                            }
                            sum += arr[i].a;
                            time += arr[i].a * arr[i].delay.real();
                            source += arr[i].a * arr[i].SrcDeclAngle;
                            receiver += arr[i].a * arr[i].RcvrDeclAngle;
                        }
                        if(sum == 0) {
                            ++missing;
                            continue;
                        }
                        double sourceAngle = std::abs(angle) * (down ? 1 : -1);
                        ampError  = std::max(ampError, std::abs(sum * distance - 1));
                        timeError = std::max(
                            timeError, std::abs(time / sum - distance / SoundSpeed));
                        declError = std::max(
                            {declError, std::abs(source / sum - sourceAngle),
                             std::abs(receiver / sum - angle)});
                    }
                }
            }
        }
    }
    bhc::finalize(params, outputs);
    char what[200];
    std::snprintf(
        what, sizeof(what),
        "%d paths missing, errors: time %.1e s, amplitude %.2f%%, declination %.3f, "
        "azimuth %.1f degrees",
        missing, timeError, 100 * ampError, declError, azimError);
    Check(
        // In 3D, the receivers are up to 3 degrees away from the center of the beams
        ok && missing == 0 && timeError < (R3D ? 6e-3 : 3e-4) && ampError < 0.01
            && declError < 0.05 && azimError <= (O3D ? betaStep + 0.01 : 0),
        Name<O3D, R3D>("arrival paths", type), what);
}

/// Curvilinear bottom which only changes along x, or only along y
template<bool R3D> static void TestSwappedXY(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {20, 70}, Range(500, 500, 8)};
    auto run = [&](bool alongY) {
        return Run<true, R3D>(
            nullptr,
            [&](bhc::bhcParams<true> &params) {
                SetPositions(params, c);
                // Beams in all directions, but not exactly along the edges or diagonals
                // of the bathymetry grid, where the results depend on rounding errors
                SetBeams(params, type, 201, 70, 72, 177.5, 11000);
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
    CheckSame(Name<true, R3D>("swapped x and y", type), alongX, alongY, 1e-4);
}

/// A curvilinear bottom without any curvature must be the same as a plane one
template<bool O3D, bool R3D> static void TestPlaneCurvilinear(char type)
{
    Case c{50, 1500, Range(500, 500, 20), {0}, Range(500, 500, 8)};
    auto run = [&](bool curvilinear) {
        return Run<O3D, R3D>(
            nullptr,
            [&](bhc::bhcParams<O3D> &params) {
                SetPositions(params, c);
                SetBeams(params, type, 201, 70, 5, 20, 11000);
                std::vector<double> nodes{-12000, 12000};
                SetBathymetry<O3D>(params, nodes, nodes, [](double x, double y) {
                    return 4000 + 0.05 * x - 0.03 * y; // less than Depth
                });
                if(curvilinear) params.bdinfo->bot.type[0] = 'C';
            },
            nullptr);
    };
    CheckSame(Name<O3D, R3D>("plane curvilinear", type), run(false), run(true), 1e-5);
}

struct RayPoint {
    Vec x, t, e1, e2; // position, unit tangent, ray normals
    double q[2][2];   // [change of elevation or bearing][component along e1 or e2]
    int32_t reflections;
};

static double Dot(const Vec &a, const Vec &b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

/// a + s * b
static Vec Add(const Vec &a, double s, const Vec &b)
{
    return {a.x + s * b.x, a.y + s * b.y, a.z + s * b.z};
}

/// Traces one ray from x = y = 0, the angles are in radians
template<bool O3D, bool R3D> static std::vector<RayPoint> TraceRay(
    const Setup<O3D> &setup, double alpha, double beta)
{
    std::vector<RayPoint> points;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    if(!bhc::setup(GetInit(nullptr), params, outputs)) return points;
    params.Beam->RunType[0] = 'R';
    params.Beam->rangeInKm  = false;
    params.Beam->deltas     = 10;
    params.Beam->Box.x = params.Beam->Box.y = 20000;
    extsetup_sz(params, 1);
    params.Pos->Sz[0] = 1000;
    extsetup_rayelevations(params, 1);
    params.Angles->alpha.angles[0] = (real)alpha;
    params.Angles->alpha.inDegrees = false;
    if constexpr(O3D) {
        params.Beam->Box.z = 20000;
        extsetup_raybearings(params, 1);
        params.Angles->beta.angles[0] = (real)beta;
        params.Angles->beta.inDegrees = false;
    }
    setup(params);
    if(bhc::run(params, outputs) && outputs.rayinfo->NRays == 1) {
        const auto &res = outputs.rayinfo->results[0];
        const double c0 = res.ray[0].c;
        for(int32_t is = 0; is < res.Nsteps; ++is) {
            const bhc::rayPt<R3D> &r = res.ray[is];
            RayPoint pt;
            pt.reflections = r.NumTopBnc + r.NumBotBnc;
            if constexpr(R3D) {
                pt.x = {r.x.x, r.x.y, r.x.z};
                pt.t = {r.t.x * r.c, r.t.y * r.c, r.t.z * r.c};
                // Normal to the ray in the vertical plane, and horizontal normal
                double h = std::hypot(pt.t.x, pt.t.y);
                Vec n1{pt.t.x * pt.t.z / h, pt.t.y * pt.t.z / h, -h};
                Vec n2{-pt.t.y / h, pt.t.x / h, 0};
                double cosphi = std::cos(r.phi), sinphi = std::sin(r.phi);
                pt.e1 = Add({cosphi * n1.x, cosphi * n1.y, cosphi * n1.z}, -sinphi, n2);
                pt.e2 = Add({sinphi * n1.x, sinphi * n1.y, sinphi * n1.z}, cosphi, n2);
                for(int32_t i = 0; i < 2; ++i) {
                    pt.q[0][i] = r.q[i][0] / c0;
                    pt.q[1][i] = r.q[i][1] / c0 * std::cos(alpha);
                }
            } else {
                pt.x       = {r.x.x, 0, r.x.y};
                pt.t       = {r.t.x * r.c, 0, r.t.y * r.c};
                pt.e1      = {-pt.t.z, 0, pt.t.x};
                pt.e2      = {0, 0, 0};
                pt.q[0][0] = r.q.x / c0;
                pt.q[0][1] = 0;
            }
            points.push_back(pt);
        }
    }
    bhc::finalize(params, outputs);
    return points;
}

/// Where a ray crosses the plane through pt which is normal to pt.t
static Vec Cross(const std::vector<RayPoint> &ray, const RayPoint &pt)
{
    Vec x{NAN, NAN, NAN};
    double closest = INFINITY;
    for(const RayPoint &p : ray) {
        if(p.reflections != pt.reflections) continue;
        double d = Dot(Add(pt.x, -1, p.x), pt.t) / Dot(p.t, pt.t);
        if(std::abs(d) < closest) {
            closest = std::abs(d);
            x       = Add(p.x, d, p.t);
        }
    }
    return x;
}

/// q must be the derivative of the position of the ray with respect to its launch angles.
/// So compare it to the differences between neighboring rays. The errors are relative to
/// the length of the ray, which is the derivative if the ray is straight. Also, the
/// length of the tangent must be right, as the travel time depends on it.
template<bool O3D, bool R3D> static void CheckNeighborRays(
    const std::string &name, double tolerance, const Setup<O3D> &setup)
{
    const double alpha = 20 * DegToRad, beta = 25 * DegToRad;
    const double delta        = Single ? 1e-3 : 1e-5;
    std::vector<RayPoint> ray = TraceRay<O3D, R3D>(setup, alpha, beta);
    std::vector<RayPoint> next[2][2]; // [elevation or bearing][smaller or larger]
    for(int32_t i = 0; i < 2; ++i) {
        double d   = (2 * i - 1) * delta;
        next[0][i] = TraceRay<O3D, R3D>(setup, alpha + d, beta);
        if(R3D) next[1][i] = TraceRay<O3D, R3D>(setup, alpha, beta + d);
    }
    double error = ray.empty() ? INFINITY : 0, tangent = 0, length = 0;
    for(size_t is = 1; is < ray.size(); ++is) {
        const RayPoint &pt = ray[is];
        Vec step           = Add(pt.x, -1, ray[is - 1].x);
        length += std::sqrt(Dot(step, step));
        tangent = std::max(tangent, std::abs(std::sqrt(Dot(pt.t, pt.t)) - 1));
        for(int32_t j = 0; j < (R3D ? 2 : 1); ++j) {
            Vec diff  = Add(Cross(next[j][1], pt), -1, Cross(next[j][0], pt));
            double q1 = Dot(diff, pt.e1) / (2 * delta);
            double q2 = Dot(diff, pt.e2) / (2 * delta);
            // The sign of q may change in a reflection
            double e = std::min(
                std::hypot(q1 - pt.q[j][0], q2 - pt.q[j][1]),
                std::hypot(q1 + pt.q[j][0], q2 + pt.q[j][1]));
            error = std::isfinite(e) ? std::max(error, e / length) : INFINITY;
        }
    }
    if(Single) tolerance += 0.005;
    const double allowed = Single ? 1e-5 : 1e-6;
    char what[200];
    std::snprintf(
        what, sizeof(what),
        "error %.1e, allowed %.1e, of tangent %.1e, allowed %.1e (%d reflections)", error,
        tolerance, tangent, allowed, ray.empty() ? 0 : (int)ray.back().reflections);
    Check(
        error <= tolerance && tangent <= allowed,
        Name<O3D, R3D>("neighboring rays, " + name), what);
}

/// The bottom is a parabola which opens to the right, and the source is at its focus. So
/// all rays must be horizontal after their first reflection. The nodes are not equally
/// spaced.
template<bool O3D, bool R3D> static void TestParabola()
{
    const double focal = 250;
    std::vector<double> nodes;
    for(double x = -200, step = 50; x < 8000; x += step, step = 200 - step) {
        nodes.push_back(x);
    }
    auto setup = [&](bhc::bhcParams<O3D> &params) {
        params.Pos->Sz[0]  = (real)0.001; // not exactly at the surface
        params.Beam->Box.x = 7000;
        SetBoundary<O3D>(params, false, nodes, {-25000, 25000}, [=](double x, double) {
            return 2 * std::sqrt(focal * (x + focal));
        });
        params.bdinfo->bot.type[0] = 'C';
    };
    double sum          = 0;
    const int32_t nRays = 36;
    for(int32_t i = 0; i < nRays; ++i) {
        double angle = INFINITY;
        for(const RayPoint &pt : TraceRay<O3D, R3D>(setup, (25 + i) * DegToRad, 0)) {
            if(pt.reflections == 0) continue;
            angle = std::atan2(pt.t.z, pt.t.x) / DegToRad;
            break;
        }
        sum += angle * angle;
    }
    double rms = std::sqrt(sum / nRays);
    char what[100];
    std::snprintf(what, sizeof(what), "error %.3f degrees, allowed 0.120 degrees", rms);
    const std::string name = R3D ? "parabola 3D" : O3D ? "parabola Nx2D" : "parabola 2D";
    Check(rms <= 0.12, name, what);
}

/// Rays which hit the segments of a circular bottom at angles smaller than those between
/// the segments and the interpolated tangents. They must neither leave the ocean nor be
/// lost. As the center is at x = 0, the grazing angle with the circle never changes.
template<bool O3D, bool R3D> static void TestSmallGrazingAngles(bool hill, bool top)
{
    const double radius = 10000, spacing = 100, boxX = 8000;
    const double source = hill ? 3000 : 5000, center = hill ? 14000 : 0;
    auto depth = [=](double x) {
        double z = std::sqrt(radius * radius - x * x);
        return hill ? center - z : z;
    };
    const double total = 15000; // turned upside down for the top

    int32_t reflections = 0, lost = 0, outside = 0;
    double error = 0;
    for(int32_t i = 0; i < 20; ++i) {
        const double grazing = (0.02 + 0.03 * i) * DegToRad;
        double z0 = source, alpha = 0;
        if(hill) {
            alpha = std::acos(radius * std::cos(grazing) / (center - z0));
        } else {
            z0 = radius * std::cos(grazing);
        }
        auto setup = [&](bhc::bhcParams<O3D> &params) {
            params.ssp->NPts = 2;
            for(int32_t iz = 0; iz < 2; ++iz) {
                params.ssp->z[iz]      = (real)(iz * total);
                params.ssp->alphaR[iz] = 1500;
                params.ssp->betaR[iz] = params.ssp->alphaI[iz] = params.ssp->betaI[iz]
                    = 0;
                params.ssp->rho[iz] = 1;
            }
            params.ssp->dirty         = true;
            params.Bdry->Bot.hs.Depth = (real)total;
            params.Bdry->Bot.hs.bc    = 'R';
            params.Pos->Sz[0]         = (real)(top ? total - z0 : z0);
            params.Beam->Box.x        = (real)boxX;
            params.Beam->deltas       = 50;
            SetBoundary<O3D>(
                params, top, Range(-9000, spacing, 181), {-9000, 9000},
                [&](double x, double) { return top ? total - depth(x) : depth(x); });
            (top ? params.bdinfo->top : params.bdinfo->bot).type[0] = 'C';
        };
        std::vector<RayPoint> ray = TraceRay<O3D, R3D>(setup, top ? -alpha : alpha, 0);
        if(ray.empty()) {
            ++lost;
            continue;
        }
        for(const RayPoint &pt : ray) {
            // Depth of the segment at x
            double x0 = std::floor(pt.x.x / spacing) * spacing;
            double s  = (pt.x.x - x0) / spacing;
            double zb = (1 - s) * depth(x0) + s * depth(x0 + spacing);
            double z  = top ? total - pt.x.z : pt.x.z;
            if(z > zb + (Single ? 0.1 : 1e-3)) ++outside;
        }
        const RayPoint &end = ray.back();
        if(end.x.x < boxX - 1) ++lost;
        if(end.reflections > 0) {
            double z  = (top ? total - end.x.z : end.x.z) - center;
            double tz = top ? -end.t.z : end.t.z;
            double d  = std::min(std::abs(end.x.x * tz - z * end.t.x) / radius, 1.0);
            error     = std::max(error, std::abs(std::acos(d) - grazing) / DegToRad);
        }
        reflections += end.reflections;
    }
    const std::string name = Name<O3D, R3D>("small grazing angles", hill ? 'H' : 'B')
        + (top ? ", top" : "");
    char what[150];
    std::snprintf(
        what, sizeof(what),
        "%d reflections, %d rays lost, %d points outside, error %.2f degrees, allowed "
        "1.00 degrees",
        reflections, lost, outside, error);
    Check(reflections > 0 && lost == 0 && outside == 0 && error <= 1, name, what);
}

/// Many rays which are almost parallel to the boundary. Due to rounding, some of them are
/// slightly outside after a reflection, or hit the boundary without crossing it. This
/// matters especially in single precision. None of them must be lost or get stuck.
template<bool O3D, bool R3D> static void TestAlmostParallelRays(
    const std::string &shape, char type, bool top, double slope,
    const std::function<double(double)> &depth)
{
    const double total = 15000, boxX = 8000; // turned upside down for the top
    const int32_t nRays = 1500;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    int32_t reflections = 0, lost = 0, maxSteps = 0;
    bool ok = bhc::setup(GetInit(nullptr), params, outputs);
    if(ok) {
        params.Beam->RunType[0] = 'R';
        params.Beam->rangeInKm  = false;
        params.Beam->deltas     = 50;
        params.Beam->Box.x      = (real)boxX;
        params.Beam->Box.y      = 20000;
        params.ssp->NPts        = 2;
        for(int32_t iz = 0; iz < 2; ++iz) {
            params.ssp->z[iz]      = (real)(iz * total);
            params.ssp->alphaR[iz] = 1500;
            params.ssp->betaR[iz] = params.ssp->alphaI[iz] = params.ssp->betaI[iz] = 0;
            params.ssp->rho[iz]                                                    = 1;
        }
        params.ssp->dirty         = true;
        params.Bdry->Bot.hs.Depth = (real)total;
        params.Bdry->Bot.hs.bc    = 'R';
        extsetup_sz(params, 1);
        const double z0   = depth(0) - 1;
        params.Pos->Sz[0] = (real)(top ? total - z0 : z0);
        extsetup_rayelevations(params, nRays);
        params.Angles->alpha.inDegrees = false;
        for(int32_t i = 0; i < nRays; ++i) {
            // From almost zero to 1.5 degrees downward (upward for the top)
            double angle = std::atan(slope) + (i + 0.5) * 0.001 * DegToRad;
            params.Angles->alpha.angles[top ? nRays - 1 - i : i] = (real)(top ? -angle
                                                                              : angle);
        }
        if constexpr(O3D) {
            params.Beam->Box.z = 20000;
            extsetup_raybearings(params, 1);
            params.Angles->beta.angles[0] = 0;
        }
        SetBoundary<O3D>(
            params, top, Range(-9000, 100, 181), {-9000, 9000},
            [&](double x, double) { return top ? total - depth(x) : depth(x); });
        (top ? params.bdinfo->top : params.bdinfo->bot).type[0] = type;
        ok = bhc::run(params, outputs) && outputs.rayinfo->NRays == nRays;
    }
    if(ok) {
        for(int32_t i = 0; i < nRays; ++i) {
            const auto &res = outputs.rayinfo->results[i];
            const auto &end = res.ray[res.Nsteps - 1];
            if(end.x.x < boxX - 1) ++lost;
            reflections += end.NumTopBnc + end.NumBotBnc;
            maxSteps = std::max(maxSteps, res.Nsteps);
        }
    }
    bhc::finalize(params, outputs);
    char what[150];
    std::snprintf(
        what, sizeof(what),
        "%d reflections, %d rays lost, at most %d steps, allowed 1000", reflections, lost,
        maxSteps);
    Check(
        ok && reflections > 0 && lost == 0 && maxSteps <= 1000,
        Name<O3D, R3D>("almost parallel rays, " + shape, type) + (top ? ", top" : ""),
        what);
}

template<bool O3D, bool R3D> static void TestAlmostParallelRays()
{
    for(bool top : {false, true}) {
        for(char type : {'L', 'C'}) {
            TestAlmostParallelRays<O3D, R3D>("circle", type, top, 0, [](double x) {
                return std::sqrt(1e8 - x * x);
            });
        }
        TestAlmostParallelRays<O3D, R3D>("slope", 'L', top, -0.2, [](double x) {
            return 9000 - 0.2 * x;
        });
        TestAlmostParallelRays<O3D, R3D>("flat", 'L', top, 0, [](double) {
            return 9000;
        });
    }
}

/// Each path from each source to each receiver has eigenrays: with hat beams, these are
/// the two rays next to it (four in 3D). They end at the receiver.
/// displaced: the beams are displaced along the bottom when they are reflected. This
/// changes their number and size, so this only checks that they end next to the receiver.
template<bool O3D, bool R3D> static void TestEigenrays(char type, bool displaced = false)
{
    Case c{10, 0, Range(1100, 1500, 5), {88, 178, 182}, {500, 2200}};
    if(!O3D) c.bearings = {0};
    const std::vector<double> sourceDepths{1500, 3050};
    const bool hat = type == 'G' || type == 'g', cartesian = type == 'G' || type == 'B';
    const double maxAngle = 70, alphaStep = 0.5, betaStep = 5;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 1000000000;
    bool ok           = bhc::setup(init, params, outputs);
    if(ok) {
        SetPositions(params, c);
        extsetup_sz(params, (int32_t)sourceDepths.size());
        Copy(sourceDepths, params.Pos->Sz);
        SetBeams(params, type, 281, maxAngle, 73, 36 * betaStep, 11000);
        params.Beam->RunType[0] = 'E';
        if(displaced) {
            bhc::HSInfo &hs         = params.Bdry->Bot.hs;
            hs.bc                   = 'A';
            hs.alphaR               = 1700;
            hs.rho                  = 1.9;
            params.Beam->RunType[6] = 'S';
        }
        ok = bhc::run(params, outputs) && bhc::postprocess(params, outputs);
    }

    // Number of rays for source, bearing, range, depth, top and bottom reflections, down
    std::map<std::array<int32_t, 7>, int32_t> counts;
    double beyond    = 0; // distance of the receiver from the last step, along the ray
    double distError = 0; // between ray and receiver, relative to the size of the beam
    const int32_t n  = ok ? outputs.eigen->neigen : 0;
    ok               = ok && n <= outputs.eigen->memsize && n == outputs.rayinfo->NRays;
    for(int32_t i = 0; ok && i < n; ++i) {
        const bhc::EigenHit &hit = outputs.eigen->hits[i];
        const auto &res          = outputs.rayinfo->results[i];
        if(res.ray == nullptr || res.Nsteps < 2) {
            ok = false;
            break;
        }
        const double bearing = c.bearings[hit.itheta] * DegToRad;
        const Vec receiver{
            c.ranges[hit.ir] * std::cos(bearing), c.ranges[hit.ir] * std::sin(bearing),
            c.depths[hit.iz]};
        auto position = [&](int32_t is) -> Vec {
            const bhc::rayPt<R3D> &pt = res.ray[is];
            if constexpr(R3D) {
                return {pt.x.x, pt.x.y, pt.x.z};
            } else {
                return {pt.x.x * std::cos(bearing), pt.x.x * std::sin(bearing), pt.x.y};
            }
        };
        const bhc::rayPt<R3D> &last = res.ray[res.Nsteps - 1];
        // Distance between the last step and the receiver. With Cartesian beams, the
        // receiver is between two vertical planes through the ends of the step.
        const Vec start = position(res.Nsteps - 2);
        const Vec step  = Add(position(res.Nsteps - 1), -1, start);
        const Vec d     = Add(receiver, -1, start);
        double t        = Dot(d, step) / Dot(step, step);
        if(cartesian) {
            const Vec stepH{step.x, step.y, 0};
            const double tH = Dot(d, stepH) / Dot(stepH, stepH);
            if(!(tH > -0.001 && tH < 1.001)) distError = INFINITY;
        } else {
            const double nearest = std::min(std::max(t, 0.0), 1.0);
            beyond = std::max(beyond, std::abs(t - nearest) * std::sqrt(Dot(step, step)));
            t      = nearest;
        }
        const Vec miss  = Add(d, -t, step);
        double image    = sourceDepths[hit.isz];
        const bool down = params.Angles->alpha.angles[hit.ialpha] > 0;
        bool atBot      = down;
        for(int32_t j = 0; j < last.NumTopBnc + last.NumBotBnc; ++j) {
            image = (atBot ? 2 * Depth : 0) - image;
            atBot = !atBot;
        }
        const double range  = c.ranges[hit.ir],
                     length = std::hypot(range, receiver.z - image);
        double size         = std::hypot(
            length * alphaStep * DegToRad, R3D ? range * betaStep * DegToRad : 0);
        // These have a minimum width
        if(type == 'B' && !R3D) size = std::max(size, Pi * SoundSpeed / c.freq);
        distError = std::max(distError, std::sqrt(Dot(miss, miss)) / size);
        ++counts
            [{hit.isz, hit.itheta, hit.ir, hit.iz, last.NumTopBnc, last.NumBotBnc, down}];
    }

    int32_t paths = 0, wrong = 0;
    for(int32_t isz = 0; isz < (int32_t)sourceDepths.size(); ++isz) {
        for(int32_t itheta = 0; itheta < (int32_t)c.bearings.size(); ++itheta) {
            for(int32_t ir = 0; ir < (int32_t)c.ranges.size(); ++ir) {
                for(int32_t iz = 0; iz < (int32_t)c.depths.size(); ++iz) {
                    for(int32_t bounces = 0; bounces < 4; ++bounces) {
                        for(bool down : {false, true}) {
                            const double source = sourceDepths[isz];
                            if(bounces == 0 && down != (c.depths[iz] > source)) continue;
                            double image = source;
                            bool atBot   = down;
                            for(int32_t i = 0; i < bounces; ++i) {
                                image = (atBot ? 2 * Depth : 0) - image;
                                atBot = !atBot;
                            }
                            const double angle = std::atan2(
                                std::abs(c.depths[iz] - image), c.ranges[ir]);
                            if(angle / DegToRad > maxAngle - 2) continue;
                            const int32_t top = (bounces + (down ? 0 : 1)) / 2;
                            ++paths;
                            auto it = counts.find(
                                {isz, itheta, ir, iz, top, bounces - top, down});
                            const int32_t count = it == counts.end() ? 0 : it->second;
                            const int32_t next  = R3D ? 4 : 2;
                            if(hat ? count != next : count < next) { ++wrong; }
                        }
                    }
                }
            }
        }
    }
    bhc::finalize(params, outputs);
    char what[200];
    if(displaced) {
        std::snprintf(
            what, sizeof(what), "%d eigenrays, up to %.1f m beyond the receiver", n,
            beyond);
        Check(ok && beyond < 1, Name<O3D, R3D>("displaced eigenrays", type), what);
        return;
    }
    std::snprintf(
        what, sizeof(what),
        "%d eigenrays, wrong number for %d of %d paths, distance to receiver %.2f beams",
        n, wrong, paths, distError);
    Check(
        // The hat beams of hit receivers extend to the neighboring rays
        ok && wrong == 0 && beyond < 1 && distError < (hat ? 1.01 : 4.04),
        Name<O3D, R3D>("eigenrays", type), what);
}

/// Rays must not end or get stuck before the end of the box, without any warnings
template<bool O3D, bool R3D> static void CheckRaysReachEnd(
    const std::string &name, const Setup<O3D> &setup)
{
    int32_t lost = 0, count = 0;
    size_t maxPoints = 0;
    for(double alpha = 16; alpha <= 26; alpha += 0.5) {
        std::vector<RayPoint> ray = TraceRay<O3D, R3D>(setup, alpha * DegToRad, 0);
        if(ray.empty() || !(ray.back().x.x >= 19999) || ray.back().reflections == 0) {
            ++lost;
        }
        maxPoints = std::max(maxPoints, ray.size());
        ++count;
    }
    char what[100];
    std::snprintf(
        what, sizeof(what), "%d of %d lost, up to %d points", lost, count,
        (int)maxPoints);
    const bool warned = messages.find("BHC_WARN") != std::string::npos;
    Check(
        lost == 0 && maxPoints < 4000 && !warned, Name<O3D, R3D>(name),
        std::string(what) + (warned ? ", warnings" : ""));
}

template<bool O3D, bool R3D> static void TestRaysReachEnd()
{
    using Params = bhc::bhcParams<O3D>;
    const std::vector<double> ends{-25000, 25000};
    // The bottom is deeper than the last point of the SSP
    CheckRaysReachEnd<O3D, R3D>("rays outside the SSP", [&](Params &params) {
        SetBoundary(params, true, ends, ends, [](double, double) { return -500; });
        SetBoundary(params, false, ends, ends, [](double, double) {
            return Depth + 500;
        });
        params.Bdry->Top.hs.Depth = params.ssp->z[0] = -500;
        params.ssp->dirty                            = true;
        params.Bdry->Bot.hs.Depth                    = (real)(Depth + 500);
    });
    // Rays are displaced to the other side of a change of slope
    CheckRaysReachEnd<O3D, R3D>("displacement at a change of slope", [&](Params &params) {
        const double depth = 5000, x0 = 9500;
        SetBoundary(params, true, ends, ends, [](double, double) { return 0; });
        SetBoundary(params, false, {ends[0], x0, ends[1]}, ends, [&](double x, double) {
            return depth - 0.1 * std::max(x - x0, 0.0);
        });
        params.Bdry->Bot.hs.Depth = params.ssp->z[params.ssp->NPts - 1] = (real)depth;
        params.ssp->dirty                                               = true;
        params.freqinfo->freq0                                          = 10;
        bhc::HSInfo &hs = params.Bdry->Bot.hs;
        hs.bc           = 'A';
        hs.alphaR       = 2500;
        hs.betaR = hs.betaI = 0;
        hs.alphaI           = (real)0.1;
        hs.rho              = 2;

        params.Beam->RunType[6] = 'S';
    });
}

/// The ray is reflected several times by slopes which are not in its direction. In Nx2D,
/// it comes back to the source.
template<bool O3D, bool R3D> static void TestNeighborRays()
{
    using Params = bhc::bhcParams<O3D>;
    auto surface = [](double x, double y) { return 600 + 0.02 * x - 0.03 * y; };
    auto bottom  = [](double x, double y) { return 5000 - 0.1 * x - 0.15 * y; };

    const std::vector<double> ends{-25000, 25000};
    auto setPlanes = [&](Params &params) {
        SetBoundary(params, true, ends, ends, surface);
        SetBoundary(params, false, ends, ends, bottom);
    };

    // The error is due to the distance between the nodes
    const std::vector<double> nodes = Range(-25000, 250, 201);
    auto setCurvilinear             = [&](Params &params) {
        SetBoundary(params, true, nodes, nodes, [&](double x, double y) {
            return surface(x, y) + 100 * std::sin(x / 3000) * std::cos(y / 4000);
        });
        SetBoundary(params, false, nodes, nodes, [](double x, double y) {
            return 4500 - 0.17 * x + 0.25 * y + 200 * std::sin(x / 3000 + y / 5000);
        });
        params.bdinfo->top.type[0] = params.bdinfo->bot.type[0] = 'C';
    };

    // The gradient of the sound speed is different in each layer
    const std::vector<double> segZ{0, 1500, 2500, 10000}, speeds{1530, 1490, 1500, 1620};
    auto setLayers = [&](Params &params) {
        params.ssp->NPts = (int32_t)segZ.size();
        for(size_t iz = 0; iz < segZ.size(); ++iz) {
            params.ssp->z[iz]      = (real)segZ[iz];
            params.ssp->alphaR[iz] = (real)speeds[iz];
            params.ssp->betaR[iz] = params.ssp->alphaI[iz] = params.ssp->betaI[iz] = 0;
            params.ssp->rho[iz]                                                    = 1;
        }
        params.ssp->dirty         = true;
        params.Bdry->Bot.hs.Depth = (real)segZ.back();
    };

    // Same, and it also changes along x and y
    const std::vector<double> segX{-25000, 2000, 8000, 25000};
    const std::vector<double> segY{-25000, 1000, 4000, 25000};
    auto setRangeDependent = [&](Params &params) {
        const int32_t nx = (int32_t)segX.size(), ny = (int32_t)segY.size();
        const int32_t nz = (int32_t)segZ.size();
        auto speed       = [&](int32_t ix, int32_t iy, int32_t iz) {
            double x = segX[ix], y = segY[iy], z = segZ[iz];
            return (real)(1500 + 0.01 * z + 10 * std::sin(x / 8000 + z / 2000)
                          + 10 * std::cos(y / 6000 - z / 3000 + x / 9000));
        };
        if constexpr(O3D) {
            bhc::extsetup_ssp_hexahedral(params, nx, ny, nz);
            Copy(segX, params.ssp->Seg.x);
            Copy(segY, params.ssp->Seg.y);
            Copy(segZ, params.ssp->Seg.z);
            for(int32_t i = 0; i < nx * ny * nz; ++i) {
                params.ssp->cMat[i] = speed(i / (ny * nz), i / nz % ny, i % nz);
            }
        } else {
            bhc::extsetup_ssp_quad(params, nz, nx);
            Copy(segX, params.ssp->Seg.r);
            Copy(segZ, params.ssp->z);
            for(int32_t i = 0; i < nx * nz; ++i) {
                params.ssp->cMat[i] = speed(i % nx, 0, i / nx);
            }
        }
        params.ssp->rangeInKm     = false;
        params.ssp->dirty         = true;
        params.Bdry->Bot.hs.Depth = (real)segZ.back();
    };

    CheckNeighborRays<O3D, R3D>("layers", 1e-3, [&](Params &params) {
        setLayers(params);
        setPlanes(params);
    });
    CheckNeighborRays<O3D, R3D>("curvilinear", 1e-2, [&](Params &params) {
        setLayers(params);
        setCurvilinear(params);
    });
    CheckNeighborRays<O3D, R3D>("range-dependent", 1e-3, [&](Params &params) {
        setRangeDependent(params);
        setPlanes(params);
    });
    // At this low frequency, the beams are displaced by about 2 km
    CheckNeighborRays<O3D, R3D>("displacement", 1e-3, [&](Params &params) {
        setLayers(params);
        SetBoundary(params, true, ends, ends, [](double, double) { return 0; });
        SetBoundary(params, false, ends, ends, [](double, double) { return 5000; });
        params.freqinfo->freq0 = 1;
        for(bhc::HSInfo *hs : {&params.Bdry->Top.hs, &params.Bdry->Bot.hs}) {
            hs->bc     = 'A';
            hs->alphaR = 2500;
            hs->betaR  = 0;
            hs->alphaI = hs->betaI = (real)0.1;
            hs->rho                = 2;
        }
        params.Beam->RunType[6] = params.Beam->Type[3] = 'S';
    });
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
    TestFlat<false, false>('S', 0.22);
    TestFlat<false, false>('C', 0.13, 3);
    TestFlat<false, false>('R', 0.04, 3);
    TestFlat<true, false>('G', 0.13);
    TestFlat<true, false>('B', 0.14);
    TestFlat<true, false>('g', 0.01);
    TestFlat<true, false>('b', 0.04);
    TestFlat<true, false>('C', 0.35);
    TestFlat<true, false>('R', 0.13);
    TestFlat<true, false>('S', 0.22);
    TestFlat<true, false>('C', 0.13, 3);
    TestFlat<true, false>('R', 0.04, 3);
    TestFlat<true, true>('G', 0.13);
    TestFlat<true, true>('B', 0.15);
    TestFlat<true, true>('g', 0.015);
    TestFlat<true, true>('b', 0.07);
    TestFlat<false, false>('C', 0.14, 3, 'F');
    TestFlat<false, false>('R', 0.045, 3, 'F');
    TestFlat<false, false>('C', 0.14, 3, 'W');
    TestFlat<false, false>('R', 0.045, 3, 'W');
    TestFlat<false, false>('C', 0.13, 3, 'C');
    TestFlat<false, false>('R', 0.03, 3, 'C');
    TestFlat<true, false>('C', 0.14, 3, 'W');
    TestFlat<true, false>('R', 0.045, 3, 'W');
    TestFlat<true, false>('C', 0.13, 3, 'C');
    TestFlat<true, false>('R', 0.03, 3, 'C');
    TestGradient<false, false>('G', 0.006);
    TestGradient<false, false>('B', 0.03);
    TestGradient<false, false>('g', 0.006);
    TestGradient<false, false>('b', 0.025);
    TestGradient<false, false>('C', 0.07);
    TestGradient<false, false>('R', 0.02);
    TestGradient<false, false>('S', 0.04);
    TestGradient<false, false>('C', 0.1, 'F');
    TestGradient<false, false>('R', 0.05, 'F');
    TestGradient<false, false>('C', 0.075, 'W');
    TestGradient<false, false>('R', 0.025, 'W');
    TestGradient<false, false>('C', 0.07, 'C');
    TestGradient<false, false>('R', 0.02, 'C');
    TestGradient<true, false>('G', 0.006);
    TestGradient<true, false>('B', 0.03);
    TestGradient<true, false>('g', 0.006);
    TestGradient<true, false>('b', 0.025);
    TestGradient<true, false>('C', 0.075, 'W');
    TestGradient<true, false>('R', 0.025, 'W');
    TestGradient<true, false>('S', 0.04);
    for(char type : {'G', 'g'}) {
        TestHorizontalGradient<false, false>(type, {-0.02, 0, 0.03}, 0, 0.02);
        TestHorizontalGradient<true, false>(type, {0.012, 0.016, 0.03}, 53.13, 0.02);
        TestHorizontalGradient<true, true>(type, {0.02, 0, 0}, 0, 0.01);
        TestHorizontalGradient<true, true>(type, {-0.02, 0.01, 0.02}, 5, 0.01);
    }
    TestGradient<true, true>('G', 0.01);
    TestGradient<true, true>('B', 0.04);
    TestGradient<true, true>('g', 0.01);
    TestGradient<true, true>('b', 0.04);
    for(char ssp : {'N', 'P', 'S', 'Q'}) TestGradient<false, false>('G', 0.02, 'M', ssp);
    for(char ssp : {'N', 'P', 'S', 'H'}) {
        TestGradient<true, false>('G', 0.02, 'M', ssp);
        TestGradient<true, true>('G', 0.01, 'M', ssp);
    }
    TestWedge2D('G', 0.09);
    TestWedge2D('B', 0.14);
    TestWedge2D('g', 0.002);
    TestWedge2D('b', 0.04);
    TestWedge2D('S', 0.16);
    TestNearSource3D('G', 0.02);
    TestNearSource3D('B', 0.03);
    TestNearSource3D('g', 0.01);
    TestNearSource3D('b', 0.025);
    TestWedge3D('G', 0.044);
    TestWedge3D('B', 0.05);
    TestWedge3D('g', 0.045);
    TestWedge3D('b', 0.05);

    TestWedgeSources('G', 0.08);
    TestWedgeSources('g', 0.06);
    TestIncoherent<false, false>('G', 0.035);
    TestIncoherent<false, false>('B', 0.055);
    TestIncoherent<false, false>('g', 0.002);
    TestIncoherent<false, false>('b', 0.006);
    TestIncoherent<false, false>('C', 0.16);
    TestIncoherent<false, false>('R', 0.08);
    TestIncoherent<false, false>('S', 0.09);
    TestIncoherent<false, false>('C', 0.21, 'W');
    TestIncoherent<false, false>('R', 0.12, 'W');
    TestIncoherent<false, false>('C', 0.13, 'C');
    TestIncoherent<false, false>('R', 0.04, 'C');
    TestIncoherent<true, false>('G', 0.035);
    TestIncoherent<true, false>('B', 0.055);
    TestIncoherent<true, false>('g', 0.002);
    TestIncoherent<true, false>('b', 0.006);
    TestIncoherent<true, false>('C', 0.16);
    TestIncoherent<true, false>('R', 0.08);
    TestIncoherent<true, false>('S', 0.09);
    TestIncoherent<true, false>('C', 0.21, 'W');
    TestIncoherent<true, false>('R', 0.12, 'W');
    TestIncoherent<true, false>('C', 0.13, 'C');
    TestIncoherent<true, false>('R', 0.04, 'C');
    TestIncoherent<true, true>('G', 0.035);
    TestIncoherent<true, true>('B', 0.06);
    TestIncoherent<true, true>('g', 0.006);
    TestIncoherent<true, true>('b', 0.006);

    // 1 dB per km in different units (the frequency is 10 kHz)
    const double neper = std::log(10) / 20, wavelengths = 10000 / SoundSpeed * 1000;
    TestAttenuation<false, false>("N ", neper / 1000, 1);
    TestAttenuation<false, false>("F ", 1.0 / 10000, 1);
    TestAttenuation<false, false>("M ", 1.0 / 1000, 1);
    TestAttenuation<false, false>("W ", 1 / wavelengths, 1);
    TestAttenuation<false, false>("Q ", Pi * wavelengths / neper, 1);
    TestAttenuation<false, false>("L ", neper / (2 * Pi * wavelengths), 1);
    // Volume attenuation
    TestAttenuation<false, false>(
        "WT", 1 / wavelengths, 1 + 0.0033 + 0.11 * 100 / 101 + 44.0 * 100 / 4200 + 0.03);
    TestAttenuation<false, false>("WF", 0, FrancoisGarrison(10, 4, 30, 7.7, 2000));
    TestAttenuation<false, false>("WB", 0, 0.1 / (std::pow(1 - 0.81, 2) + 1.0 / 9));
    TestAttenuation<true, false>("W ", 1 / wavelengths, 1);
    TestAttenuation<true, true>("W ", 1 / wavelengths, 1);
    for(char ssp : {'N', 'P', 'S', 'Q'}) {
        TestAttenuation<false, false>("W ", 1 / wavelengths, 1, ssp);
    }
    for(char ssp : {'N', 'P', 'S', 'H'}) {
        TestAttenuation<true, false>("W ", 1 / wavelengths, 1, ssp);
        TestAttenuation<true, true>("W ", 1 / wavelengths, 1, ssp);
    }

    for(const Solid &solid :
        {Solid{"sand", 1700, 0, 0.5, 0, 1.9}, Solid{"chalk", 2400, 1000, 0.2, 0.5, 2.2},
         Solid{"basalt", 5250, 2500, 0.1, 0.2, 2.7}}) {
        for(bool top : {false, true}) {
            for(bool curvilinear : {false, true}) {
                TestHalfspace<false, false>(solid, top, curvilinear);
                TestHalfspace<true, false>(solid, top, curvilinear);
                TestHalfspace<true, true>(solid, top, curvilinear);
            }
            TestHalfspace<false, false>(solid, top, false, true);
            TestHalfspace<true, false>(solid, top, false, true);
            TestHalfspace<true, true>(solid, top, false, true);
        }
    }
    for(bool curvilinear : {false, true}) {
        TestTwoMaterials<false, false>(false, curvilinear);
        TestTwoMaterials<false, false>(true, curvilinear);
        for(bool alongY : {false, true}) {
            TestTwoMaterials<true, false>(false, curvilinear, alongY);
            TestTwoMaterials<true, true>(false, curvilinear, alongY);
        }
    }
    for(const Solid &solid :
        {Solid{"sand", 1700, 0, 0.5, 0, 1.9},
         Solid{"basalt", 5250, 2500, 0.1, 0.2, 2.7}}) {
        for(double slope : {0, 5}) {
            for(bool top : {false, true}) {
                if(top && slope != 0) continue;
                TestDisplacement<false, false>(solid, top, slope, 'g');
                TestDisplacement<true, false>(solid, top, slope, 'g');
                TestDisplacement<true, true>(solid, top, slope, 'g');
            }
        }
    }
    TestPattern<false, false>();
    TestPattern<true, false>();
    TestPattern<true, true>();
    for(char type : {'G', 'g', 'b'}) {
        TestSemiCoherent<false, false>(type);
        TestSemiCoherent<true, false>(type);
        TestSemiCoherent<true, true>(type);
    }
    TestComponents<false, false>();
    TestComponents<true, false>();

    // Not for the Gaussian beams B and b in 2D: their widths depend on the travel time at
    // the end of the step.
    for(char type : {'G', 'g', 'C', 'R', 'S'}) {
        TestStepSize<false, false>(type);
        TestStepSize<true, false>(type);
    }
    for(char type : {'G', 'g', 'B', 'b'}) TestStepSize<true, true>(type);
    for(char width : {'F', 'W', 'C'}) {
        TestStepSize<false, false>('C', width);
        TestStepSize<false, false>('R', width);
    }
    for(char type : {'G', 'g', 'S'}) {
        TestFocus<false, false>(type);
        TestFocus<true, false>(type);
    }

    for(char type : {'G', 'B', 'g', 'b', 'C', 'R', 'S'}) {
        TestReceivers<false, false>(type);
        TestReceivers<true, false>(type);
        TestIrregularGrid<false, false>(type);
        TestIrregularGrid<true, false>(type);
        TestSingleRay<false, false>(type);
        TestSingleRay<true, false>(type);
        if(std::strchr("CR", type) == nullptr) { // not supported
            TestArrivals<false, false>(type);
            TestArrivals<true, false>(type);
        }
        if(std::strchr("CRS", type) == nullptr) { // only 2D and Nx2D
            TestReceivers<true, true>(type);
            TestIrregularGrid<true, true>(type);
            TestArrivals<true, true>(type);
        }
    }
    for(char type : {'G', 'g', 'B', 'b'}) {
        TestEigenrays<false, false>(type);
        TestEigenrays<true, false>(type);
        TestEigenrays<true, true>(type);
        if(type != 'g' && type != 'b') continue;
        TestEigenrays<false, false>(type, true);
        TestEigenrays<true, false>(type, true);
        TestEigenrays<true, true>(type, true);
    }
    for(char type : {'G', 'g'}) {
        TestArrivalPaths<false, false>(type);
        TestArrivalPaths<true, false>(type);
        TestArrivalPaths<true, true>(type);
    }
    for(char type : {'G', 'B', 'g', 'b'}) {
        TestSources<false>(type);
        TestSources<true>(type);
        TestSourceAboveEdge<false>(type);
        TestSourceAboveEdge<true>(type);
        TestSwappedXY<false>(type);
        TestSwappedXY<true>(type);
        TestPlaneCurvilinear<false, false>(type);
        TestPlaneCurvilinear<true, false>(type);
        TestPlaneCurvilinear<true, true>(type);
    }
    for(char type : {'C', 'R', 'S'}) TestSources<false>(type);
    TestParabola<false, false>();
    TestParabola<true, false>();
    TestParabola<true, true>();
    TestNeighborRays<false, false>();
    TestNeighborRays<true, false>();
    TestNeighborRays<true, true>();
    TestRaysReachEnd<false, false>();
    TestRaysReachEnd<true, false>();
    TestRaysReachEnd<true, true>();
    TestAlmostParallelRays<false, false>();
    TestAlmostParallelRays<true, false>();
    TestAlmostParallelRays<true, true>();
    for(bool hill : {false, true}) {
        for(bool top : {false, true}) {
            TestSmallGrazingAngles<false, false>(hill, top);
            TestSmallGrazingAngles<true, false>(hill, top);
            TestSmallGrazingAngles<true, true>(hill, top);
        }
    }

    return Finish();
}
