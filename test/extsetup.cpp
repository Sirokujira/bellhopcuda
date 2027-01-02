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

// Checks the library's extsetup_*() functions. For each one, the data which is set up
// must change the results, and an environment file written by writeenv() must give the
// same results when it is read back in. Writes files to the current directory.
// Also checks that errors during the run are returned, not thrown in another thread.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <thread>
#include <utility>

#include "testlib.hpp"

/// Coherent TL run, on top of the defaults (5000 m deep, constant sound speed)
template<bool O3D> static void BaseSetup(bhc::bhcParams<O3D> &params)
{
    extsetup_sz(params, 1);
    params.Pos->Sz[0] = 1000;
    extsetup_rcvrranges(params, 20);
    Fill(params.Pos->Rr, 20, 0.5, 0.5);
    params.Pos->RrInKm = true;
    extsetup_rcvrdepths(params, 20);
    Fill(params.Pos->Rz, 20, 100, 200);
    extsetup_rayelevations(params, 101);
    Fill(params.Angles->alpha.angles, 101, -60, 1.2);
    params.Angles->alpha.inDegrees = true;
    if constexpr(O3D) {
        extsetup_rcvrbearings(params, 4);
        Fill(params.Pos->theta, 4, 0, 90);
        extsetup_raybearings(params, 13);
        Fill(params.Angles->beta.angles, 13, 0, 30);
        params.Angles->beta.inDegrees = true;
        params.Beam->Box.x            = 11;
        params.Beam->Box.y            = 11;
        params.Beam->Box.z            = 5500;
    } else {
        params.Beam->Box.x = 11;
        params.Beam->Box.y = 5500;
    }
    params.Beam->rangeInKm = true;
    params.Beam->deltas    = 100;
}

template<bool O3D, bool R3D> static void Test(
    const std::string &name, const Setup<O3D> &setup)
{
    Result base = Run<O3D, R3D>(nullptr, BaseSetup<O3D>, nullptr);
    Result ext  = Run<O3D, R3D>(
        nullptr,
        [&](bhc::bhcParams<O3D> &params) {
            BaseSetup(params);
            setup(params);
        },
        name.c_str());
    Check(ext.ok, name, "run and writeenv");
    if(!ext.ok) return;
    double diff = Difference(base, ext);
    Check(
        std::isfinite(diff) && diff > 1e-3, name,
        "changes the results (" + std::to_string(diff) + ")");
    diff = Difference(ext, Run<O3D, R3D>(name.c_str(), nullptr, nullptr));
    // With 32-bit floats, rounding changes the phase at high frequencies
    const double tolerance = sizeof(real) == sizeof(float) ? 1e-2 : 1e-4;
    Check(
        diff < tolerance, name,
        "same results from the environment file (" + std::to_string(diff) + ")");
}

/// Boundary which does not cover the area the rays go to
static void TestRunError(bool blocking)
{
    std::string name = blocking ? "error" : "error_background";
    bhc::bhcParams<false> params;
    bhc::bhcOutputs<false, false> outputs;
    bhc::setup(GetInit(nullptr), params, outputs);
    BaseSetup(params);
    bhc::extsetup_bathymetry(params, 2, 0);
    params.bdinfo->bot.bd[0].x   = bhc::vec2(-1, 5000);
    params.bdinfo->bot.bd[1].x   = bhc::vec2(3, 5000);
    params.bdinfo->bot.rangeInKm = true;
    bhc::extsetup_blocking(params, blocking);
    completed = false;
    bool ok   = bhc::run(params, outputs);
    if(!blocking) {
        Check(ok, name, "run starts");
        while(!completed) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        ok = bhc::postprocess(params, outputs);
    }
    bool reported = messages.find("BHC_ERR_OUTSIDE_BATHYMETRY") != std::string::npos;
    Check(!ok && reported, name, "error is returned");
    bhc::finalize(params, outputs);
}

/// A boundary which is read from a file continues horizontally at both ends, even if it
/// is curvilinear
static void TestBoundaryExtension()
{
    const std::string name = "bathymetry_extension";
    bhc::bhcParams<false> params;
    bhc::bhcOutputs<false, false> outputs;
    bhc::setup(GetInit(nullptr), params, outputs);
    BaseSetup(params);
    bhc::extsetup_bathymetry(params, 2, 0);
    // The rays start at range 0, and don't get to the part which is not horizontal
    params.bdinfo->bot.bd[0].x   = bhc::vec2(-1, 4000);
    params.bdinfo->bot.bd[1].x   = bhc::vec2((real)-0.5, 5000);
    params.bdinfo->bot.type[0]   = 'C';
    params.bdinfo->bot.rangeInKm = true;
    bool ok                      = bhc::writeenv(params, name.c_str());
    bhc::finalize(params, outputs);
    Check(ok, name, "writeenv");
    Result flat = Run<false, false>(nullptr, BaseSetup<false>, nullptr);
    double diff = Difference(flat, Run<false, false>(name.c_str(), nullptr, nullptr));
    const double tolerance = sizeof(real) == sizeof(float) ? 1e-2 : 1e-4;
    Check(
        diff < tolerance, name,
        "same results as with a flat bottom (" + std::to_string(diff) + ")");
}

/// The densities and attenuations in the environment file may be given at other depths
/// than the sound speeds in the .ssp file
static void TestHexahedralDepths()
{
    const std::string name = "ssp_hexahedral_depths";
    auto run               = [](char type, const char *writeRoot) {
        return Run<true, true>(
            nullptr,
            [&](bhc::bhcParams<true> &params) {
                BaseSetup(params);
                if(type == 'H') {
                    bhc::extsetup_ssp_hexahedral(params, 2, 2, 2);
                    Fill(params.ssp->Seg.x, 2, -20, 40);
                    Fill(params.ssp->Seg.y, 2, -20, 40);
                    Fill(params.ssp->Seg.z, 2, 0, 5000);
                    for(int32_t i = 0; i < 8; ++i) params.ssp->cMat[i] = 1500;
                    params.ssp->rangeInKm = true;
                }
                for(int32_t i = 0; i < 2; ++i) {
                    params.ssp->alphaI[i] = (real)(i == 0 ? 0.002 : 0.01);
                    params.ssp->rho[i]    = (real)(i == 0 ? 1 : 1.5);
                }
                params.ssp->dirty = true;
                bhc::HSInfo &hs   = params.Bdry->Bot.hs;
                hs.bc             = 'A';
                hs.alphaR         = 1600;
                hs.betaR = hs.alphaI = hs.betaI = 0;
                hs.rho                          = 2;
            },
            writeRoot);
    };
    const double tolerance = sizeof(real) == sizeof(float) ? 1e-2 : 1e-4;
    Result linear = run('C', nullptr), original = run('H', name.c_str());
    double diff = Difference(linear, original);
    Check(diff < tolerance, name, "same as linear (" + std::to_string(diff) + ")");

    // The same sound speeds at more depths, which also end below the bottom
    std::ofstream file(name + ".ssp");
    file << "2\n-20 20\n2\n-20 20\n6\n0 500 1000 2500 4900 6000\n";
    for(int32_t i = 0; i < 6 * 2; ++i) file << "1500 1500\n";
    file.close();
    // The rays also stop at these depths, so their steps are different
    diff = Difference(original, Run<true, true>(name.c_str(), nullptr, nullptr));
    Check(
        diff < std::max(tolerance, 1e-3), name,
        "same results with other depths (" + std::to_string(diff) + ")");
}

/// The receivers of an irregular grid are pairs of ranges and depths, so the depths which
/// are read from an environment file must stay in the same order
static void TestIrregularGrid()
{
    const std::string name = "irregular_grid";
    auto run               = [](bool irregular, const char *writeRoot) {
        return Run<false, false>(
            nullptr,
            [&](bhc::bhcParams<false> &params) {
                BaseSetup(params);
                if(!irregular) return;
                params.Beam->RunType[4] = 'I';
                for(int32_t ir = 0; ir < 20; ++ir) {
                    params.Pos->Rz[ir] = (real)(100 + 200 * (ir * 7 % 20));
                }
            },
            writeRoot);
    };
    Result all = run(false, nullptr), irregular = run(true, name.c_str()), expected;
    expected.ok = all.ok;
    for(int32_t ir = 0; all.ok && ir < 20; ++ir) {
        expected.field.push_back(all.field[(ir * 7 % 20) * 20 + ir]);
    }
    Check(Difference(expected, irregular) < 1e-5, name, "same as the rectilinear grid");
    double diff
        = Difference(irregular, Run<false, false>(name.c_str(), nullptr, nullptr));
    const double tolerance = sizeof(real) == sizeof(float) ? 1e-2 : 1e-4;
    Check(
        diff < tolerance, name,
        "same results from the environment file (" + std::to_string(diff) + ")");
}

static std::string ReadFile(const std::string &name)
{
    std::ifstream f(name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), {});
}

/// The results are the same after they are read from the files. The files which are
/// written after this are not compared for text, because the arrivals and the rays in
/// Nx2D are rounded.
template<bool O3D, bool R3D> static void TestReadout(char runType, bool irregular)
{
    const std::string name = std::string("readout_")
        + (R3D       ? "3d_"
               : O3D ? "nx2d_"
                     : "")
        + runType + (runType >= 'a' ? "_binary" : "") + (irregular ? "_irregular" : "");
    const bool isRay = runType == 'R' || runType == 'E' || runType == 'V'
        || runType == 'v';
    const bool isArr = runType == 'A' || runType == 'a' || runType == 'V'
        || runType == 'v';
    const real freq = (real)50.1; // Not the same in single precision

    auto collect = [&](const bhc::bhcParams<O3D> &params,
                       const bhc::bhcOutputs<O3D, R3D> &outputs) {
        std::vector<double> res;
        if(isRay) {
            // Not all of the rays may have been traced
            for(int32_t i = 0; i < outputs.rayinfo->NRays; ++i) {
                const bhc::RayResult<O3D, R3D> &ray = outputs.rayinfo->results[i];
                if(ray.ray == nullptr) continue;
                res.push_back(ray.SrcDeclAngle);
                res.push_back(ray.Nsteps);
                for(int32_t is = 0; is < ray.Nsteps; ++is) {
                    res.push_back(ray.ray[is].x.x);
                    res.push_back(ray.ray[is].x.y);
                }
            }
        }
        const bhc::Position *Pos = params.Pos;
        size_t n = isArr || !isRay ? (size_t)Pos->NSx * Pos->NSy * Pos->NSz * Pos->Ntheta
                * Pos->NRz_per_range * Pos->NRr
                                   : 0;
        for(size_t i = 0; i < n; ++i) {
            if(!isArr) {
                res.push_back(outputs.uAllSources[i].real());
                res.push_back(outputs.uAllSources[i].imag());
                continue;
            }
            const bhc::ArrInfo *arrinfo = outputs.arrinfo;
            res.push_back(arrinfo->NArr[i]);
            for(int32_t j = 0; j < arrinfo->NArr[i]; ++j) {
                const bhc::Arrival &arr = arrinfo->Arr[i * arrinfo->MaxNArr + j];
                res.push_back(arr.a);
                res.push_back(arr.Phase);
                res.push_back(arr.delay.real());
                res.push_back(arr.RcvrDeclAngle);
                res.push_back(arr.NBotBnc);
            }
        }
        return res;
    };

    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 100000000;
    bhc::bhcParams<O3D> params, loaded;
    bhc::bhcOutputs<O3D, R3D> outputs, loadedOutputs;
    auto setup = [&](bhc::bhcParams<O3D> &p, bhc::bhcOutputs<O3D, R3D> &o) {
        bool ok = bhc::setup(init, p, o);
        BaseSetup(p);
        bhc::extsetup_rcvrranges(p, 3);
        Fill(p.Pos->Rr, 3, 3, 2);
        bhc::extsetup_rcvrdepths(p, 3);
        Fill(p.Pos->Rz, 3, 500, 1500);
        p.Beam->RunType[0] = runType;
        if(irregular) p.Beam->RunType[4] = 'I';
        p.freqinfo->freq0 = freq;
        return ok;
    };
    bool ok = setup(params, outputs) && setup(loaded, loadedOutputs)
        && bhc::run(params, outputs) && bhc::writeout(params, outputs, name.c_str());
    Check(ok, name, "write the results");
    if(ok) {
        const std::vector<double> expected = collect(params, outputs);
        ok = bhc::readout(loaded, loadedOutputs, name.c_str());
        Check(ok, name, "read the results");
        const std::vector<double> res = ok ? collect(loaded, loadedOutputs)
                                           : std::vector<double>();
        bool same                     = res.size() == expected.size() && res.size() > 5;
        for(size_t i = 0; same && i < res.size(); ++i) {
            // Coordinates close to 0 are rounded on the scale of the others
            same = std::abs(res[i] - expected[i])
                <= 1e-6 * std::abs(expected[i]) + (isRay ? 1e-2 : 1e-9);
        }
        Check(same, name, "same results after reading them");
        Check(loaded.freqinfo->freq0 == freq, name, "same frequency");
        const std::string again = name + "_again";
        ok = ok && bhc::writeout(loaded, loadedOutputs, again.c_str());
        for(const char *ext : {".ray", ".arr", ".shd"}) {
            if((ext[1] == 'r' && !isRay) || (ext[1] == 'a' && !isArr)
               || (ext[1] == 's' && (isRay || isArr))) {
                continue;
            }
            const std::string first = ReadFile(name + ext);
            Check(
                ok && !first.empty() && ReadFile(again + ext).size() == first.size(),
                name, std::string("writes a ") + ext + " file of the same size");
        }
        ok = ok && bhc::run(loaded, loadedOutputs);
        Check(
            ok && collect(loaded, loadedOutputs) == expected, name,
            "same results when running again");
    }
    bhc::finalize(params, outputs);
    bhc::finalize(loaded, loadedOutputs);
}

/// Everything which should not depend on previous runs
static std::vector<double> GetResults(
    const bhc::bhcParams<false> &params, const bhc::bhcOutputs<false, false> &outputs)
{
    std::vector<double> res;
    const char runType = params.Beam->RunType[0];
    if(runType == 'R' || runType == 'E') {
        const bhc::RayInfo<false, false> *rayinfo = outputs.rayinfo;
        for(int32_t i = 0; i < rayinfo->NRays; ++i) {
            const bhc::RayResult<false, false> &ray = rayinfo->results[i];
            res.push_back(ray.Nsteps);
            for(int32_t is = 0; ray.ray != nullptr && is < ray.Nsteps; ++is) {
                res.push_back(ray.ray[is].x.x);
                res.push_back(ray.ray[is].x.y);
            }
        }
        return res;
    }
    size_t n = (size_t)params.Pos->NRz_per_range * params.Pos->NRr;
    for(size_t i = 0; i < n; ++i) {
        if(runType == 'C') {
            res.push_back(outputs.uAllSources[i].real());
            res.push_back(outputs.uAllSources[i].imag());
            continue;
        }
        const bhc::ArrInfo *arrinfo = outputs.arrinfo;
        res.push_back(arrinfo->NArr[i]);
        for(int32_t j = 0; j < arrinfo->NArr[i]; ++j) {
            const bhc::Arrival &arr = arrinfo->Arr[i * arrinfo->MaxNArr + j];
            res.push_back(arr.a);
            res.push_back(arr.delay.real());
        }
    }
    return res;
}

/// Runs each run type in turn, compared to only running that one
static void TestRepeatedRuns(const std::string &runTypes)
{
    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 100000000;
    auto setup        = [&](bhc::bhcParams<false> &params,
                     bhc::bhcOutputs<false, false> &outputs) {
        bhc::setup(init, params, outputs);
        BaseSetup(params);
        bhc::extsetup_rcvrranges(params, 2);
        Fill(params.Pos->Rr, 2, 3, 3);
        bhc::extsetup_rcvrdepths(params, 2);
        Fill(params.Pos->Rz, 2, 500, 2000);
    };
    bhc::bhcParams<false> params, single;
    bhc::bhcOutputs<false, false> outputs, singleOutputs;
    setup(params, outputs);
    for(size_t i = 0; i < runTypes.size(); ++i) {
        setup(single, singleOutputs);
        params.Beam->RunType[0] = single.Beam->RunType[0] = runTypes[i];
        bool ok = bhc::run(single, singleOutputs) && bhc::run(params, outputs);
        std::vector<double> res;
        if(ok) res = GetResults(single, singleOutputs);
        Check(
            res.size() > 0 && res == GetResults(params, outputs), "repeated_runs",
            runTypes.substr(0, i) + "[" + runTypes[i] + "] same results as a single run");
        bhc::finalize(single, singleOutputs);
    }
    bhc::finalize(params, outputs);
}

/// Arrivals and rays use as much memory as is available, but the parameters can still be
/// enlarged after this
static void TestEnlargeAfterRun()
{
    for(char runType : std::string("REAaVvC")) {
        bhc::bhcInit init = GetInit(nullptr);
        init.maxMemory    = 100000000;
        init.numThreads   = 1;
        bhc::bhcParams<true> params;
        bhc::bhcOutputs<true, true> outputs;
        bhc::setup(init, params, outputs);
        BaseSetup(params);
        bhc::extsetup_rcvrranges(params, 2);
        Fill(params.Pos->Rr, 2, 3, 3);
        bhc::extsetup_rcvrdepths(params, 2);
        Fill(params.Pos->Rz, 2, 500, 2000);
        params.Beam->RunType[0] = runType;
        bool ok                 = bhc::run(params, outputs);
        try {
            bhc::extsetup_rcvrbearings(params, 90);
            Fill(params.Pos->theta, 90, 0, 1);
            bhc::extsetup_rayelevations(params, 3000);
            Fill(params.Angles->alpha.angles, 3000, -20, 0.01);
            params.Angles->alpha.inDegrees = true;
        } catch(const std::exception &) {
            ok = false;
        }
        params.Beam->RunType[0] = 'C';
        ok                      = ok && bhc::run(params, outputs);
        Check(
            ok, "enlarge_after_run",
            std::string("parameters can be enlarged after run type ") + runType);
        bhc::finalize(params, outputs);
    }
}

/// If not all of the eigenrays fit in memory, the memory is only divided among those
/// which do, so that these are not cut off
static void TestManyEigenrays(char runType)
{
    bhc::bhcInit init = GetInit(nullptr);
    init.maxMemory    = 100000000;
    init.numThreads   = 1;
    bhc::bhcParams<true> params;
    bhc::bhcOutputs<true, true> outputs;
    bhc::setup(init, params, outputs);
    BaseSetup(params);
    bhc::extsetup_rcvrbearings(params, 40);
    Fill(params.Pos->theta, 40, 0, 1);
    params.Beam->RunType[0] = runType;
    bool ok                 = bhc::run(params, outputs);
    bool limited            = ok && outputs.eigen->neigen > 10 * outputs.eigen->memsize;
    bool enough             = ok && outputs.rayinfo->NRays == outputs.eigen->memsize
        && outputs.rayinfo->MaxPointsPerRay > 20;
    Check(
        limited && enough, "many_eigenrays",
        std::string("memory is used for the recorded ones, run type ") + runType);
    bhc::finalize(params, outputs);
}

static std::atomic<int> completedCalls;

/// The results of a run in the background are the same, no matter if the user waits for
/// the callback or not. Calls which free the results wait for the run.
static void TestBackground()
{
    for(char runType : std::string("REAC")) {
        bhc::bhcInit init      = GetInit(nullptr);
        init.maxMemory         = 100000000;
        init.completedCallback = []() { ++completedCalls; };
        bhc::bhcParams<false> params;
        bhc::bhcOutputs<false, false> outputs;
        bhc::setup(init, params, outputs);
        BaseSetup(params);
        params.Beam->RunType[0] = runType;
        auto results            = [&]() {
            std::vector<double> res = GetResults(params, outputs);
            // The order of the eigenrays depends on the threads, as does rounding
            if(runType == 'E') std::sort(res.begin(), res.end());
            if(runType == 'A') res.assign(1, outputs.arrinfo->NArr[0]);
            return res;
        };
        auto same = [](const std::vector<double> &a, const std::vector<double> &b) {
            double max = 0, diff = a.size() == b.size() ? 0 : 1e100;
            for(size_t i = 0; i < a.size() && i < b.size(); ++i) {
                max  = std::max(max, std::abs(a[i]));
                diff = std::max(diff, std::abs(a[i] - b[i]));
            }
            return max > 0 && diff <= 1e-4 * max;
        };
        bool ok                       = bhc::run(params, outputs);
        std::vector<double> expected  = results();
        const std::string description = std::string(", run type ") + runType;

        bhc::extsetup_blocking(params, false);
        completedCalls = 0;
        ok             = ok && bhc::run(params, outputs);
        while(ok && completedCalls == 0) std::this_thread::yield();
        ok = ok && bhc::get_percent_progress(params) == 100
            && bhc::postprocess(params, outputs);
        Check(
            ok && completedCalls == 1 && same(results(), expected), "background",
            "same results after the callback" + description);

        ok = ok && bhc::run(params, outputs) && bhc::postprocess(params, outputs);
        Check(
            ok && same(results(), expected), "background",
            "same results if postprocess waits" + description);

        ok = ok && bhc::run(params, outputs) && bhc::run(params, outputs)
            && bhc::postprocess(params, outputs);
        Check(
            ok && same(results(), expected), "background",
            "same results if the next run waits" + description);

        ok = ok && bhc::run(params, outputs);
        bhc::finalize(params, outputs);
        Check(ok, "background", "finalize waits" + description);
    }
}

/// The default boundaries are at the depths of the surface and the bottom, also if the
/// user has changed these, but boundaries which the user has set up stay as they are
template<bool O3D, bool R3D> static void TestDepth()
{
    const std::string name = "depth" + std::string(R3D ? "_3d" : O3D ? "_nx2d" : "");
    const real top = 100, bottom = 3000;
    auto base = [&](bhc::bhcParams<O3D> &params) {
        BaseSetup(params);
        Fill(params.Pos->Rz, 20, 200, 100);
        params.ssp->z[0] = params.Bdry->Top.hs.Depth = top;
        params.ssp->z[1] = params.Bdry->Bot.hs.Depth = bottom;
        params.ssp->dirty                            = true;
        params.Beam->deltas                          = 0; // automatic
    };
    auto flat = [](auto &boundary, real depth) {
        for(int32_t i = 0; i < (O3D ? 4 : 2); ++i) {
            const real x = i < (O3D ? 2 : 1) ? -100 : 100;
            if constexpr(O3D) {
                boundary.bd[i].x = bhc::vec3(x, i % 2 == 0 ? -100 : 100, depth);
            } else {
                boundary.bd[i].x = bhc::vec2(x, depth);
            }
        }
        boundary.rangeInKm = true;
    };
    auto withBoundaries = [&](bhc::bhcParams<O3D> &params, real bottomDepth) {
        base(params);
        if constexpr(O3D) {
            bhc::extsetup_altimetry(params, {2, 2});
            bhc::extsetup_bathymetry(params, {2, 2}, 0);
        } else {
            bhc::extsetup_altimetry(params, 2);
            bhc::extsetup_bathymetry(params, 2, 0);
        }
        flat(params.bdinfo->top, top);
        flat(params.bdinfo->bot, bottomDepth);
    };

    Result res      = Run<O3D, R3D>(nullptr, base, name.c_str());
    Result expected = Run<O3D, R3D>(
        nullptr,
        [&](bhc::bhcParams<O3D> &params) {
            withBoundaries(params, bottom);
            params.Beam->deltas = (bottom - top) / 10;
        },
        nullptr);
    const double tolerance = sizeof(real) == sizeof(float) ? 1e-2 : 1e-4;
    double diff            = Difference(res, expected);
    Check(
        diff < tolerance, name,
        "same results as with boundaries at these depths (" + std::to_string(diff) + ")");
    diff = Difference(res, Run<O3D, R3D>(name.c_str(), nullptr, nullptr));
    Check(
        diff < tolerance, name,
        "same results from the environment file (" + std::to_string(diff) + ")");

    Result shallow = Run<O3D, R3D>(
        nullptr, [&](bhc::bhcParams<O3D> &params) { withBoundaries(params, 2500); },
        nullptr);
    Check(
        std::isfinite(Difference(shallow, expected))
            && Difference(shallow, expected) > 1e-3,
        name, "does not move the bathymetry of the user");
    // The points can also be changed without extsetup_bathymetry
    Result direct = Run<O3D, R3D>(
        nullptr,
        [&](bhc::bhcParams<O3D> &params) {
            base(params);
            for(int32_t i = 0; i < (O3D ? 4 : 2); ++i) {
                params.bdinfo->bot.bd[i].x[O3D ? 2 : 1] = 2500;
            }
        },
        nullptr);
    diff = Difference(shallow, direct);
    Check(
        diff < tolerance, name,
        "does not move points changed by the user (" + std::to_string(diff) + ")");
}

/// The frequency is stored twice, but the user only has to set one of them
static void TestFrequency()
{
    bhc::bhcParams<false> params;
    bhc::bhcOutputs<false, false> outputs;
    bhc::setup(GetInit(nullptr), params, outputs);
    BaseSetup(params);
    params.freqinfo->freq0 = 75;
    bool ok                = bhc::run(params, outputs);
    Check(
        ok && params.freqinfo->freqVec[0] == 75, "frequency", "is written to the output");
    bhc::finalize(params, outputs);
}

/// If the first and last bearing are the same direction, that beam only counts once, no
/// matter what the angles are rounded to
static void TestFullCircle()
{
    auto setup = [](int32_t n, bool inDegrees, real first) {
        return [=](bhc::bhcParams<true> &params) {
            BaseSetup(params);
            bhc::extsetup_raybearings(params, n);
            Fill(params.Angles->beta.angles, n, first, 10);
            params.Angles->beta.inDegrees = inDegrees;
            if(inDegrees) return;
            for(int32_t i = 0; i < n; ++i) {
                params.Angles->beta.angles[i] *= (real)(3.14159265358979323846 / 180.0);
            }
        };
    };
    for(real first : {(real)-180, (real)-177.3, (real)-3.1}) {
        Result once = Run<true, true>(nullptr, setup(36, true, first), nullptr);
        for(bool inDegrees : {true, false}) {
            Result twice = Run<true, true>(nullptr, setup(37, inDegrees, first), nullptr);
            const double diff = Difference(once, twice);
            Check(
                once.ok && twice.ok && diff < 1e-2, "full_circle",
                std::string(inDegrees ? "degrees" : "radians") + " from "
                    + std::to_string(first) + " (" + std::to_string(diff) + ")");
        }
    }
}

/// Values which are not valid must give an error, not a wrong result
template<bool O3D> static void TestInvalid(
    const std::string &name, const std::string &message, const Setup<O3D> &setup)
{
    Result res = Run<O3D, O3D>(
        nullptr,
        [&](bhc::bhcParams<O3D> &params) {
            BaseSetup(params);
            setup(params);
        },
        nullptr);
    bool reported = messages.find(message) != std::string::npos;
    Check(!res.ok && reported, "invalid " + name, "error is returned");
}

static void TestInvalidValues()
{
    const real nan = std::numeric_limits<real>::quiet_NaN();
    const real inf = std::numeric_limits<real>::infinity();
    using P2       = bhc::bhcParams<false>;
    using P3       = bhc::bhcParams<true>;

    TestInvalid<true>("number of rays", "Too many rays", [&](P3 &params) {
        const int32_t n = 2000;
        bhc::extsetup_sxsy(params, n, n);
        Fill(params.Pos->Sx, n, 0, 1);
        Fill(params.Pos->Sy, n, 0, 1);
        bhc::extsetup_rayelevations(params, 101);
        Fill(params.Angles->alpha.angles, 101, -50, 1);
        bhc::extsetup_raybearings(params, 11);
        Fill(params.Angles->beta.angles, 11, 0, 1);
    });
    // Also if there is only one value, so the order can't be wrong
    TestInvalid<false>("elevation angle", "RayAnglesElevation = ", [&](P2 &params) {
        bhc::extsetup_rayelevations(params, 1);
        params.Angles->alpha.angles[0] = nan;
    });
    TestInvalid<false>("last elevation angle", "RayAnglesElevation = ", [&](P2 &params) {
        params.Angles->alpha.angles[100] = inf;
    });
    TestInvalid<true>("bearing angle", "RayAnglesBearing = ", [&](P3 &params) {
        bhc::extsetup_raybearings(params, 1);
        params.Angles->beta.angles[0] = nan;
    });
    for(int32_t i : {-1, 102}) {
        TestInvalid<false>("selected beam", "Selected beam, iSingle", [&](P2 &params) {
            params.Angles->alpha.iSingle = i;
        });
        TestInvalid<true>("selected bearing", "Selected beam, iSingle", [&](P3 &params) {
            params.Angles->beta.iSingle = i;
        });
    }
    TestInvalid<true>("receiver bearing", " is invalid", [&](P3 &params) {
        bhc::extsetup_rcvrbearings(params, 1);
        params.Pos->theta[0] = nan;
    });
    TestInvalid<false>("source depth", " is invalid", [&](P2 &params) {
        params.Pos->Sz[0] = (float)nan;
    });
    TestInvalid<true>("source x", " is invalid", [&](P3 &params) {
        params.Pos->Sx[0] = (float)nan;
    });
    TestInvalid<false>("receiver range", "Receiver ranges = ", [&](P2 &params) {
        bhc::extsetup_rcvrranges(params, 1);
        params.Pos->Rr[0] = nan;
    });
    TestInvalid<false>("receiver depth", " is invalid", [&](P2 &params) {
        params.Beam->RunType[4] = 'I'; // in any order
        params.Pos->Rz[1]       = (float)nan;
    });
    for(real f : {nan, inf, (real)-50}) {
        TestInvalid<false>("frequency", "Frequency = ", [&](P2 &params) {
            params.freqinfo->freq0 = f;
        });
    }
    for(real d : {nan, inf, (real)-100}) {
        TestInvalid<false>("step length", "deltas = ", [&](P2 &params) {
            params.Beam->deltas = d;
        });
    }
    TestInvalid<false>("box", "box", [&](P2 &params) { params.Beam->Box.x = nan; });
    TestInvalid<true>("box depth", "box", [&](P3 &params) { params.Beam->Box.z = nan; });
    for(real z : {nan, inf}) {
        TestInvalid<true>("bottom depth", "bottom depth = ", [&](P3 &params) {
            params.Bdry->Bot.hs.Depth = z;
        });
    }
    TestInvalid<true>("bottom depth", "must be below the surface", [&](P3 &params) {
        params.Bdry->Bot.hs.Depth = -10;
    });
    for(real c : {nan, (real)0, (real)-1500}) {
        TestInvalid<false>("sound speed", "Sound speed = ", [&](P2 &params) {
            params.ssp->alphaR[1] = c;
            params.ssp->dirty     = true;
        });
        TestInvalid<false>("sound speed (quad)", "Sound speed = ", [&](P2 &params) {
            bhc::extsetup_ssp_quad(params, 2, 2);
            Fill(params.ssp->cMat, 4, 1500, 0);
            params.ssp->cMat[3] = c;
            Fill(params.ssp->Seg.r, 2, -20, 40);
            params.ssp->rangeInKm = true;
        });
    }
    TestInvalid<false>("density (quad)", "rho = ", [&](P2 &params) {
        bhc::extsetup_ssp_quad(params, 2, 2);
        Fill(params.ssp->cMat, 4, 1500, 0);
        params.ssp->rho[1] = nan;
        Fill(params.ssp->Seg.r, 2, -20, 40);
        params.ssp->rangeInKm = true;
    });
    TestInvalid<false>("attenuation", "alphaI = ", [&](P2 &params) {
        params.ssp->alphaI[1] = nan;
        params.ssp->dirty     = true;
    });
    TestInvalid<false>("halfspace", "alphaR = ", [&](P2 &params) {
        params.Bdry->Bot.hs.bc     = 'A';
        params.Bdry->Bot.hs.alphaR = nan;
        params.Bdry->Bot.hs.rho    = 1.5;
    });
    for(real alphaI : {(real)-0.1, inf}) {
        TestInvalid<true>("attenuation", "alphaI = ", [&](P3 &params) {
            params.ssp->alphaI[0] = alphaI;
            params.ssp->dirty     = true;
        });
    }
    TestInvalid<false>("density", "rho = ", [&](P2 &params) {
        params.ssp->rho[0] = -1;
        params.ssp->dirty  = true;
    });
    TestInvalid<false>("temperature", "Temperature = ", [&](P2 &params) {
        params.ssp->AttenUnit[1] = 'F';
        params.atten->t          = nan;
    });
    TestInvalid<false>("salinity", "Salinity = ", [&](P2 &params) {
        params.ssp->AttenUnit[1] = 'F';
        params.atten->Salinity   = -5;
    });
    // The valid ranges of the formulas are not checked, but their result is
    TestInvalid<false>("Francois-Garrison result", "Nepers/m", [&](P2 &params) {
        params.ssp->AttenUnit[1] = 'F';
        params.atten->t          = 1000;
        params.freqinfo->freq0   = 1000000;
        params.ssp->dirty        = true;
    });
    TestInvalid<false>("biological layer", "a0 = ", [&](P2 &params) {
        params.ssp->AttenUnit[1] = 'B';
        params.atten->NBioLayers = 1;
        params.atten->bio[0]     = {0, 5000, 100, 5, -1};
    });
    // {alphaR, betaR, rho, alphaI, betaI}
    const std::pair<const char *, std::array<real, 5>> halfspaces[]
        = {{"alphaR = ", {-1700, 0, 1.8, 0.5, 0}},
           {"alphaR must", {0, 0, 1.8, 0.5, 0}},
           {"betaR = ", {1700, -600, 1.8, 0.5, 0}},
           {"rho = ", {1700, 0, -1.8, 0.5, 0}},
           {"alphaI = ", {1700, 0, 1.8, -0.5, 0}},
           {"betaI = ", {1700, 600, 1.8, 0.5, -1}}};
    for(const auto &h : halfspaces) {
        const auto set = [&](bhc::HSInfo &hs) {
            hs.alphaR = h.second[0];
            hs.betaR  = h.second[1];
            hs.rho    = h.second[2];
            hs.alphaI = h.second[3];
            hs.betaI  = h.second[4];
        };
        TestInvalid<false>("halfspace", h.first, [&](P2 &params) {
            params.Bdry->Bot.hs.bc = 'A';
            set(params.Bdry->Bot.hs);
        });
        TestInvalid<false>("halfspace of a node", h.first, [&](P2 &params) {
            params.Bdry->Top.hs.bc = 'A';
            bhc::extsetup_altimetry(params, 2);
            params.bdinfo->top.type[1] = 'L';
            for(int32_t i = 0; i < 2; ++i) {
                params.bdinfo->top.bd[i].x = bhc::vec2(-200 + 400 * i, 0);
                set(params.bdinfo->top.bd[i].hs);
            }
        });
    }
    for(real Mz : {(real)-9, (real)1000}) {
        TestInvalid<false>("grain size", "Grain size = ", [&](P2 &params) {
            params.Bdry->Bot.hs.bc  = 'G';
            params.Bdry->Bot.hsx.Mz = Mz;
        });
    }
    TestInvalid<false>("reflection coefficient", "coefficient = ", [&](P2 &params) {
        bhc::extsetup_brc(params, 2);
        params.refl->bot.r[0]      = {0, -1, 0};
        params.refl->bot.r[1]      = {90, -1, 0};
        params.refl->bot.inDegrees = true;
    });
    TestInvalid<false>("bathymetry", "Bathymetry = ", [&](P2 &params) {
        bhc::extsetup_bathymetry(params, 3, 0);
        params.bdinfo->bot.bd[0].x   = bhc::vec2(-20, 5000);
        params.bdinfo->bot.bd[1].x   = bhc::vec2(5, nan);
        params.bdinfo->bot.bd[2].x   = bhc::vec2(20, 5000);
        params.bdinfo->bot.rangeInKm = true;
    });
    TestInvalid<false>("reflection coefficient", "coefficient = ", [&](P2 &params) {
        bhc::extsetup_brc(params, 2);
        params.refl->bot.r[0]      = {0, nan, 0};
        params.refl->bot.r[1]      = {90, 0.5, 0};
        params.refl->bot.inDegrees = true;
    });
    TestInvalid<false>("source beam pattern", "pattern level = ", [&](P2 &params) {
        bhc::extsetup_sbp(params, 2);
        const real pat[] = {-180, nan, 180, 1};
        std::copy(pat, pat + 4, params.sbp->SrcBmPat);
    });
    TestInvalid<false>("epsilon multiplier", "multiplier = ", [&](P2 &params) {
        params.Beam->RunType[1]    = 'C';
        params.Beam->Type[1]       = 'M';
        params.Beam->Type[2]       = 'S';
        params.Beam->epsMultiplier = nan;
    });
    TestInvalid<false>("epsilon multiplier", "must be positive", [&](P2 &params) {
        params.Beam->RunType[1]    = 'C';
        params.Beam->Type[1]       = 'F';
        params.Beam->epsMultiplier = 0;
    });
    for(char width : {'M', 'W'}) {
        TestInvalid<true>("range for beam width", "must be positive", [&](P3 &params) {
            params.Beam->RunType[1] = 'R';
            params.Beam->Type[1]    = width;
            params.Beam->rLoop      = -1;
        });
    }
    TestInvalid<false>("beam width", "Unknown beam width", [&](P2 &params) {
        params.Beam->RunType[1] = 'R'; // The default width is not set
    });
    Result res = Run<false, false>(
        nullptr,
        [](P2 &params) {
            params.Beam->RunType[0] = 'R';
            params.Beam->RunType[1] = 'R';
        },
        nullptr);
    Check(res.ok, "ray run without a beam width", "no error");
    // The properties of each node are not used, as the bottom is rigid
    res = Run<false, false>(
        nullptr,
        [](P2 &params) {
            bhc::extsetup_bathymetry(params, 2, 0);
            params.bdinfo->bot.type[1] = 'L';
            for(int32_t i = 0; i < 2; ++i) {
                params.bdinfo->bot.bd[i].x  = bhc::vec2(-200 + 400 * i, 5000);
                params.bdinfo->bot.bd[i].hs = bhc::HSInfo{};
            }
        },
        nullptr);
    Check(res.ok, "unused halfspace properties of zero", "no error");
}

/// It must be possible to call finalize() if setup() failed, however early
template<bool O3D, bool R3D> void TestSetupError()
{
    for(size_t maxMemory : {(size_t)1000, (size_t)8000001}) {
        bhc::bhcInit init;
        init.prtCallback    = [](const char *) {};
        init.outputCallback = [](const char *) {};
        init.maxMemory      = maxMemory;
        bhc::bhcParams<O3D> params;
        bhc::bhcOutputs<O3D, R3D> outputs;
        // Not initialized by the caller
        std::memset(static_cast<void *>(&params), 0xAA, sizeof(params));
        std::memset(static_cast<void *>(&outputs), 0xAA, sizeof(outputs));
        bool ok = bhc::setup(init, params, outputs);
        if(maxMemory < 8000000 && ok) {
            std::cout << "FAIL setup_error: setup succeeded\n";
            ++failed;
        }
        bhc::finalize(params, outputs);
    }
}

int main()
{
    std::cout << std::unitbuf;

    auto singleBeam = [](auto &params) { params.Angles->alpha.iSingle = 40; };
    Test<false, false>("single_beam", singleBeam);
    Test<true, true>("single_elevation_3d", singleBeam);
    Test<true, false>("single_bearing_nx2d", [](bhc::bhcParams<true> &params) {
        params.Angles->beta.iSingle = 2; // of the receiver bearings
    });
    Test<false, false>("sbp", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_sbp(params, 3);
        const real pat[] = {-180, -20, 0, 0, 180, -20};
        std::copy(pat, pat + 6, params.sbp->SrcBmPat);
        params.sbp->SBPIndB = true;
    });
    Test<false, false>("sbp_zero", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_sbp(params, 4);
        const real pat[] = {-180, 0, -10, 0, 10, 1, 180, 1};
        std::copy(pat, pat + 8, params.sbp->SrcBmPat);
        params.sbp->SBPIndB = false;
    });
    Test<false, false>("trc", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_trc(params, 2);
        params.refl->top.r[0]      = {0, 0.5, 180};
        params.refl->top.r[1]      = {90, 0.5, 180};
        params.refl->top.inDegrees = true;
    });
    Test<false, false>("brc", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_brc(params, 2);
        params.refl->bot.r[0]      = {0, 0.5, 0};
        params.refl->bot.r[1]      = {90, 0.5, 0};
        params.refl->bot.inDegrees = true;
    });
    Test<false, false>("altimetry", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_altimetry(params, 3);
        params.bdinfo->top.bd[0].x   = bhc::vec2(-20, 0);
        params.bdinfo->top.bd[1].x   = bhc::vec2(5, 80);
        params.bdinfo->top.bd[2].x   = bhc::vec2(20, 10);
        params.bdinfo->top.rangeInKm = true;
    });
    Test<false, false>("bathymetry", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_bathymetry(params, 4, 0);
        params.bdinfo->bot.bd[0].x   = bhc::vec2(-20, 5000);
        params.bdinfo->bot.bd[1].x   = bhc::vec2(3, 4000);
        params.bdinfo->bot.bd[2].x   = bhc::vec2(6, 4500);
        params.bdinfo->bot.bd[3].x   = bhc::vec2(20, 4000);
        params.bdinfo->bot.rangeInKm = true;
    });
    Test<false, false>("bottom_halfspace", [](bhc::bhcParams<false> &params) {
        params.Bdry->Bot.hs.bc     = 'A';
        params.Bdry->Bot.hs.alphaR = 1700; // The default of the other properties is 0
        params.Bdry->Bot.hs.rho    = 1.5;
    });
    // The first and last segments are flat, because the file is read as if the bottom
    // continues with the same depth
    Test<false, false>("bathymetry_curvilinear", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_bathymetry(params, 6, 0);
        const real r[] = {-12, 0, 3, 6, 8, 12},
                   z[] = {4000, 4500, 4000, 4200, 4500, 4000};
        for(int32_t i = 0; i < 6; ++i) params.bdinfo->bot.bd[i].x = bhc::vec2(r[i], z[i]);
        params.bdinfo->bot.type[0]   = 'C';
        params.bdinfo->bot.rangeInKm = true;
    });
    Test<true, true>("bathymetry_curvilinear_3d", [](bhc::bhcParams<true> &params) {
        bhc::extsetup_bathymetry(params, {5, 4}, 0);
        // No rays along the edges, where rounding would matter
        const real x[] = {-12, -7, 1, 5, 12}, y[] = {-12, -4, 4, 12};
        for(int32_t i = 0; i < 5 * 4; ++i) {
            real xi = x[i / 4], yi = y[i % 4];
            params.bdinfo->bot.bd[i].x = bhc::vec3(xi, yi, 4500 - 10 * xi + 3 * xi * yi);
        }
        params.bdinfo->bot.type[0]   = 'C';
        params.bdinfo->bot.rangeInKm = true;
    });
    auto displacement = [](auto &params) {
        params.freqinfo->freq0     = 20;
        params.Beam->RunType[6]    = 'S';
        params.Bdry->Bot.hs.bc     = 'A';
        params.Bdry->Bot.hs.alphaR = 1700;
        params.Bdry->Bot.hs.rho    = 2;
    };
    Test<false, false>("beam_displacement", displacement);
    Test<true, true>("beam_displacement_3D", displacement);
    Test<false, false>("ssp_linear", [](bhc::bhcParams<false> &params) {
        // Not an extsetup function, see the documentation of extsetup_ssp_quad
        params.ssp->Type = 'C';
        params.ssp->NPts = 3;
        for(int32_t i = 0; i < 3; ++i) {
            params.ssp->z[i]      = 2500 * i;
            params.ssp->alphaR[i] = 1500 + 20 * i;
            params.ssp->rho[i]    = 1;
            params.ssp->betaR[i] = params.ssp->alphaI[i] = params.ssp->betaI[i] = 0;
        }
        params.ssp->dirty = true;
    });
    Test<false, false>("ssp_analytic", [](bhc::bhcParams<false> &params) {
        params.ssp->Type  = 'A';
        params.ssp->dirty = true;
    });
    Test<false, false>("ssp_quad", [](bhc::bhcParams<false> &params) {
        bhc::extsetup_ssp_quad(params, 3, 2);
        for(int32_t iz = 0; iz < 3; ++iz) {
            params.ssp->z[iz]            = 2500 * iz;
            params.ssp->cMat[iz * 2 + 0] = 1500 + 10 * iz;
            params.ssp->cMat[iz * 2 + 1] = 1520 - 8 * iz;
        }
        Fill(params.ssp->Seg.r, 2, -20, 40);
        params.ssp->rangeInKm = true;
    });
    Test<true, true>("ssp_hexahedral", [](bhc::bhcParams<true> &params) {
        bhc::extsetup_ssp_hexahedral(params, 2, 3, 4);
        for(int32_t i = 0; i < 2 * 3 * 4; ++i) {
            params.ssp->cMat[i] = 1500 + 10 * (i % 4) + 2 * (i / 4);
        }
        Fill(params.ssp->Seg.x, 2, -20, 40);
        Fill(params.ssp->Seg.y, 3, -20, 20);
        Fill(params.ssp->Seg.z, 4, 0, 1250);
        params.ssp->Seg.z[3]  = 5000;
        params.ssp->rangeInKm = true;
    });

    Test<false, false>("volume_attenuation_francois_garrison", [](auto &params) {
        params.freqinfo->freq0   = 5000;
        params.ssp->AttenUnit[1] = 'F';
        params.atten->t          = 5;
        params.atten->Salinity   = 34;
        params.atten->pH         = 7.9;
        params.atten->z_bar      = 1000;
        params.ssp->dirty        = true;
    });
    Test<false, false>("volume_attenuation_biological", [](auto &params) {
        params.freqinfo->freq0   = 5000;
        params.ssp->AttenUnit[1] = 'B';
        params.atten->NBioLayers = 2;
        params.atten->bio[0]     = {0, 1000, 5000, 3, 5};
        params.atten->bio[1]     = {4000, 5000, 6000, 3, 5};
        params.ssp->dirty        = true;
    });

    TestDepth<false, false>();
    TestDepth<true, true>();
    TestDepth<true, false>();
    TestFrequency();
    TestFullCircle();
    TestInvalidValues();
    TestBoundaryExtension();
    TestIrregularGrid();
    TestHexahedralDepths();
    TestRepeatedRuns("REAC");
    TestEnlargeAfterRun();
    TestBackground();
    TestManyEigenrays('E');
    TestManyEigenrays('V');
    for(const char *t = "REAaVvC"; *t; ++t) {
        TestReadout<false, false>(*t, false);
        TestReadout<true, false>(*t, false);
        TestReadout<true, true>(*t, false);
        if(*t != 'R') TestReadout<false, false>(*t, true);
    }
    TestRepeatedRuns("EECAER");
    TestRunError(true);
    TestRunError(false);

    TestSetupError<false, false>();
    TestSetupError<true, true>();
    TestSetupError<true, false>();

    return Finish();
}
