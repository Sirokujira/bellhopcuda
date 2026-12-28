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
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <cstring>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include <bhc/bhc.hpp>

using bhc::real;
template<bool O3D> using Setup = std::function<void(bhc::bhcParams<O3D> &)>;

static std::string messages;
static std::atomic<bool> completed;
static int failed = 0;

static void OutputCallback(const char *message)
{
    messages += std::string(message) + "\n";
}
static void PrtCallback(const char *) {}
static void CompletedCallback() { completed = true; }

static void Check(bool ok, const std::string &name, const std::string &what)
{
    std::cout << (ok ? "pass " : "FAIL ") << name << ": " << what << "\n";
    if(!ok) {
        std::cout << messages;
        ++failed;
    }
    messages.clear();
}

static bhc::bhcInit GetInit(const char *FileRoot)
{
    bhc::bhcInit init;
    init.FileRoot          = FileRoot;
    init.numThreads        = 1;
    init.outputCallback    = OutputCallback;
    init.prtCallback       = PrtCallback;
    init.completedCallback = CompletedCallback;
    return init;
}

template<typename REAL> static void Fill(REAL *arr, int32_t n, real first, real step)
{
    for(int32_t i = 0; i < n; ++i) arr[i] = first + step * (real)i;
}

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

struct Result {
    bool ok = false;
    std::vector<bhc::cpxf> field;
};

template<bool O3D, bool R3D> static Result Run(
    const char *FileRoot, const Setup<O3D> &setup, const char *writeRoot)
{
    Result res;
    bhc::bhcParams<O3D> params;
    bhc::bhcOutputs<O3D, R3D> outputs;
    if(!bhc::setup(GetInit(FileRoot), params, outputs)) return res;
    if(setup) setup(params);
    res.ok = bhc::run(params, outputs);
    if(res.ok) {
        const bhc::Position *Pos = params.Pos;
        size_t n = (size_t)Pos->NSz * Pos->Ntheta * Pos->NRz_per_range * Pos->NRr;
        res.field.assign(outputs.uAllSources, outputs.uAllSources + n);
        if(writeRoot != nullptr) res.ok = bhc::writeenv(params, writeRoot);
    }
    bhc::finalize(params, outputs);
    return res;
}

/// Largest difference, relative to the largest value
static double Difference(const Result &a, const Result &b)
{
    if(!a.ok || !b.ok || a.field.size() != b.field.size()) return INFINITY;
    double largest = 0, diff = 0;
    for(size_t i = 0; i < a.field.size(); ++i) {
        double d = std::hypot(
            (double)a.field[i].real() - (double)b.field[i].real(),
            (double)a.field[i].imag() - (double)b.field[i].imag());
        if(!std::isfinite(d)) return INFINITY;
        diff    = std::max(diff, d);
        largest = std::max(
            largest, std::hypot((double)a.field[i].real(), (double)a.field[i].imag()));
    }
    return diff / largest;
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

    TestRepeatedRuns("REAC");
    TestRepeatedRuns("EECAER");
    TestRunError(true);
    TestRunError(false);

    TestSetupError<false, false>();
    TestSetupError<true, true>();
    TestSetupError<true, false>();

    if(failed > 0) {
        std::cout << failed << " failed\n";
        return 1;
    }
    std::cout << "All passed\n";
    return 0;
}
