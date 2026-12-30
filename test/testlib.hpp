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
#pragma once

// Helpers for the tests which use the library.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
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

/// Prints the summary, returns the exit code of the program
static int Finish()
{
    if(failed > 0) {
        std::cout << failed << " failed\n";
        return 1;
    }
    std::cout << "All passed\n";
    return 0;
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

struct Result {
    bool ok = false;
    std::vector<bhc::cpxf> field; // [source z][source x][source y][bearing][depth][range]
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
        size_t n                 = (size_t)Pos->NSz * Pos->NSx * Pos->NSy * Pos->Ntheta
            * Pos->NRz_per_range * Pos->NRr;
        // There is no field if this is a ray trace run
        if(outputs.uAllSources != nullptr) {
            res.field.assign(outputs.uAllSources, outputs.uAllSources + n);
        }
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
