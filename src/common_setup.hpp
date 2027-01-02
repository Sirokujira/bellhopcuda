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

#include "common.hpp"

#include <cctype>
#include <memory>
#include <vector>
#include <limits>
#include <string>
#include <locale>
#include <algorithm>
// #include <cfenv>
#include <exception>

#ifdef __NVCC__
inline __device__ int __isinf(double __a) { return __nv_isinfd(__a); }
inline __device__ int __isinff(float __a) { return __nv_isinff(__a); }
inline __device__ int __isnan(double __a) { return __nv_isnand(__a); }
inline __device__ int __isnanf(float __a) { return __nv_isnanf(__a); }
#else
#include <cmath>
inline int __isinf(double __a) { return std::isinf(__a); }
inline int __isinff(float __a) { return std::isinf(__a); }
inline int __isnan(double __a) { return std::isnan(__a); }
inline int __isnanf(float __a) { return std::isnan(__a); }
#endif

// More includes below.

namespace bhc {

////////////////////////////////////////////////////////////////////////////////
// String manipulation
////////////////////////////////////////////////////////////////////////////////

inline bool isInt(std::string str, bool allowNegative = true)
{
    if(str.empty()) return false;
    for(size_t i = 0; i < str.length(); ++i) {
        if(str[i] == '-') {
            if(i != 0 || !allowNegative || str.length() == 1) return false;
            continue;
        } else if(str[i] >= '0' && str[i] <= '9') {
            continue;
        } else {
            return false;
        }
    }
    return true;
}

inline bool isReal(std::string str)
{
    if(str.empty()) return false;
    char *ptr;
    strtod(str.c_str(), &ptr);
    return (*ptr) == '\0';
}

inline std::ostream &operator<<(std::ostream &s, const cpx &v)
{
    s << "(" << v.real() << "," << v.imag() << ")";
    return s;
}

inline std::ostream &operator<<(std::ostream &s, const vec2 &v)
{
    s << v.x << " " << v.y;
    return s;
}

HOST_DEVICE inline void PrintMatrix(const mat2x2 &m, const char *label)
{
    printf(
        "%s: /%12.7e %12.7e\\\n       \\%12.7e %12.7e/\n", label, m[0][0], m[1][0],
        m[0][1], m[1][1]);
}

// Courtesy Evan Teran, https://stackoverflow.com/a/217605
// trim from start (in place)
static inline void ltrim(std::string &s)
{
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), [](unsigned char ch) {
                return !std::isspace(ch);
            }));
}
// trim from end (in place)
static inline void rtrim(std::string &s)
{
    s.erase(
        std::find_if(
            s.rbegin(), s.rend(), [](unsigned char ch) { return !std::isspace(ch); })
            .base(),
        s.end());
}
// trim from both ends (in place)
static inline void trim(std::string &s)
{
    ltrim(s);
    rtrim(s);
}
// trim from start (copying)
static inline std::string ltrim_copy(std::string s)
{
    ltrim(s);
    return s;
}
// trim from end (copying)
static inline std::string rtrim_copy(std::string s)
{
    rtrim(s);
    return s;
}
// trim from both ends (copying)
static inline std::string trim_copy(std::string s)
{
    trim(s);
    return s;
}

inline bool startswith(const std::string &source, const std::string &target)
{
    return source.rfind(target, 0) == 0;
}

inline bool endswith(const std::string &source, const std::string &target)
{
    size_t l = source.length() - target.length();
    return source.find(target, l) == l;
}

} // namespace bhc

#define _BHC_INCLUDING_COMPONENTS_ 1
#include "util/ldio.hpp"
#include "util/directio.hpp"
#include "util/unformattedio.hpp"
#undef _BHC_INCLUDING_COMPONENTS_

namespace bhc {

////////////////////////////////////////////////////////////////////////////////
// CUDA memory
////////////////////////////////////////////////////////////////////////////////

template<bool O3D, typename T> inline void trackdeallocate(
    const bhcParams<O3D> &params, T *&ptr)
{
    if(ptr == nullptr) return;
    // Size stored two 64-bit words before returned pointer. 16 byte aligned.
    uint64_t *ptr2 = (uint64_t *)ptr;
    ptr2 -= 2;
    GetInternal(params)->usedMemory -= *ptr2;
#ifdef BHC_BUILD_CUDA
    checkCudaErrors(cudaFree(ptr2));
#else
    free(ptr2);
#endif
    ptr = nullptr;
}

/**
 * How much memory the results can use, if they use as much as is available. Some of it is
 * left for the parameters, which the user may want to enlarge for the next run before the
 * results are freed.
 */
template<bool O3D> inline size_t GetMemoryForOutputs(const bhcParams<O3D> &params)
{
    size_t maxMemory = GetInternal(params)->maxMemory;
    size_t limit     = maxMemory - maxMemory / 64;
    size_t used      = GetInternal(params)->usedMemory;
    return used < limit ? limit - used : 0;
}

template<bool O3D, typename T> inline void trackallocate(
    const bhcParams<O3D> &params, const char *description, T *&ptr, size_t n = 1)
{
    if(ptr != nullptr) trackdeallocate(params, ptr);
    if(n > GetInternal(params)->maxMemory / sizeof(T)) {
        // Avoid overflow below. n may also have been converted from a negative number.
        EXTERR("Insufficient memory to allocate %s, or invalid size", description);
    }
    uint64_t *ptr2;
    uint64_t s  = ((n * sizeof(T)) + 15ull) & ~15ull; // Round up to 16 byte aligned
    uint64_t s2 = s + 16ull; // Total size to allocate, including size info
    if(GetInternal(params)->usedMemory + s2 > GetInternal(params)->maxMemory) {
        EXTERR(
            "Insufficient memory to allocate %s, need more than %" PRIu64 " MiB",
            description, (GetInternal(params)->usedMemory + s2) / (1024ull * 1024ull));
    }
#ifdef BHC_BUILD_CUDA
    checkCudaErrors(cudaMallocManaged(&ptr2, s2));
#else
    ptr2 = (uint64_t *)malloc(s2);
    if(ptr2 == nullptr) {
        EXTERR("Could not allocate %" PRIu64 " bytes for %s", s2, description);
    }
#endif
    *ptr2 = s2;
    GetInternal(params)->usedMemory += s2;
    ptr = (T *)(ptr2 + 2);
#ifdef BHC_DEBUG
    // Debugging: Fill memory with garbage data to help detect uninitialized vars
    memset(ptr, 0xFE, s);
#endif
}

/**
 * Temporary array which is also deallocated if there is an exception.
 */
template<bool O3D, typename T> class TrackedTempArray {
public:
    TrackedTempArray(const bhcParams<O3D> &params_, const char *description, size_t n)
        : params(params_), ptr(nullptr)
    {
        trackallocate(params, description, ptr, n);
    }
    ~TrackedTempArray() { trackdeallocate(params, ptr); }
    TrackedTempArray(const TrackedTempArray &)            = delete;
    TrackedTempArray &operator=(const TrackedTempArray &) = delete;

    T *get() { return ptr; }
    T &operator[](size_t i) { return ptr[i]; }

private:
    const bhcParams<O3D> &params;
    T *ptr;
};

/**
 * Check a number of points, etc., before it is used to allocate or read an array.
 */
template<bool O3D> inline void CheckCount(
    const bhcParams<O3D> &params, const char *description, int32_t n, int32_t minimum)
{
    if(n < minimum) {
        EXTERR("Number of %s = %d, must be at least %d", description, n, minimum);
    }
}
/// For two or more dimensions, also make sure all indices fit in 32 bits.
template<bool O3D> inline void CheckTotalCount(
    const bhcParams<O3D> &params, const char *description, int64_t n1, int64_t n2,
    int64_t n3 = 1)
{
    if(n1 > INT32_MAX / n2 || n1 * n2 > INT32_MAX / n3) {
        EXTERR("Total number of %s exceeds limit", description);
    }
}

////////////////////////////////////////////////////////////////////////////////
// Vector input related
////////////////////////////////////////////////////////////////////////////////

template<typename T> inline void Sort(T *arr, size_t n)
{
    // NaN at the end. (They are not valid, but this is only checked later, and std::sort
    // may access memory outside of the array if the order is not consistent.)
    std::sort(arr, arr + n, [](const T &a, const T &b) {
        return a < b || (std::isnan(b) && !std::isnan(a));
    });
}
template<> inline void Sort(cpx *arr, size_t n)
{
    // Workaround because both libstdc++ and libcu++ provide swap
    std::complex<real> *arr2 = reinterpret_cast<std::complex<real> *>(arr);
    std::sort(
        arr2, arr2 + n, [](const std::complex<real> &a, const std::complex<real> &b) {
            return a.real() > b.real(); // Based on order of decreasing real part
        });
}

/**
 * mbp: tests whether an input vector is strictly monotonically increasing
 */
template<typename REAL> HOST_DEVICE inline bool monotonic(
    REAL *arr, size_t n, bool repeatOK = false)
{
    CHECK_REAL_T();
    if(n < 2) return true;
    for(size_t i = 0; i < n - 1; ++i) {
        REAL next = arr[i + 1];
        REAL cur  = arr[i];
        if(!(next > cur || (next == cur && repeatOK))) return false; // Also if NaN
    }
    return true;
}
template<typename VEC2> HOST_DEVICE inline bool monotonic(
    VEC2 *arr, size_t n, const int32_t dim)
{
    if(n < 2) return true;
    for(size_t i = 0; i < n - 1; ++i) {
        if(!(arr[i + 1][dim] > arr[i][dim])) return false;
    }
    return true;
}
template<typename REAL> HOST_DEVICE inline bool monotonic(
    REAL *arr, size_t n, const int32_t stridereals, const int32_t offset)
{
    CHECK_REAL_T();
    if(n < 2) return true;
    for(size_t i = 0; i < n - 1; ++i) {
        if(!(arr[(i + 1) * stridereals + offset] > arr[i * stridereals + offset]))
            return false;
    }
    return true;
}

/**
 * mbp: full 360-degree sweep? remove duplicate angle/beam
 * fullCircle: 360, or 2 pi if the angles are in radians
 */
template<typename REAL> HOST_DEVICE inline void CheckFix360Sweep(
    const REAL *angles, int32_t &n, bool &removed, REAL fullCircle = RL(360.0))
{
    CHECK_REAL_T();
    if(n <= 1) return;
    REAL rem = STD::abs(STD::fmod(angles[n - 1] - angles[0], fullCircle));
#ifndef BHC_MATCH_FORTRAN
    // Due to rounding, the difference may be slightly less than the full circle.
    rem = bhc::min(rem, fullCircle - rem);
#endif
    // LP: Changed from (the FORTRAN equivalent of) REAL_MINPOS, see Fortran
    // version readme.
    if(rem < FL(10.0) * spacing(fullCircle)) {
        --n;
        removed = true;
    }
}

/// PREC is the type used for the arithmetic.
template<typename REAL, typename PREC = REAL> inline void ToMeters(REAL *&x, int32_t &Nx)
{
    for(int32_t i = 0; i < Nx; ++i) x[i] = (PREC)x[i] * (PREC)(1000);
}

/**
 * If x[2] == -999.9 then subtabulation is performed
 * i.e., a vector is generated with Nx points in [x[0], x[1]]
 * If x[1] == -999.9 then x[0] is repeated into x[1]
 * PREC is the type used for the arithmetic.
 */
template<typename REAL, typename PREC = REAL> inline void SubTab(REAL *x, int32_t Nx)
{
    CHECK_REAL_T();
    // LP: Must be literals in the type of REAL. (double)(0.01f) != 0.01 and
    // (float)(0.01) is not guaranteed to equal 0.01f.
    // (For proof, we write the true real number as 0.01* and double as 0.01d.
    // Suppose 0.01f = 0.01* + 4.9e-9* because it is the closest floating point
    // value to 0.01*, because the next number below is 0.01* - 5.1e-9.
    // Now suppose 0.01d = 0.01* - 0.2e-9 (because the next number up is
    // 0.01* + 0.3e-9 or whatever). Now, (float)(0.01d) will evaluate to
    // 0.01* - 5.1e-9, because 0.01* - 0.2e-9 is closer to 0.01* - 5.1e-9 than
    // it is to 0.01* + 4.9e-9*.)
    REAL minus999, pointohone;
    if constexpr(sizeof(REAL) == 4) {
        minus999   = -999.9f;
        pointohone = 0.01f;
    } else {
        minus999   = -999.9;
        pointohone = 0.01;
    }
    if(Nx >= 3) {
        if(STD::abs(x[2] - minus999) < pointohone) {
            if(STD::abs(x[1] - minus999) < pointohone) x[1] = x[0];
            PREC deltax = ((PREC)x[1] - (PREC)x[0]) / (PREC)(Nx - 1);
            PREC x0     = (PREC)x[0];
            for(int32_t i = 0; i < Nx; ++i) {
                // LP: gfortran emits AVX-512 FMA instructions here. Without an
                // FMA, the resulting receiver range positions are slightly
                // different at bondaries, leading to inconsistencies later
                // x[i] = x0 + (PREC)i * deltax;
                x[i] = STD::fma((PREC)i, deltax, x0);
            }
        }
    }
}

/**
 * Reverse the operation of SubTab. Write a vector's length and contents to
 * the list-directed output file, but if the contents are uniformly spaced,
 * only write the first and last values and the slash to stop reading.
 */
template<typename REAL> inline void UnSubTab(
    LDOFile &f, REAL *x, int32_t Nx, const char *nLabel, const char *xLabel,
    REAL scale = (REAL)(1), int32_t stridereals = 1, const int32_t *afterN = nullptr)
{
    bool doSubTab = true;
    REAL firstx = (REAL)(0), lastx = (REAL)(0);
    if(Nx <= 2) {
        doSubTab = false;
    } else {
        firstx      = x[0];
        lastx       = x[stridereals * (Nx - 1)];
        REAL deltax = (lastx - firstx) / (REAL)(Nx - 1);
        REAL curx   = firstx;
        REAL thresh = (REAL)(3 * Nx)
            * spacing(std::max(std::abs(firstx), std::abs(lastx)));
        thresh = std::max(thresh, (REAL)(1e-7));
        for(int32_t i = 1; i < Nx - 1; ++i) {
            curx += deltax;
            if(abs(x[stridereals * i] - curx) > thresh) {
                doSubTab = false;
                break;
            }
            // Zeros must be reproduced exactly by SubTab. E.g. if there is a source at
            // the origin, and the origin is on a boundary between bathymetry segments,
            // even a tiny offset can put the source in a different segment.
            REAL x0  = firstx * scale;
            REAL xst = STD::fma((REAL)i, (lastx * scale - x0) / (REAL)(Nx - 1), x0);
            if(x[stridereals * i] == (REAL)(0) && xst != (REAL)(0)) {
                doSubTab = false;
                break;
            }
        }
    }
    f << Nx;
    if(afterN != nullptr) f << *afterN;
    if(nLabel != nullptr) {
        f.write("! ");
        f.write(nLabel);
    }
    f << '\n';
    if(doSubTab) {
        f << (firstx * scale) << (lastx * scale) << '/' << ' ';
    } else {
        for(int32_t i = 0; i < Nx; ++i) { f << (x[stridereals * i] * scale); }
    }
    if(xLabel != nullptr) {
        f.write("! ");
        f.write(xLabel);
    }
    f << '\n';
}

/**
 * Source x / y, receiver ranges, and receiver bearings are single precision in the
 * Fortran version.
 */
#ifdef BHC_MATCH_FORTRAN
using PosPrec = float;
#else
using PosPrec = real;
#endif

/**
 * Read a vector x
 */
template<bool O3D, typename REAL, typename PREC = REAL> inline void ReadVector(
    bhcParams<O3D> &params, REAL *&x, int32_t &Nx, LDIFile &ENVFile,
    const char *Description, [[maybe_unused]] bool sort = true)
{
    LIST(ENVFile);
    ENVFile.Read(Nx);
    CheckCount(params, Description, Nx, 1);
    trackallocate(params, Description, x, bhc::max(3, Nx));
    x[1] = FL(-999.9);
    x[2] = FL(-999.9);
    LIST(ENVFile);
    ENVFile.Read(x, Nx);
    for(int32_t i = 0; i < Nx; ++i) x[i] = (PREC)x[i];
    SubTab<REAL, PREC>(x, Nx);
#ifndef BHC_MATCH_FORTRAN
    if(!sort) return;
#endif
    Sort(x, Nx);
}

/**
 * Values which are not finite would not give an error later, but wrong results
 */
template<bool O3D> inline void CheckFinite(
    const bhcParams<O3D> &params, const char *Description, double x)
{
    if(!std::isfinite(x)) EXTERR("%s = %g is invalid", Description, x);
}

template<bool O3D> inline void CheckNotNegative(
    const bhcParams<O3D> &params, const char *Description, double x)
{
    CheckFinite(params, Description, x);
    if(x < 0) EXTERR("%s = %g must not be negative", Description, x);
}

template<bool O3D, typename REAL> inline void ValidateVector(
    bhcParams<O3D> &params, REAL *&x, int32_t &Nx, const char *Description,
    bool repeatOK = false)
{
    if(Nx <= 0) { EXTERR("ValidateVector: Number of %s must be positive", Description); }
    for(int32_t i = 0; i < Nx; ++i) CheckFinite(params, Description, x[i]);
    if(!monotonic(x, Nx, repeatOK)) {
        EXTERR("ValidateVector: %s are not monotonically increasing", Description);
    }
}

template<typename REAL> inline void EchoVector(
    REAL *v, int32_t Nv, PrintFileEmu &PRTFile, int32_t NEcho = 10,
    const char *ExtraSpaces = "", REAL multiplier = RL(1.0), int32_t stridereals = 1,
    int32_t offset = 0)
{
    CHECK_REAL_T();
    PRTFile << std::setprecision(6) << ExtraSpaces;
    for(int32_t i = 0, r = 0; i < bhc::min(Nv, NEcho); ++i) {
        PRTFile << std::setw(14) << (multiplier * v[i * stridereals + offset]) << " ";
        ++r;
        if(r == 5) {
            r = 0;
            PRTFile << "\n" << ExtraSpaces;
        }
    }
    if(Nv > NEcho)
        PRTFile << "... " << std::setw(14)
                << (multiplier * v[(Nv - 1) * stridereals + offset]);
    PRTFile << "\n";
    /*
    PRTFile << std::setprecision(12);
    for(int32_t i=0; i<Nv; ++i) PRTFile << std::setw(20) << v[i] << "\n";
    PRTFile << "\n";
    */
}

/**
 * LP: Echo vector with description
 * Description is something like 'receiver ranges'
 * Units       is something like 'km'
 */
template<bool O3D, typename REAL> inline void EchoVectorWDescr(
    bhcParams<O3D> &params, REAL *&x, int32_t &Nx, REAL multiplier,
    const char *Description, const char *Units)
{
    PrintFileEmu &PRTFile = GetInternal(params)->PRTFile;

    PRTFile << "\n_______________________________________________________________________"
               "___\n\n";
    PRTFile << "   Number of " << Description << " = " << Nx << "\n";
    PRTFile << "   " << Description << " (" << Units << ")\n";
    EchoVector(x, Nx, PRTFile, 10, "   ", multiplier);
    PRTFile << "\n";
}

} // namespace bhc
