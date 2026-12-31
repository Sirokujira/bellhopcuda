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
#include "common_run.hpp"
#include "ssp.hpp"
#include "eigenrays.hpp"
#include "arrivals.hpp"

// #define INFL_DEBUGGING_ITHETA 0
// #define INFL_DEBUGGING_IZ 52
// #define INFL_DEBUGGING_IR 230

namespace bhc {

////////////////////////////////////////////////////////////////////////////////
// General helper functions
////////////////////////////////////////////////////////////////////////////////

/**
 * detect and skip duplicate points (happens at boundary reflection)
 * LP: Despite const_thresh == true being very likely a bug, as it's only used
 * once and the non-constant threshold is commented out at that point, the
 * constant threshold is a better approach. This is always comparing positions,
 * not other kinds of data. 1000*spacing is likely to be on the order of 1.0e-10
 * or so, whereas 1.0e-4 is just one tenth of a millimeter. Duplicate steps are
 * typically closer to the latter scale, so the former won't actually skip
 * anything.
 */
template<bool R3D> HOST_DEVICE inline bool IsSmallValue(
    real delta, real ref, bool const_thresh)
{
    const real threshold = const_thresh ? FL(1.0e-4) : RL(1.0e3) * spacing(ref);
    if constexpr(R3D)
        return delta <= threshold;
    else
        return delta < threshold;
}

template<bool R3D> HOST_DEVICE inline bool IsDuplicatePoint(
    real a, real b, bool const_thresh)
{
    return IsSmallValue<R3D>(STD::abs(b - a), b, const_thresh);
}

HOST_DEVICE inline bool IsDuplicatePoint(
    const rayPt<false> &point0, const rayPt<false> &point1, bool const_thresh)
{
    return IsDuplicatePoint<false>(point0.x.x, point1.x.x, const_thresh);
}

HOST_DEVICE inline bool IsDuplicatePoint(
    const rayPt<true> &point0, const rayPt<true> &point1, bool const_thresh)
{
    return IsSmallValue<true>(glm::length(point1.x - point0.x), point1.x.x, const_thresh);
}

////////////////////////////////////////////////////////////////////////////////
// Geometrical-only helper functions
////////////////////////////////////////////////////////////////////////////////

/**
 * Whether each receiver range has its own depth, i.e. the receivers are the pairs of
 * Pos->Rr[ir] and Pos->Rz[ir] (and iz is always 0).
 */
template<bool O3D> HOST_DEVICE inline bool HasOwnDepths(
    [[maybe_unused]] const BeamStructure<O3D> *Beam)
{
#ifdef BHC_MATCH_FORTRAN
    // The Fortran version only supports this for geometric Cartesian beams in 2D / Nx2D.
    // The others use the first depth for all receivers.
    return false;
#else
    return IsIrregularGrid(Beam);
#endif
}

/**
 * index of nearest rcvr before normal
 * Compute upper index on rcvr line
 * This is the last receiver which is not beyond r, or -1 if r is before all receivers.
 */
HOST_DEVICE inline int32_t RToIR(real r, const Position *Pos)
{
#ifdef BHC_MATCH_FORTRAN
    // Assumes Pos->Rr is a vector of equally spaced points
    real temp = (r - Pos->Rr[0]) / Pos->Delta_r;
    // LP: Added snapping to deal with floating-point error at the int boundaries.
    if(STD::abs(temp - STD::round(temp)) < RL(1e-6)) { temp = STD::round(temp); }
    // mbp: should be ", -1);"? [LP: for 2D computation of ir1 / irA]
    // Because of this, the first receiver never gets any contributions.
    return bhc::max(bhc::min((int)temp, Pos->NRr - 1), 0);
#else
    // LP: Added snapping to deal with floating-point error at the receivers.
    r += RL(1e-6) * Pos->Delta_r;
    if(!(r >= Pos->Rr[0])) return -1; // also if r is NaN
    int32_t ir = 0;
    if(Pos->NRr > 1) {
        // This is the result if the receivers are equally spaced...
        ir = (int32_t)bhc::min((r - Pos->Rr[0]) / Pos->Delta_r, (real)(Pos->NRr - 1));
        // ...and if not, search from there.
        while(ir < Pos->NRr - 1 && Pos->Rr[ir + 1] <= r) ++ir;
        while(ir > 0 && Pos->Rr[ir] > r) --ir;
    }
    return ir;
#endif
}

template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline void AdjustSigma(
    real &sigma, const rayPt<R3D> &point0, const rayPt<R3D> &point1,
    const InfluenceRayInfo<R3D> &inflray, const BeamStructure<O3D> *Beam)
{
    if(!IsGaussianGeomInfl(Beam)) return;
    real lambda = point0.c / inflray.freq0; // local wavelength
    // min pi * lambda, unless near
    sigma = bhc::max(
        sigma, bhc::min(FL(0.2) * inflray.freq0 * point1.tau.real(), REAL_PI * lambda));
}

/**
 * mbp: sqrt(2*pi) represents a sum of Gaussians in free space
 * LP: Can't be constexpr as sqrt is not without GCC extensions
 */
template<bool R3D> HOST_DEVICE inline real GaussScaleFactor()
{
    if constexpr(R3D) {
        return FL(2.0) * REAL_PI;
    } else {
        return STD::sqrt(FL(2.0) * REAL_PI);
    }
}

// area of parallelogram formed by ray tube
template<typename MV> HOST_DEVICE inline real QScalar(const MV &q);
template<> HOST_DEVICE inline real QScalar(const vec2 &q) { return q.x; }
template<> HOST_DEVICE inline real QScalar(const mat2x2 &q)
{
    return glm::determinant(q);
}

template<bool R3D> HOST_DEVICE inline void ReceiverAngles(
    real &RcvrDeclAngle, real &RcvrAzimAngle, const VEC23<R3D> &rayt,
    const InfluenceRayInfo<R3D> &inflray)
{
    real angleXY = RadDeg * STD::atan2(rayt.y, rayt.x);
    if constexpr(R3D) {
        RcvrDeclAngle = RadDeg * STD::atan2(rayt.z, glm::length(XYCOMP(rayt)));
        RcvrAzimAngle = angleXY;
    } else {
        RcvrDeclAngle = angleXY;
        // LP: Needed for Nx2D; for 2D, debug value
        RcvrAzimAngle = inflray.init.SrcAzimAngle;
    }
}

////////////////////////////////////////////////////////////////////////////////
// Size of 3D geometric beams
////////////////////////////////////////////////////////////////////////////////

#ifndef BHC_MATCH_FORTRAN
/**
 * The cross section of a hat beam is the parallelogram a * v1 + b * v2 with a, b from -1
 * to 1, where v1 and v2 are the rows of q, scaled to the distances to the next beams.
 * This is half of its size along the ray normal e1 (dim = 0) or e2 (dim = 1).
 */
HOST_DEVICE inline real BeamExtent(
    const mat2x2 &q, int32_t dim, const InfluenceRayInfo<true> &inflray)
{
    return STD::abs(q[dim][0] * inflray.rcp_q0) + STD::abs(q[dim][1] * inflray.rcp_qhat0);
}

/**
 * Half of the longest diagonal of this parallelogram
 */
HOST_DEVICE inline real BeamDiagonal(
    const mat2x2 &q, const InfluenceRayInfo<true> &inflray)
{
    vec2 v1 = glm::row(q, 0) * inflray.rcp_q0;
    vec2 v2 = glm::row(q, 1) * inflray.rcp_qhat0;
    return bhc::max(glm::length(v1 + v2), glm::length(v1 - v2));
}
#endif

////////////////////////////////////////////////////////////////////////////////
// Geom ray-centered helper functions
////////////////////////////////////////////////////////////////////////////////

template<bool R3D> HOST_DEVICE inline void RayNormalRayCen(
    const rayPt<R3D> &point, VEC23<R3D> &rayn1, VEC23<R3D> &rayn2)
{
    if constexpr(R3D) {
        RayNormal(point.t, point.phi, point.c, rayn1, rayn2);
    } else {
        // ray normal based on tangent with c(s) scaling
        rayn1 = vec2(point.t.y, -point.t.x) * point.c;
        rayn2 = vec2(NAN, NAN);
    }
}

HOST_DEVICE inline void Compute_RayCenCross(
    vec3 &xt, vec3 &xtxe1, vec3 &xtxe2, const vec3 &x, const vec3 &rayn1,
    const vec3 &rayn2, real zR, const InfluenceRayInfo<true> &inflray)
{
    // mbp: vector from receiver to each step of ray
    // LP: Not sure what this vector is, but it's not that.
    xt    = x - vec3(inflray.xs.x, inflray.xs.y, zR);
    xtxe1 = glm::cross(xt, rayn1);
    xtxe2 = glm::cross(xt, rayn2);
}

HOST_DEVICE inline void Compute_N_R_IR(
    real &n, real &r, int32_t &ir, const vec2 &x, const vec2 &normal, real zR,
    const Position *Pos)
{
    n  = (zR - DEP(x)) / DEP(normal);
    r  = x.x + n * normal.x;
    ir = RToIR(r, Pos); // index of receiver
}

/**
 * *** Compute coordinates of intercept: nB, mB, rB ***
 */
HOST_DEVICE inline bool Compute_M_N_R_IR(
    real &m, real &n, real &r, int32_t &ir, const vec3 &e1xe2, const vec3 &xtxe1,
    const vec3 &xtxe2, const vec3 &xt, const vec2 &t_rcvr, const Position *Pos)
{
    real delta = -glm::dot(t_rcvr, XYCOMP(e1xe2));
    if(STD::abs(delta) < FL(1e-3)) return true; // ray normal || radial of rcvr line
    m  = glm::dot(t_rcvr, XYCOMP(xtxe1)) / delta;
    n  = -glm::dot(t_rcvr, XYCOMP(xtxe2)) / delta;
    r  = -glm::dot(xt, e1xe2) / delta;
    ir = RToIR(r, Pos); // index of nearest rcvr before normal
    return false;
}

////////////////////////////////////////////////////////////////////////////////
// Cerveny-only helper functions
////////////////////////////////////////////////////////////////////////////////

/**
 * Picks the optimum value for epsilon (LP: "beam constant" / "beam initial conditions")
 *
 * omega: angular frequency
 * c: sound speed
 * gradc: gradient
 * Dangle: angular spacing for ray fan (LP: either Dalpha or Dbeta)
 * rLoop: loop range (LP: in Beam struct)
 * EpsMultiplier: multiplier to manually adjust result (LP: in Beam struct)
 *
 * LP: For 3D, called twice, once for alpha and once for beta.
 * LP: Claims to support non-Cerveny cases, but never called or results never
 * used in non-Cerveny cases.
 */
template<bool O3D, bool R3D> HOST_DEVICE inline cpx PickEpsilon(
    real omega, real c, const VEC23<O3D> &gradc, real angle, real Dangle,
    const BeamStructure<O3D> *Beam, ErrState *errState)
{
    // LP: BUG: Multiple codepaths do not set epsilonOpt, would lead to UB if
    // set up that way in env file. Instead, here they are set to NaN.
    real halfwidth        = R3D ? RL(0.0) : NAN;
    cpx epsilonOpt        = cpx(NAN, NAN);
    bool defaultHalfwidth = true, defaultEps = true, zeroEps = false;
    if(IsCervenyInfl(Beam)) {
        defaultHalfwidth = defaultEps = false;
        if(IsBeamWidthSpaceFilling(Beam)) {
            defaultHalfwidth = defaultEps = true;
        } else if(IsBeamWidthMinimum(Beam)) {
            halfwidth  = STD::sqrt(FL(2.0) * c * FL(1000.0) * Beam->rLoop / omega);
            defaultEps = true;
        } else if(IsBeamWidthWKB(Beam)) {
#ifndef BHC_MATCH_FORTRAN
            // The real part (initial curvature) matches the wave fronts of the WKB
            // solution. The imaginary part gives the beams a finite width, the same as
            // for minimum width beams. Without it, they are singular at caustics. The
            // real part is infinite if there is no gradient, so limit it.
            halfwidth          = RL(0.0);
            const real epsImag = c * RL(1000.0) * Beam->rLoop;
            const real num     = -STD::sin(angle) * SQ(c);
            const real den     = SQ(STD::cos(angle)) * DEP(gradc);
            real epsReal       = epsImag;
            if(STD::abs(num) < epsImag * STD::abs(den)) {
                epsReal = num / den;
            } else if(
                (num < RL(0.0) && den > RL(0.0)) || (num > RL(0.0) && den < RL(0.0))) {
                epsReal = -epsImag;
            }
            epsilonOpt = cpx(epsReal, epsImag);
#else
            if(O3D) {
                RunWarning(errState, BHC_WARN_WKB_UNIMPLEMENTED_3D);
            } else {
                halfwidth  = REAL_MAX;
                real cz    = DEP(gradc);
                epsilonOpt = NearlyZero(cz)
                    ? RL(1e10)
                    : ((-STD::sin(angle) / STD::cos(SQ(angle))) * c * c / cz);
            }
#endif
        } else if(IsBeamWidthCerveny(Beam)) {
#ifdef BHC_MATCH_FORTRAN
            RunWarning(errState, BHC_WARN_CERVENY_WIDTH_BUGGY);
#endif
            // Not used, see Compute_eps_pB_qB
        } else {
            RunWarning(errState, BHC_WARN_INVALID_WIDTH_BUGGY);
        }
    } else if(IsGeometricInfl(Beam)) {
        if constexpr(R3D) {
            zeroEps = true;
        } else {
            if(Beam->Type[0] == '^' || Beam->Type[0] == ' ') {
                RunWarning(errState, BHC_WARN_BEAMTYPE_CARETSPACE);
                defaultHalfwidth = defaultEps = false;
            }
        }
    } else if(IsSGBInfl(Beam)) {
        // LP: Supported here in 3D even though not supported in Influence 3D.
        NULLSTATEMENT;
    } else {
        RunWarning(errState, BHC_WARN_INVALID_TYPE_BUGGY);
        defaultHalfwidth = defaultEps = false;
    }

    if(zeroEps) {
        epsilonOpt = FL(0.0);
    } else if(defaultEps) {
        if(defaultHalfwidth) {
            halfwidth = (NearlyZero(Dangle)) ? FL(0.0)
                                             : (FL(2.0) / ((omega / c) * Dangle));
        }
        epsilonOpt = J * FL(0.5) * omega * SQ(halfwidth);
    }

    return Beam->epsMultiplier * epsilonOpt;
}

/**
 * Form gamma
 *
 * LP: This is for Cerveny, so R3D == false
 */
template<typename CFG, bool O3D> HOST_DEVICE inline cpx Compute_gamma(
    const rayPt<false> &point, const cpx &pB, const cpx &qB,
    const Origin<O3D, false> &org, const SSPStructure *ssp, SSPSegState &iSeg,
    ErrState *errState)
{
    vec2 rayt = point.c * point.t;     // unit tangent
    vec2 rayn = vec2(rayt.y, -rayt.x); // unit normal

    SSPOutputs<false> o;
    EvaluateSSP<CFG, O3D, false>(point.x, point.t, o, org, ssp, iSeg, errState);

    real csq = SQ(o.ccpx.real());
    real cS  = glm::dot(o.gradc, rayt);
    real cN  = glm::dot(o.gradc, rayn);

    real Tr = rayt.x;
    real Tz = rayt.y;

    if(NotNearlyZero(qB)) {
        return FL(0.5)
            * (pB / qB * SQ(Tr) + FL(2.0) * cN / csq * Tz * Tr - cS / csq * SQ(Tz));
    } else {
        return FL(0.0);
    }
}

/**
 * p, q: of the ray, at its point or interpolated between two points
 */
template<bool O3D> HOST_DEVICE inline void Compute_eps_pB_qB(
    cpx &eps, cpx &pB, cpx &qB, const vec2 &p, const vec2 &q,
    const InfluenceRayInfo<false> &inflray, const BeamStructure<O3D> *Beam)
{
    if(IsBeamWidthCerveny(Beam)) {
#ifdef BHC_MATCH_FORTRAN
        eps = J * STD::abs(q.x / q.y);
#else
        // q.x is zero at a point source
        const real tiny = RL(1e-10);
        eps = J * (bhc::max(STD::abs(q.x), tiny) / bhc::max(STD::abs(q.y), tiny));
#endif
    } else {
        eps = inflray.epsilon1;
    }
    pB = p.x + eps * p.y;
    qB = q.x + eps * q.y;
}

/**
 * Whether epsilon changes along the ray, so it is different within a step
 */
template<bool O3D> HOST_DEVICE inline bool IsEpsilonVariable(
    [[maybe_unused]] const BeamStructure<O3D> *Beam)
{
#ifdef BHC_MATCH_FORTRAN
    // The Fortran version mixes up the values at the start and end of the step.
    return false;
#else
    return IsBeamWidthCerveny(Beam);
#endif
}

/**
 * Factor of the pressure of a beam, with the principal branch of the root of q
 */
HOST_DEVICE inline cpx CervenyFactor(real c, const cpx &eps, const cpx &q)
{
#ifdef BHC_MATCH_FORTRAN
    // The Fortran version ignores the phase of eps, which matters for WKB beams.
    return STD::sqrt(c * STD::abs(eps) / q);
#else
    // eps is purely imaginary for all other beam widths
    if(eps.real() == RL(0.0)) return STD::sqrt(c * STD::abs(eps) / q);
    return STD::sqrt(-J * c * eps) * STD::sqrt(RL(1.0) / q);
#endif
}

/**
 * Intensity of a beam, for incoherent and semi-coherent runs
 */
HOST_DEVICE inline cpx CervenyIntensity(
    const cpx &contri, [[maybe_unused]] const cpx &eps,
    [[maybe_unused]] const InfluenceRayInfo<false> &inflray)
{
    cpx intensity = contri * STD::conj(contri);
#ifndef BHC_MATCH_FORTRAN
    // The beams are normalized so that the sum of their pressures is right. The sum of
    // the squares depends on how much the beams overlap. Correct this, based on the
    // integral of a Gaussian. The result is the same everywhere along the ray.
    // Not if there is only one ray.
    if(eps.imag() > RL(0.0) && inflray.Dalpha > RL(0.0)) {
        intensity *= inflray.c0 * STD::sqrt(eps.imag())
            / (inflray.Dalpha * STD::abs(eps) * STD::sqrt(FL(0.5) * inflray.freq0));
    }
#endif
    return intensity;
}

/**
 * Calculates a smoothing function based on the h0 hermite cubic
 * x is the point where the function is to be evaluated
 * returns:
 * [ 0, x1 ] = 1
 * [x1, x2 ] = cubic taper from 1 to 0
 * [x2, inf] = 0
 */
HOST_DEVICE inline real Hermite(real x, real x1, real x2)
{
    real Ax = STD::abs(x);
    if(Ax <= x1) {
        return RL(1.0);
    } else if(Ax >= x2) {
        return RL(0.0);
    } else {
        real u = (Ax - x1) / (x2 - x1);
        return (RL(1.0) + RL(2.0) * u) * SQ(RL(1.0) - u);
    }
    // ret /= (FL(0.5) * (x1 + x2));
}

/**
 * Checks for a branch cut crossing and updates kmah accordingly
 */
template<bool O3D> HOST_DEVICE inline void BranchCut(
    const cpx &q1C, const cpx &q2C, int32_t &kmah,
    [[maybe_unused]] const BeamStructure<O3D> *Beam)
{
    real q1, q2;
#ifdef BHC_MATCH_FORTRAN
    // In the Fortran version, eps is real for WKB beams, so q is also real.
    const bool realq = IsBeamWidthWKB(Beam);
#else
    const bool realq = false;
#endif
    if(realq) {
        q1 = q1C.real();
        q2 = q2C.real();
    } else {
        if(q2C.real() >= FL(0.0)) return;
        q1 = q1C.imag();
        q2 = q2C.imag();
    }
    if((q1 < FL(0.0) && q2 >= FL(0.0)) || (q1 > FL(0.0) && q2 <= FL(0.0))) kmah = -kmah;
}

HOST_DEVICE inline vec2 FlipBeamForImage(
    const vec2 &x, int32_t image, const BdryType *Bdry, ErrState *errState)
{
    if(image == 1) { // True beam
        return x;
    } else if(image == 2) { // Surface-reflected beam
        return vec2(x.x, FL(2.0) * Bdry->Top.hs.Depth - x.y);
    } else if(image == 3) { // Bottom-reflected beam
        return vec2(x.x, FL(2.0) * Bdry->Bot.hs.Depth - x.y);
    } else {
        RunError(errState, BHC_ERR_INVALID_IMAGE_INDEX);
        return vec2(NAN, NAN);
    }
}

HOST_DEVICE inline vec2 FlipNormalForImage(const vec2 &rayn, int32_t image)
{
#ifdef BHC_MATCH_FORTRAN
    // The Fortran version flips it twice for the bottom-reflected beam.
    const bool flip = image == 2;
#else
    const bool flip = image != 1;
#endif
    return vec2(rayn.x, flip ? -rayn.y : rayn.y);
}

////////////////////////////////////////////////////////////////////////////////
// Caustics tracking system
////////////////////////////////////////////////////////////////////////////////

/**
 * LP: There are two versions of the phase shift condition used in the BELLHOP
 * code, with the equalities in opposite positions. qleq0 false is only used in
 * SGB.
 */
template<bool R3D> HOST_DEVICE inline bool IsAtCaustic(
    const InfluenceRayInfo<R3D> &inflray, real q, bool qleq0)
{
    if(qleq0) {
        return (q <= RL(0.0) && inflray.qOld > RL(0.0))
            || (q >= RL(0.0) && inflray.qOld < RL(0.0));
    } else {
        return (q < RL(0.0) && inflray.qOld >= RL(0.0))
            || (q > RL(0.0) && inflray.qOld <= RL(0.0));
    }
}

/**
 * phase shifts at caustics
 */
template<bool R3D> HOST_DEVICE inline void IncPhaseIfCaustic(
    InfluenceRayInfo<R3D> &inflray, real q, bool qleq0)
{
    if(IsAtCaustic<R3D>(inflray, q, qleq0)) inflray.phase += REAL_PI / FL(2.0);
}

/**
 * phase shifts at caustics
 */
template<bool R3D> HOST_DEVICE inline real FinalPhase(
    const rayPt<R3D> &point, const InfluenceRayInfo<R3D> &inflray, real q)
{
    real phaseInt = point.Phase + inflray.phase;
    if(IsAtCaustic<R3D>(inflray, q, true)) {
#ifdef BHC_MATCH_FORTRAN
        // LP: All 2D influence functions discard point.Phase when this
        // condition is met. Probably a BUG as none of the 3D functions do this.
        if constexpr(!R3D) phaseInt = inflray.phase;
#endif
        phaseInt += REAL_PI / FL(2.0);
    }
    return phaseInt;
}

////////////////////////////////////////////////////////////////////////////////
// Storing results
////////////////////////////////////////////////////////////////////////////////

template<bool R3D> HOST_DEVICE inline void AddToField(
    cpxf *uAllSources, const cpxf &dfield, int32_t itheta, int32_t ir, int32_t iz,
    const InfluenceRayInfo<R3D> &inflray, const Position *Pos)
{
    size_t base = GetFieldAddr(
        inflray.init.isx, inflray.init.isy, inflray.init.isz, itheta, iz, ir, Pos);
    AtomicAddCpx(&uAllSources[base], dfield);
}

template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline void ApplyContribution(
    cpxf *uAllSources, real cnst, real w, real omega, cpx delay, real phaseInt,
    real RcvrDeclAngle, real RcvrAzimAngle, int32_t itheta, int32_t ir, int32_t iz,
    int32_t is, const InfluenceRayInfo<R3D> &inflray, const rayPt<R3D> &point1,
    const Position *Pos, const BeamStructure<O3D> *Beam, EigenInfo *eigen,
    const ArrInfo *arrinfo)
{
    if constexpr(O3D && !R3D) { itheta = inflray.init.ibeta; }
    if constexpr(CFG::run::IsEigenrays()) {
        // eigenrays
        RecordEigenHit(itheta, ir, iz, is, inflray.init, eigen);
    } else if constexpr(CFG::run::IsArrivals()) {
        // arrivals
        AddArr<R3D>(
            itheta, iz, ir, cnst * w, omega, phaseInt, delay, inflray.init, RcvrDeclAngle,
            RcvrAzimAngle, point1.NumTopBnc, point1.NumBotBnc, arrinfo, Pos);
        if(IsAlsoEigenraysRun(Beam)) {
            // TODO: check how much this if statement costs
            RecordEigenHit(itheta, ir, iz, is, inflray.init, eigen);
        }
    } else {
        cpxf dfield;
        if(IsCoherentRun(Beam)) {
            // coherent TL
            dfield = Cpx2Cpxf(cnst * w * STD::exp(-J * (omega * delay - phaseInt)));
            // printf("%20.17f %20.17f\n", dfield.real(), dfield.imag());
            // omega * SQ(n) / (FL(2.0) * SQ(point1.c) * delay)))) // curvature correction
            // [LP: 2D only]
        } else {
            // incoherent/semicoherent TL
            real v = cnst * STD::exp((omega * delay).imag());
            v      = SQ(v) * w;
            if(IsGaussianGeomInfl(Beam)) {
                // Gaussian beam
                v *= GaussScaleFactor<R3D>();
            }
            dfield = cpxf((float)v, 0.0f);
        }
        // printf("ApplyContribution dfield (%g,%g)\n", dfield.real(), dfield.imag());
        AddToField<R3D>(uAllSources, dfield, itheta, ir, iz, inflray, Pos);
    }
}

////////////////////////////////////////////////////////////////////////////////
// Init_Influence
////////////////////////////////////////////////////////////////////////////////

template<bool O3D, bool R3D> inline void PreRun_Influence(bhcParams<O3D> &params)
{
    if(IsCervenyInfl(params.Beam)) {
        if constexpr(R3D) {
            // LP: The Influence3D (Cerveny) function is commented out; was
            // obviously implemented at some point.
            EXTERR(
                IsCartesianInfl(params.Beam) ? "Run Type 'C' not supported at this time"
                                             : "Invalid Run Type");
        } else {
            if constexpr(O3D) {
                if(IsCartesianInfl(params.Beam)) {
#ifdef BHC_LIMIT_FEATURES
                    EXTERR("Nx2D Cerveny Cartesian is not supported by BELLHOP3D "
                           "but can be supported by " BHC_PROGRAMNAME " if you turn off "
                           "BHC_LIMIT_FEATURES");
#else
                    EXTWARN("Warning: Nx2D Cerveny Cartesian is not supported by "
                            "BELLHOP3D, but is supported by " BHC_PROGRAMNAME);
#endif
                }
#ifndef BHC_MATCH_FORTRAN
                if(IsBeamWidthWKB(params.Beam)) {
#ifdef BHC_LIMIT_FEATURES
                    EXTERR("Nx2D WKB beams are not supported by BELLHOP3D "
                           "but can be supported by " BHC_PROGRAMNAME " if you turn off "
                           "BHC_LIMIT_FEATURES");
#else
                    EXTWARN("Warning: Nx2D WKB beams are not supported by "
                            "BELLHOP3D, but are supported by " BHC_PROGRAMNAME);
#endif
                }
#endif
            }
            if(!IsTLRun(params.Beam)) {
                EXTERR("Cerveny influence does not support eigenrays or arrivals");
            }
        }
    } else if(IsSGBInfl(params.Beam)) {
        if constexpr(R3D) { EXTERR("Invalid Run Type"); }
    } else if(IsGeometricInfl(params.Beam)) {
        if constexpr(!R3D) {
            if(IsRayCenInfl(params.Beam) && IsGaussianGeomInfl(params.Beam)) {
#ifdef BHC_LIMIT_FEATURES
                EXTERR("2D/Nx2D Gaussian RayCen is not supported by BELLHOP "
                       "but can be supported by " BHC_PROGRAMNAME " if you turn off "
                       "BHC_LIMIT_FEATURES");
#else
                EXTWARN("Warning: 2D/Nx2D Gaussian RayCen is not supported by "
                        "BELLHOP, but is supported by " BHC_PROGRAMNAME);
#endif
            }
        }
    } else {
        EXTERR("Invalid Run Type");
    }
}

template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline void Init_Influence(
    InfluenceRayInfo<R3D> &inflray, const rayPt<R3D> &point0, RayInitInfo &rinit,
    const VEC23<O3D> &gradc, const Position *Pos, const Origin<O3D, R3D> &org,
    [[maybe_unused]] const SSPStructure *ssp, SSPSegState &iSeg,
    const AnglesStructure *Angles, const FreqInfo *freqinfo,
    const BeamStructure<O3D> *Beam, ErrState *errState)
{
    bool isGaussian = IsGaussianGeomInfl(Beam);

    inflray.init  = rinit;
    inflray.freq0 = freqinfo->freq0;
    inflray.omega = FL(2.0) * REAL_PI * inflray.freq0;
    inflray.c0    = point0.c;
    inflray.xs    = point0.x;
    // LP: The 5x version is changed to 50x on both codepaths before it is used.
    // inflray.RadMax = FL(5.0) * ccpx.real() / freqinfo->freq0; // 5 wavelength max
    // radius
    inflray.RadMax = FL(50.0) * point0.c / freqinfo->freq0; // 50 wavelength max radius
    inflray.Dalpha = Angles->alpha.d;
    inflray.Dbeta  = Angles->beta.d;

    const real BeamWindow = RL(4.0); // LP: Integer (!) in 2D
    inflray.BeamWindow    = isGaussian ? BeamWindow : RL(1.0);
    inflray.iBeamWindow2  = SQ(Beam->iBeamWindow);

    // LP: Did not have the abs for SGB, but it has been added.
    inflray.Ratio1 = STD::sqrt(STD::abs(STD::cos(rinit.alpha))); // point source
    if constexpr(R3D) {
        inflray.Ratio1 *= STD::sqrt(inflray.Dalpha * inflray.Dbeta) / point0.c;
    } else {
        bool line = IsLineSource(Beam);
#ifdef BHC_MATCH_FORTRAN
        // The Fortran version always assumes a point source for this type.
        if constexpr(CFG::infl::IsSGB()) line = false;
#endif
        if(line) inflray.Ratio1 = RL(1.0);
    }
    if(isGaussian) { inflray.Ratio1 /= GaussScaleFactor<R3D>(); }

    if constexpr(CFG::infl::IsCerveny()) {
        inflray.epsilon1 = PickEpsilon<O3D, R3D>(
            inflray.omega, point0.c, gradc, rinit.alpha, Angles->alpha.d, Beam, errState);
        if constexpr(R3D) {
            inflray.epsilon2 = PickEpsilon<O3D, R3D>(
                inflray.omega, point0.c, gradc, rinit.beta, Angles->beta.d, Beam,
                errState);
        }
    }

    // LP: For all geometric types
    inflray.rcp_q0 = inflray.Dalpha / point0.c; // Reference for J = q0 / q = q * rcp_q0
    if constexpr(R3D) {
        inflray.rcp_qhat0 = STD::abs(STD::cos(inflray.init.alpha)) * inflray.Dbeta
            / point0.c;
    }

    // LP: For all geometric types
    inflray.phase = FL(0.0);

    // LP: For Cartesian types
    inflray.qOld = QScalar(point0.q); // used to track KMAH index

    // LP: For RayCen types
    if constexpr(CFG::infl::IsRayCen()) {
#ifdef BHC_MATCH_FORTRAN
        if constexpr(CFG::infl::IsCerveny()) {
            // mbp: This logic means that the first step along the ray is skipped
            // which is a problem if deltas is very large, e.g. isospeed problems
            // I [mbp] fixed this in InfluenceGeoHatRayCen
            inflray.rayn1      = VEC23<R3D>(RL(0.0));
            DEP(inflray.rayn1) = RL(1.0);
            inflray.rayn2      = VEC23<R3D>(NAN);
            inflray.x          = VEC23<R3D>(RL(0.0));
            inflray.lastValid  = false;
        } else
#endif
        {
            RayNormalRayCen<R3D>(point0, inflray.rayn1, inflray.rayn2);
            inflray.x = point0.x;
            // LP: Ignored in 3D
            inflray.lastValid = STD::abs(DEP(inflray.rayn1)) >= RL(1e-6);
        }
    } else {
        // LP: For Cartesian types
        inflray.x = point0.x;
    }

    // LP: For Cerveny
    inflray.kmah = 1;

    // For SGB
    inflray.length = RL(0.0);

    if constexpr(
        CFG::infl::IsSGB() || (CFG::infl::IsGeometric() && CFG::infl::IsCartesian())) {
        // what if never satisfied?
        // what if there is a single receiver (ir = -1 possible)
        // LP: ir is always valid, even if it means not meeting the condition.
        real r;
        if constexpr(R3D) {
            // LP: Originally glm::distance(XYCOMP(point0.x), XYCOMP(inflray.xs))
            // but the ray always starts at the source
            r = RL(0.0);
        } else {
            r = point0.x.x;
        }
        // find index of first receiver to the right of rA
        inflray.ir = BinarySearchGT(Pos->Rr, Pos->NRr, 1, 0, r);
        if constexpr(!R3D) {
            if(point0.t.x < RL(0.0) && inflray.ir > 0)
                --inflray.ir; // if ray is left-traveling, get the first receiver to the
                              // left of rA
        }
    }

#ifdef BHC_MATCH_FORTRAN
    if constexpr(CFG::infl::IsSGB()) {
        inflray.qOld = FL(1.0);
        inflray.ir   = 0;
    }
#else
    // For geometric Cartesian in 3D: normal of the plane at the start of the next step
    if constexpr(R3D && CFG::infl::IsCartesian()) inflray.rayn1 = point0.t;
#endif

    if constexpr(CFG::infl::IsCerveny() && CFG::infl::IsCartesian() && !R3D) {
        // LP: Partially supported in Nx2D (O3D but not R3D)
        cpx eps0, pB0, qB0;
        Compute_eps_pB_qB<O3D>(eps0, pB0, qB0, point0.p, point0.q, inflray, Beam);
        if(IsEpsilonVariable(Beam)) { // See Step_InfluenceCervenyCart
            pB0 = RL(0.0);
            qB0 = RL(1.0);
        }
        inflray.gamma
            = Compute_gamma<CFG, O3D>(point0, pB0, qB0, org, ssp, iSeg, errState);
    } else {
        // LP: not used
        inflray.gamma = RL(0.0);
    }
}

////////////////////////////////////////////////////////////////////////////////
// Cerveny step functions
////////////////////////////////////////////////////////////////////////////////

/**
 * Paraxial (Cerveny-style) beams in ray-centered coordinates
 */
template<typename CFG, bool O3D> HOST_DEVICE inline bool Step_InfluenceCervenyRayCen(
    const rayPt<false> &point0, const rayPt<false> &point1,
    InfluenceRayInfo<false> &inflray, [[maybe_unused]] int32_t is, cpxf *uAllSources,
    const BdryType *Bdry, const Position *Pos, const BeamStructure<O3D> *Beam,
    ErrState *errState)
{
    cpx eps0, eps1, pB0, pB1, qB0, qB1, gamma0, gamma1;

    // During reflection imag(q) is constant and adjacent normals cannot bracket
    // a segment of the TL line, so no special treatment is necessary

    Compute_eps_pB_qB<O3D>(eps0, pB0, qB0, point0.p, point0.q, inflray, Beam);
    Compute_eps_pB_qB<O3D>(eps1, pB1, qB1, point1.p, point1.q, inflray, Beam);
    gamma0 = pB0 / qB0;
    gamma1 = pB1 / qB1;

    vec2 rayn1, dummy;
    RayNormalRayCen<false>(point1, rayn1, dummy);
    // If normal parallel to TL-line, skip to next step on ray
    // LP: Changed from (the FORTRAN equivalent of) REAL_MINPOS, see Fortran
    // version readme.
    if(STD::abs(DEP(rayn1)) < REAL_EPSILON) return true;

    // detect and skip duplicate points (happens at boundary reflection)
    if(IsDuplicatePoint(point0, point1, false)) {
        inflray.lastValid = true;
        inflray.x         = point1.x;
        inflray.rayn1     = rayn1;
        return true;
    }

    // compute KMAH index
    // Following is incorrect for 'Cerveny'-style beamwidth (narrow as possible)
    int32_t old_kmah = inflray.kmah;
    BranchCut<O3D>(qB0, qB1, inflray.kmah, Beam);

    const bool ownDepths = HasOwnDepths(Beam);
    const int32_t Ndepth = ownDepths ? Pos->NRr : Pos->NRz_per_range;
    for(int32_t idepth = 0; idepth < Ndepth; ++idepth) {
        real zR          = Pos->Rz[idepth];
        const int32_t iz = ownDepths ? 0 : idepth;

        for(int32_t image = 1; image <= Beam->Nimage; ++image) {
            real nA, rA, nB, rB;
            int32_t ir1, ir2; // LP: mbp switches from A/B naming to 1/2 here.
            Compute_N_R_IR(
                nB, rB, ir2, FlipBeamForImage(point1.x, image, Bdry, errState),
                FlipNormalForImage(rayn1, image), zR, Pos);
            Compute_N_R_IR(
                nA, rA, ir1, FlipBeamForImage(inflray.x, image, Bdry, errState),
                FlipNormalForImage(inflray.rayn1, image), zR, Pos);

            if(inflray.lastValid && ir1 < ir2) {
                for(int32_t ir = ir1 + 1; ir <= ir2; ++ir) {
                    // receiver has another depth
                    if(ownDepths && ir != idepth) continue;
                    real w, n, nSq, c;
                    cpx q, gamma, tau, contri, eps;
                    w     = (Pos->Rr[ir] - rA) / (rB - rA);
                    q     = qB0 + w * (qB1 - qB0);
                    gamma = gamma0 + w * (gamma1 - gamma0);
                    eps   = eps1;
                    if(IsEpsilonVariable(Beam)) {
                        cpx pB;
                        Compute_eps_pB_qB<O3D>(
                            eps, pB, q, point0.p + w * (point1.p - point0.p),
                            point0.q + w * (point1.q - point0.q), inflray, Beam);
                        gamma = pB / q;
                    }
                    n   = nA + w * (nB - nA);
                    nSq = SQ(n);
                    if(gamma.imag() > 0) {
#ifndef BHC_USE_FLOATS
                        RunWarning(errState, BHC_WARN_UNBOUNDED_BEAM);
#endif
                        continue;
                    }

                    if(FL(-0.5) * inflray.omega * gamma.imag() * nSq
                       < inflray.iBeamWindow2) { // Within beam window?
                        c      = point0.c;
                        tau    = point0.tau + w * (point1.tau - point0.tau);
                        contri = inflray.Ratio1 * point1.Amp * CervenyFactor(c, eps, q)
                            * STD::exp(
                                     -J
                                     * (inflray.omega * (tau + FL(0.5) * gamma * nSq)
                                        - point1.Phase));

                        // Derivatives of the pressure along the normal and the tangent
                        cpx P_n = -J * inflray.omega * gamma * n * contri;
                        cpx P_s = -J * inflray.omega / c * contri;
#ifdef BHC_MATCH_FORTRAN
                        // The Fortran version uses the opposite normal and the direction
                        // of the true beam for its images, and DOT_PRODUCT conjugates
                        // its first argument.
                        switch(Beam->Component) {
                        case 'P': // pressure
                            break;
                        case 'V': // vertical component
                            contri = c
                                * (STD::conj(P_n) * point1.t.x
                                   + STD::conj(P_s) * point1.t.y);
                            break;
                        case 'H': // horizontal component
                            contri = c * (-P_n * point1.t.y + P_s * point1.t.x);
                            break;
                        }
#else
                        vec2 rayn = FlipNormalForImage(rayn1, image);
                        vec2 rayt = FlipNormalForImage(point1.c * point1.t, image);
                        switch(Beam->Component) {
                        case 'P': // pressure
                            break;
                        case 'V': // vertical component
                            contri = P_n * rayn.y + P_s * rayt.y;
                            break;
                        case 'H': // horizontal component
                            contri = P_n * rayn.x + P_s * rayt.x;
                            break;
                        }
#endif

                        int32_t kmah = old_kmah;
                        BranchCut<O3D>(qB0, q, kmah, Beam); // Get correct branch of
                                                            // STD::sqrt

                        if(kmah < 0) contri = -contri;
                        if(image == 2) contri = -contri;

                        // LP: Non-TL runs not handled correctly.
                        if constexpr(CFG::run::IsTL()) {
                            if(!IsCoherentRun(Beam)) {
                                contri = CervenyIntensity(contri, eps, inflray);
                            }
                        }
                        contri *= Hermite(n, inflray.RadMax, FL(2.0) * inflray.RadMax);

                        AddToField<false>(
                            uAllSources, Cpx2Cpxf(contri), O3D ? inflray.init.ibeta : 0,
                            ir, iz, inflray, Pos);
                    }
                }
            }
        }
    }

    inflray.lastValid = true;
    inflray.x         = point1.x;
    inflray.rayn1     = rayn1;
    return true;
}

/**
 * Paraxial (Cerveny-style) beams in Cartesian coordinates
 */
template<typename CFG, bool O3D> HOST_DEVICE inline bool Step_InfluenceCervenyCart(
    const rayPt<false> &point0, const rayPt<false> &point1,
    InfluenceRayInfo<false> &inflray, [[maybe_unused]] int32_t is, cpxf *uAllSources,
    const BdryType *Bdry, const Origin<O3D, false> &org, const SSPStructure *ssp,
    SSPSegState &iSeg, const Position *Pos, const BeamStructure<O3D> *Beam,
    ErrState *errState)
{
    cpx eps0, eps1, pB0, pB1, qB0, qB1, gamma0, gamma1;
    real zR;

    // During reflection imag(q) is constant and adjacent normals cannot bracket
    // a segment of the TL line, so no special treatment is necessary

    Compute_eps_pB_qB<O3D>(eps0, pB0, qB0, point0.p, point0.q, inflray, Beam);
    Compute_eps_pB_qB<O3D>(eps1, pB1, qB1, point1.p, point1.q, inflray, Beam);

    // Form gamma and KMAH index
    // Treatment of KMAH index is incorrect for 'Cerveny' style beam width BeamType
    int32_t old_kmah = inflray.kmah;
    BranchCut<O3D>(qB0, qB1, inflray.kmah, Beam);

    gamma0 = inflray.gamma;
    if(IsEpsilonVariable(Beam)) {
        // Only the part due to the gradient, the rest is added at the receiver
        pB1 = RL(0.0);
        qB1 = RL(1.0);
    }
    gamma1        = Compute_gamma<CFG, O3D>(point1, pB1, qB1, org, ssp, iSeg, errState);
    inflray.gamma = gamma1;

#ifdef BHC_MATCH_FORTRAN
    if(is == 0) return true; // LP: Skips the first valid pair.
#endif
    real rA = point0.x.x;
    real rB = point1.x.x;
    // LP: Assumes rays may never travel left.
#ifdef BHC_MATCH_FORTRAN
    // This loses the contributions of the step which goes beyond the last receiver.
    if(rB > Pos->Rr[Pos->NRr - 1]) {
#else
    if(rA > Pos->Rr[Pos->NRr - 1]) {
#endif
        return false; // LP: Terminates ray.
    }
    if(IsDuplicatePoint(point0, point1, false))
        return true; // don't process duplicate points

    // Compute upper index on rcvr line
    int32_t irA = RToIR(rA, Pos);
    int32_t irB = RToIR(rB, Pos);

    if(irA >= irB) return true;

    for(int32_t ir = irA + 1; ir <= irB; ++ir) {
        real w, c;
        vec2 x, rayt;
        cpx q, tau, gamma, cnst, eps;
        w     = (Pos->Rr[ir] - rA) / (rB - rA);
        x     = point0.x + w * (point1.x - point0.x);
        rayt  = point0.t + w * (point1.t - point0.t);
        c     = point0.c + w * (point1.c - point0.c);
        q     = qB0 + w * (qB1 - qB0);
        tau   = point0.tau + w * (point1.tau - point0.tau);
        gamma = gamma0 + w * (gamma1 - gamma0);
        eps   = eps0;
        if(IsEpsilonVariable(Beam)) {
            cpx pB;
            Compute_eps_pB_qB<O3D>(
                eps, pB, q, point0.p + w * (point1.p - point0.p),
                point0.q + w * (point1.q - point0.q), inflray, Beam);
            gamma += FL(0.5) * pB / q * SQ(c * rayt.x);
        }

        if(gamma.imag() > FL(0.0)) {
#ifndef BHC_USE_FLOATS
            RunWarning(errState, BHC_WARN_UNBOUNDED_BEAM);
#endif
            continue;
        }

        cnst = inflray.Ratio1 * CervenyFactor(c, eps, q);

        // Get correct branch of STD::sqrt
        int32_t kmah = old_kmah;
        BranchCut<O3D>(qB0, q, kmah, Beam);
        if(kmah < 0) cnst = -cnst;

        for(int32_t iz = 0; iz < Pos->NRz_per_range; ++iz) {
            zR = Pos->Rz[HasOwnDepths(Beam) ? ir : iz];

            cpx contri = FL(0.0);
            for(int32_t image = 1; image <= Beam->Nimage; ++image) {
                real deltaz, Polarity;
                if(image == 1) { // True beam
                    deltaz   = zR - x.y;
                    Polarity = RL(1.0);
                } else if(image == 2) { // Surface reflected beam
                    deltaz   = -zR + FL(2.0) * Bdry->Top.hs.Depth - x.y;
                    Polarity = RL(-1.0);
                } else if(image == 3) { // Bottom  reflected beam
                    deltaz   = -zR + FL(2.0) * Bdry->Bot.hs.Depth - x.y;
                    Polarity = RL(1.0); // assumes rigid bottom
                } else {
                    RunError(errState, BHC_ERR_INVALID_IMAGE_INDEX);
                    deltaz = Polarity = NAN;
                }
                if(inflray.omega * gamma.imag() * SQ(deltaz) < inflray.iBeamWindow2) {
                    contri += Polarity * point1.Amp
                        * Hermite(deltaz, inflray.RadMax, FL(2.0) * inflray.RadMax)
                        * STD::exp(
                                  -J
                                  * (inflray.omega
                                         * (tau + rayt.y * deltaz + gamma * SQ(deltaz))
                                     - point1.Phase));
                }
            }

            // LP: Non-TL not handled correctly.
            if constexpr(CFG::run::IsTL()) {
                contri = cnst * contri;
                if(!IsCoherentRun(Beam)) {
                    contri = CervenyIntensity(contri, eps, inflray);
                }
            }

            AddToField<false>(
                uAllSources, Cpx2Cpxf(contri), O3D ? inflray.init.ibeta : 0, ir, iz,
                inflray, Pos);
        }
    }

    return true;
}

////////////////////////////////////////////////////////////////////////////////
// Geom step functions
////////////////////////////////////////////////////////////////////////////////

/**
 * LP: Core influence function for all geometrical types: 2D/3D, Cartesian /
 * ray-centered, hat / Gaussian
 */
template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline void InfluenceGeoCore(
    real s, real n1, [[maybe_unused]] real n2, const V2M2<R3D> &dq, const cpx &dtau,
    int32_t itheta, int32_t ir, int32_t iz, int32_t is, const rayPt<R3D> &point0,
    const rayPt<R3D> &point1, real RcvrDeclAngle, real RcvrAzimAngle,
    const InfluenceRayInfo<R3D> &inflray, cpxf *uAllSources, const Position *Pos,
    const BeamStructure<O3D> *Beam, EigenInfo *eigen, const ArrInfo *arrinfo)
{
    static_assert(
        CFG::infl::IsGeometric(), "InfluenceGeoCore templated with non-geometric type!");
    bool isGaussian = IsGaussianGeomInfl(Beam);

    V2M2<R3D> qInterp = point0.q + s * dq; // interpolated amplitude
    if constexpr(R3D) {
        qInterp[0][0] *= inflray.rcp_q0;
        qInterp[1][0] *= inflray.rcp_q0;
        qInterp[0][1] *= inflray.rcp_qhat0;
        qInterp[1][1] *= inflray.rcp_qhat0;
    }
    real qFinal = QScalar(qInterp);

    real n1prime, sigma; // LP: equal to n1 in 2D, rotated & normalized in 3D (were a, b)
    [[maybe_unused]] real n2prime, sigma_orig; // sigma = beam radius
    real beamCoordDist;
    if constexpr(R3D) {
        if constexpr(CFG::infl::IsCartesian()) {
            real l1 = glm::length(glm::row(qInterp, 0));
            real l2 = glm::length(glm::row(qInterp, 1));
            if(NearlyZero(l1) || NearlyZero(l2)) {
#ifdef INFL_DEBUGGING_IR
                if(itheta == INFL_DEBUGGING_ITHETA && ir == INFL_DEBUGGING_IR
                   && iz == INFL_DEBUGGING_IZ) {
                    printf(
                        "is itheta iz ir %3d %3d %3d %3d: Skipping b/c l1/l2\n", is,
                        itheta, iz, ir);
                }
#endif
                return;
            }
        }

        if(NearlyZero(qFinal)) {
// receiver is outside the beam
#ifdef INFL_DEBUGGING_IR
            if(itheta == INFL_DEBUGGING_ITHETA && ir == INFL_DEBUGGING_IR
               && iz == INFL_DEBUGGING_IZ) {
                printf(
                    "is itheta iz ir %3d %3d %3d %3d: Skipping b/c qFinal\n", is, itheta,
                    iz, ir);
            }
#endif
            return;
        }

#ifdef BHC_MATCH_FORTRAN
        // Without the signs, these are wrong if the beam is not aligned with e1 and e2
        n1 = STD::abs(n1);
        n2 = STD::abs(n2);
#endif
        n1prime = STD::abs((-qInterp[0][1] * n2 + qInterp[1][1] * n1) / qFinal);
        n2prime = STD::abs((qInterp[0][0] * n2 - qInterp[1][0] * n1) / qFinal);
#ifdef INFL_DEBUGGING_IR
        if(itheta == INFL_DEBUGGING_ITHETA && ir == INFL_DEBUGGING_IR
           && iz == INFL_DEBUGGING_IZ) {
            printf("is itheta iz ir %3d %3d %3d %3d:\n", is, itheta, iz, ir);
            PrintMatrix(qInterp, "qInterp");
            printf("qFinal n1 n2 %13.8g %13.8g %13.8g\n", qFinal, n1, n2);
            printf("n1prime %13.8f n2prime %13.8f\n", n1prime, n2prime);
        }
#endif

        beamCoordDist = isGaussian ? n1prime + n2prime : bhc::max(n1prime, n2prime);
        sigma         = FL(1.0);
    } else {
        // At the source, or exactly at a focus. The contribution of a Gaussian beam goes
        // to zero there, but it can't be computed.
        if(qFinal == RL(0.0)) return;

        // LP: called RadiusMax or l in non-Gaussian
        sigma = sigma_orig = STD::abs(qFinal * inflray.rcp_q0);
        AdjustSigma<CFG, O3D, R3D>(sigma, point0, point1, inflray, Beam);

        beamCoordDist = n1prime = STD::abs(n1);
    }
#ifdef INFL_DEBUGGING_IR
    if(itheta == INFL_DEBUGGING_ITHETA && ir == INFL_DEBUGGING_IR
       && iz == INFL_DEBUGGING_IZ) {
        printf(
            "is itheta iz ir %3d %3d %3d %3d: (a+b) %g BeamWindow %g\n", is, itheta, iz,
            ir, beamCoordDist, inflray.BeamWindow * sigma);
    }
#endif
    if((beamCoordDist > inflray.BeamWindow * sigma ||
        // LP: 2D versions use >= (or rather < for write)
        (!R3D && beamCoordDist == inflray.BeamWindow * sigma))
       // LP: The "outside of beam window" condition is commented out in 3D Gaussian
       // raycen.
       && !(R3D && CFG::infl::IsRayCen() && isGaussian)) {
        // receiver is outside the beam
        return;
    }
#ifndef BHC_MATCH_FORTRAN
    if constexpr(R3D && CFG::infl::IsRayCen() && !CFG::run::IsTL()) {
        // Without this, rays which are far away from the receiver would be eigenrays, and
        // arrivals with (almost) no amplitude.
        if(isGaussian && SQ(n1prime) + SQ(n2prime) > SQ(inflray.BeamWindow)) return;
    }
#endif

    cpx delay    = point0.tau + s * dtau; // interpolated delay
    real cfactor = point1.c;
    if constexpr(!R3D) {
        cfactor = STD::sqrt(cfactor);
    } else {
#ifndef BHC_MATCH_FORTRAN
        // qFinal is relative to the sound speed at the source c0, so the amplitude must
        // be proportional to sqrt(c * c0) / c0. With c instead of sqrt(c * c0), swapping
        // the source and the receiver would change the result.
        cfactor = STD::sqrt(cfactor * inflray.c0);
#endif
    }
    real cnst = inflray.Ratio1 * cfactor * point1.Amp / STD::sqrt(STD::abs(qFinal));
    real w;
    if constexpr(R3D) {
        if(isGaussian) {
            w = STD::exp(FL(-0.5) * (SQ(n1prime) + SQ(n2prime)));
        } else {
            w = (FL(1.0) - n1prime) * (FL(1.0) - n2prime);
        }
    } else {
        if(isGaussian) {
            // Gaussian decay
            w = STD::exp(FL(-0.5) * SQ(n1prime / sigma)) * (sigma_orig / sigma);
        } else {
            w = (sigma - n1prime) / sigma; // hat function: 1 on center, 0 on edge
        }
    }
    real phaseInt
        = FinalPhase<R3D>((!R3D && isGaussian ? point1 : point0), inflray, qFinal);

#ifdef INFL_DEBUGGING_IR
    if(itheta == INFL_DEBUGGING_ITHETA && ir == INFL_DEBUGGING_IR
       && iz == INFL_DEBUGGING_IZ) {
        printf(
            "is itheta iz ir %3d %3d %3d %3d: cnst w delay phaseInt %g %g (%g,%g) %g\n",
            is, itheta, iz, ir, cnst, w, delay.real(), delay.imag(), phaseInt);
    }
#endif
    // printf("%d\n", iz);

    ApplyContribution<CFG, O3D, R3D>(
        uAllSources, cnst, w, inflray.omega, delay, phaseInt, RcvrDeclAngle,
        RcvrAzimAngle, itheta, ir, iz, is, inflray, point1, Pos, Beam, eigen, arrinfo);
}

/**
 * Geometrically-spreading beams with a hat- or Gaussian-shaped beam
 * in ray-centered coordinates
 */
template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline bool
Step_InfluenceGeoRayCen(
    const rayPt<R3D> &point0, const rayPt<R3D> &point1, InfluenceRayInfo<R3D> &inflray,
    int32_t is, cpxf *uAllSources, const Position *Pos, const BeamStructure<O3D> *Beam,
    EigenInfo *eigen, const ArrInfo *arrinfo)
{
    real phaseq = QScalar(point0.q);
    IncPhaseIfCaustic<R3D>(inflray, phaseq, true);
    inflray.qOld = phaseq;

    V2M2<R3D> dq = point1.q - point0.q;
    cpx dtau     = point1.tau - point0.tau;

    [[maybe_unused]] vec3 e1xe2A, e1xe2B;
    if constexpr(R3D) {
        e1xe2A = point0.c * point0.t;
        e1xe2B = point1.c * point1.t;
    }

    VEC23<R3D> rayn1, rayn2; // LP: rayn1 was rn, zn in 2D
    RayNormalRayCen<R3D>(point1, rayn1, rayn2);
    if constexpr(!R3D) {
        // Skip vertical rays, whose normal does not intersect the line of receivers.
#ifdef BHC_USE_FLOATS
        const real threshold = RL(1e-6); // cos(90 degrees) is about 4e-8
#else
        const real threshold = RL(1e-10);
#endif
        if(STD::abs(DEP(rayn1)) < threshold) return true;
    }

    // LP: In 3D hat, non-constant threshold (same as all others) commented out
    // in favor of constant one.
    if(IsDuplicatePoint(point0, point1, R3D && IsHatGeomInfl(Beam))) {
        inflray.lastValid = true;
        inflray.x         = point1.x;
        inflray.rayn1     = rayn1;
        inflray.rayn2     = rayn2;
#ifdef INFL_DEBUGGING_IR
        printf("Skipping b/c dupl\n");
#endif
        return true;
    }

    real RcvrDeclAngle, RcvrAzimAngle;
    ReceiverAngles<R3D>(
        RcvrDeclAngle, RcvrAzimAngle, R3D ? (point1.x - point0.x) : point1.t, inflray);

    // During reflection imag(q) is constant and adjacent normals cannot bracket
    // a segment of the TL line, so no special treatment is necessary

    const bool ownDepths = HasOwnDepths(Beam);
    const int32_t Ndepth = ownDepths ? Pos->NRr : Pos->NRz_per_range;
    for(int32_t idepth = 0; idepth < Ndepth; ++idepth) {
        real zR          = Pos->Rz[idepth];
        const int32_t iz = ownDepths ? 0 : idepth;

        [[maybe_unused]] vec3 xtA, xtB, xtxe1A, xtxe1B, xtxe2A, xtxe2B;
        if constexpr(R3D) {
            Compute_RayCenCross(
                xtA, xtxe1A, xtxe2A, point0.x, inflray.rayn1, inflray.rayn2, zR, inflray);
            Compute_RayCenCross(xtB, xtxe1B, xtxe2B, point1.x, rayn1, rayn2, zR, inflray);
        }

        int32_t itheta = -1;
        do {
            ++itheta;
            if constexpr(R3D) {
                if(itheta >= Pos->Ntheta) break;
            }

            [[maybe_unused]] real mA, mB;
            real nA, nB, rA, rB;
            int32_t irA, irB;
            if constexpr(R3D) {
                if(Compute_M_N_R_IR(
                       mA, nA, rA, irA, e1xe2A, xtxe1A, xtxe2A, xtA, Pos->t_rcvr[itheta],
                       Pos)) {
#ifdef INFL_DEBUGGING_IR
                    if(itheta == INFL_DEBUGGING_ITHETA && iz == INFL_DEBUGGING_IZ) {
                        printf("Skipping b/c deltaA\n");
                    }
#endif
                    continue;
                }
                if(Compute_M_N_R_IR(
                       mB, nB, rB, irB, e1xe2B, xtxe1B, xtxe2B, xtB, Pos->t_rcvr[itheta],
                       Pos)) {
#ifdef INFL_DEBUGGING_IR
                    if(itheta == INFL_DEBUGGING_ITHETA && iz == INFL_DEBUGGING_IZ) {
                        printf("Skipping b/c deltaB\n");
                    }
#endif
                    continue;
                }
                if(IsGaussianGeomInfl(Beam)) {
                    // Possible contribution if max possible beamwidth > min possible
                    // distance to receiver
#ifdef BHC_MATCH_FORTRAN
                    real MaxRadius_m = inflray.BeamWindow
                        * bhc::max(STD::abs(point0.q[1][1] * inflray.rcp_qhat0),
                                   STD::abs(point1.q[1][1] * inflray.rcp_qhat0));
                    real MaxRadius_n = inflray.BeamWindow
                        * bhc::max(STD::abs(point0.q[0][0] * inflray.rcp_q0),
                                   STD::abs(point1.q[0][0] * inflray.rcp_q0));
#else
                    // The beam may not be aligned with the ray normals
                    real MaxRadius_m = inflray.BeamWindow
                        * bhc::max(BeamExtent(point0.q, 1, inflray),
                                   BeamExtent(point1.q, 1, inflray));
                    real MaxRadius_n = inflray.BeamWindow
                        * bhc::max(BeamExtent(point0.q, 0, inflray),
                                   BeamExtent(point1.q, 0, inflray));
#endif
                    if(MaxRadius_m <= bhc::min(STD::abs(mA), STD::abs(mB))
                       && mA * mB >= RL(0.0)) {
#ifdef INFL_DEBUGGING_IR
                        if(itheta == INFL_DEBUGGING_ITHETA && iz == INFL_DEBUGGING_IZ) {
                            printf(
                                "Skipping b/c MaxRadius_m %g mA %g mB %g\n", MaxRadius_m,
                                mA, mB);
                        }
#endif
                        continue;
                    }
                    if(MaxRadius_n <= bhc::min(STD::abs(nA), STD::abs(nB))
                       && nA * nB >= RL(0.0)) {
#ifdef INFL_DEBUGGING_IR
                        if(itheta == INFL_DEBUGGING_ITHETA && iz == INFL_DEBUGGING_IZ) {
                            printf(
                                "Skipping b/c MaxRadius_n %g nA %g nB %g\n", MaxRadius_n,
                                nA, nB);
                        }
#endif
                        continue;
                    }
                }
            } else {
                if(!inflray.lastValid) {
                    nA  = RL(1e10);
                    rA  = RL(1e10);
                    irA = 0;
                } else {
                    Compute_N_R_IR(nA, rA, irA, inflray.x, inflray.rayn1, zR, Pos);
                }
                Compute_N_R_IR(nB, rB, irB, point1.x, rayn1, zR, Pos);
            }

            if(irA == irB) {
#ifdef INFL_DEBUGGING_IR
                if(itheta == INFL_DEBUGGING_ITHETA && iz == INFL_DEBUGGING_IZ) {
                    printf("Skipping b/c irA == irB\n");
                }
#endif
                continue;
            }

            // *** Compute contributions to bracketed receivers ***

            // Was previously the below, but changed to always step from A to B
            // like BELLHOP/BELLHOP3D to match the order of eigenrays and arrivals
            // int32_t ir = bhc::min(irA, irB) + 1; ir <= bhc::max(irA, irB); ++ir
            int32_t notii = (irB <= irA) ? 0 : 1; // LP: not a typo
            for(int32_t ir = irA + notii; ir != irB + notii; ir += (notii << 1) - 1) {
                // receiver has another depth
                if(ownDepths && ir != idepth) continue;
                real s  = (Pos->Rr[ir] - rA) / (rB - rA); // LP: called w in 2D
                real n1 = nA + s * (nB - nA); // normal distance to ray, with sign
                real n2 = NAN;                // LP: n1, n2 were called n, m in 3D
                if constexpr(R3D) {
                    n2 = mA + s * (mB - mA); // normal distance to ray, with sign
                }
                InfluenceGeoCore<CFG, O3D, R3D>(
                    s, n1, n2, dq, dtau, itheta, ir, iz, is, point0, point1,
                    RcvrDeclAngle, RcvrAzimAngle, inflray, uAllSources, Pos, Beam, eigen,
                    arrinfo);
            }
        } while(R3D);
    }

    inflray.lastValid = true;
    inflray.x         = point1.x;
    inflray.rayn1     = rayn1;
    inflray.rayn2     = rayn2;
    return true;
}

/**
 * The next receiver range after ir when going towards rB, or -1 if it is not before rB.
 */
HOST_DEVICE inline int32_t NextRangeTowards(int32_t ir, real rB, const Position *Pos)
{
    if(rB > Pos->Rr[ir]) {
        if(ir >= Pos->NRr - 1) return -1;
        ++ir; // bump right
        if(Pos->Rr[ir] >= rB) return -1;
    } else {
        if(ir <= 0) return -1;
        --ir; // bump left
#ifdef BHC_MATCH_FORTRAN
        // The Fortran version loses the contribution to a receiver which is exactly at
        // rB: it stops before the receiver here, and in the next step, where the receiver
        // is at rA, it is not in [rB, rA).
        if(Pos->Rr[ir] <= rB) return -1;
#else
        // Unlike above, include rB: the interval is [rB, rA) when traveling left.
        if(Pos->Rr[ir] < rB) return -1;
#endif
    }
    return ir;
}

#ifndef BHC_MATCH_FORTRAN
/**
 * Contributions of one step to all receivers, for geometric Cartesian beams in 3D.
 *
 * In 2D, a step influences the receivers with ranges between its start and end. Here,
 * these are the receivers between two vertical planes through its start and end, which
 * are perpendicular to the horizontal direction of the ray there. So each receiver near
 * the ray belongs to one step, no matter in which direction the ray travels relative to
 * the source.
 *
 * rayt, rayn1, rayn2: unit tangent and normals of this step
 * L_max: maximum distance of the edge of the beam from the ray
 */
template<typename CFG, bool O3D> HOST_DEVICE inline void InfluenceGeoCartReceivers3D(
    const rayPt<true> &point0, const rayPt<true> &point1, const vec3 &rayt, real rlen,
    const vec3 &rayn1, const vec3 &rayn2, real L_max, const mat2x2 &dq, const cpx &dtau,
    real RcvrDeclAngle, real RcvrAzimAngle, const InfluenceRayInfo<true> &inflray,
    int32_t is, cpxf *uAllSources, const Position *Pos, const BeamStructure<O3D> *Beam,
    EigenInfo *eigen, const ArrInfo *arrinfo)
{
    const vec2 rayt_h  = XYCOMP(rayt);
    const real cosdecl = glm::length(rayt_h);
    if(cosdecl == RL(0.0)) return; // exactly vertical, does not get to any receiver

    // Horizontal normals of the planes
    vec2 dA = XYCOMP(inflray.rayn1);
    vec2 dB = XYCOMP(point1.t);
    if(glm::dot(dA, dB) <= RL(0.0)) dA = dB = rayt_h; // turned back within this step
    const vec2 dN(-rayt_h.y, rayt_h.x);
    // Relative to the source, like the receivers
    const real bA = glm::dot(XYCOMP(inflray.x) - XYCOMP(inflray.xs), dA);
    const real bB = glm::dot(XYCOMP(point1.x) - XYCOMP(inflray.xs), dB);
    const real bN = glm::dot(XYCOMP(point0.x) - XYCOMP(inflray.xs), dN);

    // Depth limits of the beam
    const real L_z  = L_max / cosdecl;
    const real zmin = bhc::min(point0.x.z, point1.x.z) - L_z;
    const real zmax = bhc::max(point0.x.z, point1.x.z) + L_z;
    const bool own  = HasOwnDepths(Beam);
    if(!own && (Pos->Rz[0] > zmax || Pos->Rz[Pos->NRz_per_range - 1] < zmin)) return;

    // All receivers which this step may influence are in a circle around its middle. Most
    // steps are not close to any receiver, so check this first.
    const vec2 mid = RL(0.5) * (XYCOMP(point0.x) + XYCOMP(point1.x)) - XYCOMP(inflray.xs);
    const real rmid    = glm::length(mid);
    const auto extends = [&](const vec2 &d) { // beyond the step, if a plane is tilted
        real c = glm::dot(d, rayt_h);
        return c > RL(0.0) ? L_z * STD::abs(glm::dot(d, dN)) / c : REAL_MAX;
    };
    const real along = RL(0.5) * rlen * cosdecl + bhc::max(extends(dA), extends(dB))
        + glm::length(XYCOMP(point0.x) - XYCOMP(inflray.x));
    const real tol    = RL(1e-6) * Pos->Delta_r; // the exact check is below
    const real radius = (along + L_z) * RL(1.0001) + tol;
    const real rnear = rmid - radius, rfar = rmid + radius;
    const int32_t ir0 = RToIR(rnear, Pos);
    if((ir0 < 0 || Pos->Rr[ir0] < rnear)
       && (ir0 + 1 >= Pos->NRr || Pos->Rr[ir0 + 1] > rfar))
        return;

    for(int32_t itheta = 0; itheta < Pos->Ntheta; ++itheta) {
        const vec2 t_rcvr = Pos->t_rcvr[itheta];
        // Does the line of receivers get to the circle?
        if(STD::abs(t_rcvr.x * mid.y - t_rcvr.y * mid.x) > radius) continue;
        if(glm::dot(t_rcvr, mid) < -radius) continue;
        const real aA = glm::dot(t_rcvr, dA);
        const real aB = glm::dot(t_rcvr, dB);
        const real aN = glm::dot(t_rcvr, dN);

        // Ranges between the planes, and not too far to the left or right of the ray
        real rmin        = bhc::max(rnear, (real)Pos->Rr[0]);
        real rmax        = bhc::min(rfar, (real)Pos->Rr[Pos->NRr - 1]);
        const auto limit = [&](real a, real b) { // to a * r >= b
            if(a > RL(0.0)) {
                rmin = bhc::max(rmin, b / a - tol);
            } else if(a < RL(0.0)) {
                rmax = bhc::min(rmax, b / a + tol);
            } else if(b > RL(0.0)) {
                rmax = -REAL_MAX;
            }
        };
        limit(aA, bA);
        limit(-aB, -bB);
        limit(aN, bN - L_max);
        limit(-aN, -bN - L_max);
        if(rmin > rmax) continue;

        for(int32_t ir = bhc::max(RToIR(rmin, Pos), 0);
            ir < Pos->NRr && Pos->Rr[ir] <= rmax; ++ir) {
            const real r = Pos->Rr[ir];
            if(!(aA * r >= bA && aB * r < bB)) continue;
            vec3 x_rcvr;
            SETXY(x_rcvr, XYCOMP(inflray.xs) + r * t_rcvr);
            for(int32_t iz = 0; iz < Pos->NRz_per_range; ++iz) {
                x_rcvr.z = Pos->Rz[own ? ir : iz];
                if(x_rcvr.z < zmin || x_rcvr.z > zmax) continue;
                const vec3 x_rcvr_ray = x_rcvr - point0.x;
                InfluenceGeoCore<CFG, O3D, true>(
                    // proportional distance along ray; normal distances, with sign
                    glm::dot(x_rcvr_ray, rayt) / rlen, glm::dot(x_rcvr_ray, rayn1),
                    glm::dot(x_rcvr_ray, rayn2), dq, dtau, itheta, ir, iz, is, point0,
                    point1, RcvrDeclAngle, RcvrAzimAngle, inflray, uAllSources, Pos, Beam,
                    eigen, arrinfo);
            }
        }
    }
}
#endif

/**
 * Geometric, hat-shaped or Gaussian beams in Cartesian coordintes
 *
 * In 3D, the loop over the receivers is only for BHC_MATCH_FORTRAN, see above.
 *
 * uAllSources: complex pressure field
 */
template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline bool Step_InfluenceGeoCart(
    const rayPt<R3D> &point0, const rayPt<R3D> &point1, InfluenceRayInfo<R3D> &inflray,
    int32_t is, cpxf *uAllSources, const Position *Pos, const BeamStructure<O3D> *Beam,
    EigenInfo *eigen, const ArrInfo *arrinfo)
{
    // LP: Replaced ScaleBeam in 3D with applying the same scale factors below.
    // This avoids modifying the ray and makes the codepaths more similar.

    real rA, rB;
    if constexpr(R3D) {
        // LP: 3D updates rA even in the early return conditions below, so
        // it doesn't use inflray.x at all.
#ifdef BHC_MATCH_FORTRAN
        rA = glm::length(XYCOMP(point0.x) - XYCOMP(inflray.xs));
        rB = glm::length(XYCOMP(point1.x) - XYCOMP(inflray.xs));
        // This also skips steps which pass the source, if it is in the middle.
        if(IsDuplicatePoint<R3D>(rB, rA, false)) {
            // printf("Skipping is %d bc dupl point 1\n", is);
            return true;
        }
        // LP: This is silly logic, see comments in influence3D.f90
        if(is == 0) { inflray.ir = (rB > rA) ? 0 : Pos->NRr - 1; }
#else
        rA = rB = RL(0.0); // not used
#endif
    } else {
        // LP: This is different from point0.x.x due to early return for duplicate points.
        rA = inflray.x.x;
        rB = point1.x.x;
    }
    VEC23<R3D> x_ray = point0.x;

    // compute normalized tangent (compute it because we need to measure the step length)
    VEC23<R3D> rayt = point1.x - point0.x;
    real rlen       = glm::length(rayt);
    // if duplicate point in ray, skip to next step along the ray
    // LP: 2D: and don't update rA (inflray.x) for next time
    if(IsSmallValue<R3D>(rlen, point1.x.x, false)) {
        // printf("Skipping is bc dupl point 2\n");
#ifndef BHC_MATCH_FORTRAN
        // After a reflection, the next step starts in the new direction
        if constexpr(R3D) inflray.rayn1 = point1.t;
#endif
        return true;
    }
    rayt /= rlen;

    // printf("is rA rB %d %20.17f %20.17f\n", is, rA, rB);

    // LP: Ray normals
    VEC23<R3D> rayn1;                  // LP: e1 in 3D, rayn in 2D
    [[maybe_unused]] VEC23<R3D> rayn2; // LP: e2 in 3D
    if constexpr(R3D) {
        RayNormal_unit(rayt, point1.phi, rayn1, rayn2);
    } else {
        rayn1 = vec2(-rayt.y, rayt.x); // unit normal to ray
    }
    real RcvrDeclAngle, RcvrAzimAngle;
    ReceiverAngles<R3D>(RcvrDeclAngle, RcvrAzimAngle, rayt, inflray);

    // LP: Quantities to be interpolated between steps
    V2M2<R3D> dq = point1.q - point0.q;     // LP: dqds in 2D
    cpx dtau     = point1.tau - point0.tau; // LP: dtauds in 2D

    // phase shifts at caustics
    real phaseq = QScalar(point0.q);
    IncPhaseIfCaustic<R3D>(inflray, phaseq, true);
    inflray.qOld = phaseq;

    [[maybe_unused]] real L_diag; // LP: 3D
    real zmin, zmax;              // LP: 2D here, 3D later
    // beam window: kills beams outside exp(RL(-0.5) * SQ(ibwin))
    if constexpr(R3D) {
        // beamwidths / LP: Variable values don't carry over to per-receiver beamwidth
        // below
#ifdef BHC_MATCH_FORTRAN
        real l1 = bhc::max(
            glm::length(glm::row(point0.q, 0) * inflray.rcp_q0),
            glm::length(glm::row(point1.q, 0) * inflray.rcp_q0));
        real l2 = bhc::max(
            glm::length(glm::row(point0.q, 1) * inflray.rcp_qhat0),
            glm::length(glm::row(point1.q, 1) * inflray.rcp_qhat0));
        // worst case is when rectangle is rotated to catch the hypotenuse
        L_diag = STD::sqrt(SQ(l1) + SQ(l2));
#else
        // worst case is when parallelogram is rotated to catch the longest diagonal
        L_diag
            = bhc::max(BeamDiagonal(point0.q, inflray), BeamDiagonal(point1.q, inflray));
#endif
    } else {
        real sigma, RadiusMax;
        sigma = bhc::max(STD::abs(point0.q.x), STD::abs(point1.q.x)) * inflray.rcp_q0
            / STD::abs(rayt.x); // beam radius projected onto vertical line
        AdjustSigma<CFG, O3D, R3D>(sigma, point0, point1, inflray, Beam);
        RadiusMax = inflray.BeamWindow * sigma; // LP: 1 * sigma for non-Gaussian
        // depth limits of beam
        // LP: For rays shot at exactly 60 degrees, they will hit this edge case.
        // This is a sharp edge--the handling on each side of this edge may be
        // significantly different. So, moved the edge away from the round number.
        if(STD::abs(rayt.x) > FL(0.50001)) { // shallow angle ray
            zmin = bhc::min(point0.x.y, point1.x.y) - RadiusMax;
            zmax = bhc::max(point0.x.y, point1.x.y) + RadiusMax;
        } else { // steep angle ray
            zmin = -REAL_MAX;
            zmax = REAL_MAX;
        }
    }

#ifndef BHC_MATCH_FORTRAN
    if constexpr(R3D) {
        InfluenceGeoCartReceivers3D<CFG, O3D>(
            point0, point1, rayt, rlen, rayn1, rayn2, inflray.BeamWindow * L_diag, dq,
            dtau, RcvrDeclAngle, RcvrAzimAngle, inflray, is, uAllSources, Pos, Beam,
            eigen, arrinfo);
        inflray.rayn1 = point1.t;
    } else // the loop below
#endif
        // compute beam influence for this segment of the ray
        while(true) {
            // is Rr[ir] contained in [rA, rB)? Then compute beam influence
            // LP: Because of the new setup and always incrementing regardless of
            // which direction the ray goes, we only have to check this side.
            if(Pos->Rr[inflray.ir] >= bhc::min(rA, rB)
               && Pos->Rr[inflray.ir] < bhc::max(rA, rB)) {
                [[maybe_unused]] int32_t itheta = -1;
                do {
                    VEC23<R3D> x_rcvr;

                    ++itheta;
                    if constexpr(R3D) {
                        // LP: Loop logic
                        if(itheta >= Pos->Ntheta) break;

                        vec2 t_rcvr = Pos->t_rcvr[itheta];
                        SETXY(
                            x_rcvr,
                            XYCOMP(inflray.xs) + (real)Pos->Rr[inflray.ir] * t_rcvr);
                        // normal distance from rcvr to ray segment
                        real m_prime = STD::abs(glm::dot(
                            XYCOMP(x_rcvr) - XYCOMP(x_ray), vec2(-rayt.y, rayt.x)));
                        // LP: Commented out in Gaussian
                        if(IsHatGeomInfl(Beam) && m_prime > inflray.BeamWindow * L_diag) {
                            // printf("Skip theta b/c m_prime %g > L_diag %g\n", m_prime,
                            // L_diag);
                            continue;
                        }

                        // The set of possible receivers is a ring
                        // However, extrapolating the beam backwards produces
                        // contributions with s negative and large We do not want to
                        // accept these contributions--- they have the proper range but
                        // are 180 degrees away from this segment of the ray LP: This s
                        // value is not reused below vector to rcvr dotted into vector to
                        // ray point This is always zero in the first step, so there these
                        // contributions are accepted. In general, they are not 180
                        // degrees away: the line through the segment crosses the ring
                        // before and after the point closest to the source.
                        real s = glm::dot(
                            XYCOMP(x_rcvr) - XYCOMP(inflray.xs),
                            XYCOMP(x_ray) - XYCOMP(inflray.xs));
                        if(s < RL(0.0)) {
                            // printf("Skip theta b/c s\n");
                            continue;
                        }

                        // calculate z-limits for the beam (could be pre-cacluated for
                        // each itheta) normal to the vertical receiver plane
                        vec2 e_theta = vec2(-t_rcvr.y, t_rcvr.x);
                        // normal to the ray in the vertical receiver plane
                        real n_ray_z = rayt.x * e_theta.y - rayt.y * e_theta.x;

                        if(STD::abs(n_ray_z) < RL(1e-9)) {
                            // printf("Skip theta b/c L_z divide by zero %g\n", n_ray_z);
                            continue; // avoid divide by zero
                        }
                        real L_z = inflray.BeamWindow * L_diag / STD::abs(n_ray_z);
                        // min depth of ray segment
                        zmin = bhc::min(point0.x.z, point1.x.z) - L_z;
                        // max depth of ray segment
                        zmax = bhc::max(point0.x.z, point1.x.z) + L_z;

                        // if(inflray.ir == 7 && itheta == 59){
                        //     printf("step ir itheta %d %d %d\n", is, inflray.ir,
                        //     itheta);
                        // }
                    } else {
                        x_rcvr.x = Pos->Rr[inflray.ir];
                    }

                    for(int32_t iz = 0; iz < Pos->NRz_per_range; ++iz) {
                        // irregular or rectilinear grid
                        const bool ownDepths = !R3D && IsIrregularGrid(Beam);
                        DEP(x_rcvr)          = Pos->Rz[ownDepths ? inflray.ir : iz];
                        if(DEP(x_rcvr) < zmin || DEP(x_rcvr) > zmax) continue;

                        VEC23<R3D> x_rcvr_ray = x_rcvr - x_ray;

                        // linear interpolation of q's.
                        // proportional distance along ray
                        real s = glm::dot(x_rcvr_ray, rayt) / rlen;
                        // normal distance to ray, with sign
                        real n1 = glm::dot(x_rcvr_ray, rayn1);
                        real n2 = NAN;
                        if constexpr(R3D) {
                            // normal distance to ray, with sign
                            n2 = glm::dot(x_rcvr_ray, rayn2);
                        }
                        InfluenceGeoCore<CFG, O3D, R3D>(
                            s, n1, n2, dq, dtau, itheta, inflray.ir, iz, is, point0,
                            point1, RcvrDeclAngle, RcvrAzimAngle, inflray, uAllSources,
                            Pos, Beam, eigen, arrinfo);
                    }
                } while(R3D);
            }

            // receiver not bracketed; bump receiver index, inflray.ir, towards rB
            int32_t ir = NextRangeTowards(inflray.ir, rB, Pos);
            if(ir < 0) break; // go to next step on ray
            inflray.ir = ir;
        }

    inflray.x = point1.x;
    return true;
}

////////////////////////////////////////////////////////////////////////////////
// Other step function
////////////////////////////////////////////////////////////////////////////////

/**
 * Bucker's Simple Gaussian Beams in Cartesian coordinates
 */
template<typename CFG, bool O3D> HOST_DEVICE inline bool Step_InfluenceSGB(
    const rayPt<false> &point0, const rayPt<false> &point1,
    InfluenceRayInfo<false> &inflray, int32_t is, cpxf *uAllSources, const Position *Pos,
    const BeamStructure<O3D> *Beam, EigenInfo *eigen, const ArrInfo *arrinfo)
{
    real RcvrDeclAngle, RcvrAzimAngle;
    ReceiverAngles<false>(RcvrDeclAngle, RcvrAzimAngle, point1.t, inflray);

    const real beta = FL(0.98); // Beam Factor
    real a          = FL(-4.0) * STD::log(beta) / SQ(inflray.Dalpha);
    real cn         = inflray.Dalpha * STD::sqrt(a / REAL_PI);

#ifdef BHC_MATCH_FORTRAN
    real w;
    vec2 x, rayt;
    cpx tau;
    real rA = point0.x.x;
    real rB = point1.x.x;

    // This also adds pi / 2 after the first step.
    real q = point0.q.x;
    IncPhaseIfCaustic<false>(inflray, q, false);
    inflray.qOld = q;

    // Loop over bracketed receiver ranges
    // LP: BUG: This assumes the ray always travels towards positive R.
    while(STD::abs(rB - rA) > RL(1.0e3) * spacing(rA) && rB > Pos->Rr[inflray.ir]) {
        w    = (Pos->Rr[inflray.ir] - rA) / (rB - rA);
        x    = point0.x + w * (point1.x - point0.x);
        rayt = point0.t + w * (point1.t - point0.t);
        q    = point0.q.x + w * (point1.q.x - point0.q.x);
        tau  = point0.tau + w * (point1.tau - point0.tau);

        // following is incorrect because ray doesn't always use a step of deltas
        // LP: The while ignores extremely small steps, but those small steps
        // still increment is, so the later ray segments still treat it as if
        // all steps leading up to them were of size deltas.
        real sint = ((real)(is + 1) + w) * Beam->deltas;

        IncPhaseIfCaustic<false>(inflray, q, false);

        // printf("is ir %d %d\n", is, inflray.ir);

        for(int32_t iz = 0; iz < Pos->NRz_per_range; ++iz) {
            real deltaz = Pos->Rz[iz] - x.y; // ray to rcvr distance
            // LP: Reinstated this condition for eigenrays and arrivals, as
            // without it every ray would be an eigenray / arrival.
            real Adeltaz = STD::abs(deltaz);
            if(Adeltaz < inflray.RadMax || CFG::run::IsTL()) {
                // LP: Changed to use ApplyContribution in order to support
                // incoherent, semi-coherent, and arrivals.
                real cpa = STD::abs(deltaz * (rB - rA))
                    / STD::sqrt(SQ(rB - rA) + SQ(point1.x.y - point0.x.y));
                // Due to rounding, this difference can be negative if the ray is
                // horizontal.
                real ds       = STD::sqrt(bhc::max(SQ(deltaz) - SQ(cpa), RL(0.0)));
                real sx1      = sint + ds;
                real thet     = STD::atan(cpa / sx1);
                cpx delay     = tau + rayt.y * deltaz;
                real cnst     = inflray.Ratio1 * cn * point1.Amp / STD::sqrt(sx1);
                w             = STD::exp(-a * SQ(thet));
                real phaseInt = point1.Phase + inflray.phase;
                ApplyContribution<CFG, O3D, false>(
                    uAllSources, cnst, w, inflray.omega, delay, phaseInt, RcvrDeclAngle,
                    RcvrAzimAngle, 0, inflray.ir, iz, is, inflray, point1, Pos, Beam,
                    eigen, arrinfo);
            }
        }

        inflray.qOld = q;
        ++inflray.ir;
        if(inflray.ir >= Pos->NRr) return false;
    }
#else
    // If there is only one ray, the beam has no width, as for the other types.
    if(!(inflray.Dalpha > RL(0.0))) return true;

    // For incoherent runs, the squares are summed up, and this must be 1 for them.
    if(CFG::run::IsTL() && !IsCoherentRun(Beam)) cn = STD::sqrt(cn);

    // phase shifts at caustics
    IncPhaseIfCaustic<false>(inflray, point0.q.x, true);
    inflray.qOld = point0.q.x;

    const real rlen = glm::length(point1.x - point0.x);
    // if duplicate point in ray, skip to next step along the ray
    if(IsSmallValue<false>(rlen, point1.x.x, false)) return true;

    const real rA = inflray.x.x; // not point0, as the last step may have been skipped
    const real rB = point1.x.x;
    while(true) {
        const real r = Pos->Rr[inflray.ir];
        // is r contained in [rA, rB)? Then compute beam influence
        if(r >= bhc::min(rA, rB) && r < bhc::max(rA, rB)) {
            const real w        = (r - rA) / (rB - rA);
            const vec2 x        = point0.x + w * (point1.x - point0.x);
            const vec2 t        = point0.t + w * (point1.t - point0.t);
            const real rcp_c    = glm::length(t);
            const cpx tau       = point0.tau + w * (point1.tau - point0.tau);
            const real q        = point0.q.x + w * (point1.q.x - point0.q.x);
            const real phaseInt = FinalPhase<false>(point1, inflray, q);

            for(int32_t iz = 0; iz < Pos->NRz_per_range; ++iz) {
                // ray to rcvr distance
                real deltaz = Pos->Rz[HasOwnDepths(Beam) ? inflray.ir : iz] - x.y;
                // The point of the ray which is closest to the receiver: its distance
                // along the ray from the source, and its distance from the receiver
                real s   = inflray.length + w * rlen + deltaz * t.y / rcp_c;
                real cpa = STD::abs(deltaz * t.x) / rcp_c;
                if(s <= RL(0.0)) continue; // receiver is behind the source
                // The beam is a Gaussian of the angle, as seen from the source
                real exponent = a * SQ(STD::atan(cpa / s));
                // Otherwise, every ray would be an eigenray / arrival.
                if(!CFG::run::IsTL() && exponent > FL(0.5) * SQ(RL(4.0))) continue;
                ApplyContribution<CFG, O3D, false>(
                    uAllSources, inflray.Ratio1 * cn * point1.Amp / STD::sqrt(s),
                    STD::exp(-exponent), inflray.omega, tau + t.y * deltaz, phaseInt,
                    RcvrDeclAngle, RcvrAzimAngle, 0, inflray.ir, iz, is, inflray, point1,
                    Pos, Beam, eigen, arrinfo);
            }
        }

        // receiver not bracketed; bump receiver index, inflray.ir, towards rB
        int32_t ir = NextRangeTowards(inflray.ir, rB, Pos);
        if(ir < 0) break; // go to next step on ray
        inflray.ir = ir;
    }

    inflray.length += rlen;
    inflray.x = point1.x;
#endif
    return true;
}

////////////////////////////////////////////////////////////////////////////////
// Main step function
////////////////////////////////////////////////////////////////////////////////

/**
 * LP: Returns whether to continue the ray.
 */
template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline bool Step_Influence(
    const rayPt<R3D> &point0, const rayPt<R3D> &point1, InfluenceRayInfo<R3D> &inflray,
    int32_t is, cpxf *uAllSources, [[maybe_unused]] const BdryType *Bdry,
    const Origin<O3D, R3D> &org, [[maybe_unused]] const SSPStructure *ssp,
    SSPSegState &iSeg, const Position *Pos, const BeamStructure<O3D> *Beam,
    EigenInfo *eigen, const ArrInfo *arrinfo, ErrState *errState)
{
    // See PreRun_Influence, make sure these remain in sync.
    if constexpr(CFG::infl::IsCerveny()) {
        if constexpr(R3D) {
            RunError(errState, BHC_ERR_TEMPLATE);
            return false;
        } else {
            if constexpr(CFG::infl::IsRayCen()) {
                return Step_InfluenceCervenyRayCen<CFG, O3D>(
                    point0, point1, inflray, is, uAllSources, Bdry, Pos, Beam, errState);
            } else {
                return Step_InfluenceCervenyCart<CFG, O3D>(
                    point0, point1, inflray, is, uAllSources, Bdry, org, ssp, iSeg, Pos,
                    Beam, errState);
            }
        }
    } else if constexpr(CFG::infl::IsSGB()) {
        if constexpr(R3D) {
            RunError(errState, BHC_ERR_TEMPLATE);
            return false;
        } else {
            return Step_InfluenceSGB<CFG, O3D>(
                point0, point1, inflray, is, uAllSources, Pos, Beam, eigen, arrinfo);
        }
    } else if constexpr(CFG::infl::IsGeometric()) {
        if constexpr(CFG::infl::IsCartesian()) {
            return Step_InfluenceGeoCart<CFG, O3D, R3D>(
                point0, point1, inflray, is, uAllSources, Pos, Beam, eigen, arrinfo);
        } else {
            return Step_InfluenceGeoRayCen<CFG, O3D, R3D>(
                point0, point1, inflray, is, uAllSources, Pos, Beam, eigen, arrinfo);
        }
    } else {
        static_assert(!sizeof(CFG), "Invalid template in Step_Influence");
    }
}

////////////////////////////////////////////////////////////////////////////////
// Post-processing
////////////////////////////////////////////////////////////////////////////////

/**
 * Scale the pressure field
 *
 * r: ranges (LP: [Nr])
 * Dalpha, Dbeta: angular spacing between rays
 * freq: source frequency
 * c: nominal sound speed
 * u [LP: 3D: P]: Pressure field (LP: [NRz][Nr])
 *
 * [LP: 3D only:] mbp: this routine should be eliminated
 * LP: The conversion of intensity to pressure can't be eliminated (moved into
 * the Influence* functions) because it must occur after the summing of
 * contributions from different rays/beams.
 */
template<bool O3D, bool R3D> HOST_DEVICE inline void ScalePressure(
    real Dalpha, [[maybe_unused]] real Dbeta, real c, [[maybe_unused]] cpx epsilon1,
    [[maybe_unused]] cpx epsilon2, real *r, cpxf *u, int32_t Ntheta, int32_t NRz,
    int32_t Nr, real freq, const BeamStructure<O3D> *Beam)
{
    real cnst;
    cpx cnst3d;

    // Compute scale factor for field
    if constexpr(R3D) {
        if(IsCervenyInfl(Beam) && IsCartesianInfl(Beam)) {
            // Cerveny Gaussian beams in Cartesian coordinates
            // epsilon is normally imaginary here, so cnst is complex
            real sqrtc  = STD::sqrt(c);
            real sqrtc3 = CUBE(sqrtc);
            // put this factor into the beam instead?
            cnst3d = STD::sqrt(epsilon1 * epsilon2) * freq * Dbeta * Dalpha / sqrtc3;
            // LP: This is applied before the intensity to pressure conversion.
            for(int32_t itheta = 0; itheta < Ntheta; ++itheta) {
                for(int32_t irz = 0; irz < NRz; ++irz) {
                    for(int32_t ir = 0; ir < Nr; ++ir) {
                        size_t addr = ((size_t)itheta * NRz + irz) * Nr + ir;
                        u[addr] *= Cpx2Cpxf(cnst3d);
                    }
                }
            }
        } else {
            cnst3d = cpx(FL(1.0), FL(0.0)); // LP: set but not used
        }
    } else {
        if(IsCervenyInfl(Beam)) {
            cnst = -Dalpha * STD::sqrt(freq) / c;
        } else {
            cnst = FL(-1.0);
        }
    }

    // For incoherent run, convert intensity to pressure
    if(!IsCoherentRun(Beam)) {
        for(int32_t itheta = 0; itheta < Ntheta; ++itheta) {
            for(int32_t irz = 0; irz < NRz; ++irz) {
                for(int32_t ir = 0; ir < Nr; ++ir) {
                    size_t addr = ((size_t)itheta * NRz + irz) * Nr + ir;
                    u[addr]     = cpxf(STD::sqrt(u[addr].real()), 0.0f);
                }
            }
        }
    }

    if constexpr(!R3D) {
        // scale and/or incorporate cylindrical spreading
        for(int32_t ir = 0; ir < Nr; ++ir) {
            real factor;
            if(IsLineSource(Beam)) {
                const float local_pi = 3.14159265f;
                factor               = FL(-4.0) * STD::sqrt(local_pi) * cnst;
            } else {
                if(NearlyZero(r[ir])) {
                    factor = RL(0.0); // avoid /0 at origin, return pressure = 0
                } else {
                    factor = cnst / (real)STD::sqrt(STD::abs(r[ir]));
                }
            }
            for(int32_t itheta = 0; itheta < Ntheta; ++itheta) {
                for(int32_t irz = 0; irz < NRz; ++irz) {
                    size_t addr = ((size_t)itheta * NRz + irz) * Nr + ir;
                    u[addr] *= (float)factor;
                }
            }
        }
    }
}

} // namespace bhc
