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
#include "step.hpp"

namespace bhc {

/**
 * Given an angle RInt%ThetaInt, returns the magnitude and
 * phase of the reflection coefficient (RInt%R, RInt%phi).
 *
 * Uses linear interpolation using the two nearest abscissas
 * Assumes phi has been unwrapped so that it varies smoothly.
 * I tried modifying it to allow a complex angle of incidence but
 * stopped when I realized I needed to fuss with a complex atan2 routine
 * LP: C++ supports complex atan, though there is no complex atan2.
 *
 * RInt: interpolated value of refl. coef.
 * rtb: Reflection coefficient table
 * NPts: # pts in refl. coef.
 */
HOST_DEVICE inline void InterpolateReflectionCoefficient(
    ReflectionCoef &RInt, const ReflectionInfoTopBot &rtb, ErrState *errState)
{
    int32_t iLeft, iRight, iMid;
    real alpha, thetaIntr;

    iLeft  = 0;
    iRight = rtb.NPts - 1;

    // LP: This was originally the FORTRAN version of RInt.theta.real(), but
    // theta is definitely already a real (originally double).
    thetaIntr = RInt.theta; // This should be unnecessary? probably used when I was doing
                            // complex angles

    // Three cases: ThetaInt left, in, or right of tabulated interval

    if(thetaIntr < rtb.r[iLeft].theta) {
        // iRight = 1;
        RInt.r   = FL(0.0); // rtb.r[iLeft].r
        RInt.phi = FL(0.0); // rtb.r[iLeft].phi
        RunWarning(errState, BHC_WARN_OUTSIDE_REFLCOEF);
        // printf("Warning in InterpolateReflectionCoefficient : Refl. Coef. being "
        //        "set to 0 outside tabulated domain : angle = %f, lower limit = %f",
        //        thetaIntr, rtb.r[iLeft].theta);
    } else if(thetaIntr > rtb.r[iRight].theta) {
        // iLeft = rtb.NPts - 2;
        RInt.r   = FL(0.0); // rtb.r[iRight].r
        RInt.phi = FL(0.0); // rtb.r[iRight].phi
        // LP: The warning is commented out in BELLHOP in this case.
        // RunWarning(errState, BHC_WARN_OUTSIDE_REFLCOEF);
        // printf("Warning in InterpolateReflectionCoefficient : Refl. Coef. being "
        //        "set to 0 outside tabulated domain : angle = %f, lower limit = %f",
        //        thetaIntr, rtb.r[iRight].theta);
    } else {
        // Search for bracketing abscissas: STD::log2(rtb.NPts) stabs required for a
        // bracket

        while(iLeft != iRight - 1) {
            iMid = (iLeft + iRight) / 2;
            if(rtb.r[iMid].theta > thetaIntr) {
                iRight = iMid;
            } else {
                iLeft = iMid;
            }
        }

        // Linear interpolation for reflection coef

        alpha = (RInt.theta - rtb.r[iLeft].theta)
            / (rtb.r[iRight].theta - rtb.r[iLeft].theta);
        RInt.r   = (FL(1.0) - alpha) * rtb.r[iLeft].r + alpha * rtb.r[iRight].r;
        RInt.phi = (FL(1.0) - alpha) * rtb.r[iLeft].phi + alpha * rtb.r[iRight].phi;
    }
}

/**
 * The curvature kappa for Nx2D is positive if the slope of the depth increases with
 * range.
 */
template<bool O3D, bool R3D> HOST_DEVICE inline ReflCurvature<R3D> OceanToRayCurvature(
    const ReflCurvature<O3D> &rcurv, [[maybe_unused]] const VEC23<O3D> &nBdry,
    const Origin<O3D, R3D> &org, [[maybe_unused]] bool isTop)
{
    static_assert(O3D || !R3D, "2D ocean but 3D rays not allowed!");
    if constexpr(O3D && !R3D) {
        ReflCurvature<false> rcurv_out;
#ifdef BHC_MATCH_FORTRAN
        // mbp: use kappa_xx or z_xx?
        // rcurv_out.kappa = rcurv.z_xx * SQ(org.tradial.x)
        //     + FL(2.0) * rcurv.z_xy * org.tradial.x * org.tradial.y
        //     + rcurv.z_yy * SQ(org.tradial.y);
        rcurv_out.kappa = rcurv.kappa_xx * SQ(org.tradial.x)
            + FL(2.0) * rcurv.kappa_xy * org.tradial.x * org.tradial.y
            + rcurv.kappa_yy * SQ(org.tradial.y);
        if(isTop) rcurv_out.kappa = -rcurv_out.kappa;
#else
        // This needs the curvature of the line where the boundary intersects the plane of
        // the rays. The formula with kappa_xx etc. is only correct if the boundary does
        // not slope, or the plane is along x or y.
        real z_rr = rcurv.z_xx * SQ(org.tradial.x)
            + FL(2.0) * rcurv.z_xy * org.tradial.x * org.tradial.y
            + rcurv.z_yy * SQ(org.tradial.y); // second derivative of depth, * nBdry.z
        real n_r        = nBdry.x * org.tradial.x + nBdry.y * org.tradial.y;
        rcurv_out.kappa = z_rr * SQ(nBdry.z) / CUBE(STD::sqrt(SQ(n_r) + SQ(nBdry.z)));
#endif
        return rcurv_out;
    } else {
        return rcurv;
    }
}

#ifndef BHC_MATCH_FORTRAN
/**
 * Reflects p and q of a 3D ray, and the ray normals e1, e2 which they refer to. The
 * tangent t and the sound speed c of newPoint must already be set.
 *
 * Neighboring rays must have the same travel time before and after the reflection at each
 * point of the boundary, up to second order (see Cerveny, Seismic Ray Theory, section
 * 4.4). For p and q in the system of the mirrored e1, e2, this results in
 *   p = p + q S,  S_ij = 2 T_n / c^2 (c_n w_i w_j + c K(u_i, u_j)),  w_i = e_i.n / T_n
 * where T is the unit ray tangent, n the normal to the boundary, T_n = T.n, c_n the
 * normal derivative of c, K(u, v) the curvature of the boundary, and u_i = e_i - w_i T
 * the vector along the boundary to the ray which is shifted by e_i.
 *
 * The Fortran version differs from this if the plane of the reflection is not vertical:
 * - It swaps the rows and columns of p and q (see ComputeDeltaPQ).
 * - R2 (S_12) has the opposite sign for p_hat, and contains the derivative of c normal to
 *   the plane of reflection, which has no effect.
 * - The horizontal directions of T and of the normal to the plane of reflection are used
 *   in place of directions along the boundary in DMat.
 * - It loses the sign of the change of phi, and p and q are not mirrored.
 */
HOST_DEVICE inline void ReflectBeam3D(
    const rayPt<true> &oldPoint, rayPt<true> &newPoint, const vec3 &nBdry,
    const ReflCurvature<true> &rcurv, const vec3 &gradc)
{
    const real c = newPoint.c;
    vec3 rayt    = c * oldPoint.t; // unit tangent to ray
    vec3 e1, e2;
    RayNormal_unit(rayt, oldPoint.phi, e1, e2);

    real Tn = glm::dot(rayt, nBdry);
    vec2 w(glm::dot(e1, nBdry) / Tn, glm::dot(e2, nBdry) / Tn);
    // LP: z_xx etc. already include the factor to get the distance normal to the boundary
    // from the depth. The rows / columns of this matrix are x and y.
    mat2x2 zMat(rcurv.z_xx, rcurv.z_xy, rcurv.z_xy, rcurv.z_yy);
    mat2x2 uMat(XYCOMP(e1) - w.x * XYCOMP(rayt), XYCOMP(e2) - w.y * XYCOMP(rayt));

    mat2x2 sMat = glm::outerProduct(w, w) * glm::dot(gradc, nBdry)
        + (glm::transpose(uMat) * zMat * uMat) * c;
    sMat *= RL(2.0) * Tn / SQ(c);

    newPoint.p = oldPoint.p + oldPoint.q * sMat;
    newPoint.q = oldPoint.q;

    // The mirrored e1, e2 are not a right-handed system with the reflected tangent, so
    // invert e1, and with it the first column of p and q. The first row (p_tilde,
    // q_tilde) is also inverted: this has no effect on the beam, but keeps the sign of
    // det(q), whose changes are counted as caustics.
    newPoint.p[0][1] = -newPoint.p[0][1];
    newPoint.p[1][0] = -newPoint.p[1][0];
    newPoint.q[0][1] = -newPoint.q[0][1];
    newPoint.q[1][0] = -newPoint.q[1][0];

    // phi for the mirrored e2: this is e2 = sin(phi) * n1 + cos(phi) * n2, where n1, n2
    // are the normals for phi = 0
    vec3 n1, n2;
    RayNormal_unit(c * newPoint.t, RL(0.0), n1, n2);
    e2 -= RL(2.0) * glm::dot(e2, nBdry) * nBdry;
    newPoint.phi = STD::atan2(glm::dot(e2, n1), glm::dot(e2, n2));
}
#endif

#ifndef BHC_MATCH_FORTRAN
/// A complex function of one variable, and its first and second derivatives
struct CpxDerivs {
    cpx v, d1, d2;
};
HOST_DEVICE inline CpxDerivs operator+(const CpxDerivs &a, const CpxDerivs &b)
{
    return {a.v + b.v, a.d1 + b.d1, a.d2 + b.d2};
}
HOST_DEVICE inline CpxDerivs operator*(const cpx &a, const CpxDerivs &b)
{
    return {a * b.v, a * b.d1, a * b.d2};
}
HOST_DEVICE inline CpxDerivs operator*(const CpxDerivs &a, const CpxDerivs &b)
{
    return {
        a.v * b.v, a.d1 * b.v + a.v * b.d1,
        a.d2 * b.v + RL(2.0) * a.d1 * b.d1 + a.v * b.d2};
}
HOST_DEVICE inline CpxDerivs Sqrt(const CpxDerivs &a)
{
    cpx v = STD::sqrt(a.v);
    // As in Reflect, use the positive branch
    if(NearlyZero(v.real()) && v.imag() < RL(0.0)) v = -v;
    const cpx d1 = a.d1 / (RL(2.0) * v);
    return {v, d1, (RL(0.5) * a.d2 - d1 * d1) / v};
}

/**
 * A beam which is reflected at a halfspace is displaced along the boundary, because the
 * phase phi of the reflection coefficient depends on the angle. With the phase
 * omega * tau - phi, the paths of stationary phase have
 *   shift = d phi / d k_x = Im(R' / R) / omega,
 * where k_x = omega * s is the wavenumber along the boundary, and R' = dR/ds. This is
 * for the same reflection coefficient as in Reflect, including shear waves.
 *
 * s, sn: components of the ray tangent (slowness) along and normal to the boundary, >= 0
 * shift: displacement in m, in the direction of the ray along the boundary
 * dshift: its derivative with respect to s
 * return: false if there is no finite displacement (exactly at a critical angle)
 */
HOST_DEVICE inline bool BeamDisplacement(
    const HSInfo &hs, real rhoWater, real omega, real s, real sn, real &shift,
    real &dshift)
{
    const cpx one(RL(1.0), RL(0.0));
    const CpxDerivs s2 = {one * SQ(s), one * (RL(2.0) * s), one * RL(2.0)};
    // d (s^2 + sn^2) = 0
    const CpxDerivs kz
        = {one * sn, one * (-s / sn), one * (-(SQ(s) + SQ(sn)) / CUBE(sn))};
    const cpx zero(RL(0.0), RL(0.0));
    const CpxDerivs kzP2 = s2 + CpxDerivs{-one / SQ(hs.cP), zero, zero};
    const CpxDerivs kzP  = Sqrt(kzP2);
    CpxDerivs f, g;
    if(hs.cS.real() > FL(0.0)) {
        const CpxDerivs kzS2 = s2 + CpxDerivs{-one / SQ(hs.cS), zero, zero};
        const CpxDerivs sum  = kzS2 + s2;
        g = hs.rho * SQ(hs.cS) * (sum * sum + (-RL(4.0) * one) * (Sqrt(kzS2) * kzP * s2));
        f = kzP * CpxDerivs{one / SQ(hs.cS), zero, zero};
    } else {
        g = {one * hs.rho, zero, zero};
        f = kzP;
    }
    // Derivatives of log(R), R = num / den
    const CpxDerivs a = J * (kz * g), b = (one * rhoWater) * f;
    const CpxDerivs num = a + (-one) * b, den = a + b;
    const cpx num1 = num.d1 / num.v, den1 = den.d1 / den.v;
    const cpx log1 = num1 - den1;
    const cpx log2 = num.d2 / num.v - num1 * num1 - den.d2 / den.v + den1 * den1;
    shift          = log1.imag() / omega;
    dshift         = log2.imag() / omega;
    return STD::isfinite(shift) && STD::isfinite(dshift);
}

/**
 * Displaces a ray along the boundary after the reflection, see BeamDisplacement. The
 * neighboring rays have a different displacement, which changes q: if their slowness
 * along the boundary differs by ds, this is dshift * ds in the direction of the ray, and
 * shift * ds / s perpendicular to it (only in 3D). If the rays are curved, i.e. there is
 * a gradient of c, this displacement also changes their direction, p. It is assumed that
 * the boundary is plane, and that c only changes normal to it.
 *
 * tBdry: unit vector along the boundary, s = dot(t, tBdry), sn: see BeamDisplacement
 */
template<bool R3D> HOST_DEVICE inline void DisplaceBeam(
    rayPt<R3D> &point, const HSInfo &hs, real rhoWater, real omega,
    const VEC23<R3D> &tBdry, const VEC23<R3D> &nBdry, const VEC23<R3D> &gradc, real s,
    real sn, bool isCerveny)
{
    real shift, dshift;
    const real sabs = STD::abs(s);
    if(!(sabs > RL(0.0) && sn > RL(0.0))) return;
    if(!BeamDisplacement(hs, rhoWater, omega, sabs, sn, shift, dshift)) return;
    const auto qOld    = point.q;
    const real c       = point.c;
    const VEC23<R3D> u = s < RL(0.0) ? -tBdry : tBdry; // direction of the ray
    if constexpr(R3D) {
        vec3 e1, e2;
        RayNormal_unit(c * point.t, point.phi, e1, e2);
        const vec3 v = glm::cross(nBdry, u);
        const vec2 eu(glm::dot(e1, u), glm::dot(e2, u));
        const vec2 ev(glm::dot(e1, v), glm::dot(e2, v));
        const vec2 gu = vec2(glm::dot(gradc, e1), glm::dot(gradc, e2)) * (sabs / c);
        // Columns of p and q: component along e1 or e2, rows: change of elevation or
        // bearing. du, dv: relative displacements along u and v
        const vec2 du = dshift * (point.p * eu - point.q * gu);
        const vec2 dv = (shift / sabs) * (point.p * ev);
        point.p += glm::outerProduct(du, gu);
        point.q += glm::outerProduct(du, eu) + glm::outerProduct(dv, ev);
    } else {
        // The normal has the opposite direction for the reflected ray, see above, but
        // this cancels out.
        const vec2 rayn = c * vec2(-point.t.y, point.t.x);
        const real eu   = glm::dot(rayn, u);
        const real gu   = glm::dot(gradc, rayn) * (sabs / c);
        const vec2 du   = dshift * (point.p * eu - point.q * gu);
        point.p += du * gu;
        point.q += du * eu;
    }
    point.x += shift * u;
    point.tau += shift * sabs;

    // If the neighboring rays have crossed, there is a caustic, but unlike the others, it
    // is passed backward: the phase changes by -pi/2. At any change of the sign of q, all
    // beams except Cerveny's add pi/2.
    real sign;
    if constexpr(R3D) {
        sign = glm::determinant(qOld) * glm::determinant(point.q);
    } else {
        sign = qOld.x * point.q.x;
    }
    if(sign < RL(0.0) && !isCerveny) point.Phase -= REAL_PI;
}
#endif

/**
 * LP: Given that a reflection has occurred, reflect the ray/beam off the top
 * or bottom boundary.
 *
 * hs: half-space properties
 * isTop: Flag indicating bottom or top reflection
 * tBdry, nBdry: Tangent and normal to the boundary
 * rcurv: Boundary curvature
 * rtb: Reflection coefficient table
 */
template<typename CFG, bool O3D, bool R3D> HOST_DEVICE inline void Reflect(
    const rayPt<R3D> &oldPoint, rayPt<R3D> &newPoint, const HSInfo &hs, bool isTop,
    VEC23<R3D> tBdry, const VEC23<O3D> &nBdry, const ReflCurvature<O3D> &rcurv, real freq,
    const ReflectionInfoTopBot &rtb, [[maybe_unused]] const BeamStructure<O3D> *Beam,
    const Origin<O3D, R3D> &org, const SSPStructure *ssp, SSPSegState &iSeg,
    ErrState *errState)
{
    VEC23<R3D> nBdry_ray = OceanToRayT<O3D, R3D>(nBdry, org);
    if constexpr(O3D && !R3D) nBdry_ray *= RL(1.0) / glm::length(nBdry_ray);

    real Th = glm::dot(oldPoint.t, nBdry_ray); // component of ray tangent, normal to
                                               // boundary

    if constexpr(O3D) {
        // LP: tBdry is computed here for Nx2D and 3D. It is not only precomputed,
        // but computed differently from this formula, in 2D.
        tBdry       = oldPoint.t - Th * nBdry_ray;
        real tBdryl = glm::length(tBdry);
        // It is zero if the ray is exactly normal to the boundary. Then Tg is zero too.
        if(tBdryl > RL(0.0)) tBdry *= RL(1.0) / tBdryl;
        // mbp: could also calculate tBdry as +/- of vec2(nBdry.y, -nBdry.x), but need
        // sign
    }

    real Tg = glm::dot(oldPoint.t, tBdry); // component of ray tangent, along boundary

    ReflCurvature<R3D> rcurv_ray
        = OceanToRayCurvature<O3D, R3D>(rcurv, nBdry, org, isTop);

    // LP: Incrementing bounce count moved here
    newPoint.NumTopBnc = oldPoint.NumTopBnc + (int)isTop;
    newPoint.NumBotBnc = oldPoint.NumBotBnc + (1 - (int)isTop);
    newPoint.x         = oldPoint.x;
    newPoint.t = oldPoint.t - FL(2.0) * Th * nBdry_ray; // changing the ray direction

    // Calculate the change in curvature
    // Based on formulas given by Muller, Geoph. J. R.A.S., 79 (1984).

    // just to get c [LP: o.ccpx.real(); also, this comment is wrong, it is also using
    // o.gradc]
    SSPOutputs<R3D> o;
    EvaluateSSP<CFG, O3D, R3D>(
        oldPoint.x, (O3D ? newPoint.t : oldPoint.t), o, org, ssp, iSeg, errState);

    newPoint.c   = o.ccpx.real();
    newPoint.tau = oldPoint.tau;

    if constexpr(R3D) {
#ifdef BHC_MATCH_FORTRAN
        vec3 rayt, rayn1, rayn2, rayt_tilde, rayn1_tilde, rayn2_tilde;
        CalcTangent_Normals(
            oldPoint, o.ccpx.real(), nBdry, rayt, rayn1, rayn2, RL(-1.0)); // incident
        CalcTangent_Normals(
            newPoint, o.ccpx.real(), nBdry, rayt_tilde, rayn1_tilde, rayn2_tilde,
            RL(-1.0)); // reflected

        // printf("point0 (%g,%g,%g) (%g,%g,%g) (%g,%g,%g)\n",
        //     rayt.x, rayt.y, rayt.z, rayn1.x, rayn1.y, rayn1.z, rayn2.x, rayn2.y,
        //     rayn2.z);
        // printf("point1 (%g,%g,%g) (%g,%g,%g) (%g,%g,%g)\n",
        //     rayt_tilde.x, rayt_tilde.y, rayt_tilde.z, rayn1_tilde.x, rayn1_tilde.y,
        //     rayn1_tilde.z, rayn2_tilde.x, rayn2_tilde.y, rayn2_tilde.z);

        // rotation matrix to get surface curvature in and perpendicular to the reflection
        // plane we use only the first two elements of the vectors because we want the
        // projection in the x-y plane
        vec2 t_rot = XYCOMP(rayt);
        t_rot *= RL(1.0) / glm::length(t_rot);
        vec2 n_rot = XYCOMP(rayn2);
        n_rot *= RL(1.0) / glm::length(n_rot);

        mat2x2 RotMat;
        RotMat[0] = t_rot; // LP: not a typo, the Fortran sets the columns
        RotMat[1] = n_rot;

        mat2x2 kappaMat; // LP: not clear why divided by 2 and then multiplied by 2
        kappaMat[0][0] = rcurv_ray.z_xx / FL(2.0);
        kappaMat[1][0] = rcurv_ray.z_xy / FL(2.0);
        kappaMat[0][1] = rcurv_ray.z_xy / FL(2.0);
        kappaMat[1][1] = rcurv_ray.z_yy / FL(2.0);

        // apply the rotation to get the matrix D of curvatures (see Popov 1977 for
        // definition of DMat) DMat = RotMat^T * kappaMat * RotMat, with RotMat
        // anti-symmetric
        mat2x2 DMatTemp = (FL(2.0) * kappaMat) * RotMat;
        mat2x2 DMat     = glm::transpose(RotMat) * DMatTemp;
        // PrintMatrix(DMat, "DMat");

        // normal and tangential derivatives of the sound speed
        real cn1jump = glm::dot(o.gradc, -rayn1_tilde - rayn1);
        real cn2jump = glm::dot(o.gradc, -rayn2_tilde - rayn2);
        real csjump  = -glm::dot(o.gradc, rayt_tilde - rayt);
        // printf("cn1jump cn2jump csjump %g, %g, %g\n", cn1jump, cn2jump, csjump);

        // // not sure if cn2 needs a sign flip also
        // if(isTop){
        //     cn1jump = -cn1jump; // flip sign for top reflection
        //     cn2jump = -cn2jump; // flip sign for top reflection
        // }

        vec3 e1, e2;
        RayNormal(oldPoint.t, oldPoint.phi, oldPoint.c, e1, e2);

        // LP: The routine below modifies newPoint in place, so have to copy first.
        newPoint.p   = oldPoint.p;
        newPoint.q   = oldPoint.q;
        newPoint.phi = oldPoint.phi;
        CurvatureCorrection3D<true>(
            newPoint, DMat, Tg, Th, cn1jump, cn2jump, csjump, rayn1, rayn2, e1, e2);
#else
        ReflectBeam3D(oldPoint, newPoint, nBdry, rcurv_ray, o.gradc);
#endif
    } else {
#ifdef BHC_MATCH_FORTRAN
        // incident unit ray tangent and normal
        VEC23<R3D> rayt = o.ccpx.real() * oldPoint.t; // unit tangent to ray
        VEC23<R3D> rayn = vec2(-rayt.y, rayt.x);      // unit normal  to ray

        // reflected unit ray tangent and normal (the reflected tangent, normal system has
        // a different orientation)
        VEC23<R3D> rayt_tilde = o.ccpx.real() * newPoint.t;         // unit tangent to ray
        VEC23<R3D> rayn_tilde = -vec2(-rayt_tilde.y, rayt_tilde.x); // unit normal  to ray
        // boundary curvature correction
        real rn = FL(2.0) * rcurv_ray.kappa / SQ(o.ccpx.real()) / Th;

        // get the jumps (this could be simplified, e.g. jump in rayt is roughly 2 * Th *
        // nbdry
        real cnjump = -glm::dot(o.gradc, rayn_tilde - rayn);
        real csjump = -glm::dot(o.gradc, rayt_tilde - rayt);

        if(isTop) {
            cnjump = -cnjump; // this is because the (t,n) system of the top boundary has
                              // a different sense to the bottom boundary
            rn = -rn;
        }

        real rm = Tg / Th; // this is tan( alpha ) where alpha is the angle of incidence
        rn += rm * (FL(2.0) * cnjump - rm * csjump) / SQ(o.ccpx.real());
#else
        // Same as in ReflectBeam3D. As the rays stay in a plane, e_1.n = T_g (except for
        // the sign), and u_1 has the length 1 / T_n. So
        //   rn = S_11 = 2 / (c^2 T_n) (c_n T_g^2 + c kappa)
        // The signs of T_n, c_n and kappa depend on whether n points up or down, which
        // cancels out. The formula above is equal to this if n points out of the ocean,
        // and tBdry to larger ranges. This is always true in 2D. But in Nx2D, n points
        // down if the top is curvilinear, and tBdry points to the source if the ray does.
        const real c = o.ccpx.real();
        real kappa   = nBdry_ray.y < RL(0.0) ? -rcurv_ray.kappa : rcurv_ray.kappa;
        real cn      = glm::dot(o.gradc, nBdry_ray);
        real rn      = RL(2.0) * (cn * SQ(c * Tg) + c * kappa) / (CUBE(c) * Th);
#endif

#ifdef BHC_MATCH_FORTRAN
        // In Nx2D, the Fortran version checks the letter for the beam width instead.
        const char curvature = Beam->Type[O3D ? 1 : 2];
#else
        const char curvature = Beam->Type[2];
#endif
        if(curvature == 'D') {
            rn *= FL(2.0);
        } else if(curvature == 'Z') {
            rn = FL(0.0);
        }

        newPoint.p = oldPoint.p + oldPoint.q * rn;
        newPoint.q = oldPoint.q;
    }

    // account for amplitude and phase change

    if(hs.bc == 'R') { // rigid
        newPoint.Amp   = oldPoint.Amp;
        newPoint.Phase = oldPoint.Phase;
    } else if(hs.bc == 'V') { // vacuum
        newPoint.Amp   = oldPoint.Amp;
        newPoint.Phase = oldPoint.Phase + REAL_PI;
    } else if(hs.bc == 'F') { // file
        ReflectionCoef RInt;
        RInt.theta = RadDeg * STD::abs(STD::atan2(Th, Tg)); // angle of incidence
                                                            // (relative to normal to
                                                            // bathymetry)
        if(RInt.theta > FL(90.0))
            RInt.theta = FL(180.0) - RInt.theta; // reflection coefficient is symmetric
                                                 // about 90 degrees
        InterpolateReflectionCoefficient(RInt, rtb, errState);
        newPoint.Amp   = oldPoint.Amp * RInt.r;
        newPoint.Phase = oldPoint.Phase + RInt.phi;
    } else if(hs.bc == 'A' || hs.bc == 'G') { // half-space
        real omega = FL(2.0) * REAL_PI * freq;
        cpx Refl;
#ifdef BHC_MATCH_FORTRAN
        // The Fortran version ignores the shear waves in the halfspace in 3D and Nx2D,
        // and also the density of the water in 3D.
        if constexpr(O3D) {
            const real rho = R3D ? RL(1.0) : o.rho;
            cpx gk         = omega * Tg; // wavenumber in direction parallel to bathymetry
            // MINPOS prevents g95 [LP: gfortran] giving -zero, and wrong branch cut
            cpx gamma1Sq = SQ(omega / o.ccpx.real()) - SQ(gk) - J * REAL_MINPOS;
            cpx gamma2Sq = SQ(omega / hs.cP) - SQ(gk) - J * REAL_MINPOS;
            cpx gamma1   = STD::sqrt(-gamma1Sq);
            cpx gamma2   = STD::sqrt(-gamma2Sq);

            Refl = (hs.rho * gamma1 - rho * gamma2) / (hs.rho * gamma1 + rho * gamma2);

            // printf("%f %f %f %f %f\n", STD::abs(Refl), o.ccpx.real(), hs.cP, rho,
            // hs.rho);
            // LP: Removed this code as it was obviously modified to do nothing
            // (abs(anything) < 0 is always false), and users would likely be
            // unpleasantly surprised if it did do what it was intended to do.
            /*
            if constexpr(R3D) {
                // Hack to make a wall (where the bottom slope is more than 80 degrees) be
                // a perfect reflector
                if(STD::abs(
                       RadDeg
                       * STD::atan2(nBdry.z, glm::length(bhc::vec2(nBdry.x, nBdry.y))))
                   < 0) { // was 60 degrees
                    Refl = FL(1.0);
                }
            }
            */
        } else
#endif
        {
            cpx kx = omega * Tg; // wavenumber in direction parallel      to bathymetry
            cpx kz = omega * Th; // wavenumber in direction perpendicular to bathymetry
                                 // (in ocean)
            // In 3D, the normal may point inward
            if constexpr(O3D) kz = omega * STD::abs(Th);
            cpx kx2 = SQ(kx);

            // notation below is a bit misleading
            // kzS, kzP is really what I called gamma in other codes, and differs by a
            // factor of +/- i
            cpx f, g;
            if(hs.cS.real() > FL(0.0)) {
                cpx kzS2 = kx2 - SQ(omega / hs.cS);
                cpx kzP2 = kx2 - SQ(omega / hs.cP);
                cpx kzS  = STD::sqrt(kzS2);
                cpx kzP  = STD::sqrt(kzP2);
                cpx mu   = hs.rho * SQ(hs.cS);

                cpx y2 = (SQ(kzS2 + kx2) - RL(4.0) * kzS * kzP * kx2) * mu;
                cpx y4 = kzP * (kx2 - kzS2);

                f = SQ(omega) * y4;
                g = y2;
            } else {
                cpx kzP = STD::sqrt(kx2 - SQ(omega / hs.cP));

                // Intel and GFortran compilers return different branches of the SQRT for
                // negative reals LP: looks like this just means we want the positive
                // branch
                if(NearlyZero(kzP.real()) && kzP.imag() < RL(0.0)) kzP = -kzP;
                f = kzP;
                g = hs.rho;
            }

            Refl = -(o.rho * f - J * kz * g) / (o.rho * f + J * kz * g); // complex
                                                                         // reflection
                                                                         // coef.
            /*
            printf("cS cP rho (%g,%g) (%g,%g) %g\n", hs.cS.real(), hs.cS.imag(),
                hs.cP.real(), hs.cP.imag(), hs.rho);
            printf("kx kz f g Refl (%g,%g) (%g,%g) (%g,%g) (%g,%g) (%g,%g)\n",
                kx.real(), kx.imag(), kz.real(), kz.imag(), f.real(), f.imag(),
                g.real(), g.imag(), Refl.real(), Refl.imag());
            */
        }

        if(STD::abs(Refl) < FL(1.0e-5)) { // kill a ray that has lost its energy in
                                          // reflection
            newPoint.Amp   = FL(0.0);
            newPoint.Phase = oldPoint.Phase;
        } else {
            newPoint.Amp   = STD::abs(Refl) * oldPoint.Amp;
            newPoint.Phase = oldPoint.Phase + STD::atan2(Refl.imag(), Refl.real());

#ifndef BHC_MATCH_FORTRAN
            if(Beam->Type[3] == 'S') { // beam displacement
                DisplaceBeam<R3D>(
                    newPoint, hs, o.rho, omega, tBdry, nBdry_ray, o.gradc, Tg,
                    STD::abs(Th), IsCervenyInfl(Beam));
            }
#else
            // The Fortran version ignores this option in 3D. Its formulas ignore the
            // density of the water, shear waves, and the slope of the boundary for the
            // angle. The displacement at the top, and the change of q close to the
            // critical angle have the wrong sign.
            if constexpr(!R3D) {
                // compute beam-displacement Tindle, Eq. (14)
                // needs a correction to beam-width as well ...
                // LP: most of these variables don't exist, likely very old code
                // if(kz2Sq.real() < FL(0.0)){
                //     rhoW = FL(1.0); // density of water
                //     rhoWSq = rhoW * rhoW;
                //     rhoHSSq = rhoHS * rhoHS;
                //     delta = FL(2.0) * gk * rhoW * rhoS * (kz1Sq - kz2Sq) /
                //         (kz1 * i * kz2 *
                //             (-rhoWSq * kz2Sq + rhoHSSq * kz1Sq));
                //     rv[is+1] = rv[is+1] + delta;
                // }

                if(Beam->Type[3] == 'S') { // beam displacement & width change (Seongil's
                                           // version)
                    cpx ch  = oldPoint.c / STD::conj(hs.cP);
                    real co = oldPoint.t.x * oldPoint.c;
                    real si = oldPoint.t.y * oldPoint.c;
                    real ck = omega / oldPoint.c;

                    cpx a    = FL(2.0) * hs.rho * (FL(1.0) - SQ(ch));
                    cpx b    = SQ(co) - SQ(ch);
                    cpx d    = SQ(hs.rho) * SQ(si) + b;
                    cpx sb   = STD::sqrt(b);
                    real cco = SQ(co);
                    real ssi = SQ(si);

                    cpx delta;
                    if(NotNearlyZero(si)) {
                        delta = a * co / si / (ck * sb * d); // Do we need an abs() on
                                                             // this???
                    } else {
                        delta = FL(0.0);
                    }

                    real pdelta = delta.real() / (oldPoint.c / co);
                    // LP: The spacing in the original version of this formula,
                    // the fact that several terms could be factored out to reduce
                    // computation, and the repeated divisons, lead me to believe
                    // that it may not be correct.
                    // Here is the original version with the weird spacing:
                    // ddelta = -a / (ck*sb*d) - a*cco / ssi / (ck*sb*d) + a*cco /
                    // (ck*b*sb*d)
                    //     -a*co / si / (ck*sb*d*d) * (FL(2.0)* SQ(hs.rho)
                    //     *si*co-FL(2.0)*co*si);
                    // Here is a version with things factored better:
                    cpx cksbd  = ck * sb * d;
                    cpx ddelta = a
                        * (cco / (cksbd * b) - (RL(1.0) + (cco / ssi)) / cksbd
                           - FL(2.0) * SQ(co) * (SQ(hs.rho) - RL(1.0)) / (cksbd * d));
                    real rddelta = -ddelta.real();
                    real sddelta = rddelta / STD::abs(rddelta);

                    if constexpr(!O3D) {
                        // next 3 lines have an update by Diana McCammon to allow a
                        // sloping bottom I think the formulas are good, but this won't be
                        // reliable because it doesn't have the logic that tracks crossing
                        // into new segments after the ray displacement.

                        real theta_bot = STD::atan(tBdry.y / tBdry.x); // bottom angle
                        newPoint.x.x   = newPoint.x.x
                            + delta.real() * STD::cos(theta_bot); // range displacement
                        newPoint.x.y = newPoint.x.y
                            + delta.real() * STD::sin(theta_bot); // depth displacement
                    } else {
                        newPoint.x.x = newPoint.x.x + delta.real(); // displacement
                    }
                    newPoint.tau = newPoint.tau + pdelta; // phase change
                    newPoint.q   = newPoint.q
                        + sddelta * rddelta * si * o.ccpx.real()
                            * oldPoint.p; // beam-width
                                          // change
                }
            }
#endif
        }
    } else {
        RunError(errState, BHC_ERR_BOUNDARY_CONDITION_TYPE);
        newPoint.Amp   = NAN;
        newPoint.Phase = NAN;
    }

    // printf("Reflection amp changed from to %g %g\n", oldPoint.Amp, newPoint.Amp);
}

} // namespace bhc
