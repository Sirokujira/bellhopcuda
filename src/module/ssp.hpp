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
#include "../common_setup.hpp"
#include "paramsmodule.hpp"
#include "../curves.hpp"

namespace bhc { namespace module {

template<bool O3D> class SSP : public ParamsModule<O3D> {
public:
    SSP() {}
    virtual ~SSP() {}

    virtual void Init(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp = params.ssp;

        ssp->cMat  = nullptr;
        ssp->czMat = nullptr;
        ssp->Seg.r = nullptr;
        ssp->Seg.x = nullptr;
        ssp->Seg.y = nullptr;
        ssp->Seg.z = nullptr;
    }

    virtual void SetupPre(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp = params.ssp;

        ssp->NPts = 2;
        ssp->z[0] = RL(0.0);
        ssp->z[1] = RL(5000.0);
        // Also needed if the analytic SSP is read, which has no points in the file
        for(int32_t i = 0; i < 2; ++i) SetDefaultPoint(ssp, i);

        ssp->Nr = ssp->Nx = ssp->Ny = 0;
        ssp->Nz                     = ssp->NPts;

        ssp->dirty     = true;
        ssp->rangeInKm = false;
    }

    virtual void Default(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp         = params.ssp;
        params.Bdry->Bot.hs.Depth = ssp->z[1];

        ssp->dirty = true;
        Preprocess(params);
    }

    virtual void Read(
        bhcParams<O3D> &params, LDIFile &ENVFile, HSInfo &RecycledHS) const override
    {
        SSPStructure *ssp     = params.ssp;
        PrintFileEmu &PRTFile = GetInternal(params)->PRTFile;

        int32_t NPts; // LP: ignored
        real Sigma;   // LP: ignored
        LIST(ENVFile);
        ENVFile.Read(NPts);
        ENVFile.Read(Sigma);
        ENVFile.Read(params.Bdry->Bot.hs.Depth);

        if(ssp->Type == 'A') return;

        ssp->NPts = 0;

        while(true) {
            if(ssp->NPts >= MaxSSP) {
                EXTERR("ReadSSP: Number of SSP points exceeds limit");
                return;
            }

            LIST_WARNLINE(ENVFile);
            ENVFile.Read(ssp->z[ssp->NPts]);
            ENVFile.Read(RecycledHS.alphaR);
            ENVFile.Read(RecycledHS.betaR);
            ENVFile.Read(RecycledHS.rho);
            ENVFile.Read(RecycledHS.alphaI);
            ENVFile.Read(RecycledHS.betaI);

            ssp->alphaR[ssp->NPts] = RecycledHS.alphaR;
            ssp->betaR[ssp->NPts]  = RecycledHS.betaR;
            ssp->rho[ssp->NPts]    = RecycledHS.rho;
            ssp->alphaI[ssp->NPts] = RecycledHS.alphaI;
            ssp->betaI[ssp->NPts]  = RecycledHS.betaI;

            ++ssp->NPts;

            // Did we read the last point?
            // LP: FLT_EPSILON is not a typo
            if(std::abs(ssp->z[ssp->NPts - 1] - params.Bdry->Bot.hs.Depth)
               < FL(100.0) * FLT_EPSILON) {
                break;
            }
        }

        ssp->Nz = ssp->NPts;

        if(ssp->Type == 'Q') {
            // read in extra SSP data for 2D
            ssp->rangeInKm = true;

            LDIFile SSPFile(GetInternal(params), GetInternal(params)->FileRoot + ".ssp");
            if(!SSPFile.Good()) {
                PRTFile << "SSPFile = " << GetInternal(params)->FileRoot << ".ssp\n";
                EXTERR("ReadSSP: Unable to open quad SSP file");
            }
            LIST(SSPFile);
            SSPFile.Read(ssp->Nr);
            CheckCount(params, "quad SSP ranges", ssp->Nr, 2);

            AllocateArrays(params);

            LIST(SSPFile);
            SSPFile.Read(ssp->Seg.r, ssp->Nr);

            for(int32_t iz2 = 0; iz2 < ssp->NPts; ++iz2) {
                LIST(SSPFile);
                SSPFile.Read(&ssp->cMat[iz2 * ssp->Nr], ssp->Nr);
            }
        } else if(ssp->Type == 'H') {
            // read in extra SSP data for 3D
            ssp->rangeInKm = true;

            // Read the 3D SSP matrix
            LDIFile SSPFile(GetInternal(params), GetInternal(params)->FileRoot + ".ssp");
            if(!SSPFile.Good()) {
                PRTFile << "SSPFile = " << GetInternal(params)->FileRoot << ".ssp\n";
                EXTERR("ReadSSP: Unable to open hexahedral SSP file");
            }

            // x coordinates
            LIST(SSPFile);
            SSPFile.Read(ssp->Nx);
            CheckCount(params, "hexahedral SSP x coordinates", ssp->Nx, 2);
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.x, ssp->Nx);
            LIST(SSPFile);
            SSPFile.Read(ssp->Seg.x, ssp->Nx);

            // y coordinates
            LIST(SSPFile);
            SSPFile.Read(ssp->Ny);
            CheckCount(params, "hexahedral SSP y coordinates", ssp->Ny, 2);
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.y, ssp->Ny);
            LIST(SSPFile);
            SSPFile.Read(ssp->Seg.y, ssp->Ny);

            // z coordinates
            LIST(SSPFile);
            SSPFile.Read(ssp->Nz);
            CheckCount(params, "hexahedral SSP z coordinates", ssp->Nz, 2);
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.z, ssp->Nz);
            LIST(SSPFile);
            SSPFile.Read(ssp->Seg.z, ssp->Nz);
            ResampleProfile(params);
            SegZToZ(params);

            AllocateArrays(params);

            for(int32_t iz2 = 0; iz2 < ssp->Nz; ++iz2) {
                for(int32_t iy2 = 0; iy2 < ssp->Ny; ++iy2) {
                    LIST(SSPFile);
                    for(int32_t ix2 = 0; ix2 < ssp->Nx; ++ix2) {
                        SSPFile.Read(ssp->cMat[((ix2)*ssp->Ny + iy2) * ssp->Nz + iz2]);
                    }
                }
            }
        }
    }

    virtual void Write(bhcParams<O3D> &params, LDOFile &ENVFile) const override
    {
        SSPStructure *ssp = params.ssp;

        ENVFile << 0 << FL(0.0) << params.Bdry->Bot.hs.Depth;
        ENVFile.write("! NPts (ignored), Sigma (ignored), bot depth\n");

        if(ssp->Type == 'A') return;

        if(ssp->Type == 'Q' || ssp->Type == 'H') {
            // The .ssp file overrides the sound speeds here, but not the densities and
            // attenuations (nor, for quad, the depths), so the whole profile must be
            // written.
            // Reading the profile stops at the bottom depth. For hexahedral, the grid
            // may not end there, so the last point may have to be added or moved.
            const real bot  = params.Bdry->Bot.hs.Depth;
            const bool useZ = ssp->Type == 'Q' || ssp->z[ssp->NPts - 1] == bot;
            int32_t n       = ssp->NPts;
            if(!useZ) {
                while(n > 0 && ssp->z[n - 1] > bot - RL(1e-3)) --n;
            }
            for(int32_t i = 0; i < n; ++i) {
                ENVFile << ssp->z[i];
                ENVFile << ssp->alphaR[i] << ssp->betaR[i];
                ENVFile << ssp->rho[i] << ssp->alphaI[i] << ssp->betaI[i];
                if(i == 0) ENVFile.write("! Sound speeds overridden by .ssp file");
                ENVFile << '\n';
            }
            if(!useZ) {
                const ProfileInterp at(ssp, bot);
                ENVFile << bot;
                ENVFile << at(ssp->alphaR) << at(ssp->betaR);
                ENVFile << at(ssp->rho) << at(ssp->alphaI) << at(ssp->betaI);
                ENVFile << '\n';
            }
        } else {
            for(int32_t i = 0; i < ssp->NPts; ++i) {
                if(i >= 1 && ssp->betaR[i] == ssp->betaR[i - 1]
                   && ssp->rho[i] == ssp->rho[i - 1]
                   && ssp->alphaI[i] == ssp->alphaI[i - 1]
                   && ssp->betaI[i] == ssp->betaI[i - 1]) {
                    ENVFile << ssp->z[i] << ssp->alphaR[i] << '/' << '\n';
                } else {
                    ENVFile << ssp->z[i] << ssp->alphaR[i] << ssp->betaR[i];
                    ENVFile << ssp->rho[i] << ssp->alphaI[i] << ssp->betaI[i] << '\n';
                }
            }
        }

        if(ssp->Type == 'Q') {
            // write out extra SSP data for 2D
            LDOFile SSPFile(GetInternal(params));
            SSPFile.setStyle(
                ssp->NPts * ssp->Nr <= 50 ? LDOFile::Style::WRITTEN_BY_HAND
                                          : LDOFile::Style::MATLAB_OUTPUT);
            SSPFile.open(GetInternal(params)->FileRoot + ".ssp");
            SSPFile << ssp->Nr;
            SSPFile.write("! " BHC_PROGRAMNAME "- quad SSP file for ");
            SSPFile.write(params.Title);
            SSPFile << '\n';
            SSPFile.writescale(ssp->Seg.r, ssp->Nr, RL(0.001));
            SSPFile << '\n';
            SSPFile.write(ssp->cMat, ssp->NPts, ssp->Nr);
            SSPFile.close();
        } else if(ssp->Type == 'H') {
            // write out extra SSP data for 3D
            LDOFile SSPFile(GetInternal(params));
            SSPFile.setStyle(LDOFile::Style::MATLAB_OUTPUT);
            SSPFile.open(GetInternal(params)->FileRoot + ".ssp");

            SSPFile << ssp->Nx;
            SSPFile.write("! " BHC_PROGRAMNAME "- hexahedral SSP file for ");
            SSPFile.write(params.Title);
            SSPFile << '\n';
            SSPFile.writescale(ssp->Seg.x, ssp->Nx, RL(0.001));
            SSPFile << '\n';

            SSPFile << ssp->Ny << '\n';
            SSPFile.writescale(ssp->Seg.y, ssp->Ny, RL(0.001));
            SSPFile << '\n';

            SSPFile << ssp->Nz << '\n';
            SSPFile.write(ssp->Seg.z, ssp->Nz);
            SSPFile << '\n';

            for(int32_t iz2 = 0; iz2 < ssp->Nz; ++iz2) {
                for(int32_t iy2 = 0; iy2 < ssp->Ny; ++iy2) {
                    for(int32_t ix2 = 0; ix2 < ssp->Nx; ++ix2) {
                        SSPFile << ssp->cMat[((ix2)*ssp->Ny + iy2) * ssp->Nz + iz2];
                    }
                    SSPFile << '\n';
                }
            }
            SSPFile.close();
        }
    }

    virtual void SetupPost(bhcParams<O3D> &params) const override
    {
        // Depth of top boundary is taken from first SSP point
        // LP: Must be here, used later in env setup.
        params.Bdry->Top.hs.Depth = params.ssp->z[0];
        // [mbp:] bottom depth should perhaps be set the same way?
    }

    void ExtSetup(
        bhcParams<O3D> &params, int32_t NPts_Nx, int32_t Nr_Ny,
        [[maybe_unused]] int32_t None_Nz) const
    {
        SSPStructure *ssp = params.ssp;
        if constexpr(!O3D) {
            // quad
            ssp->Type = 'Q';
            ssp->Nz   = NPts_Nx;
            ssp->Nr   = Nr_Ny;
        } else {
            // hexahedral
            ssp->Type = 'H';
            ssp->Nx   = NPts_Nx;
            ssp->Ny   = Nr_Ny;
            ssp->Nz   = None_Nz;
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.x, ssp->Nx);
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.y, ssp->Ny);
            trackallocate(params, "hexahedral SSP grid", ssp->Seg.z, ssp->Nz);
        }
        // The profile is also used for the density, so set the new points to the defaults
        if(ssp->Nz > MaxSSP) EXTERR("ssp: Number of SSP points in Z exceeds limit");
        for(int32_t i = ssp->NPts; i < ssp->Nz; ++i) SetDefaultPoint(ssp, i);
        ssp->NPts = ssp->Nz;
        AllocateArrays(params);
        ssp->dirty = true;
    }

    virtual void Validate(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp = params.ssp;

        CheckFinite(params, "Ocean surface depth", params.Bdry->Top.hs.Depth);
        CheckFinite(params, "Ocean bottom depth", params.Bdry->Bot.hs.Depth);
        if(!(params.Bdry->Bot.hs.Depth > params.Bdry->Top.hs.Depth)) {
            EXTERR("Ocean bottom (Bdry->Bot.hs.Depth) must be below the surface "
                   "(Bdry->Top.hs.Depth)");
        }

        switch(ssp->Type) {
        case 'N': break;
        case 'C': break;
        case 'S': break;
        case 'P':
            if constexpr(O3D) {
#ifdef BHC_LIMIT_FEATURES
                EXTERR("PreprocessSSP: PCHIP is not supported in BELLHOP3D in "
                       "3D or Nx2D mode, but can be supported in " BHC_PROGRAMNAME
                       "if you turn off BHC_LIMIT_FEATURES");
#else
                EXTWARN("PreprocessSSP: warning: PCHIP not supported in BELLHOP3D in "
                        "3D or Nx2D mode, but supported in " BHC_PROGRAMNAME);
#endif
            }
            break;
        case 'Q':
            if constexpr(O3D) {
                EXTERR("PreprocessSSP: 2D profile not supported in 3D or Nx2D mode");
            }
            if(ssp->Nr < 2) {
                EXTERR("ssp: Quad: You must have a least two profiles in your 2D SSP "
                       "field\n");
            }
            if(!monotonic(ssp->Seg.r, ssp->Nr)) {
                EXTERR("ssp: Quad: The ranges in the SSP must be monotone increasing");
            }
            break;
        case 'H':
            if constexpr(!O3D) {
                EXTERR("PreprocessSSP: 3D profile not supported in 2D mode");
            }
            if(ssp->Nx < 2 || ssp->Ny < 2 || ssp->Nz < 2) {
                EXTERR("ssp: Hexahedral: You must have at least two points in x, y, z "
                       "directions in your 3D SSP field");
            }
            if(ssp->Nz >= MaxSSP) {
                EXTERR("ssp: Hexahedral: Number of SSP points in Z exceeds limit");
            }
            if(!monotonic(ssp->Seg.x, ssp->Nx)) {
                EXTERR("ssp: Hexahedral: The x coordinates in the SSP must be monotone "
                       "increasing");
            }
            if(!monotonic(ssp->Seg.y, ssp->Ny)) {
                EXTERR("ssp: Hexahedral: The y coordinates in the SSP must be monotone "
                       "increasing");
            }
            if(!monotonic(ssp->Seg.z, ssp->Nz)) {
                EXTERR("ssp: Hexahedral: The z coordinates in the SSP must be monotone "
                       "increasing");
            }
            // The user only fills in Seg.z, but z is checked below
            SegZToZ(params);
            break;
        case 'A': break;
        default: EXTERR("PreprocessSSP: Invalid profile option %c", ssp->Type);
        }

        // Nz is only independent in hexahedral mode
        if(ssp->Type != 'H') ssp->Nz = ssp->NPts;

        if(ssp->NPts > MaxSSP) {
            EXTERR("ReadSSP: Number of SSP points exceeds limit");
        } else if(ssp->NPts < 2) {
            EXTERR("ReadSSP: The SSP must have at least 2 points");
        }
        if(ssp->NPts != ssp->Nz) {
            EXTERR("ssp->Npts / ssp->Nz have not been set up correctly");
        }
        if(!monotonic(ssp->z, ssp->NPts)) {
            EXTERR("PreprocessSSP: The depths in the SSP must be monotone increasing");
        }
        if(ssp->Type == 'Q' || ssp->Type == 'H') {
            const size_t n = (size_t)ssp->Nz
                * (O3D ? (size_t)ssp->Nx * ssp->Ny : (size_t)ssp->Nr);
            for(size_t i = 0; i < n; ++i) CheckSpeed(params, ssp->cMat[i]);
            for(int32_t i = 0; i < ssp->NPts; ++i) {
                CheckNotNegative(params, "SSP: rho", ssp->rho[i]);
                CheckNotNegative(params, "SSP: alphaI", ssp->alphaI[i]);
            }
        } else if(ssp->Type != 'A') {
            for(int32_t i = 0; i < ssp->NPts; ++i) {
                CheckSpeed(params, ssp->alphaR[i]);
                CheckFinite(params, "SSP: betaR", ssp->betaR[i]);
                CheckNotNegative(params, "SSP: rho", ssp->rho[i]);
                CheckNotNegative(params, "SSP: alphaI", ssp->alphaI[i]);
                CheckFinite(params, "SSP: betaI", ssp->betaI[i]);
            }
        }

        if(ssp->z[0] != params.Bdry->Top.hs.Depth) {
            EXTERR("Ocean surface (Bdry->Top.hs.Depth) must be at first SSP depth "
                   "(ssp->z[0])");
        }
        if(std::abs(ssp->z[ssp->NPts - 1] - params.Bdry->Bot.hs.Depth)
           >= FL(100.0) * FLT_EPSILON) {
            // By overriding the z coordinates in hexahedral mode, you can make
            // a SSP which does not end at the bottom. BELLHOP(3D) silently
            // accepts this at the start, but when the rays go outside the SSP
            // box, then an error is thrown.
            EXTWARN("Ocean bottom (Bdry->Bot.hs.Depth) must be at last SSP depth "
                    "(ssp->z[ssp->NPts-1])");
        }
    }

    virtual void Echo(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp     = params.ssp;
        PrintFileEmu &PRTFile = GetInternal(params)->PRTFile;

        PRTFile << "\n  Depth = " << std::setw(10) << std::setprecision(2)
                << params.Bdry->Bot.hs.Depth << "  m\n";

        if(ssp->Type == 'A') {
            PRTFile << "Analytic SSP option\n";
            return;
        }

        switch(ssp->Type) {
        case 'Q':
            PRTFile << "\nSound speed profile from environment file has been overridden "
                       "by .ssp file (quad)\n\n";
            PRTFile << "_________________________________________________________________"
                       "_________\n\n";
            PRTFile << "Using range-dependent sound speed\n";

            PRTFile << "Number of SSP ranges = " << ssp->Nr << "\n";
            PRTFile << "\nProfile ranges (km):\n" << std::setprecision(2);
            for(int32_t i = 0; i < ssp->Nr; ++i) PRTFile << ssp->Seg.r[i] << " ";
            PRTFile << "\n";

            PRTFile << "\nSound speed matrix:\n";
            PRTFile << " Depth (m )     Soundspeed (m/s)\n";
            for(int32_t iz2 = 0; iz2 < ssp->NPts; ++iz2) {
                // PRTFile << "iSeg.z depth = " << std::setprecision(2) << ssp->z[iz2] <<
                // " m\n";
                PRTFile << std::setprecision(2) << ssp->z[iz2] << " ";
                for(int32_t i = 0; i < ssp->Nr; ++i)
                    PRTFile << ssp->cMat[iz2 * ssp->Nr + i] << " ";
                PRTFile << "\n";
            }
            break;
        case 'H':
            PRTFile << "\nSound speed profile from environment file has been overridden "
                       "by .ssp file (hexahedral)\n\n";
            PRTFile << "\nReading sound speed profile from file\n";
            PRTFile << "\nNumber of points in x = " << ssp->Nx << "\n";
            PRTFile << "\nNumber of points in y = " << ssp->Ny << "\n";
            PRTFile << "\nNumber of points in z = " << ssp->Nz << "\n";
            PRTFile << "\n";
            break;
        default:
            PRTFile << "\nSound speed profile:\n";
            PRTFile
                << "      z         alphaR      betaR     rho        alphaI     betaI\n";
            PRTFile
                << "     (m)         (m/s)      (m/s)   (g/cm^3)      (m/s)     (m/s)\n";

            for(int32_t i = 0; i < ssp->NPts; ++i) {
                PRTFile << std::setprecision(2) << ssp->z[i] << " ";
                PRTFile << ssp->alphaR[i] << " ";
                PRTFile << ssp->betaR[i] << " ";
                PRTFile << ssp->rho[i] << " ";
                PRTFile << std::setprecision(4) << ssp->alphaI[i] << " ";
                PRTFile << ssp->betaI[i] << "\n";
            }
        }
    }

    virtual void Preprocess(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp = params.ssp;

        if(ssp->rangeInKm) {
            // convert km to m
            if(ssp->Type == 'Q') {
                ToMeters(ssp->Seg.r, ssp->Nr);
            } else if(ssp->Type == 'H') {
                ToMeters(ssp->Seg.x, ssp->Nx);
                ToMeters(ssp->Seg.y, ssp->Ny);
            }
            ssp->rangeInKm = false;
        }

        if(!ssp->dirty) return;
        ssp->dirty = false;

        if(ssp->Type == 'H') {
            // calculate cz
            for(int32_t iSegxt = 0; iSegxt < ssp->Nx; ++iSegxt) {
                for(int32_t iSegyt = 0; iSegyt < ssp->Ny; ++iSegyt) {
                    for(int32_t iz2 = 1; iz2 < ssp->Nz; ++iz2) {
                        ssp->czMat[((iSegxt)*ssp->Ny + iSegyt) * (ssp->Nz - 1) + iz2 - 1]
                            = (ssp->cMat[((iSegxt)*ssp->Ny + iSegyt) * ssp->Nz + iz2]
                               - ssp->cMat
                                     [((iSegxt)*ssp->Ny + iSegyt) * ssp->Nz + iz2 - 1])
                            / (ssp->Seg.z[iz2] - ssp->Seg.z[iz2 - 1]);
                    }
                }
            }
            SegZToZ(params);
        }

        // For quad and hexahedral, only the imaginary part (the attenuation) is used
        for(int32_t iz = 0; iz < ssp->NPts; ++iz) {
            ssp->c[iz] = crci(
                params, ssp->z[iz], ssp->alphaR[iz], ssp->alphaI[iz], ssp->AttenUnit);

            // compute gradient, cz
            if(iz > 0)
                ssp->cz[iz - 1] = (ssp->c[iz] - ssp->c[iz - 1])
                    / (ssp->z[iz] - ssp->z[iz - 1]);
        }
        // LP: Gradient at last point is uninitialized.
        ssp->cz[ssp->NPts - 1] = cpx(NAN, NAN);

        switch(ssp->Type) {
        case 'N': // N2-linear profile option
            for(int32_t i = 0; i < ssp->NPts; ++i) ssp->n2[i] = FL(1.0) / SQ(ssp->c[i]);

            // compute gradient, n2z
            for(int32_t iz = 1; iz < ssp->NPts; ++iz) {
                ssp->n2z[iz - 1] = (ssp->n2[iz] - ssp->n2[iz - 1])
                    / (ssp->z[iz] - ssp->z[iz - 1]);
            }
            break;
        case 'S': { // Cubic spline profile option
            for(int32_t i = 0; i < ssp->NPts; ++i) ssp->cSpline[0][i] = ssp->c[i];

            // Compute spline coefs
            int32_t iBCBeg = 0;
            int32_t iBCEnd = 0;
            cSpline(
                ssp->z, ssp->cSpline[0], ssp->cSpline[1], ssp->cSpline[2],
                ssp->cSpline[3], ssp->NPts, iBCBeg, iBCEnd, ssp->NPts);
        } break;
        case 'P': // monotone PCHIP ACS profile option
            //                                                               2      3
            // compute coefficients of std cubic polynomial: c0 + c1*x + c2*x + c3*x
            //
            pchip(
                ssp->z, ssp->c, ssp->NPts, ssp->cCoef[0], ssp->cCoef[1], ssp->cCoef[2],
                ssp->cCoef[3], ssp->CSWork[0], ssp->CSWork[1], ssp->CSWork[2],
                ssp->CSWork[3]);
            break;
        case 'Q':
            // calculate cz
            for(int32_t iSegt = 0; iSegt < ssp->Nr; ++iSegt) {
                for(int32_t iz2 = 1; iz2 < ssp->NPts; ++iz2) {
                    real delta_z = ssp->z[iz2] - ssp->z[iz2 - 1];
                    ssp->czMat[(iz2 - 1) * ssp->Nr + iSegt]
                        = (ssp->cMat[iz2 * ssp->Nr + iSegt]
                           - ssp->cMat[(iz2 - 1) * ssp->Nr + iSegt])
                        / delta_z;
                }
            }
            break;
        }
    }

    virtual void Finalize(bhcParams<O3D> &params) const override
    {
        SSPStructure *ssp = params.ssp;

        trackdeallocate(params, ssp->cMat);
        trackdeallocate(params, ssp->czMat);
        trackdeallocate(params, ssp->Seg.r);
        trackdeallocate(params, ssp->Seg.x);
        trackdeallocate(params, ssp->Seg.y);
        trackdeallocate(params, ssp->Seg.z);
    }

private:
    struct ReadPoint {
        real alphaR, betaR, rho, alphaI, betaI;
    };
    static void SetDefaultPoint(SSPStructure *ssp, int32_t i)
    {
        ssp->alphaR[i] = RL(1500.0);
        ssp->alphaI[i] = RL(0.0);
        ssp->rho[i]    = RL(1.0);
        ssp->betaR[i]  = RL(0.0);
        ssp->betaI[i]  = RL(0.0);
    }
    static void CheckSpeed(const bhcParams<O3D> &params, real c)
    {
        CheckFinite(params, "SSP: Sound speed", c);
        if(c <= RL(0.0)) EXTERR("SSP: Sound speed = %g is invalid", c);
    }
    inline void SegZToZ(bhcParams<O3D> &params) const
    {
        SSPStructure *ssp = params.ssp;
        if(ssp->Nz > MaxSSP) {
            EXTERR("SSP: Hexahedral: Number of z coordinates exceeds limit");
        }
        // over-ride the SSP%z values read in from the environmental file with these
        // new values
        for(int32_t iz = 0; iz < ssp->Nz; ++iz) ssp->z[iz] = ssp->Seg.z[iz];
        ssp->NPts = ssp->Nz;
    }
    /**
     * Linear interpolation of the values in the profile. Outside of its depths, it has
     * the values of the first or last point.
     */
    struct ProfileInterp {
        ProfileInterp(const SSPStructure *ssp, real z) : i(0), j(0), w(RL(0.0))
        {
            while(j < ssp->NPts - 1 && ssp->z[j] < z) i = j++;
            const real dz = ssp->z[j] - ssp->z[i];
            if(dz > RL(0.0)) w = bhc::min((z - ssp->z[i]) / dz, RL(1.0));
        }
        real operator()(const real *values) const
        {
            return (RL(1.0) - w) * values[i] + w * values[j];
        }
        int32_t i, j;
        real w;
    };
    /**
     * For hexahedral: the densities and attenuations are only given in the environmental
     * file, but its depths may be different from those of the .ssp file.
     */
    void ResampleProfile(bhcParams<O3D> &params) const
    {
        SSPStructure *ssp = params.ssp;
        if(ssp->Nz > MaxSSP) return; // Error in SegZToZ
        std::vector<ReadPoint> points(ssp->Nz);
        for(int32_t iz = 0; iz < ssp->Nz; ++iz) {
#ifdef BHC_MATCH_FORTRAN
            // The Fortran version only replaces the depths of the points
            const ProfileInterp at(ssp, ssp->z[bhc::min(iz, ssp->NPts - 1)]);
#else
            const ProfileInterp at(ssp, ssp->Seg.z[iz]);
#endif
            points[iz]
                = {at(ssp->alphaR), at(ssp->betaR), at(ssp->rho), at(ssp->alphaI),
                   at(ssp->betaI)};
        }
        for(int32_t iz = 0; iz < ssp->Nz; ++iz) {
            ssp->alphaR[iz] = points[iz].alphaR;
            ssp->betaR[iz]  = points[iz].betaR;
            ssp->rho[iz]    = points[iz].rho;
            ssp->alphaI[iz] = points[iz].alphaI;
            ssp->betaI[iz]  = points[iz].betaI;
        }
    }
    void AllocateArrays(bhcParams<O3D> &params) const
    {
        SSPStructure *ssp = params.ssp;
        if(ssp->Type == 'Q') {
            // quad
            CheckCount(params, "quad SSP depths", ssp->NPts, 2);
            CheckCount(params, "quad SSP ranges", ssp->Nr, 2);
            CheckTotalCount(params, "quad SSP values", ssp->NPts, ssp->Nr);
            trackallocate(params, "quad SSP", ssp->cMat, (size_t)ssp->NPts * ssp->Nr);
            trackallocate(
                params, "quad SSP derivatives", ssp->czMat,
                (size_t)(ssp->NPts - 1) * ssp->Nr);
            trackallocate(params, "quad SSP ranges", ssp->Seg.r, ssp->Nr);
        } else if(ssp->Type == 'H') {
            // hexahedral
            CheckCount(params, "hexahedral SSP x coordinates", ssp->Nx, 2);
            CheckCount(params, "hexahedral SSP y coordinates", ssp->Ny, 2);
            CheckCount(params, "hexahedral SSP z coordinates", ssp->Nz, 2);
            CheckTotalCount(params, "hexahedral SSP values", ssp->Nx, ssp->Ny, ssp->Nz);
            trackallocate(
                params, "hexahedral SSP values", ssp->cMat,
                (size_t)ssp->Nx * ssp->Ny * ssp->Nz);
            trackallocate(
                params, "hexahedral SSP derivatives", ssp->czMat,
                (size_t)ssp->Nx * ssp->Ny * (ssp->Nz - 1));
        }
    }
};

}} // namespace bhc::module
