# bellhopcxx / bellhopcuda - C++/CUDA port of BELLHOP / BELLHOP3D underwater acoustics simulator
# Copyright (C) 2021-2023 The Regents of the University of California
# Marine Physical Lab at Scripps Oceanography, c/o Jules Jaffe, jjaffe@ucsd.edu
# Based on BELLHOP / BELLHOP3D, which is Copyright (C) 1983-2022 Michael B. Porter
# 
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.
# 
# This program is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE. See the GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License along with
# this program. If not, see <https://www.gnu.org/licenses/>.

cmake_minimum_required(VERSION 3.15)
cmake_policy(SET CMP0091 NEW) # MSVC runtime static library / DLL selection

option(BHC_DEBUG "Enable debugging features, reduces performance" OFF)
# option(BHC_PROF  "Enable profiling features" OFF)
if(BHC_DEBUG)# OR BHC_PROF)
    set(BUILD_TYPE_INTERNAL RelWithDebInfo) # don't use Debug
else()
    set(BUILD_TYPE_INTERNAL Release)
endif()
set(CMAKE_BUILD_TYPE ${BUILD_TYPE_INTERNAL})
# Only allow Visual Studio to generate the correct build type (not default to Debug).
# This is a cache variable, so leave it alone when another project includes this one
# with add_subdirectory(): it would change that project's configurations too.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(CMAKE_CONFIGURATION_TYPES ${CMAKE_BUILD_TYPE} CACHE STRING "" FORCE)
endif()

project(bellhoptoplevel LANGUAGES NONE)

option(BHC_GIT_SUBMODULE "Check out missing git submodules (glm) during configure" ON)

# glm is a git submodule. A plain "git clone" (without --recursive) leaves glm/
# empty, and the build then fails much later with a confusing
# "'glm/common.hpp' file not found" error from every translation unit. Detect
# that here and either fix it automatically or explain exactly what to run.
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/glm/glm/common.hpp")
    if(BHC_GIT_SUBMODULE AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
        find_package(Git QUIET)
        if(GIT_FOUND)
            message(STATUS "glm submodule not checked out, running git submodule update --init --recursive")
            execute_process(
                COMMAND "${GIT_EXECUTABLE}" submodule update --init --recursive
                WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                RESULT_VARIABLE bhc_submodule_result
            )
            if(NOT bhc_submodule_result EQUAL 0)
                message(FATAL_ERROR "git submodule update --init --recursive failed "
                "(exit code ${bhc_submodule_result}). Please run it manually in "
                "${CMAKE_CURRENT_SOURCE_DIR} and re-run CMake.")
            endif()
        endif()
    endif()
endif()
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/glm/glm/common.hpp")
    message(FATAL_ERROR "The glm submodule is missing: ${CMAKE_CURRENT_SOURCE_DIR}/glm is "
    "empty. bellhopcxx/bellhopcuda needs it for <glm/common.hpp>. Run\n"
    "    git submodule update --init --recursive\n"
    "in ${CMAKE_CURRENT_SOURCE_DIR}, then re-run CMake. (Clone with "
    "\"git clone --recursive\" to get it up front.)")
endif()

option(BHC_ENABLE_CUDA "Build CUDA version in addition to C++ version" ON)
set(BHC_CUDA_ARCHITECTURES "native" CACHE STRING
    "GPU architectures to build CUDA code for, e.g. \"70\" or \"75;86\", or \"native\" for the GPUs in this system")

option(BHC_BUILD_EXAMPLES "Build example programs. Requires 2D, 3D, Nx2D all enabled" ON)
option(BHC_LIMIT_FEATURES "Limit bellhopcxx/bellhopcuda to only features supported by BELLHOP/BELLHOP3D" OFF)
option(BHC_USE_FLOATS  "Perform all floating-point arithmetic as 32-bit" OFF)
option(BHC_MATCH_FORTRAN "Undo changes which make results differ from the Fortran version, for testing" OFF)

option(BHC_DIM_ENABLE_2D   "Enable 2D runs" ON)
option(BHC_DIM_ENABLE_3D   "Enable 3D runs" ON)
option(BHC_DIM_ENABLE_NX2D "Enable Nx2D runs" ON)

option(BHC_RUN_ENABLE_TL        "Enable TL runs        (Beam->RunType[0] == 'C' or 'S' or 'I')" ON)
option(BHC_RUN_ENABLE_EIGENRAYS "Enable eigenrays runs (Beam->RunType[0] == 'E')"               ON)
option(BHC_RUN_ENABLE_ARRIVALS  "Enable arrivals runs  (Beam->RunType[0] == 'A' or 'a')"        ON)

option(BHC_INFL_ENABLE_CERVENY_RAYCEN "Enable Cerveny     ray-centered influence (Beam->Type[0] == 'R')" ON)
option(BHC_INFL_ENABLE_CERVENY_CART   "Enable Cerveny     Cartesian    influence (Beam->Type[0] == 'C')" ON)
option(BHC_INFL_ENABLE_GEOM_RAYCEN    "Enable geometrical ray-centered influence (Beam->Type[0] == 'g' hat, 'b' Gaussian)" ON)
option(BHC_INFL_ENABLE_GEOM_CART      "Enable geometrical Cartesian    influence (Beam->Type[0] == 'G' hat, 'B' Gaussian)" ON)
option(BHC_INFL_ENABLE_SGB            "Enable simple Gaussian beams    influence (Beam->Type[0] == 'S')" ON)

option(BHC_SSP_ENABLE_N2LINEAR   "Enable N2-linear     1D SSP (ssp->Type == 'N')" ON)
option(BHC_SSP_ENABLE_CLINEAR    "Enable C-linear      1D SSP (ssp->Type == 'C')" ON)
option(BHC_SSP_ENABLE_CUBIC      "Enable cubic spline  1D SSP (ssp->Type == 'S')" ON)
option(BHC_SSP_ENABLE_PCHIP      "Enable PCHIP         1D SSP (ssp->Type == 'P')" ON)
option(BHC_SSP_ENABLE_QUAD       "Enable quadrilateral 2D SSP (ssp->Type == 'Q')" ON)
option(BHC_SSP_ENABLE_HEXAHEDRAL "Enable hexahedral    3D SSP (ssp->Type == 'H')" ON)
option(BHC_SSP_ENABLE_ANALYTIC   "Enable analytic   2D/3D SSP (ssp->Type == 'A')" ON)

add_subdirectory(config)
