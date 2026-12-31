# Accuracy of bellhopcxx / bellhopcuda

The physics model in the original `BELLHOP` / `BELLHOP3D` has a number of
properties which make it sensitive to numerical details. For example, moving a
source by 1 cm in a basic test case causes up to about 3 dB differences
throughout the field. As a more extreme example, we created a modified version
of the original `BELLHOP` code which adds random perturbations less than *100
microns* to the position (not even direction!) of each ray after each step.
(Steps are typically on the order of 1 km, so this is a relative error on the
order of 10^-7.) This was chosen because on the one hand, the real-world
uncertainty in the ocean is at a far larger scale, and on the other hand, these
perturbations wreak havoc on `BELLHOP`'s edge case handling (see below). These
tiny perturbations result in up to 40 dB differences in the field, which are
visible when comparing the transmission loss plots by eye.

Of course, `BELLHOP` has been providing useful results to researchers for four
decades now, despite these limitations of its model. We mention this for the
sake of context for the discussion below. Usually in software development, any
mismatch between the program's output and the reference output means the test
has failed and the program has a bug somewhere. In this project, such a mismatch
could be caused by something as subtle as the Fortran compiler emitting a fused
multiply-add instruction where the C++ compiler emitted separate multiply and
add instructions. (In fact, in one case, we confirmed this was the source of a
discrepancy from examining the disassembly, and explicitly added the FMA to the
C++ version.)

But not only is it not realistic to try to reproduce the exact set of floating-
point operations in a different language and compiler to get exactly matching
results--we *want* the set of operations to be different in some cases. For
example, early on in the project, we found a combination of bugs and edge case
conditions--documented in [the readme of our modified Fortran
version](https://github.com/A-New-BellHope/bellhop)--which made it impossible to
parallelize the computation if we wanted to reproduce the original results (with
the bugs). Instead of abandoning the parallelization--which was one of the main
goals of the project--we decided to fix (many of) the bugs and improve the
numerical stability.

Since then, we have been comparing the results of `bellhopcxx` / `bellhopcuda`
to our modified Fortran version, not to the original `BELLHOP` / `BELLHOP3D`.
When we find a discrepancy, we find the failing ray, print out its state as it
travels, find the step where it diverges, and isolate the part of the code
responsible. Of course, if it is a bug in our new code, we fix that. But when it
is a numerical stability / robustness issue, we implement a change in *both*
versions which attempts to make that part of the code more reproducible, and
hopefully then the results start matching again.

We have made a variety of these changes, [documented
here](https://github.com/A-New-BellHope/bellhop), but the most significant set
of changes was to the handling of boundaries. Boundaries are locations in the
ocean, such as a change in SSP or a change in the bathymetry slope, where the
ray may have to recompute its direction to curve. As such, the ray steps forward
until it hits the next boundary in the direction it is traveling, and then
adjusts its direction. Thus, most steps place a ray directly on a boundary--in
other words, almost every step of every ray hits an edge case. Due to
floating-point imprecision, this may actually be slightly in front of or behind
the boundary. This affects the subsequent trajectory in a way which is usually
very small, but can be amplified to large changes later. The original `BELLHOP`
/ `BELLHOP3D` made no attempt to handle stepping to boundaries consistently; our
version handles most boundaries in a fully consistent manner and the remaining
couple in a manner which is perhaps about 99.99% consistent. (Of course, that
means the remaining ~0.01% of rays diverge slightly, potentially causing
results to not match.)

So all of the results discussed here are as compared to [our modified Fortran
version](https://github.com/A-New-BellHope/bellhop), not the original `BELLHOP`
/ `BELLHOP3D`. And when we report results that do not match, these are mostly
either cases where the best methods we were able to come up with still
occasionally diverge, or cases we have not studied in detail. Because of how
many cases do match, it's unlikely that these are just the result of bugs in our
version, though it is possible that there are bugs on codepaths which have been
rarely or never tested.

One final note: We generally compare values, whether ray positions or complex
field values, with a combination of absolute and relative error thresholds.
There is also logic for things such as reordering and getting rid of duplicate
steps in rays, and combining arrivals. However, the criteria are always much
more strict than what would be noticed from simply looking at MATLAB plots of
the outputs.

### Coverage Tests

A set of scripts are provided which generate test environment files (along with
SSP files, bathymetry, etc. as appropriate) for every combination of run type,
influence type, SSP, and dimensionality (about 1500 tests), and for other options
such as the units of the attenuation or the properties of the bottom (about 100
tests). These are primarily for code coverage, rather than testing the
correctness of the physics, and are short to be able to run relatively quickly.
The scripts also test to make sure that any combinations of these settings which
are not supported by `BELLHOP` / `BELLHOP3D` are rejected by our version,
assuming the `BHC_LIMIT_FEATURES` build option was enabled.

`python3 gen_tests.py` generates the tests, and `run_all_gen.sh` runs them (e.g.
`./run_all_gen.sh 4` to run 4 at the same time). They matched on all the coverage
tests before version 1.5.0. Since then, some intentional changes make most results
differ from our Fortran version:

- When a step has to be shortened, the second phase of the step starts from the
  step size of the first phase instead of from the full step size. This changes
  where the rays have their points. In a test with a Munk profile, the ray
  positions were as close to the converged solution as before for most rays, and
  the largest errors were smaller.
- Source X / Y, receiver ranges and receiver bearings are double precision,
  whereas they are single precision in the Fortran version. The positions which
  can't be represented exactly in single precision (e.g. 3.1 km) differ by
  rounding, which is visible where the contributions to the field nearly cancel.
- Some contributions to the field, eigenrays and arrivals are no longer lost:
  - For beams `G` and `B`: those of rays which travel back toward the source, at
    receiver ranges where a step of the ray ends, e.g. at a node of the
    bathymetry.
  - For beams `g`, `b`, `R` and `C`: everything at the first receiver range. (So if
    there was only one receiver range, the field was zero.) Also, these beams
    assumed that the receiver ranges are equally spaced.
  - For beams `R` and `C`: the first step of each ray, and for `C` also the step
    which goes past the last receiver range.
- In 2D and Nx2D, our Fortran version has these errors:
  - Simple Gaussian beams (`S`) assume that all steps of a ray have the maximum length, so
    the level depends on the step size. The phase is off by 90 degrees. Rays which travel
    back toward the source have no influence. A line source is treated like a point
    source.
  - In incoherent and semi-coherent runs with beams `S`, `C` and `R`, the level depends on
    how much the beams overlap. In the test below, it is 8 to 13 dB too low, and more if
    there are more beams.
  - For beams `R`, the image from the bottom (if there are 3 images) is at the wrong
    ranges. The components `V` and `H` are wrong near the surface and bottom, as the
    directions of the images are not taken into account.
  - For beams `R` and `C` with the option `W` for the beam width (WKB), the phase is off
    by 45 degrees or more, and the beams are infinitely wide, so the field is wrong by
    75 % or more even without any reflections. In Nx2D, this option is not implemented
    (the field is zero or NaN). With our version, these beams have the same initial
    curvature (with a wrong cosine corrected, and limited where the sound speed is
    constant) and the same width as with the option `M`.
  - With the option `C` for the beam width, the width changes along the ray, but this is
    ignored within each step, and the first step has no influence.
  - If a ray reaches a caustic in the middle of a step, the phase changes due to previous
    reflections are ignored in the rest of this step. (Not for beams `R` and `C`.)
  - In 2D, the interpolated normals of a curvilinear boundary are not used if its type
    has two letters (`CS` or `CL`). In Nx2D, the option for the change of the curvature
    at reflections (`D` or `Z`) is read from the letter for the beam width.
- In 3D and Nx2D, shear waves in the bottom (and in ice above the water) are taken into
  account like in 2D. Our Fortran version ignores them. In 3D, it also ignores the density
  of the water.
- In an irregular receiver grid (option `I`), each receiver range has its own depth. In
  our Fortran version, this only works for beams `G` and `B` in 2D and Nx2D. The other
  beams, and all beams in 3D, use the first depth for all receivers. Also, it sorts the
  depths, so the receivers can't e.g. follow the bottom up and down.
- Eigenrays and arrivals which are too far away from the receiver to matter are left out.
  (In our Fortran version, all rays are eigenrays in 3D with beams `b`.) The amplitudes of
  arrivals at negative receiver ranges are no longer NaN.
- In 3D, each step of a ray with beams `G` and `B` contributes to the receivers between
  the vertical planes through its start and end which are perpendicular to the ray. In our
  Fortran version, it contributes to the receivers which are at the same range from the
  source as the step. If the ray travels sideways relative to the direction from the
  source, these receivers may be far ahead of or behind the ray. For example, with the
  bathymetry of `test/in/Weymouth3D`, some eigenrays end up to 345 m away from a receiver
  at a range of 300 m. Also, rays passing close to the source contribute twice or not at
  all to the receivers there.
- If a boundary is curvilinear, the directions of its normals are more accurate if the
  nodes are not equally spaced. Also, a 2D boundary from a file continues horizontally
  beyond its ends. In our Fortran version, rays are reflected there as if the boundary had
  half the slope of its first or last segment.
- If a boundary is curvilinear, rays still hit its straight segments, but are reflected
  with an interpolated normal. In our Fortran version, rays at very small angles to the
  segment can travel out of the ocean after this, and are lost. (For example, with nodes
  every 100 m on a circle with a radius of 10 km, this happens up to about 0.6 degrees.)
  In these cases, we use the normal of the segment instead.
- Rays which are almost parallel to the surface or bottom are no longer lost or stuck if
  they are slightly outside, or exactly at the boundary, due to rounding. In single
  precision (`BHC_USE_FLOATS`), this could affect more than 10 % of the rays within about
  a degree of a boundary which they follow over many reflections.
- In 3D and Nx2D, each cell of the surface and bottom consists of two triangles. If the
  source is exactly above or below the edge between them (the diagonal of the cell,
  including its ends, which are nodes), our Fortran version uses the same triangle for all
  rays until the end of their first step, also for those which travel to the other side. We
  use the triangle on the side to which the ray travels.
- In 3D, if two arrivals are combined into one, their mean azimuth angles are correct if
  they are on both sides of 180 degrees. In our Fortran version, the mean of e.g. 175 and
  -180 degrees is close to 0. (Arrivals are only combined with one thread.)
- If the last ray angle is the first one plus 360°, it is removed, even if the difference
  is slightly less than 360° due to rounding. Our Fortran version counts this beam twice.
- If the source beam pattern (`.sbp`) doesn't cover the angles of all rays, the level of
  its first or last angle is used outside. The Fortran version extrapolates the amplitude
  linearly, so it can become large, or negative, in which case the rays are lost.
- In 3D, the amplitude is proportional to the square root of the sound speeds at the
  source and at the receiver, as in 2D and in the exact solution. The Fortran version uses
  the sound speed at the receiver instead, so the pressure is too high or low by the
  square root of the ratio of the two (e.g. 1 % from 1500 to 1530 m/s).
- The displacement of beams which are reflected at a halfspace (option `S`, the seventh
  letter of the run type) is the derivative of the phase of the reflection coefficient.
  This also works in 3D, where the Fortran version ignores the option. In 2D and Nx2D, the
  Fortran version has these errors:
  - It ignores the density of the water and the shear waves.
  - The displacement has the wrong sign at the surface, and its effect on the size of the
    beam has the wrong sign close to the critical angle.
  - The angle is relative to the horizontal, even if the boundary slopes.
  - The field may be NaN.
  - The displacement itself counts as a step along the ray. With ray-centered beams, this
    adds contributions to receivers which may be far away from the ray.
  - If the displacement makes neighboring rays cross, the phase is wrong by 180 degrees.
  - Rays are lost if they are displaced below a bottom which becomes shallower.
- In 2D, the SSP is extrapolated if a boundary is outside of it, as in 3D and Nx2D.
  Otherwise, rays would get stuck there. (For the bottom, there is only a warning if the
  depths are different.)
- For hexahedral SSPs, the densities and attenuations in the environmental file are
  interpolated to the depths of the `.ssp` file. The Fortran version uses those of the
  first point for the first depth etc., even if the depths are different, and doesn't set
  them if the `.ssp` file has more depths.
- The size and shape of the beams match the distances between neighboring rays. (The
  paths of the rays only change if a boundary is curvilinear.) Our Fortran version has
  these errors when rays are reflected, or the gradient of the sound speed changes:
  - In 3D, it mixes up the two directions normal to the ray, and loses the sign of the
    angle by which the ray normals are rotated. This has no effect if the ray stays in a
    vertical plane. But even then, each reflection rotates the beam by up to about 0.01
    radians, because tiny numerical errors are amplified. Also, it does not take into
    account on which side of the ray a receiver is, which matters if the beam is not
    aligned with the ray normals.
  - In Nx2D, the effect of the gradient on reflections has the wrong sign if the ray
    travels back toward the source, or if the surface is curvilinear. Changes of the
    gradient in X and Y are ignored.
  - If a boundary is curvilinear, it uses the curvature at a node, instead of the one
    where the ray is reflected. In Nx2D, the curvature is also wrong if the boundary
    slopes, except for rays along X or Y. The interpolated normals are not of length 1,
    so each reflection makes the ray a little slower.
  - The mixed derivatives of the sound speed are missing for hexahedral SSPs.

Build with `-DBHC_MATCH_FORTRAN=ON` to undo these changes, then all the coverage
tests match. This is only meant for finding bugs by comparing to the Fortran
version, as its results are less accurate (see below).

### Exact Solutions

If the sound speed is constant, and the ocean has a flat bottom or is a wedge with
certain angles, the exact field is a sum over image sources. `test/accuracy.cpp`
compares our results to it. These are the rms errors of the complex field (relative
to its rms value) for 5000 m deep water at 10 Hz with a rigid bottom and receivers up
to 25 km, and for a 30 degree wedge at 50 Hz with receivers up to 3 km. They depend
on the number of beams, frequency etc., so this mostly shows how the types of beams
compare:

| Beams                        | Flat 2D, Nx2D | Flat 3D | Wedge 2D | Wedge 3D |
|------------------------------|--------------:|--------:|---------:|---------:|
| `G` hat, Cartesian           |          11 % |    11 % |      7 % |      4 % |
| `B` Gaussian, Cartesian      |          12 % |    13 % |     12 % |      5 % |
| `g` hat, ray-centered        |         0.6 % |     1 % |    0.1 % |      4 % |
| `b` Gaussian, ray-centered   |           3 % |     6 % |      3 % |      4 % |
| `R` Cerveny, ray-centered    |           3 % |         |          |          |
| `C` Cerveny, Cartesian       |          12 % |         |          |          |
| `S` simple Gaussian          |          20 % |         |     14 % |          |

With `BHC_MATCH_FORTRAN`, the errors over the flat bottom are 44 % or more for `g`, `b`,
`R` and `C`, because the field at the first receiver range is missing. In the 2D wedge,
they are 80 % for `G` and `B` (all the receivers in this test are at nodes of the
bathymetry) and 13 % for `g` and `b`, and in the 3D wedge, they are 16 % to 59 %.

There are some known weaknesses, which are the same in the Fortran version:

- Simple Gaussian beams (`S`) spread as if the sound speed was constant, and their wave
  fronts are plane. So they need more beams than the other types. In the test above, the
  error is 8 % with 1600 beams instead of 400.
- Cerveny beams (`R` and `C`) need `Beam->Nimage = 3` close to the bottom. (This was used
  for the table above. With the default of only one image, the errors are 10 % and 29 %.)
  The table is for the beam width option `M`. The errors are similar with `F`, `W` and `C`.

### OALIB MATLAB Tests

Dr. Porter provided a set of test cases with the Acoustics Toolbox. We have
run these test cases in all three dimensionalities and all run types, where possible.
Test cases that do not involve Bellhop are not considered here. The results are plotted 
in MATLAB and compared visually across three versions, OALIB 2024, bellhopcxx, and bellhopcuda.

In 2D, all run types match very well visually. In 3D there is one case where shallow angles
from reflections off a seamount lead to sufficient numerical differences that the results do not match.

The full comparison files are available externally 
[here](https://drive.google.com/file/d/1Zutv8WRyhSAXvqsJ2-jKeZPwTjNaoPXg)