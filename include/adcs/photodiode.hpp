// =============================================================================
//  ADCS-1 :: photodiode.hpp
// -----------------------------------------------------------------------------
//  Coarse Sun Sensor (Photodiode) Celestial-Sphere Coverage Analysis
//  Ported verbatim from Team Anant's PDR_Second_Draft_ADCS.pdf, Appendix 8.4:
//    - matlab_original/AEtoXYZ.m
//    - matlab_original/XYZtoAE.m
//    - matlab_original/SS_fov.m
//    - matlab_original/photodiode_coverage_main.m
//
//  ROLE IN THE ADCS
//  ----------------
//  CubeSat size and power budgets prevent mounting enough fine sun sensors to
//  cover all 4*pi steradians.  Team Anant's satellite therefore carries 14
//  surface-mounted coarse sun-sensor photodiodes (Silonex SLCD-61N8, PDR
//  Section 3.1.1) distributed across all six CubeSat faces.  A single
//  photodiode only measures one cosine component of the sun direction; at least
//  three illuminated photodiodes are required to reconstruct a full 3D sun
//  vector for attitude determination (QUEST / Murrell MEKF).
//
//  This module evaluates how many of the 14 photodiodes simultaneously see each
//  candidate sun direction on the celestial sphere for a given photodiode
//  full field-of-view cone angle h [deg], allowing the team to verify full-sky
//  coverage and inspect any regions with fewer than 3 visible sensors.
//
//  CONVENTIONS & UNITS
//  -------------------
//  * Angles (azimuth A, elevation E, field-of-view h): degrees.
//  * Spherical-to-Cartesian mapping (body frame):
//        x = cosd(E) * cosd(A)
//        y = cosd(E) * sind(A)
//        z = sind(E)
//    Azimuth A in [-180, 180] deg measured from +X toward +Y;
//    Elevation E in [-90, 90] deg measured from the XY plane toward +Z.
//  * All matrices use adcs::ml::Mat with 1-based MATLAB indexing.
// =============================================================================
#pragma once

#include <cstddef>
#include <string>

#include "adcs/matlab_shim.hpp"

namespace adcs {

// -----------------------------------------------------------------------------
// AEtoXYZ
//   Ports: matlab_original/AEtoXYZ.m (PDR Appendix 8.4.2, p. 63)
//     function Photo = AEtoXYZ(P)
//
//   Converts an N x 2 matrix P of photodiode (or celestial) pointing directions
//   given in [Azimuth_deg, Elevation_deg] into an N x 3 matrix of unit
//   Cartesian direction vectors [x, y, z] in the satellite body frame.
//
//   ADCS role: transforms the 14 photodiode mounting angles (table Po) from
//   mechanical azimuth/elevation specs into 3D boresight unit vectors so their
//   angular separation from sun vectors can be computed via dot products.
// -----------------------------------------------------------------------------
ml::Mat AEtoXYZ(const ml::Mat& P);

// -----------------------------------------------------------------------------
// XYZtoAE
//   Ports: matlab_original/XYZtoAE.m (PDR Appendix 8.4.2, pp. 62-63)
//     function [X2] = XYZtoAE(M, v)
//
//   Converts the first v rows of an N x 3 Cartesian direction matrix M into a
//   v x 2 matrix X2 = [azimuth_deg, elevation_deg] using the original script's
//   explicit atand + quadrant-fix formulas and zero-vector guard.
//
//   ADCS role: projects classified 3D celestial-sphere directions back onto a
//   2D azimuth-vs-elevation coverage map for plotting.
//
//   ORIGINAL QUIRKS preserved:
//     1. Returns a single v x 2 matrix X2 = [x2, y2], whereas the original
//        main script calls `[To1x, To1y] = XYZtoAE(T1, iter)` (which would
//        throw "Too many output arguments" in MATLAB).  Callers take columns
//        1 and 2 of the returned matrix.
//     2. Rows equal to [0, 0, 0] are explicitly mapped to (0, 0) deg (creating
//        a spurious origin point on plots of masked matrices T1..T4).
//     3. Poles (0, 0, +/-1) have M(i,1)==0 and M(i,2)==0 (not < 0), so azimuth
//        is assigned +90 deg rather than 0 deg, and elevation uses
//        atand((+/-1)/0) = +/-90 deg via IEEE-754 signed infinity.
//     4. (-x, 0, z) with x > 0 maps to azimuth -180 deg rather than +180 deg.
// -----------------------------------------------------------------------------
ml::Mat XYZtoAE(const ml::Mat& M, std::size_t v);

// -----------------------------------------------------------------------------
// SS_fov
//   Ports: matlab_original/SS_fov.m (PDR Appendix 8.4.2, p. 64)
//     function Tally = SS_fov(A, B, h)
//
//   For every candidate celestial-sphere direction A(i,:) (dim x 3), counts how
//   many photodiode boresight vectors B(j,:) (num x 3) lie within half-angle
//   h/2 [deg] (i.e. cosine of angle between A(i,:) and B(j,:) satisfies
//   cosd(h/2) <= cos <= 1).
//   Returns a dim x 4 matrix Tally whose columns are [x, y, z, count].
//
//   ADCS role: evaluates sun-sensor redundancy across the entire sky so the
//   team can verify that at least 3 photodiodes illuminate almost everywhere
//   and no blind spots (0 visible diodes) exist.
//
//   ORIGINAL QUIRK preserved:
//     The upper check `(cos_ <= 1.0)` can occasionally reject an exact boresight
//     match if floating-point rounding produces `val/mag == 1.0 + eps`.
// -----------------------------------------------------------------------------
ml::Mat SS_fov(const ml::Mat& A, const ml::Mat& B, double h);

// -----------------------------------------------------------------------------
// default_photodiode_angles_Po
//   Ports: matlab_original/photodiode_coverage_main.m lines 10-25
//
//   Returns the exact 14 x 2 matrix Po of [azimuth_deg, elevation_deg] from
//   the Appendix 8.4.1 listing.
//
//   ORIGINAL QUIRK preserved:
//     Compared to the PDR Section 3.1.1 table (p. 7), every non-polar elevation
//     has the opposite sign (-15/+30 in code vs +15/-30 in table), and the two
//     +/-Y side diodes at +/-116 deg in the table appear as +/-126 deg in Po.
// -----------------------------------------------------------------------------
ml::Mat default_photodiode_angles_Po();

// -----------------------------------------------------------------------------
// celestial_sphere_directions
//   Substitute generator for the undefined workspace matrix `M` (N x 3) in
//   matlab_original/photodiode_coverage_main.m.
//
//   PDR Reference [2] cites Max Tegmark's equal-area icosahedron pixelisation
//   (ApJ Lett. 470, L81-L84, 1996), whose MATLAB/C output matrix M was not
//   included in the library.  This function implements a geodesic icosahedron
//   subdivision (dividing each icosahedron edge into `resolution` segments and
//   projecting vertices radially onto the unit sphere), producing exactly
//   N = 10 * resolution^2 + 2 unique unit vectors in an N x 3 Mat.
//
//   Note: radial geodesic subdivision is a documented substitute for Tegmark's
//   equal-area tangent-plane projection.  To run with the team's exact M, pass
//   a CSV file to load_directions_csv().
// -----------------------------------------------------------------------------
ml::Mat celestial_sphere_directions(int resolution);

// -----------------------------------------------------------------------------
// load_directions_csv
//   Loads an N x 3 matrix of Cartesian celestial-sphere directions [x, y, z]
//   from a comma-separated file (automatically skipping an optional non-numeric
//   header row and blank lines).  Allows dropping in the team's original M
//   matrix from Tegmark's pixelisation tool.
// -----------------------------------------------------------------------------
ml::Mat load_directions_csv(const std::string& path);

}  // namespace adcs
