// =============================================================================
//  ADCS-1 :: determination.hpp
// -----------------------------------------------------------------------------
//  Attitude DETERMINATION building blocks shared by the ported scripts.
//
//  Right now this is a single function, Quat_QUEST, because that is the only
//  determination routine that the PDR listings CALL without giving its source:
//
//      murrell_mekf.m, line 67:   q=Quat_QUEST(b1_meas,b2_meas,r1,r2);
//
//  The QUEST algorithm itself is printed in full -- inline, not as a function --
//  in quest_main.m (PDR Appendix 8.1, lines 36-57).  apps/quest_main.cpp keeps
//  that inline copy line for line; Quat_QUEST below is the same code factored
//  out so the MEKF can be initialised with it.  See docs/quest.md.
//
//  Conventions: see env_dynamics.hpp (scalar-last quaternion, q(4) = scalar;
//  attitude_matrix(q) maps INERTIAL -> BODY, b = A(q) r).
// =============================================================================
#pragma once

#include "adcs/matlab_shim.hpp"

namespace adcs {

// -----------------------------------------------------------------------------
//  Quat_QUEST  --  RECONSTRUCTED (the team's Quat_QUEST.m is not in the library)
// -----------------------------------------------------------------------------
//  WHAT IT DOES
//    Solves Wahba's problem for exactly TWO vector observations with QUEST
//    (Shuster's QUaternion ESTimator) and returns the optimal attitude
//    quaternion q (4x1, scalar-last, unit norm) such that
//          b_i  ~=  attitude_matrix(q) * r_i ,   i = 1,2
//    i.e. q rotates the INERTIAL (ECI) frame into the BODY frame.
//
//  ARGUMENTS (argument order of the MEKF call site, murrell_mekf.m line 67)
//    b1 : 3x1 first  body-frame measurement   (MEKF: magnetometer, unit)
//    b2 : 3x1 second body-frame measurement   (MEKF: sun sensor,   unit)
//    r1 : 3x1 first  reference (ECI) vector   (MEKF: model field,  unit)
//    r2 : 3x1 second reference (ECI) vector   (MEKF: sun ephemeris,unit)
//    Inputs are used as given (NOT re-normalised here) -- exactly like the
//    inline code, which normalises before it builds B.
//
//  WHY QUEST (and not TRIAD / SVD / q-method)
//    The PDR (section 4) groups the options into matrix methods (TRIAD,
//    Markley SVD, FOAM) and quaternion methods (Davenport q-method, QUEST,
//    ESOQ, ESOQ2) and picks the quaternion family because it is "computationally
//    less demanding and almost as robust as SVD".  Within that family QUEST
//    replaces Davenport's 4x4 eigen-decomposition by a few Newton iterations
//    on the scalar characteristic polynomial (cheap on an OBC), and, unlike
//    TRIAD, it WEIGHTS both observations (a1, a2) instead of trusting the
//    first vector completely.  Its output is directly a quaternion, which is
//    the state the MEKF needs for initialisation.
//
//  WHAT IS PORTED -- the algorithm is quest_main.m lines 12-13 and 36-57:
//      a1=0.5;  a2=0.5;
//      B = (a1*b1*r1')+(a2*b2*r2'); %Attitude covariance matrix
//      I=[1,0,0;0,1,0;0,0,1];
//      z = [B(2,3)-B(3,2);B(3,1)-B(1,3);B(1,2)-B(2,1)];
//      S=B+B';
//      X=det(S)*inv(S);                 % adj(S) for invertible S
//      k=trace(X);                      % trace(adj S)
//      mz=z(1)^2+z(2)^2+z(3)^2;         % z'z
//      v2 = k-2*((trace(B))^2)-mz;      % = -(a+b)        (PDR notation)
//      v3 = z'*S*z+det(S);              % =  c
//      v4 = k*(-(trace(B)^2)-mz)+trace(B)^4+(trace(B)^2)*mz
//           +trace(B)*(z'*S*z+det(S))-z'*S*S*z;   % = ab + cs - d
//      max=1;                           % Newton start: lambda0 = a1+a2 = 1
//      for i=1:10
//          f = (max^4)+v2*(max^2)-v3*(max)+v4;
//          df = 4*(max^3)+2*v2*max-v3;
//          max=max-(f/df);
//      end
//      rho = max + trace(B);
//      p=det(rho*I-S)*inv(rho*I-S);     % adj(rho*I - S)
//      l=p*z;
//      q1 = [l(1);l(2);l(3);det(rho*I-S)];
//      q = q1/norm(q1);                 %Optimum Quaternion
//    Same constants, same 10 fixed Newton iterations (no convergence test),
//    same adjugate-via-det*inv construction, same variable names.
//    `max` is called `max_` here: the MATLAB variable shadows the builtin
//    max() -- harmless in the script, but it is not a legal/clear C++ name.
//
//  RECONSTRUCTION NOTE
//    Weights a1 = a2 = 0.5 are taken from quest_main.m lines 12-13 (the only
//    QUEST in the PDR).  Whether the lost Quat_QUEST.m used other weights is
//    unknown; the MEKF only uses it once, at T==1, to initialise q.
//
//  UNITS: dimensionless (unit vectors in, unit quaternion out).
//  SINGULARITIES (kept, not handled -- like the MATLAB): if S or rho*I-S is
//  singular, det*inv produces Inf/NaN (MATLAB would warn and do the same).
// -----------------------------------------------------------------------------
ml::Mat Quat_QUEST(const ml::Mat& b1, const ml::Mat& b2, const ml::Mat& r1, const ml::Mat& r2);

}  // namespace adcs
