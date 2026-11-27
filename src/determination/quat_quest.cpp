// =============================================================================
//  ADCS-1 :: src/determination/quat_quest.cpp
//  RECONSTRUCTED Quat_QUEST(b1,b2,r1,r2) -- see include/adcs/determination.hpp
//  and docs/quest.md.  The body is the inline QUEST core of quest_main.m
//  (PDR Appendix 8.1, lines 12-13 and 36-57), statement for statement.
// =============================================================================
#include "adcs/determination.hpp"

#include <cmath>

namespace adcs {

using ml::Mat;

Mat Quat_QUEST(const Mat& b1, const Mat& b2, const Mat& r1, const Mat& r2) {
    // a1=0.5;  a2=0.5;            (quest_main.m lines 12-13: equal weights)
    const double a1 = 0.5;
    const double a2 = 0.5;

    // B = (a1*b1*r1')+(a2*b2*r2'); %Attitude covariance matrix
    //   Wahba's "attitude profile" matrix B = sum a_i b_i r_i'.
    Mat B = (a1 * b1 * ml::t(r1)) + (a2 * b2 * ml::t(r2));
    // I=[1,0,0;0,1,0;0,0,1];
    Mat I(3, 3, {1, 0, 0,
                 0, 1, 0,
                 0, 0, 1});
    // z = [B(2,3)-B(3,2);B(3,1)-B(1,3);B(1,2)-B(2,1)];
    Mat z = Mat::col({B(2, 3) - B(3, 2), B(3, 1) - B(1, 3), B(1, 2) - B(2, 1)});
    // S=B+B';
    Mat S = B + ml::t(B);
    // X=det(S)*inv(S);     -> adjugate of S (valid when S is invertible)
    Mat X = ml::det(S) * ml::inv(S);
    // k=trace(X);          -> trace(adj S)
    double k = ml::trace(X);
    // mz=z(1)^2+z(2)^2+z(3)^2;   -> z'z
    double mz = std::pow(z(1), 2) + std::pow(z(2), 2) + std::pow(z(3), 2);
    // v2 = k-2*((trace(B))^2)-mz;                          -> -(a+b)
    double v2 = k - 2 * (std::pow(ml::trace(B), 2)) - mz;
    // v3 = z'*S*z+det(S);                                  ->  c
    double v3 = (ml::t(z) * S * z).scalar() + ml::det(S);
    // v4 = k*(-(trace(B)^2)-mz)+trace(B)^4+(trace(B)^2)*mz+trace(B)*(z'*S*z+det(S))-z'*S*S*z;
    //                                                      ->  ab + cs - d
    double v4 = k * (-(std::pow(ml::trace(B), 2)) - mz) + std::pow(ml::trace(B), 4) +
                (std::pow(ml::trace(B), 2)) * mz + ml::trace(B) * ((ml::t(z) * S * z).scalar() + ml::det(S)) -
                (ml::t(z) * S * S * z).scalar();

    // max=1;   (MATLAB name `max` shadows the builtin; renamed max_ here)
    //   Newton start at lambda = 1 = a1 + a2 (lambda_max <= sum of weights,
    //   with equality for noise-free data), so 10 iterations are plenty.
    double max_ = 1;
    // for i=1:10   -- fixed count, no convergence test (kept)
    for (int i = 1; i <= 10; ++i) {
        // f = (max^4)+v2*(max^2)-v3*(max)+v4;
        double f = (std::pow(max_, 4)) + v2 * (std::pow(max_, 2)) - v3 * (max_) + v4;
        // df = 4*(max^3)+2*v2*max-v3;
        double df = 4 * (std::pow(max_, 3)) + 2 * v2 * max_ - v3;
        // max=max-(f/df);
        max_ = max_ - (f / df);
    }
    // rho = max + trace(B);
    double rho = max_ + ml::trace(B);
    // p=det(rho*I-S)*inv(rho*I-S);    -> adj(rho I - S)
    Mat p = ml::det(rho * I - S) * ml::inv(rho * I - S);
    // l=p*z;
    Mat l = p * z;
    // q1 = [l(1);l(2);l(3);det(rho*I-S)];
    Mat q1 = Mat::col({l(1), l(2), l(3), ml::det(rho * I - S)});
    // q = q1/norm(q1);                    %Optimum Quaternion
    Mat q = q1 / ml::norm(q1);
    return q;
}

}  // namespace adcs
