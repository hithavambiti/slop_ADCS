// =============================================================================
//  ADCS-1 :: matlab_shim.hpp
// -----------------------------------------------------------------------------
//  A deliberately tiny "MATLAB semantics in C++" layer.
//
//  WHY THIS FILE EXISTS
//  --------------------
//  The goal of ADCS-1 is a *faithful* port of Team Anant's MATLAB ADCS code
//  (QUEST, Murrell MEKF, w x B detumbling, photodiode coverage, OP plotting).
//  The rule was "do not clean anything up, implement the same algorithms".
//  The cheapest way to honour that rule is to make the C++ read like the
//  MATLAB, line for line.  So instead of pulling in Eigen (not installed on
//  the dev box, and it would push us toward idiomatic rewrites), this header
//  gives us exactly the MATLAB primitives the original scripts touch:
//
//    * Mat            - dense double matrix, column vectors are N x 1 Mats.
//                       Indexing operator()(r,c) / operator()(i) is 1-BASED,
//                       exactly like MATLAB, so `q(4)` in MATLAB is `q(4)` here.
//    * eye/zeros      - same as MATLAB.
//    * +,-,*,'        - matrix algebra.  t(A) is A'.
//    * times(A,B)     - element-wise A.*B
//    * inv/det/trace  - LU with partial pivoting (that is what MATLAB uses).
//    * mrdivide(A,B)  - MATLAB's A/B  ==  A*inv(B) solved via LU (no explicit inv).
//    * norm/dot/cross - vector versions.
//    * hcat/vcat      - [A,B] and [A;B] block building.
//    * acosd/atand/cosd/sind - degree trig.
//    * matlab_std     - MATLAB std() (N-1 normalisation, std of 1 sample = 0).
//    * MatlabRand     - bit-exact MATLAB default `rand` stream
//                       (Mersenne Twister mt19937ar seeded 5489, 53-bit doubles
//                       built exactly like MATLAB / genrand_res53).  With the
//                       default stream the first rand() is 0.8147236863931789,
//                       same as a fresh MATLAB session.
//    * Grow / GrowCols - MATLAB's "assign past the end and the array grows,
//                       zero-filled" behaviour, which the original scripts rely
//                       on everywhere (theta(t)=..., B_eci(:,count)=..., etc.).
//    * tic/toc        - wall clock, like MATLAB.
//
//  Everything is header-only, C++17, no dependencies.
// =============================================================================
#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace adcs {
namespace ml {

constexpr double pi = 3.14159265358979323846;

// -----------------------------------------------------------------------------
//  Mat : dense, column-major (MATLAB storage order), 1-based accessors.
// -----------------------------------------------------------------------------
class Mat {
public:
    Mat() = default;
    Mat(std::size_t r, std::size_t c, double v = 0.0) : r_(r), c_(c), d_(r * c, v) {}

    // Row-major initializer, the way you would type it in MATLAB:
    //   Mat A(2,2,{1,2,
    //              3,4});
    Mat(std::size_t r, std::size_t c, std::initializer_list<double> rowMajor) : r_(r), c_(c), d_(r * c, 0.0) {
        if (rowMajor.size() != r * c) throw std::invalid_argument("Mat init: wrong element count");
        std::size_t k = 0;
        for (double v : rowMajor) { d_[(k % c) * r + (k / c)] = v; ++k; }
    }

    // Column vector from a list:  Mat v = col({1,2,3});
    static Mat col(std::initializer_list<double> v) {
        Mat m(v.size(), 1);
        std::size_t k = 0;
        for (double x : v) m.d_[k++] = x;
        return m;
    }

    std::size_t rows() const { return r_; }
    std::size_t cols() const { return c_; }
    std::size_t numel() const { return d_.size(); }
    bool empty() const { return d_.empty(); }

    // 1-based (MATLAB) access ---------------------------------------------
    double& operator()(std::size_t r, std::size_t c) { return d_[(c - 1) * r_ + (r - 1)]; }
    double operator()(std::size_t r, std::size_t c) const { return d_[(c - 1) * r_ + (r - 1)]; }
    // Linear (column-major) 1-based access, so v(3) works on vectors.
    double& operator()(std::size_t i) { return d_[i - 1]; }
    double operator()(std::size_t i) const { return d_[i - 1]; }

    // 0-based raw access for library internals.
    double& at0(std::size_t r, std::size_t c) { return d_[c * r_ + r]; }
    double at0(std::size_t r, std::size_t c) const { return d_[c * r_ + r]; }
    std::vector<double>& raw() { return d_; }
    const std::vector<double>& raw() const { return d_; }

    // A(:,j)  (1-based)
    Mat colv(std::size_t j) const {
        Mat out(r_, 1);
        for (std::size_t i = 0; i < r_; ++i) out.d_[i] = at0(i, j - 1);
        return out;
    }
    // A(i,:)  (1-based)
    Mat rowv(std::size_t i) const {
        Mat out(1, c_);
        for (std::size_t j = 0; j < c_; ++j) out.d_[j] = at0(i - 1, j);
        return out;
    }
    // A(r0:r1, c0:c1)  (1-based, inclusive)
    Mat block(std::size_t r0, std::size_t r1, std::size_t c0, std::size_t c1) const {
        Mat out(r1 - r0 + 1, c1 - c0 + 1);
        for (std::size_t j = c0; j <= c1; ++j)
            for (std::size_t i = r0; i <= r1; ++i) out(i - r0 + 1, j - c0 + 1) = (*this)(i, j);
        return out;
    }
    // A(r0:..., c0:...) = B  (1-based)
    void setBlock(std::size_t r0, std::size_t c0, const Mat& B) {
        for (std::size_t j = 1; j <= B.cols(); ++j)
            for (std::size_t i = 1; i <= B.rows(); ++i) (*this)(r0 + i - 1, c0 + j - 1) = B(i, j);
    }
    void setCol(std::size_t j, const Mat& v) {
        for (std::size_t i = 1; i <= r_; ++i) (*this)(i, j) = v(i);
    }

    // arithmetic --------------------------------------------------------------
    Mat& operator+=(const Mat& o) { chk(o); for (std::size_t k = 0; k < d_.size(); ++k) d_[k] += o.d_[k]; return *this; }
    Mat& operator-=(const Mat& o) { chk(o); for (std::size_t k = 0; k < d_.size(); ++k) d_[k] -= o.d_[k]; return *this; }
    Mat& operator*=(double s) { for (double& x : d_) x *= s; return *this; }
    Mat& operator/=(double s) { for (double& x : d_) x /= s; return *this; }

    // A 1x1 Mat behaves like a scalar in MATLAB (e.g. z'*S*z).
    double scalar() const {
        if (d_.size() != 1) throw std::logic_error("Mat::scalar on non-1x1");
        return d_[0];
    }

private:
    void chk(const Mat& o) const {
        if (o.r_ != r_ || o.c_ != c_) throw std::invalid_argument("Mat: dimension mismatch");
    }
    std::size_t r_ = 0, c_ = 0;
    std::vector<double> d_;
};

inline Mat operator+(Mat a, const Mat& b) { return a += b; }
inline Mat operator-(Mat a, const Mat& b) { return a -= b; }
inline Mat operator-(Mat a) { for (double& x : a.raw()) x = -x; return a; }
inline Mat operator*(Mat a, double s) { return a *= s; }
inline Mat operator*(double s, Mat a) { return a *= s; }
inline Mat operator/(Mat a, double s) { return a /= s; }
// scalar + matrix (MATLAB broadcasting of a scalar)
inline Mat operator+(Mat a, double s) { for (double& x : a.raw()) x += s; return a; }
inline Mat operator-(Mat a, double s) { for (double& x : a.raw()) x -= s; return a; }

inline Mat operator*(const Mat& a, const Mat& b) {
    // A 1x1 operand acts as a scalar, like MATLAB.
    if (a.numel() == 1 && !(b.numel() == 1)) return b * a.raw()[0];
    if (b.numel() == 1 && !(a.numel() == 1)) return a * b.raw()[0];
    if (a.cols() != b.rows()) throw std::invalid_argument("Mat*: inner dimensions must agree");
    Mat c(a.rows(), b.cols());
    for (std::size_t j = 0; j < b.cols(); ++j)
        for (std::size_t k = 0; k < a.cols(); ++k) {
            const double bkj = b.at0(k, j);
            if (bkj == 0.0) continue;
            for (std::size_t i = 0; i < a.rows(); ++i) c.at0(i, j) += a.at0(i, k) * bkj;
        }
    return c;
}

// A'  (real transpose)
inline Mat t(const Mat& a) {
    Mat o(a.cols(), a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) o.at0(j, i) = a.at0(i, j);
    return o;
}

// A.*B
inline Mat times(const Mat& a, const Mat& b) {
    if (a.rows() != b.rows() || a.cols() != b.cols()) throw std::invalid_argument("times: dimension mismatch");
    Mat o = a;
    for (std::size_t k = 0; k < o.numel(); ++k) o.raw()[k] *= b.raw()[k];
    return o;
}

inline Mat eye(std::size_t n) { Mat I(n, n); for (std::size_t i = 1; i <= n; ++i) I(i, i) = 1.0; return I; }
inline Mat eye(std::size_t r, std::size_t c) { Mat I(r, c); for (std::size_t i = 1; i <= std::min(r, c); ++i) I(i, i) = 1.0; return I; }
inline Mat zeros(std::size_t n) { return Mat(n, n); }
inline Mat zeros(std::size_t r, std::size_t c) { return Mat(r, c); }

// [A, B]
inline Mat hcat(const Mat& a, const Mat& b) {
    if (a.rows() != b.rows()) throw std::invalid_argument("hcat: rows differ");
    Mat o(a.rows(), a.cols() + b.cols());
    o.setBlock(1, 1, a);
    o.setBlock(1, a.cols() + 1, b);
    return o;
}
// [A; B]
inline Mat vcat(const Mat& a, const Mat& b) {
    if (a.cols() != b.cols()) throw std::invalid_argument("vcat: cols differ");
    Mat o(a.rows() + b.rows(), a.cols());
    o.setBlock(1, 1, a);
    o.setBlock(a.rows() + 1, 1, b);
    return o;
}

inline double trace(const Mat& a) { double s = 0; for (std::size_t i = 1; i <= std::min(a.rows(), a.cols()); ++i) s += a(i, i); return s; }

// --- LU with partial pivoting (LAPACK dgetrf style, which is what MATLAB uses)
struct LU {
    Mat lu;
    std::vector<std::size_t> piv;
    int sign = 1;
    bool singular = false;
    explicit LU(const Mat& a) : lu(a), piv(a.rows()) {
        if (a.rows() != a.cols()) throw std::invalid_argument("LU: matrix must be square");
        const std::size_t n = a.rows();
        for (std::size_t i = 0; i < n; ++i) piv[i] = i;
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t p = k;
            double mx = std::fabs(lu.at0(k, k));
            for (std::size_t i = k + 1; i < n; ++i)
                if (std::fabs(lu.at0(i, k)) > mx) { mx = std::fabs(lu.at0(i, k)); p = i; }
            if (mx == 0.0) { singular = true; continue; }
            if (p != k) {
                for (std::size_t j = 0; j < n; ++j) std::swap(lu.at0(k, j), lu.at0(p, j));
                std::swap(piv[k], piv[p]);
                sign = -sign;
            }
            for (std::size_t i = k + 1; i < n; ++i) {
                lu.at0(i, k) /= lu.at0(k, k);
                const double l = lu.at0(i, k);
                for (std::size_t j = k + 1; j < n; ++j) lu.at0(i, j) -= l * lu.at0(k, j);
            }
        }
    }
    double det() const {
        double d = sign;
        for (std::size_t i = 0; i < lu.rows(); ++i) d *= lu.at0(i, i);
        return d;
    }
    // Solve A X = B
    Mat solve(const Mat& b) const {
        const std::size_t n = lu.rows();
        Mat x(n, b.cols());
        for (std::size_t c = 0; c < b.cols(); ++c) {
            std::vector<double> y(n);
            for (std::size_t i = 0; i < n; ++i) {
                double s = b.at0(piv[i], c);
                for (std::size_t j = 0; j < i; ++j) s -= lu.at0(i, j) * y[j];
                y[i] = s;
            }
            for (std::size_t ii = n; ii-- > 0;) {
                double s = y[ii];
                for (std::size_t j = ii + 1; j < n; ++j) s -= lu.at0(ii, j) * x.at0(j, c);
                x.at0(ii, c) = s / lu.at0(ii, ii);  // singular -> Inf/NaN, like MATLAB (+warning there)
            }
        }
        return x;
    }
};

inline double det(const Mat& a) { return LU(a).det(); }
inline Mat inv(const Mat& a) { return LU(a).solve(eye(a.rows())); }
// MATLAB A\B
inline Mat mldivide(const Mat& a, const Mat& b) { return LU(a).solve(b); }
// MATLAB A/B  ==  (B'\A')'
inline Mat mrdivide(const Mat& a, const Mat& b) { return t(LU(t(b)).solve(t(a))); }

// Vector 2-norm (MATLAB norm(v) on a vector).
inline double norm(const Mat& v) {
    if (!(v.rows() == 1 || v.cols() == 1)) throw std::invalid_argument("norm: only vector norm implemented");
    double s = 0; for (double x : v.raw()) s += x * x; return std::sqrt(s);
}
inline double dot(const Mat& a, const Mat& b) {
    if (a.numel() != b.numel()) throw std::invalid_argument("dot: length mismatch");
    double s = 0; for (std::size_t k = 0; k < a.numel(); ++k) s += a.raw()[k] * b.raw()[k]; return s;
}
// cross(a,b) for 3-vectors; output has the shape of `a` (MATLAB keeps orientation).
inline Mat cross(const Mat& a, const Mat& b) {
    if (a.numel() != 3 || b.numel() != 3) throw std::invalid_argument("cross: need 3-vectors");
    Mat o(a.rows(), a.cols());
    o(1) = a(2) * b(3) - a(3) * b(2);
    o(2) = a(3) * b(1) - a(1) * b(3);
    o(3) = a(1) * b(2) - a(2) * b(1);
    return o;
}

// --- degree trig, exactly like MATLAB's *d functions -------------------------
inline double acosd(double x) { return std::acos(x) * 180.0 / pi; }
inline double asind(double x) { return std::asin(x) * 180.0 / pi; }
inline double atand(double x) { return std::atan(x) * 180.0 / pi; }
inline double atan2d(double y, double x) { return std::atan2(y, x) * 180.0 / pi; }
// cosd/sind: MATLAB returns exact 0 for odd multiples of 90 / multiples of 180.
inline double cosd(double x) {
    double r = std::fmod(x, 360.0);
    if (std::fmod(std::fabs(r), 180.0) == 90.0) return 0.0;
    return std::cos(x * pi / 180.0);
}
inline double sind(double x) {
    double r = std::fmod(x, 360.0);
    if (std::fmod(std::fabs(r), 180.0) == 0.0) return 0.0;
    return std::sin(x * pi / 180.0);
}
// MATLAB sign(): -1, 0, +1 (sign(0) == 0).
inline double sign(double x) { return (x > 0) - (x < 0); }
// MATLAB mod for doubles (result has the sign of the divisor).
inline double mod(double a, double m) { if (m == 0) return a; double r = std::fmod(a, m); if (r != 0 && ((r < 0) != (m < 0))) r += m; return r; }

// MATLAB std(x) for a vector: normalised by N-1; std of a single sample is 0.
inline double matlab_std(const std::vector<double>& x) {
    const std::size_t n = x.size();
    if (n <= 1) return 0.0;
    double mu = 0; for (double v : x) mu += v; mu /= double(n);
    double s = 0; for (double v : x) s += (v - mu) * (v - mu);
    return std::sqrt(s / double(n - 1));
}

// -----------------------------------------------------------------------------
//  MatlabRand : bit-exact MATLAB default `rand` (rng('default') == twister, 0).
//  MATLAB's seed 0 maps to the reference mt19937ar init_genrand(5489).
//  Doubles: genrand_res53 -> (a*67108864 + b) / 9007199254740992 with
//  a = u32>>5, b = u32>>6.  This is also what NumPy's legacy RandomState uses,
//  which is how the 0.8147236863931789 first draw is cross-checked.
// -----------------------------------------------------------------------------
class MatlabRand {
public:
    explicit MatlabRand(std::uint32_t seed = 5489u) { init(seed); }
    void init(std::uint32_t s) {
        mt_[0] = s;
        for (mti_ = 1; mti_ < N; ++mti_)
            mt_[mti_] = (1812433253u * (mt_[mti_ - 1] ^ (mt_[mti_ - 1] >> 30)) + std::uint32_t(mti_));
    }
    // MATLAB rng(seed,'twister'): seed 0 is special-cased to 5489.
    void rng(std::uint32_t matlabSeed) { init(matlabSeed == 0 ? 5489u : matlabSeed); }
    std::uint32_t u32() {
        static const std::uint32_t mag01[2] = {0x0u, 0x9908b0dfu};
        std::uint32_t y;
        if (mti_ >= N) {
            int kk;
            for (kk = 0; kk < N - M; ++kk) {
                y = (mt_[kk] & UPPER) | (mt_[kk + 1] & LOWER);
                mt_[kk] = mt_[kk + M] ^ (y >> 1) ^ mag01[y & 0x1u];
            }
            for (; kk < N - 1; ++kk) {
                y = (mt_[kk] & UPPER) | (mt_[kk + 1] & LOWER);
                mt_[kk] = mt_[kk + (M - N)] ^ (y >> 1) ^ mag01[y & 0x1u];
            }
            y = (mt_[N - 1] & UPPER) | (mt_[0] & LOWER);
            mt_[N - 1] = mt_[M - 1] ^ (y >> 1) ^ mag01[y & 0x1u];
            mti_ = 0;
        }
        y = mt_[mti_++];
        y ^= (y >> 11);
        y ^= (y << 7) & 0x9d2c5680u;
        y ^= (y << 15) & 0xefc60000u;
        y ^= (y >> 18);
        return y;
    }
    double operator()() {
        const std::uint32_t a = u32() >> 5, b = u32() >> 6;
        return (a * 67108864.0 + b) * (1.0 / 9007199254740992.0);
    }

private:
    static constexpr int N = 624, M = 397;
    static constexpr std::uint32_t UPPER = 0x80000000u, LOWER = 0x7fffffffu;
    std::uint32_t mt_[N];
    int mti_ = N + 1;
};

// NOTE: always call it qualified, `ml::rand()`: an unqualified `rand()` after
// `using namespace adcs::ml;` is ambiguous with C's ::rand from <cstdlib>.
// The one global stream, so `rand()` in ported code behaves like MATLAB's
// global `rand` (every call advances the same stream, in program order).
inline MatlabRand& global_rng() { static MatlabRand r; return r; }
inline double rand() { return global_rng()(); }

// -----------------------------------------------------------------------------
//  Grow : MATLAB row vector that grows (zero-filled) when you write past the
//  end, e.g.  theta(t) = ...;   1-based.
// -----------------------------------------------------------------------------
class Grow {
public:
    double& operator()(std::size_t i) {
        if (i == 0) throw std::out_of_range("Grow: MATLAB indices start at 1");
        if (i > v_.size()) v_.resize(i, 0.0);
        return v_[i - 1];
    }
    double operator()(std::size_t i) const { return v_.at(i - 1); }
    std::size_t size() const { return v_.size(); }
    const std::vector<double>& vec() const { return v_; }
    std::vector<double>& vec() { return v_; }

private:
    std::vector<double> v_;
};

// -----------------------------------------------------------------------------
//  GrowCols : MATLAB R x N matrix where columns are assigned past the end,
//  e.g.  B_eci(:,count) = ... ;  q(:,count+1) = ... ;   1-based.
//  Reading a column that was never written returns zeros (like MATLAB, provided
//  the array has grown that far); reading beyond the end throws (MATLAB errors).
// -----------------------------------------------------------------------------
class GrowCols {
public:
    explicit GrowCols(std::size_t rows = 3) : rows_(rows) {}
    void set(std::size_t j, const Mat& v) {
        if (v.numel() != rows_) throw std::invalid_argument("GrowCols::set: wrong column length");
        grow(j);
        for (std::size_t i = 0; i < rows_; ++i) d_[(j - 1) * rows_ + i] = v.raw()[i];
    }
    double& operator()(std::size_t i, std::size_t j) { grow(j); return d_[(j - 1) * rows_ + (i - 1)]; }
    double operator()(std::size_t i, std::size_t j) const {
        if (j == 0 || j > cols()) throw std::out_of_range("GrowCols: index exceeds matrix dimensions");
        return d_[(j - 1) * rows_ + (i - 1)];
    }
    Mat get(std::size_t j) const {
        if (j == 0 || j > cols()) throw std::out_of_range("GrowCols: index exceeds matrix dimensions");
        Mat v(rows_, 1);
        for (std::size_t i = 0; i < rows_; ++i) v.raw()[i] = d_[(j - 1) * rows_ + i];
        return v;
    }
    std::size_t rows() const { return rows_; }
    std::size_t cols() const { return rows_ ? d_.size() / rows_ : 0; }

private:
    void grow(std::size_t j) {
        if (j == 0) throw std::out_of_range("GrowCols: MATLAB indices start at 1");
        if (j > cols()) d_.resize(j * rows_, 0.0);
    }
    std::size_t rows_;
    std::vector<double> d_;
};

// -----------------------------------------------------------------------------
//  tic / toc
// -----------------------------------------------------------------------------
inline std::chrono::steady_clock::time_point& tic_point() { static auto t0 = std::chrono::steady_clock::now(); return t0; }
inline void tic() { tic_point() = std::chrono::steady_clock::now(); }
inline double toc() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tic_point()).count(); }

// -----------------------------------------------------------------------------
//  Tiny CSV writer used instead of MATLAB `plot` (see docs/PLOTTING.md):
//  every figure the MATLAB script would draw is written as a CSV so it can be
//  plotted with gnuplot / Python / Excel / MATLAB itself.
// -----------------------------------------------------------------------------
inline void write_csv(const std::string& path, const std::vector<std::string>& header,
                      const std::vector<const std::vector<double>*>& columns) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("write_csv: cannot open " + path);
    f << std::setprecision(17);
    for (std::size_t c = 0; c < header.size(); ++c) f << (c ? "," : "") << header[c];
    f << "\n";
    std::size_t n = 0;
    for (auto* c : columns) n = std::max(n, c->size());
    for (std::size_t r = 0; r < n; ++r) {
        for (std::size_t c = 0; c < columns.size(); ++c) {
            if (c) f << ",";
            if (r < columns[c]->size()) f << (*columns[c])[r];
        }
        f << "\n";
    }
}

}  // namespace ml
}  // namespace adcs
