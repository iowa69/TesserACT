// The steps of the route solver (route_solution.h) that take nearly all of its time in large knots: the Cholesky decomposition
// of a matrix, the solution of its two triangles, and the product of a symmetric matrix with a vector. The plain loops add up
// one number at a time, and each addition waits for the one before it. Here four numbers of the result are worked on side by
// side. Every single number is still made by the same operations in the same order, so the results are the same to the last bit
// (tests/test_exact_cholesky.cpp compares them with the plain loops). That holds as long as a * b - c stays two operations
// (-ffp-contract=off, see the Makefile).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

namespace ts {
namespace exact {

constexpr size_t kTile = 4;

// Four numbers that are worked on at once. A compiler without this extension gets four plain ones.
#if defined(__GNUC__) || defined(__clang__)
struct Four {
    typedef double Two __attribute__((vector_size(16)));
    Two a, b;
    static Four at(const double* p) { Four x; std::memcpy(&x.a, p, sizeof x.a); std::memcpy(&x.b, p + 2, sizeof x.b); return x; }
    void to(double* p) const { std::memcpy(p, &a, sizeof a); std::memcpy(p + 2, &b, sizeof b); }
    void less(double f, const Four& y) { const Two g = {f, f}; a -= g * y.a; b -= g * y.b; }
    void more(double f, const Four& y) { const Two g = {f, f}; a += g * y.a; b += g * y.b; }
};
#else
struct Four {
    double v[4];
    static Four at(const double* p) { Four x; for (int i = 0; i < 4; ++i) x.v[i] = p[i]; return x; }
    void to(double* p) const { for (int i = 0; i < 4; ++i) p[i] = v[i]; }
    void less(double f, const Four& y) { for (int i = 0; i < 4; ++i) v[i] -= f * y.v[i]; }
    void more(double f, const Four& y) { for (int i = 0; i < 4; ++i) v[i] += f * y.v[i]; }
};
#endif

// The lower triangle of a symmetric matrix, and after decompose() its Cholesky triangle, in the same half of the memory of a
// square. Strip s is the rows 4s ... 4s + 3; in it the four numbers of one column lie side by side, column after column.
class Lower {
public:
    // The numbers have to be written anew after this, all of them.
    void resize(size_t n) {
        n_ = n;
        strips_ = (n + kTile - 1) / kTile;
        if (v_.size() < start(strips_)) v_.resize(start(strips_));
        for (size_t i = n; i < kTile * strips_; ++i) for (size_t j = 0; j < kTile * strips_; ++j) if (j <= i) at(i, j) = 0;       // rows that fill up the last strip
    }
    double& at(size_t i, size_t j) { return v_[start(i / kTile) + kTile * j + i % kTile]; }                    // j <= i
    double at(size_t i, size_t j) const { return v_[start(i / kTile) + kTile * j + i % kTile]; }

    // False: not positive definite, and the numbers are of no use. The plain loops: for every column j, d = a[j][j] - the sum
    // over k < j of a[j][k]^2, L[j][j] = sqrt(d), and for every i > j L[i][j] = (a[i][j] - the sum over k < j of
    // a[i][k] * a[j][k]) * (1 / L[j][j]), k always upwards. Here four columns and four rows are one tile.
    //
    // Zeros at the beginning of a row stay zeros in L (a walk that shares no piece with the walks before it), and to take a zero
    // away changes no number: every strip begins with its first tile that holds something else.
    bool decompose() {
        first_.resize(strips_);
        for (size_t s = 0; s < strips_; ++s) {
            const double* const p = v_.data() + start(s);
            const double* const end = p + kTile * kTile * s;
            first_[s] = static_cast<size_t>(std::find_if(p, end, [](double x) { return x != 0; }) - p) / (kTile * kTile);
        }
        double id[kTile];
        for (size_t t = 0; t < strips_; ++t) {
            const double* const left = v_.data() + start(t);
            const size_t before = kTile * t;                                                // columns that are done
            for (size_t s = t; s < strips_; ++s) {
                if (first_[s] > t) continue;
                double* const strip = v_.data() + start(s);
                double* const tile = strip + kTile * before;                                // a column of the tile: four numbers
                if (s == t) for (size_t c = 1; c < kTile; ++c) for (size_t r = 0; r < c; ++r) tile[kTile * c + r] = 0;
                Four x0 = Four::at(tile), x1 = Four::at(tile + kTile), x2 = Four::at(tile + 2 * kTile), x3 = Four::at(tile + 3 * kTile);
                for (size_t k = kTile * std::max(first_[s], first_[t]); k < before; ++k) {
                    const Four y = Four::at(strip + kTile * k);
                    const double* const f = left + kTile * k;
                    x0.less(f[0], y);
                    x1.less(f[1], y);
                    x2.less(f[2], y);
                    x3.less(f[3], y);
                }
                x0.to(tile);
                x1.to(tile + kTile);
                x2.to(tile + 2 * kTile);
                x3.to(tile + 3 * kTile);
                const double* const top = left + kTile * before;                            // the tile on the diagonal
                for (size_t c = 0; c < kTile && before + c < n_; ++c) {
                    double* const x = tile + kTile * c;
                    const size_t from = s == t ? c : 0;
                    for (size_t k = 0; k < c; ++k) for (size_t r = from; r < kTile; ++r) x[r] -= tile[kTile * k + r] * top[kTile * k + c];
                    if (s == t) {
                        if (!(x[c] > 1e-12)) return false;
                        x[c] = std::sqrt(x[c]);
                        id[c] = 1 / x[c];
                    }
                    for (size_t r = s == t ? c + 1 : 0; r < kTile; ++r) x[r] *= id[c];
                }
            }
        }
        return true;
    }

    // After decompose(): L * L' * out = x, out in the place of x.
    void solve(std::vector<double>& x) const {
        for (size_t s = 0; s < strips_; ++s) {
            const double* const p = v_.data() + start(s);
            const size_t i0 = kTile * s, high = std::min(kTile, n_ - i0);
            double sum[kTile] = {};
            for (size_t r = 0; r < high; ++r) sum[r] = x[i0 + r];
            Four y = Four::at(sum);
            for (size_t k = 0; k < i0; ++k) y.less(x[k], Four::at(p + kTile * k));
            y.to(sum);
            for (size_t r = 0; r < high; ++r) {
                for (size_t k = 0; k < r; ++k) sum[r] -= p[kTile * (i0 + k) + r] * x[i0 + k];
                x[i0 + r] = sum[r] / p[kTile * (i0 + r) + r];
            }
        }
        for (size_t i = n_; i-- > 0;) {
            double sum = x[i];
            for (size_t k = i + 1; k < n_; ++k) sum -= at(k, i) * x[k];
            x[i] = sum / at(i, i);
        }
    }

private:
    static size_t start(size_t s) { return kTile * kTile * (s * (s + 1) / 2); }             // strip s holds 4 (s + 1) columns of four
    size_t n_ = 0, strips_ = 0;
    std::vector<double> v_;
    std::vector<size_t> first_;
};

// out[i] = sum over j, upwards, of k[i][j] * x[j]. k must be symmetric to the last bit: its row j is read as its column j.
inline void timesSymmetric(const std::vector<double>& k, size_t n, const std::vector<double>& x, std::vector<double>& out) {
    const size_t whole = n - n % kTile;
    out.assign(n, 0.0);
    double* const o = out.data();
    for (size_t j = 0; j < n; j += kTile) {
        const size_t rows = std::min(kTile, n - j);
        const double* const row = k.data() + j * n;
        for (size_t i = 0; i < whole; i += kTile) {
            Four s = Four::at(o + i);
            for (size_t r = 0; r < rows; ++r) s.more(x[j + r], Four::at(row + r * n + i));
            s.to(o + i);
        }
        for (size_t i = whole; i < n; ++i) for (size_t r = 0; r < rows; ++r) o[i] += x[j + r] * row[r * n + i];
    }
}

}  // namespace exact
}  // namespace ts
