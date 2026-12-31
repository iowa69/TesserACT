// The fast decomposition, solution and product of src/exact_cholesky.h give the same numbers as the plain loops, to the last bit:
// every size from 1 to 70 and some large ones, full matrices, matrices with zeros at the beginning of the rows (walks that share
// no piece), and matrices that are not positive definite.
#include "exact_cholesky.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {
int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAILED: %s\n", what.c_str()); }
}
using Matrix = std::vector<double>;

// The loops of route_solution.h, as they were.
bool plain(Matrix& a, size_t n) {
    for (size_t j = 0; j < n; ++j) {
        double d = a[j * n + j];
        for (size_t k = 0; k < j; ++k) d -= a[j * n + k] * a[j * n + k];
        if (!(d > 1e-12)) return false;
        d = std::sqrt(d);
        a[j * n + j] = d;
        const double id = 1 / d;
        for (size_t i = j + 1; i < n; ++i) {
            double s = a[i * n + j];
            for (size_t k = 0; k < j; ++k) s -= a[i * n + k] * a[j * n + k];
            a[i * n + j] = s * id;
        }
    }
    return true;
}
bool sameBits(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }

double draw(std::mt19937& r) { return (static_cast<double>(r() >> 4) + 0.5) / 268435456.0; }
// Symmetric, with a depth law like the solver's; groups > 1: that many walks, zeros between them, but for a few cells of the last one.
Matrix make(size_t n, size_t groups, std::mt19937& r) {
    Matrix k(n * n, 0.0);
    std::vector<double> h(n);
    for (double& x : h) x = std::sqrt(40 * draw(r));
    const size_t each = (n + groups - 1) / groups;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j) {
            const bool together = i / each == j / each, shared = groups > 2 && i / each == groups - 1 && i % 7 == 3 && j % 5 == 1;
            double x = together ? 1 + 0.3 * std::exp(-static_cast<double>(i - j) / 7) : shared ? 0.2 * draw(r) : 0.0;
            x = h[i] * x * h[j];
            if (i == j) x += 1;
            k[i * n + j] = k[j * n + i] = x;
        }
    return k;
}

// The two triangles, as they were solved.
void plainSolve(const Matrix& a, size_t n, std::vector<double>& x) {
    for (size_t i = 0; i < n; ++i) { double s = x[i]; for (size_t k = 0; k < i; ++k) s -= a[i * n + k] * x[k]; x[i] = s / a[i * n + i]; }
    for (size_t i = n; i-- > 0;) { double s = x[i]; for (size_t k = i + 1; k < n; ++k) s -= a[k * n + i] * x[k]; x[i] = s / a[i * n + i]; }
}

void decomposition() {
    std::mt19937 r(5);
    ts::exact::Lower b;                                                               // one for all: it holds the numbers of the matrix before
    std::vector<size_t> sizes;
    for (size_t n = 1; n <= 70; ++n) sizes.push_back(n);
    for (const size_t n : {97u, 130u, 251u, 400u, 33u}) sizes.push_back(n);          // a small one after a large one
    size_t yes = 0, no = 0;
    for (const size_t n : sizes)
        for (const size_t groups : {1u, 2u, 3u, 5u})
            for (int spoil = 0; spoil < 3; ++spoil) {
                Matrix a = make(n, groups, r);
                const size_t at = r() % n;
                if (spoil == 1) a[at * n + at] = -1;                                   // not positive definite from this row on
                if (spoil == 2 && n > 1) a[at * n + at] = std::numeric_limits<double>::quiet_NaN();
                b.resize(n);
                for (size_t i = 0; i < n; ++i) for (size_t j = 0; j <= i; ++j) b.at(i, j) = a[i * n + j];
                const bool x = plain(a, n), y = b.decompose();
                bool same = x == y;
                if (x) for (size_t i = 0; same && i < n; ++i) for (size_t j = 0; same && j <= i; ++j) same = sameBits(a[i * n + j], b.at(i, j));
                if (x) {
                    std::vector<double> u(n), v;
                    for (double& z : u) z = 100 * (draw(r) - 0.5);
                    v = u;
                    plainSolve(a, n, u);
                    b.solve(v);
                    for (size_t i = 0; same && i < n; ++i) same = sameBits(u[i], v[i]);
                }
                ++(x ? yes : no);
                expect(same, "decomposition of " + std::to_string(n) + " rows, " + std::to_string(groups) + " walks, spoiled " + std::to_string(spoil));
            }
    expect(yes > 200 && no > 200, "both kinds were there");
    std::printf("decompositions: %zu done, %zu refused, all as the plain loops\n", yes, no);
}

void product() {
    std::mt19937 r(6);
    for (const size_t n : {1u, 2u, 3u, 4u, 5u, 7u, 8u, 31u, 64u, 101u, 302u}) {
        const Matrix k = make(n, 1 + n % 4, r);
        std::vector<double> x(n), out(3, 7.0), plainOut(n);
        for (double& v : x) v = 1000 * (draw(r) - 0.5);
        for (size_t i = 0; i < n; ++i) { double s = 0; for (size_t j = 0; j < n; ++j) s += k[i * n + j] * x[j]; plainOut[i] = s; }
        ts::exact::timesSymmetric(k, n, x, out);
        bool same = out.size() == n;
        for (size_t i = 0; same && i < n; ++i) same = sameBits(out[i], plainOut[i]);
        expect(same, "product with " + std::to_string(n) + " rows");
    }
}
}  // namespace

int main() {
    decomposition();
    product();
    std::printf("test_exact_cholesky: %d checks, %d failed\n", checks, failed);
    return failed != 0;
}
