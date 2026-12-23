// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include <array>
#include <cmath>
#include <cstddef>
namespace variation {
using Vec = std::array<double, 3>;
using Seven = std::array<double, 7>;
struct Jet {
  double z;
  Vec g{};
  Vec h[3]{};
  Jet(double value = 0.) : z(value) {}
  Jet part(std::size_t i) const {
    Jet a(g[i]);
    a.g = h[i];
    return a;
  }
  double delta(const Seven& w) const {
    return g[0] * w[0] + g[1] * w[1] + g[2] * w[2];
  }
};
inline Jet operator+(const Jet& a, const Jet& b) {
  Jet c(a.z + b.z);
  for (std::size_t i = 0; i < 3; i++) {
    c.g[i] = a.g[i] + b.g[i];
    for (std::size_t j = 0; j < 3; j++) {
      c.h[i][j] = a.h[i][j] + b.h[i][j];
    }
  }
  return c;
}
inline Jet operator*(const Jet& a, const Jet& b) {
  Jet c(a.z * b.z);
  for (std::size_t i = 0; i < 3; i++) {
    c.g[i] = a.g[i] * b.z + a.z * b.g[i];
    for (std::size_t j = 0; j < 3; j++) {
      c.h[i][j] = a.h[i][j] * b.z + a.z * b.h[i][j] +
                  (a.g[i] * b.g[j] + a.g[j] * b.g[i]);
    }
  }
  return c;
}
inline Jet unary(const Jet& a, double val, double d, double dd) {
  Jet c(val);
  for (std::size_t i = 0; i < 3; i++) {
    c.g[i] = a.g[i] * d;
    for (std::size_t j = 0; j < 3; j++) {
      c.h[i][j] = a.h[i][j] * d + dd * (a.g[i] * a.g[j]);
    }
  }
  return c;
}
inline Jet root(const Jet& a) {
  double r = std::sqrt(a.z);
  return unary(a, r, .5 / r, -.25 / (r * a.z));
}
inline Jet inv(const Jet& a) {
  double u = 1 / a.z;
  return unary(a, u, -u * u, 2 * u * u * u);
}
struct Fields {
  Jet alpha, beta[3], G[3][3], gamma[3][3], K[3][3];
  explicit Fields(const Seven& y, double a = .999, double mass = 1) {
    Jet x(y[0]), b(y[1]), z(y[2]);
    x.g[0] = b.g[1] = z.g[2] = 1;
    Jet u = (x * x + b * b + z * z + (-a * a)) * .5;
    Jet r2 = u + root(u * u + a * a * z * z), r = root(r2), d = inv(r2 + a * a);
    Jet l[] = {(r * x + a * b) * d, (r * b + (-a) * x) * d, z * inv(r)};
    Jet H2 = 2 * mass * r * r2 * inv(r2 * r2 + a * a * z * z);
    Jet c = inv(1 + H2);
    alpha = root(c);
    for (std::size_t i = 0; i < 3; i++) {
      beta[i] = H2 * c * l[i];
      for (std::size_t j = 0; j < 3; j++) {
        gamma[i][j] = double(i == j) + H2 * l[i] * l[j];
        G[i][j] = double(i == j) + (-1) * H2 * c * l[i] * l[j];
      }
    }
    // Stationary K = Lie_beta(gamma)/(2 alpha). Only first derivatives of K
    // needed.
    for (std::size_t i = 0; i < 3; i++) {
      for (std::size_t j = 0; j < 3; j++) {
        Jet s;
        for (std::size_t k = 0; k < 3; k++) {
          s = s + beta[k] * gamma[i][j].part(k) +
              gamma[i][k] * beta[k].part(j) + gamma[k][j] * beta[k].part(i);
        }
        K[i][j] = s * inv(2 * alpha);
      }
    }
  }
  Seven rate(const Seven& y, const Seven& w, const Seven& f) const {
    Seven out{};
    Vec v{}, V{};
    const double da = alpha.delta(w);
    for (std::size_t i = 0; i < 3; i++) {
      for (std::size_t j = 0; j < 3; j++) {
        v[i] += G[i][j].z * y[j + 3];
        V[i] += G[i][j].delta(w) * y[j + 3] + G[i][j].z * w[j + 3];
      }
    }
    for (std::size_t i = 0; i < 3; i++) {
      out[i] = da * v[i] + alpha.z * V[i] - beta[i].delta(w);
      out[6] -= V[i] * alpha.g[i] + v[i] * alpha.part(i).delta(w);
      for (std::size_t j = 0; j < 3; j++) {
        out[6] += (da * K[i][j].z + alpha.z * K[i][j].delta(w)) * v[i] * v[j] +
                  2 * alpha.z * K[i][j].z * v[i] * V[j];
      }
    }
    for (std::size_t i = 0; i < 3; i++) {
      out[3 + i] =
          -alpha.part(i).delta(w) - w[3 + i] * f[6] - y[3 + i] * out[6];
      for (std::size_t j = 0; j < 3; j++) {
        out[3 + i] +=
            w[3 + j] * beta[j].g[i] + y[3 + j] * beta[j].part(i).delta(w);
        for (std::size_t k = 0; k < 3; k++) {
          const Jet& g = G[j][k];
          out[3 + i] -=
              (.5 * da * y[3 + j] + alpha.z * w[3 + j]) * y[3 + k] * g.g[i] +
              .5 * alpha.z * y[3 + j] * y[3 + k] * g.part(i).delta(w);
        }
      }
    }
    return out;
  }
  double constraint(const Seven& y, const Seven& w, bool deriv) const {
    double s = deriv ? 0. : -1.;
    for (std::size_t i = 0; i < 3; i++) {
      for (std::size_t j = 0; j < 3; j++) {
        s += y[3 + i] *
             (deriv ? 2 * G[i][j].z * w[3 + j] + G[i][j].delta(w) * y[3 + j]
                    : G[i][j].z * y[3 + j]);
      }
    }
    return s;
  }
};
}  // namespace variation
