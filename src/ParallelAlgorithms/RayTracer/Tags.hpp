// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "DataStructures/DataBox/Tag.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"

namespace ray_tracing::Tags {

/*!
 * Coordinate position of the ray
 */
template <typename DataType, size_t Dim = 3, typename Frame = Frame::Inertial>
struct Position : db::SimpleTag {
  /// Contravariant spatial coordinate components.
  using type = tnsr::I<DataType, Dim, Frame>;
};

/*!
 * Spatial momentum variable $\Pi_i = \frac{p_i}{\alpha p^0} =
 * \frac{p_i}{\sqrt{\gamma^{jk} p_j p_k}}$ as defined in \cite Bohn:2014xxa
 * (Eq. (3)) or \cite Bohn:2016afc (Eq. (5)).
 * See `gr::geodesic_equation` for details.
 */
template <typename DataType, size_t Dim = 3, typename Frame = Frame::Inertial>
struct Momentum : db::SimpleTag {
  /// Normalized spatial covector components.
  using type = tnsr::i<DataType, Dim, Frame>;
};

/*!
 * Logarithmic energy variable of \cite Bohn:2014xxa (Eq. (5)), initialized
 * to zero at launch, so $L=\ln(E/E_c)$ with $E=\alpha k^0$.
 * See `gr::geodesic_equation` for details.
 */
template <typename DataType>
struct Redshift : db::SimpleTag {
  /// Scalar logarithmic energy variable.
  using type = Scalar<DataType>;
};

/*!
 * Coordinate time to integrate the ray.
 */
struct IntegrationTime : db::SimpleTag {
  /// Signed duration in coordinate time.
  using type = double;
};

}  // namespace ray_tracing::Tags
