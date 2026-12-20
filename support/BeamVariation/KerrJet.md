<!-- Distributed under the MIT License. -->
<!-- See LICENSE.txt for details. -->

# Why KerrJet recomputes the Kerr fields

In P7A.5d.2d, both methods used SpECTRE's existing Kerr–Schild background
for the central geodesic. The numerical tangent method also used that
background for its stencil evaluations.

For the analytic tangent method, [KerrJet.hpp](KerrJet.hpp) reimplements
the Kerr–Schild field formulas. The ray tracer's background interface
lacked some spatial derivatives needed by the variational equations.
Second-order automatic differentiation of the local formulas produces
the field values, gradients and Hessians together. This duplicates the
zeroth- and first-order calculations for the lapse, shift, spatial metric
and inverse metric. The code also computes the extrinsic curvature and
its gradient from stationarity.

We checked the overlapping values and first derivatives against SpECTRE.
The local formulas assume centered, stationary Kerr with spin along the
z-axis. For production, extending SpECTRE's KerrSchild implementation to
supply the missing derivatives would keep both paths consistent as the
code evolves.
