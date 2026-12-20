// Distributed under the MIT License.
// See LICENSE.txt for details.
if constexpr (std::is_same_v<BackgroundSpacetime, Kerr>) {
  if (const char* mode = std::getenv("BEAM_MODE")) {
    const auto& sol = background_spacetime.wrapped_solution();
    if (sol.mass() != 1. ||
        sol.dimensionless_spin() != variation::Vec{0., 0., .999} ||
        sol.center() != variation::Vec{} ||
        sol.boost_velocity() != variation::Vec{} ||
        stencil.length_scale != 100.)
      throw std::runtime_error("Kerr configuration");
    const std::string choice(mode);
    if ((choice != "NP" && choice != "VP" && choice != "N" && choice != "V") ||
        !std::getenv("BEAM_PATH") || !std::getenv("BEAM_ETA"))
      throw std::runtime_error("Missing or invalid private study settings");
    result = Stats{};
    result.keep = mode[1] == 'P';
    auto st = stencil;
    st.stencil_scale = std::stod(std::getenv("BEAM_ETA"));
    Variational system{background_spacetime, st, mode[0] == 'V'};
    auto solve = [&](auto& s, auto& rate) {
      auto status = integrate(make_not_null(&s), start_time, integration_time,
                              rate, beam_options, std::nullopt, 0,
                              std::optional{crossing_search});
      dump(s, background_spacetime, crossing_search->time.value_or(0.),
           st.length_scale, *beam);
      std::copy_n(s.begin(), 21, scaled_beam.begin());
      *beam = scale_column_positions(scaled_beam, st.length_scale);
      return status;
    };
    if (result.keep) {
      Pair s{};
      std::copy(scaled_beam.begin(), scaled_beam.end(), s.begin());
      std::copy(scaled_beam.begin() + 7, scaled_beam.end(), s.begin() + 21);
      return solve(s, system);
    }
    if (mode[0] == 'N') {
      LightBeamEquation<Kerr> numeric{&background_spacetime, st};
      return solve(scaled_beam, numeric);
    }
    return solve(scaled_beam, system);
  }
}
