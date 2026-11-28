# Distributed under the MIT License.
# See LICENSE.txt for details.

import logging
from pathlib import Path
from typing import Dict, Literal, Optional, Sequence, Tuple, Union

import click
import numpy as np
import yaml
from rich.pretty import pretty_repr

from SimulationSupport.EccentricityControl.InitialOrbitalParameters import (
    initial_orbital_parameters,
)
from spectre.Pipelines.EccentricityControl.DirectoryStructure import (
    EccIteration,
)
from spectre.support.Schedule import schedule, scheduler_options

logger = logging.getLogger(__name__)

ID_INPUT_FILE_TEMPLATE = Path(__file__).parent / "InitialData.yaml"

TargetParams = Literal[
    "MassRatio",
    "MassA",
    "MassB",
    "DimensionlessSpinA",
    "DimensionlessSpinB",
    "CenterOfMass",
    "AdmLinearMomentum",
    "AdmMass",
    "AdmAngularMomentumZ",
    "Eccentricity",
    "EccentricityAbsoluteTolerance",
    "MeanAnomalyFraction",
    "NumOrbits",
    "TimeToMerger",
    "EvolutionLev",
]

DEFAULT_TARGET_PARAMS: Dict[TargetParams, float] = {
    "EccentricityAbsoluteTolerance": 1e-3,
}

# How the shift of the negative-expansion solutions is imposed at the
# excisions. These are the values of the 'SolutionShift' option of the
# 'ApparentHorizon' boundary condition that the pipeline supports.
SolutionShift = Literal[
    "Comoving",
    "ComovingWithTangential",
    "ComovingWithBoostedTangential",
    "ComovingWithConformalTangential",
]
SOLUTION_SHIFT_VALUES = [
    "Comoving",
    "ComovingWithTangential",
    "ComovingWithBoostedTangential",
    "ComovingWithConformalTangential",
]


def orbital_horizon_rotation(
    orbital_angular_velocity: float,
    velocity: Sequence[float],
    negative_expansion_bc: bool,
    solution_shift: SolutionShift,
) -> float:
    """z component of the orbital frame rotation in the horizon rotation.

    The pipeline adds this term to the z component of the horizon rotation
    parameters ('Rotation' of the 'ApparentHorizon' boundary condition), which
    otherwise only contain the spin of the black hole.

    - With the tangential shift of the negative-expansion solution
      ('ComovingWithTangential'), the orbital frame rotation is already
      contained in the comoving shift of the solution, so the term is zero.
    - With 'ComovingWithConformalTangential', the rotation parameters are rates
      per rest-frame time of the black hole, and the boundary condition divides
      them by the Lorentz factor gamma of its velocity. The orbital frame
      rotation is a rate per coordinate time, so the term is gamma * Omega_0.
      This neglects the precession of the gyroscope frame of the black hole.
    - Otherwise the term is Omega_0.

    Arguments:
      orbital_angular_velocity: Omega_0.
      velocity: Velocity of the black hole, i.e. the boost velocity of its
        negative-expansion solution.
      negative_expansion_bc: Whether the negative-expansion boundary condition
        is used.
      solution_shift: How the shift of the negative-expansion solution is
        imposed.
    """
    if not negative_expansion_bc:
        return orbital_angular_velocity
    if solution_shift == "ComovingWithTangential":
        return 0.0
    if solution_shift == "ComovingWithConformalTangential":
        velocity = np.asarray(velocity, dtype=float)
        return orbital_angular_velocity / np.sqrt(
            1.0 - np.dot(velocity, velocity)
        )
    return orbital_angular_velocity


def horizon_rotations_without_orbital_rotation(
    id_input_file: dict,
    negative_expansion_bc: bool,
    solution_shift: SolutionShift,
) -> Tuple[np.ndarray, np.ndarray]:
    """Horizon rotations of an initial data input file without the orbital
    frame rotation (see 'orbital_horizon_rotation').

    These are the values to pass as 'horizon_rotation_a/b' to 'generate_id' or
    'id_parameters', which add the orbital frame rotation again.

    Returns the horizon rotations of black hole A (on the positive x-axis) and
    B.
    """
    binary_data = id_input_file["Background"]["Binary"]
    domain_data = id_input_file["DomainCreator"]["BinaryCompactObject"]
    orbital_angular_velocity = binary_data["AngularVelocity"]
    result = []
    for obj, kerr in [("ObjectA", "ObjectRight"), ("ObjectB", "ObjectLeft")]:
        horizon_rotation = np.array(
            domain_data[obj]["Interior"]["ExciseWithBoundaryCondition"][
                "ApparentHorizon"
            ]["Rotation"],
            dtype=float,
        )
        horizon_rotation[2] -= orbital_horizon_rotation(
            orbital_angular_velocity,
            velocity=binary_data[kerr]["KerrSchild"].get(
                "Velocity", [0.0, 0.0, 0.0]
            ),
            negative_expansion_bc=negative_expansion_bc,
            solution_shift=solution_shift,
        )
        result.append(horizon_rotation)
    return result[0], result[1]


def L1_distance(m1, m2, separation):
    """Distance of the L1 Lagrangian point from m1, in Newtonian gravity"""
    return separation * (0.5 - 0.227 * np.log10(m2 / m1))


def rest_frame_spin(
    chi_boosted: Sequence[float], velocity: Sequence[float]
) -> np.ndarray:
    """Rest-frame spin of a black hole whose spin is given in the boosted frame.

    Under a Lorentz boost with velocity v, the angular momentum tensor J^{ij}
    of a spinning black hole (measured about its center at fixed coordinate
    time) transforms such that the spin component parallel to v is unchanged
    and the components perpendicular to v are scaled by the Lorentz factor
    gamma: chi_boosted ∝ chi_par + gamma * chi_perp. This function inverts that
    transformation for the direction only and keeps the magnitude:

      chi_rest ∝ chi_boosted_par + chi_boosted_perp / gamma,
      |chi_rest| = |chi_boosted|.

    Using the identity v^2 = (gamma^2 - 1) / gamma^2, this is evaluated without
    normalizing the velocity as

      chi_rest ∝ chi_boosted / gamma
                 + gamma / (gamma + 1) * (chi_boosted . v) v,

    which is also well defined for v = 0.
    """
    chi_boosted = np.asarray(chi_boosted, dtype=float)
    velocity = np.asarray(velocity, dtype=float)
    chi_magnitude = np.linalg.norm(chi_boosted)
    if chi_magnitude == 0.0:
        return chi_boosted.copy()
    speed_squared = np.dot(velocity, velocity)
    assert (
        speed_squared < 1.0
    ), f"Boost speed must be less than 1, but is {np.sqrt(speed_squared)}."
    lorentz_factor = 1.0 / np.sqrt(1.0 - speed_squared)
    chi_rest = (
        chi_boosted / lorentz_factor
        + lorentz_factor
        / (lorentz_factor + 1.0)
        * np.dot(chi_boosted, velocity)
        * velocity
    )
    return chi_magnitude * chi_rest / np.linalg.norm(chi_rest)


def black_hole_velocities(
    mass_a: float,
    mass_b: float,
    separation: float,
    orbital_angular_velocity: float,
    radial_expansion_velocity: float,
    center_of_mass_offset: Sequence[float],
    linear_velocity: Sequence[float],
) -> Tuple[np.ndarray, np.ndarray]:
    """Velocities of the black holes given by the background shift at their
    centers, Omega0 z cross c + adot0 c + v0.

    Returns the velocities of black hole A (on the positive x-axis) and B.
    """
    x_A = mass_b / (mass_a + mass_b) * separation + center_of_mass_offset[0]
    x_B = x_A - separation
    omega_vector = np.array([0.0, 0.0, orbital_angular_velocity])
    center_A = np.array(
        [x_A, center_of_mass_offset[1], center_of_mass_offset[2]]
    )
    center_B = np.array(
        [x_B, center_of_mass_offset[1], center_of_mass_offset[2]]
    )
    velocity_A = (
        np.cross(omega_vector, center_A)
        + radial_expansion_velocity * center_A
        + np.asarray(linear_velocity, dtype=float)
    )
    velocity_B = (
        np.cross(omega_vector, center_B)
        + radial_expansion_velocity * center_B
        + np.asarray(linear_velocity, dtype=float)
    )
    return velocity_A, velocity_B


def id_parameters(
    conformal_mass_a: float,
    conformal_mass_b: float,
    horizon_rotation_a: Sequence[float],
    horizon_rotation_b: Sequence[float],
    center_of_mass_offset: Sequence[float],
    linear_velocity: Sequence[float],
    separation: float,
    orbital_angular_velocity: float,
    radial_expansion_velocity: float,
    refinement_level: int,
    polynomial_order: int,
    negative_expansion_bc: bool,
    solution_shift: SolutionShift,
    target_params: Dict[TargetParams, Union[float, Sequence[float]]],
):
    """Determine initial data parameters from options.

    These parameters fill the 'ID_INPUT_FILE_TEMPLATE'.

    Arguments:
      conformal_mass_a: Mass parameter of the larger black hole.
      conformal_mass_b: Mass parameter of the smaller black hole.
      horizon_rotation_a: Rotation parameter of the larger black hole, Omega_A.
      horizon_rotation_b: Rotation parameter of the smaller black hole, Omega_B.
      center_of_mass_offset: Offset from the Newtonian center of mass.
      linear_velocity: Velocity added to the shift boundary condition.
      separation: Coordinate separation D of the black holes.
      orbital_angular_velocity: Omega_0.
      radial_expansion_velocity: adot_0.
      refinement_level: h-refinement level.
      polynomial_order: p-refinement level.
      negative_expansion_bc: Place the excision boundaries inside of the
        apparent horizons.
      solution_shift: How the shift of the negative-expansion solutions is
        imposed at the excisions, 'Comoving', 'ComovingWithTangential',
        'ComovingWithBoostedTangential' or 'ComovingWithConformalTangential'.
        Only used if 'negative_expansion_bc' is True. It determines the
        orbital frame rotation added to the horizon rotations (see
        'orbital_horizon_rotation').
      target_params: Target parameters for the initial data control loop.
    """
    assert solution_shift in SOLUTION_SHIFT_VALUES, (
        f"Invalid 'solution_shift' {solution_shift!r}. Must be one of "
        f"{SOLUTION_SHIFT_VALUES}."
    )
    for required_target in [
        "MassA",
        "MassB",
        "DimensionlessSpinA",
        "DimensionlessSpinB",
    ]:
        assert (
            required_target in target_params
        ), f"{required_target} must be specified in 'target_params'."

    x_A = (
        target_params["MassB"]
        / (target_params["MassA"] + target_params["MassB"])
        * separation
        + center_of_mass_offset[0]
    )
    x_B = x_A - separation

    # Spins
    chi_A = np.asarray(target_params["DimensionlessSpinA"])
    r_plus_A = conformal_mass_a * (1.0 + np.sqrt(1 - np.dot(chi_A, chi_A)))
    chi_B = np.asarray(target_params["DimensionlessSpinB"])
    r_plus_B = conformal_mass_b * (1.0 + np.sqrt(1 - np.dot(chi_B, chi_B)))
    # Falloff widths of superposition
    L1_dist_A = L1_distance(conformal_mass_a, conformal_mass_b, separation)
    L1_dist_B = separation - L1_dist_A
    falloff_width_A = 3.0 / 5.0 * L1_dist_A
    falloff_width_B = 3.0 / 5.0 * L1_dist_B
    # Extra radial refinement and object B's cube log map strength scale
    # logarithmically with mass ratio to resolve the small black hole.
    q = target_params["MassA"] / target_params["MassB"]
    object_b_cube_log_map_strength = 1.0 + 0.15 * np.log(q)
    extra_radial_refinement_l = round(0.3 * np.log(q))
    extra_radial_refinement_p = round(0.9 * np.log(q))
    assert (
        polynomial_order + 2 + extra_radial_refinement_p <= 20
    ), "The polynomial order + extra radial points exceeds the maximum of 20."
    horizon_l_max = (
        40 if max(np.linalg.norm(chi_A), np.linalg.norm(chi_B)) > 0.9 else 20
    )

    # Boost each black hole with the background shift at its center,
    # Omega0 z cross c + adot0 c + v0
    velocity_A, velocity_B = black_hole_velocities(
        mass_a=target_params["MassA"],
        mass_b=target_params["MassB"],
        separation=separation,
        orbital_angular_velocity=orbital_angular_velocity,
        radial_expansion_velocity=radial_expansion_velocity,
        center_of_mass_offset=center_of_mass_offset,
        linear_velocity=linear_velocity,
    )
    # The spins chi_A and chi_B are given in the boosted frame. Transform
    # their direction (not their magnitude) to the rest frame of each black
    # hole, which is where the conformal spins are defined.
    chi_A_rest = rest_frame_spin(chi_A, velocity_A)
    chi_B_rest = rest_frame_spin(chi_B, velocity_B)
    # Horizon rotations: add the orbital frame rotation to the z component
    Omega_A = np.array(horizon_rotation_a, dtype=float)
    Omega_A[2] += orbital_horizon_rotation(
        orbital_angular_velocity,
        velocity=velocity_A,
        negative_expansion_bc=negative_expansion_bc,
        solution_shift=solution_shift,
    )
    Omega_B = np.array(horizon_rotation_b, dtype=float)
    Omega_B[2] += orbital_horizon_rotation(
        orbital_angular_velocity,
        velocity=velocity_B,
        negative_expansion_bc=negative_expansion_bc,
        solution_shift=solution_shift,
    )
    if negative_expansion_bc:
        # For high spins, we need to place the excisions closer to the outer
        # horizon in order to avoid the inner horizon.
        excision_factor = (
            0.97
            if (
                max(np.linalg.norm(chi_A), np.linalg.norm(chi_B)) > 0.9
                or max(np.linalg.norm(velocity_A), np.linalg.norm(velocity_B))
                > 0.8
            )
            else 0.93
        )
    else:
        excision_factor = 1.0
    return {
        "ConformalMassRight": conformal_mass_a,
        "ConformalMassLeft": conformal_mass_b,
        "XRight": x_A,
        "XLeft": x_B,
        "CenterOfMassOffset_y": center_of_mass_offset[1],
        "CenterOfMassOffset_z": center_of_mass_offset[2],
        "LinearVelocity_x": linear_velocity[0],
        "LinearVelocity_y": linear_velocity[1],
        "LinearVelocity_z": linear_velocity[2],
        "ExcisionRadiusRight": excision_factor * r_plus_A,
        "ExcisionRadiusLeft": excision_factor * r_plus_B,
        "ObjectAOuterRadius": separation / 3.75,
        "ObjectBOuterRadius": separation / 3.75 / q,
        "CubeScale": 1.0,
        "ObjectBCubeLogMapStrength": object_b_cube_log_map_strength,
        "OrbitalAngularVelocity": orbital_angular_velocity,
        "RadialExpansionVelocity": radial_expansion_velocity,
        "ConformalSpinRight_x": chi_A_rest[0],
        "ConformalSpinRight_y": chi_A_rest[1],
        "ConformalSpinRight_z": chi_A_rest[2],
        "ConformalSpinLeft_x": chi_B_rest[0],
        "ConformalSpinLeft_y": chi_B_rest[1],
        "ConformalSpinLeft_z": chi_B_rest[2],
        "HorizonRotationRight_x": Omega_A[0],
        "HorizonRotationRight_y": Omega_A[1],
        "HorizonRotationRight_z": Omega_A[2],
        "HorizonRotationLeft_x": Omega_B[0],
        "HorizonRotationLeft_y": Omega_B[1],
        "HorizonRotationLeft_z": Omega_B[2],
        "FalloffWidthRight": falloff_width_A,
        "FalloffWidthLeft": falloff_width_B,
        "EnvelopeRadius": 4.0 * separation,
        # Resolution
        "L": refinement_level,
        "P": polynomial_order,
        "ExtraRadRef": extra_radial_refinement_l,
        "ExtraRadPoints": extra_radial_refinement_p,
        "HorizonLMax": horizon_l_max,
        "ConformalVelocityRight_x": velocity_A[0],
        "ConformalVelocityRight_y": velocity_A[1],
        "ConformalVelocityRight_z": velocity_A[2],
        "ConformalVelocityLeft_x": velocity_B[0],
        "ConformalVelocityLeft_y": velocity_B[1],
        "ConformalVelocityLeft_z": velocity_B[2],
        "SolutionShift": solution_shift,
    }


def generate_id(
    target_params: Dict[TargetParams, Union[float, Sequence[float]]],
    # Orbital parameters
    separation: Optional[float] = None,
    orbital_angular_velocity: Optional[float] = None,
    radial_expansion_velocity: Optional[float] = None,
    # Control parameters
    conformal_mass_a: Optional[float] = None,
    conformal_mass_b: Optional[float] = None,
    horizon_rotation_a: Optional[Sequence[float]] = None,
    horizon_rotation_b: Optional[Sequence[float]] = None,
    center_of_mass_offset: Sequence[float] = [0.0, 0.0, 0.0],
    linear_velocity: Sequence[float] = [0.0, 0.0, 0.0],
    # Resolution
    refinement_level: int = 1,
    polynomial_order: int = 9,
    # Scheduling options
    id_input_file_template: Union[str, Path] = ID_INPUT_FILE_TEMPLATE,
    control: bool = False,
    evolve: bool = False,
    eccentricity_control: bool = False,
    negative_expansion_bc: bool = True,
    solution_shift: SolutionShift = "Comoving",
    pipeline_dir: Optional[Union[str, Path]] = None,
    run_dir: Optional[Union[str, Path]] = None,
    segments_dir: Optional[Union[str, Path]] = None,
    out_file_name: str = "spectre.out",
    **scheduler_kwargs,
):
    """Generate initial data for a BBH simulation.

    Parameters for the initial data will be inserted into the
    'id_input_file_template'. The remaining options are forwarded to the
    'schedule' command. See 'schedule' docs for details.

    The 'target_params' are the parameters that the simulation should converge
    to. These values will never change during the simulation. Two control loops
    will try to drive the simulation towards these values, i.e., ID control
    (enable with 'control=True') and eccentricity control (enable with
    'eccentricity_control=True').

    ## ID control

    The ID control loop adjusts the conformal masses and spins to drive the
    horizon masses and spins to the specified values in a series of consecutive
    initial data solves. See 'support.Pipelines.Bbh.ControlId' for details. If
    unspecified, initial guesses for the conformal masses and spins default to
    the target masses and spins.

    ## Eccentricity control

    The eccentricity control loop adjusts the orbital parameters (initial
    coordinate separation D_0, orbital angular velocity Omega_0, and radial
    expansion velocity adot_0) to drive the eccentricity to the specified value
    in a series of short evolutions. See
    'support.Pipelines.Bbh.EccentricityControl' for details. If unspecified,
    initial guesses for the orbital parameters are obtained with the function
    'initial_orbital_parameters' in
    'SimulationSupport.EccentricityControl.InitialOrbitalParameters'.

    Scheduling options:
      id_input_file_template: Input file template where parameters are inserted.
      control: If set to True, a postprocessing control loop will adjust the
        input parameters to drive the horizon masses and spins to the specified
        values. If set to False, the horizon masses and spins in the generated
        data will differ from the input parameters. (default: False)
      evolve: Set to True to evolve the initial data after generation.
      eccentricity_control: If set to True, an eccentricity reduction script is
        run on the initial data to correct the initial orbital parameters.
      negative_expansion_bc: If set to True, the excision boundaries are set to
        be inside of the apparent horizons. This helps to find horizons and
        start an evolution from the initial data without extrapolation.
        (default: True)
      solution_shift: How the shift of the boosted Kerr solutions is imposed
        at the excisions if 'negative_expansion_bc' is True. 'Comoving':
        impose the orthogonal part of the comoving shift.
        'ComovingWithTangential': impose the full comoving shift, including
        its tangential part. The tangential part includes the frame dragging
        of the spinning solutions and the orbital frame rotation, so the
        horizon rotation starts at zero (unless 'horizon_rotation_a/b' are
        given) and the orbital angular velocity is not added to it. This may
        be useful for highly boosted, spinning black holes.
        'ComovingWithBoostedTangential': like 'Comoving', but the rigid
        horizon rotation is replaced by the rotation of the horizon generators
        of a black hole moving with the background shift at its center
        (Lorentz contracted, with a position-dependent rate). The horizon
        rotation is set as for 'Comoving'.
        'ComovingWithConformalTangential': like 'Comoving', but the rigid
        horizon rotation is replaced by the tangential comoving shift of the
        solutions, plus the deviation of the horizon rotation from the Kerr
        value in terms of the rotational conformal Killing vectors of the
        horizons. The horizon rotation is set as for 'Comoving', but with the
        orbital angular velocity multiplied by the Lorentz factor of each
        black hole.
        (default: 'Comoving')
      pipeline_dir: Directory of the simulation, in which the pipeline
        creates its runs. Required when 'evolve' is set to True. The initial
        data runs in the 'ID' directory of the next eccentricity-control
        iteration, e.g. 'Ecc0/ID/0000_InitialData'.
      run_dir: Directory where the initial data is generated. Mutually exclusive
        with 'pipeline_dir'.
      segments_dir: Directory in which the initial-data run is created. Every
        run of the control loop is a new segment in it. Mutually exclusive with
        'pipeline_dir' and 'run_dir'.
      out_file_name: Optional. Name of the log file. (Default: "spectre.out")
    """
    logger.warning(
        "The BBH pipeline is still experimental. Please review the"
        " generated input files."
    )

    # Resolve directories
    if pipeline_dir:
        pipeline_dir = Path(pipeline_dir).resolve()
    if evolve:
        assert pipeline_dir is not None, (
            "Specify a '--pipeline-dir' / '-d' to evolve the initial data."
            " Don't specify a '--run-dir' / '-o' because it will be created in"
            " the 'pipeline_dir' automatically."
        )
        assert run_dir is None and segments_dir is None, (
            "Specify the '--pipeline-dir' / '-d' rather than '--run-dir' / '-o'"
            " or '--segments-dir' / '-O' when evolving the initial data."
            " Directories for the initial data, evolution, etc will be created"
            " in the 'pipeline_dir' automatically."
        )
    # If there is a pipeline directory, set the segments directory as well. The
    # initial data starts a new eccentricity-control iteration.
    if pipeline_dir and not run_dir and not segments_dir:
        segments_dir = EccIteration.next(pipeline_dir).id_dir
    if control:
        # Every run of the control loop is a segment, so the initial data runs
        # in a segment rather than directly in the 'run_dir'
        if run_dir and not segments_dir:
            segments_dir = run_dir
            run_dir = None
        # Collect the logs of all runs in the control loop in a single file
        out_file_name = f"../{out_file_name}"

    # Determine orbital parameters
    if (
        separation is None
        or orbital_angular_velocity is None
        or radial_expansion_velocity is None
    ):
        separation, orbital_angular_velocity, radial_expansion_velocity = (
            initial_orbital_parameters(
                target_params,
                separation=separation,
                orbital_angular_velocity=orbital_angular_velocity,
                radial_expansion_velocity=radial_expansion_velocity,
            )
        )
    if eccentricity_control:
        assert (
            target_params["Eccentricity"] is not None
        ), "For eccentricity control the target eccentricity must be set."

    # This is an empirical factor based on an equal-mass non-spinning case, in
    # which ~0.41 conformal masses result in ~0.5 horizon masses.
    # mass_initial_guess_factor = 1.0
    mass_initial_guess_factor = 0.82 if separation < 100.0 else 1.0
    if conformal_mass_a is None:
        conformal_mass_a = mass_initial_guess_factor * target_params["MassA"]
    if conformal_mass_b is None:
        conformal_mass_b = mass_initial_guess_factor * target_params["MassB"]

    # With the tangential shift of the negative-expansion solution, the frame
    # dragging of the spinning Kerr solutions is already imposed through the
    # comoving shift of the solutions, so the horizon rotation starts at zero.
    # Otherwise the spin would be counted twice in the initial guess. The
    # control loop can still adjust the rotation as a small correction.
    # The tangential correction may be useful for highly boosted, spinning
    # black holes, for which the frame dragging seen in the comoving frame is
    # not a rigid rotation with the rest-frame value -chi / (2 r_+).
    if negative_expansion_bc and solution_shift == "ComovingWithTangential":
        if horizon_rotation_a is None:
            horizon_rotation_a = np.zeros(3)
        if horizon_rotation_b is None:
            horizon_rotation_b = np.zeros(3)
    # The target spins are given in the boosted frame, but the horizon rotation
    # is a rest-frame quantity, so transform the direction of the spins to the
    # rest frame of each black hole (moving with the background shift at its
    # center) for the initial guess.
    velocity_A, velocity_B = black_hole_velocities(
        mass_a=target_params["MassA"],
        mass_b=target_params["MassB"],
        separation=separation,
        orbital_angular_velocity=orbital_angular_velocity,
        radial_expansion_velocity=radial_expansion_velocity,
        center_of_mass_offset=center_of_mass_offset,
        linear_velocity=linear_velocity,
    )
    # The 0.9 is an empirical factor that avoids an ill-posed elliptic problem
    # for very high spins.
    if horizon_rotation_a is None:
        chi_a = np.asarray(target_params["DimensionlessSpinA"])
        chi_a_rest = rest_frame_spin(chi_a, velocity_A)
        rotation_initial_guess_factor = (
            0.9 if np.linalg.norm(chi_a) > 0.99 else 1.0
        )
        horizon_rotation_a = (
            -rotation_initial_guess_factor
            * 0.5
            * chi_a_rest
            / (conformal_mass_a * (1.0 + np.sqrt(1 - np.dot(chi_a, chi_a))))
        )
    if horizon_rotation_b is None:
        chi_b = np.asarray(target_params["DimensionlessSpinB"])
        chi_b_rest = rest_frame_spin(chi_b, velocity_B)
        rotation_initial_guess_factor = (
            0.9 if np.linalg.norm(chi_b) > 0.99 else 1.0
        )
        horizon_rotation_b = (
            -rotation_initial_guess_factor
            * 0.5
            * chi_b_rest
            / (conformal_mass_b * (1.0 + np.sqrt(1 - np.dot(chi_b, chi_b))))
        )

    # Determine initial data parameters from options
    id_params = id_parameters(
        conformal_mass_a=conformal_mass_a,
        conformal_mass_b=conformal_mass_b,
        horizon_rotation_a=horizon_rotation_a,
        horizon_rotation_b=horizon_rotation_b,
        separation=separation,
        orbital_angular_velocity=orbital_angular_velocity,
        radial_expansion_velocity=radial_expansion_velocity,
        center_of_mass_offset=center_of_mass_offset,
        linear_velocity=linear_velocity,
        refinement_level=refinement_level,
        polynomial_order=polynomial_order,
        negative_expansion_bc=negative_expansion_bc,
        solution_shift=solution_shift,
        target_params=target_params,
    )
    logger.debug(f"Initial data parameters: {pretty_repr(id_params)}")

    # Store target parameters in the input file
    id_params["TargetParams"] = yaml.safe_dump(
        {"TargetParams": target_params}
    ).strip()

    # Schedule!
    return schedule(
        id_input_file_template,
        **id_params,
        **scheduler_kwargs,
        control=control,
        evolve=evolve,
        eccentricity_control=eccentricity_control,
        negative_expansion_bc=negative_expansion_bc,
        pipeline_dir=pipeline_dir,
        run_dir=run_dir,
        segments_dir=segments_dir,
        out_file_name=out_file_name,
    )


@click.command(name="generate-id", help=generate_id.__doc__)
@click.option(
    "--mass-ratio",
    "-q",
    type=click.FloatRange(1.0, None),
    help="Mass ratio of the binary, defined as q = M_A / M_B >= 1.",
    required=True,
)
@click.option(
    "--dimensionless-spin-A",
    "--chi-A",
    type=click.FloatRange(-1.0, 1.0),
    nargs=3,
    help="Dimensionless spin of the larger black hole, chi_A.",
    required=True,
)
@click.option(
    "--dimensionless-spin-B",
    "--chi-B",
    type=click.FloatRange(-1.0, 1.0),
    nargs=3,
    help="Dimensionless spin of the smaller black hole, chi_B.",
    required=True,
)
# Orbital parameters
@click.option(
    "--separation",
    "-D",
    type=click.FloatRange(0.0, None, min_open=True),
    help="Coordinate separation D of the black holes.",
)
@click.option(
    "--orbital-angular-velocity",
    "-w",
    type=float,
    help="Orbital angular velocity Omega_0.",
)
@click.option(
    "--radial-expansion-velocity",
    "-a",
    type=float,
    help=(
        "Radial expansion velocity adot0 which is radial velocity over radius."
    ),
)
@click.option(
    "--eccentricity",
    "-e",
    type=click.FloatRange(0.0, 1.0),
    help=(
        "Eccentricity of the orbit. Specify together with _one_ of the other"
        " orbital parameters. Currently only an eccentricity of 0 is supported"
        " (circular orbit)."
    ),
)
@click.option(
    "--eccentricity-abs-tol",
    type=click.FloatRange(0.0, 1.0),
    default=DEFAULT_TARGET_PARAMS["EccentricityAbsoluteTolerance"],
    show_default=True,
    help="Absolute tolerance for eccentricity control.",
)
@click.option(
    "--mean-anomaly-fraction",
    "-l",
    type=click.FloatRange(0.0, 1.0, max_open=True),
    help=(
        "Mean anomaly of the orbit divided by 2 pi, so it is a number between 0"
        " and 1. The value 0 corresponds to the pericenter of the orbit"
        " (closest approach), and the value 0.5 corresponds to the apocenter of"
        " the orbit (farthest distance)."
    ),
)
@click.option(
    "--num-orbits",
    type=click.FloatRange(0.0, None, min_open=True),
    help=(
        "Number of orbits until merger. Specify together with a zero"
        " eccentricity to compute initial orbital parameters for a circular"
        " orbit."
    ),
)
@click.option(
    "--time-to-merger",
    type=click.FloatRange(0.0, None, min_open=True),
    help=(
        "Time to merger. Specify together with a zero eccentricity to compute"
        " initial orbital parameters for a circular orbit."
    ),
)
# Resolution
@click.option(
    "--evolution-lev",
    "--lev",
    type=int,
    help=(
        "Resolution level for the evolution. See 'start-inspiral' for details."
    ),
    default=1,
    show_default=True,
)
@click.option(
    "--refinement-level",
    "-L",
    type=click.IntRange(0, None),
    help="h-refinement level for the initial data.",
    default=1,
    show_default=True,
)
@click.option(
    "--polynomial-order",
    "-P",
    type=click.IntRange(1, None),
    help="p-refinement level for the initial data.",
    default=9,
    show_default=True,
)
# Scheduling options
@click.option(
    "--id-input-file-template",
    type=click.Path(
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        path_type=Path,
    ),
    default=ID_INPUT_FILE_TEMPLATE,
    help="Input file template for the initial data.",
    show_default=True,
)
@click.option(
    "--control/--no-control",
    default=True,
    show_default=True,
    help="Control BBH physical parameters.",
)
@click.option(
    "--evolve",
    is_flag=True,
    help=(
        "Evolve the initial data after generation. When this flag"
        "is specified, you must also specify a pipeline directory (-d),"
        "instead of a run directory (-o)."
    ),
)
@click.option(
    "--eccentricity-control",
    is_flag=True,
    help=(
        "Perform eccentricity reduction script that finds current eccentricity"
        "and better guesses for the input orbital parameters."
    ),
)
@click.option(
    "--negative-expansion-bc/--no-negative-expansion-bc",
    default=True,
    show_default=True,
    help=(
        "Use negative expansion boundary condition so that the excision"
        "boundaries are inside of the apparent horizons. This helps to find"
        "horizons and start an evolution from the initial data without"
        "extrapolation."
    ),
)
@click.option(
    "--solution-shift",
    type=click.Choice(SOLUTION_SHIFT_VALUES),
    default="Comoving",
    show_default=True,
    help=(
        "How the shift of the boosted Kerr solutions is imposed at the "
        "excisions with the negative expansion boundary condition. "
        "'Comoving': impose the orthogonal part of the comoving shift. "
        "'ComovingWithTangential': impose the full comoving shift, including "
        "its tangential part. The latter includes the frame dragging of the "
        "spinning solutions, so the initial horizon rotation is zero and the "
        "orbital angular velocity is not added to it. May be useful for highly "
        "boosted, spinning black holes. 'ComovingWithBoostedTangential': like "
        "'Comoving', but the rigid horizon rotation is replaced by the "
        "rotation of the horizon generators of a black hole moving with the "
        "background shift at its center. 'ComovingWithConformalTangential': "
        "like 'Comoving', but the rigid horizon rotation is replaced by the "
        "tangential comoving shift of the solutions, plus the deviation of "
        "the horizon rotation from the Kerr value in terms of the rotational "
        "conformal Killing vectors of the horizons."
    ),
)
@click.option(
    "--pipeline-dir",
    "-d",
    type=click.Path(
        writable=True,
        path_type=Path,
    ),
    help="Directory of the simulation, in which the pipeline creates its runs.",
)
@scheduler_options
def generate_id_command(
    mass_ratio,
    dimensionless_spin_a,
    dimensionless_spin_b,
    separation,
    orbital_angular_velocity,
    radial_expansion_velocity,
    eccentricity,
    eccentricity_abs_tol,
    mean_anomaly_fraction,
    num_orbits,
    time_to_merger,
    evolution_lev,
    **kwargs,
):
    _rich_traceback_guard = True  # Hide traceback until here
    target_params = {
        "MassRatio": mass_ratio,
        "MassA": mass_ratio / (1.0 + mass_ratio),
        "MassB": 1.0 / (1.0 + mass_ratio),
        "DimensionlessSpinA": dimensionless_spin_a,
        "DimensionlessSpinB": dimensionless_spin_b,
        "Eccentricity": eccentricity,
        "EccentricityAbsoluteTolerance": eccentricity_abs_tol,
        "MeanAnomalyFraction": mean_anomaly_fraction,
        "NumOrbits": num_orbits,
        "TimeToMerger": time_to_merger,
        "CenterOfMass": [0.0, 0.0, 0.0],
        "AdmLinearMomentum": [0.0, 0.0, 0.0],
        "EvolutionLev": evolution_lev,
    }
    if kwargs["eccentricity_control"]:
        # Only circular orbits are currently supported for eccentricity control,
        # so set target eccentricity to zero
        target_params["Eccentricity"] = 0.0

    generate_id(
        target_params,
        separation=separation,
        orbital_angular_velocity=orbital_angular_velocity,
        radial_expansion_velocity=radial_expansion_velocity,
        **kwargs,
    )


if __name__ == "__main__":
    generate_id_command(help_option_names=["-h", "--help"])
