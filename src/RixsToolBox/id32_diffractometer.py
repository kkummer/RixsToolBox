"""Offline E4CH UB calculations using NumPy.

Angles are in degrees, lengths and wavelengths in Å, and UB in rad/Å.
The incident beam points along +x. The sample rotation is
Rz(th) @ Rx(chi) @ Rz(phi); th is libhkl's omega axis (the motor
angle), and the detector rotation is Rz(tth).

Example
-------
>>> oa0 = Reflection((0, 1, 0), Angles(7.18075578, 0, 0, 14.36151156))
>>> oa1 = Reflection((1, 0, 0), Angles(7.18075578, 0, 90, 14.36151156))
>>> d = FourCH((4, 4, 4, 90, 90, 90), oa0, oa1, wavelength=1)
>>> angles = d.forward((1, 0, 1), mode="constant_phi", value=90)[0]
>>> np.round(d.backward(angles), 8).tolist()
[1.0, 0.0, 1.0]
>>> [round(hkl[2], 3) for hkl, angles in d.fixed_tth(1, 0, 30)]
[-1.813, 1.813]
"""

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np


__all__ = ["Angles", "Reflection", "FourCH", "wavelength_from_energy"]

_TOL = 1e-12
_LIMIT_TOL_DEG = 1e-9
_X, _Y, _Z = np.eye(3)


class Angles(NamedTuple):
    """Sample th (omega), chi, phi, and detector tth, in degrees."""

    th: float
    chi: float
    phi: float
    tth: float


@dataclass(frozen=True)
class Reflection:
    """Indexed orientation reflection with its measured angles.

    Override wavelength if this reflection was measured at a different
    wavelength from the one supplied to FourCH.
    """

    hkl: tuple[float, float, float]
    angles: Angles
    wavelength: float | None = None


def _positive(value, name):
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def wavelength_from_energy(energy_ev):
    """Convert photon energy in eV to wavelength in Å."""
    return 12398.419843320026 / _positive(energy_ev, "energy_ev")


def _vector(values, length, name):
    result = np.asarray(values, dtype=float)
    if result.shape != (length,) or not np.isfinite(result).all():
        raise ValueError(f"{name} must contain {length} finite values")
    return result


def _rotation(axis, angle):
    """Active right-handed rotation about a unit vector."""
    x, y, z = axis
    skew = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    sine, cosine = np.sin(angle), np.cos(angle)
    return np.eye(3) + sine * skew + (1 - cosine) * (skew @ skew)


def _sample(angles):
    th, chi, phi = angles[:3]
    return _rotation(_Z, th) @ _rotation(_X, chi) @ _rotation(_Z, phi)


def _q(tth, wavelength):
    half = tth / 2
    return (4 * np.pi / wavelength * np.sin(half)) * np.array(
        [-np.sin(half), np.cos(half), 0.0]
    )


def _basis(first, second):
    first_norm, second_norm = np.linalg.norm(first), np.linalg.norm(second)
    if min(first_norm, second_norm) == 0:
        raise ValueError("The orientation vectors must be nonzero")
    x = first / first_norm
    z = np.cross(x, second / second_norm)
    z_norm = np.linalg.norm(z)
    if z_norm <= _TOL:
        raise ValueError("The orientation vectors must be nonparallel")
    z /= z_norm
    return np.column_stack((x, np.cross(z, x), z))


def _reciprocal(lattice):
    a, b, c, alpha, beta, gamma = _vector(lattice, 6, "lattice")
    if min(a, b, c) <= 0 or any(not 0 < angle < 180 for angle in (alpha, beta, gamma)):
        raise ValueError("Cell lengths must be positive and angles must be in (0, 180)")
    ca, cb, cg = np.cos(np.deg2rad([alpha, beta, gamma]))
    metric = np.array([[1, cg, cb], [cg, 1, ca], [cb, ca, 1]])
    try:
        # Inverting the direct basis yields an upper-triangular reciprocal
        # basis after rotating its first axis onto a* and its second into a*b*.
        direct = np.linalg.cholesky(metric).T * [a, b, c]
        reciprocal = 2 * np.pi * np.linalg.inv(direct).T
    except np.linalg.LinAlgError as exc:
        raise ValueError("The lattice does not define a nondegenerate cell") from exc
    return np.triu(_basis(*reciprocal.T[:2]).T @ reciprocal)


def _measured_q(reflection, default_wavelength):
    angles = np.deg2rad(_vector(reflection.angles, 4, "reflection angles"))
    wavelength = default_wavelength if reflection.wavelength is None else _positive(
        reflection.wavelength, "reflection wavelength"
    )
    if abs(np.sin(angles[3] / 2)) <= _TOL:
        raise ValueError("Each orientation reflection must have nonzero scattering angle")
    return _sample(angles).T @ _q(angles[3], wavelength)


def _wrap(angle):
    return (angle + np.pi) % (2 * np.pi) - np.pi


def _euler(matrix, fixed_axis, value):
    """Decompose Rz(th) Rx(chi) Rz(phi), including both signed chi branches."""
    sine = np.hypot(matrix[0, 2], matrix[1, 2])
    chi = np.arctan2(sine, matrix[2, 2])
    if sine <= _TOL:
        # At chi=0 or 180 only th ± phi is determined.
        combined = np.arctan2(matrix[1, 0], matrix[0, 0])
        sign = 1 if matrix[2, 2] > 0 else -1
        if fixed_axis == 0:
            th = value
        elif fixed_axis == 2:
            th = combined - sign * value
        else:
            th = combined
        return [(th, chi, sign * (combined - th))]
    th = np.arctan2(matrix[0, 2], -matrix[1, 2])
    phi = np.arctan2(matrix[2, 0], matrix[2, 1])
    return [(th, chi, phi), (th + np.pi, -chi, phi + np.pi)]


def _harmonic_roots(residual):
    """Find zeros of a first harmonic over one full revolution."""
    zero, half_turn = residual(0), residual(np.pi)
    offset = (zero + half_turn) / 2
    cosine = (zero - half_turn) / 2
    sine = residual(np.pi / 2) - offset
    amplitude = np.hypot(sine, cosine)
    if amplitude <= _TOL:
        if abs(offset) <= _TOL:
            return [0, np.pi / 2, np.pi, -np.pi / 2]
        return []
    if abs(offset) > amplitude + _TOL:
        return []
    phase = np.arctan2(sine, cosine)
    delta = np.arccos(np.clip(-offset / amplitude, -1, 1))
    return [phase + delta, phase - delta]


def _motor_residual(matrix, axis, value):
    sine, cosine = np.sin(value), np.cos(value)
    if axis == 0:
        return matrix[0, 2] * cosine + matrix[1, 2] * sine
    if axis == 1:
        return matrix[2, 2] - cosine
    return matrix[2, 0] * cosine - matrix[2, 1] * sine


class FourCH:
    """Orient an E4CH crystal from two indexed, nonparallel reflections.

    The first reflection defines the primary orientation direction. The
    second fixes the plane spanned by the two reflections. With measurement
    error, a single rotation generally cannot match both vectors exactly.
    Inspect orientation_residuals for the two measured minus fitted Q
    vectors at zero motor angles, in rad/Å.

    motor_limits maps axis names (th, chi, phi, tth) to inclusive
    (minimum, maximum) bounds in degrees. Omitted axes are unrestricted.

    surface_normal is the outward surface normal in reciprocal-lattice
    coordinates, e.g. (0, 0, 1) for the outward normal along +c*.
    """

    def __init__(self, lattice, oa0: Reflection, oa1: Reflection, *, wavelength,
                 motor_limits=None, surface_normal=None):
        self.wavelength = _positive(wavelength, "wavelength")
        self.set_motor_limits({} if motor_limits is None else motor_limits)
        self.b = _reciprocal(lattice)
        crystal = np.array([self.b @ _vector(r.hkl, 3, "reflection hkl") for r in (oa0, oa1)])
        measured = np.array([_measured_q(r, self.wavelength) for r in (oa0, oa1)])
        self.u = _basis(*measured) @ _basis(*crystal).T
        self.ub = self.u @ self.b
        self.orientation_residuals = measured - crystal @ self.u.T
        self._surface_normal = None
        if surface_normal is not None:
            normal = self.ub @ _vector(surface_normal, 3, "surface_normal")
            length = np.linalg.norm(normal)
            if length == 0:
                raise ValueError("surface_normal must be nonzero")
            self._surface_normal = normal / length

    def _require_surface_normal(self):
        if self._surface_normal is None:
            raise ValueError("Supply surface_normal when constructing FourCH")
        return self._surface_normal

    def surface_angles(self, angles) -> tuple[float, float]:
        """Return (incidence, exit) in degrees, measured from the surface plane.

        Incidence is positive for a beam directed into the selected face;
        exit is positive for a beam directed out of the selected face.
        """
        normal = self._require_surface_normal()
        motors = np.deg2rad(_vector(angles, 4, "angles"))
        lab_normal = _sample(motors) @ normal
        outgoing = _rotation(_Z, motors[3]) @ _X
        projections = [-(_X @ lab_normal), outgoing @ lab_normal]
        degrees = np.rad2deg(np.arcsin(np.clip(projections, -1.0, 1.0)))
        return tuple(map(float, degrees))

    def set_motor_limits(self, motor_limits):
        """Replace the configured bounds. Pass an empty mapping to clear them."""
        limits = {}
        for axis, bounds in motor_limits.items():
            if axis not in Angles._fields:
                raise ValueError(f"Unknown motor axis: {axis!r}; use th, chi, phi, or tth")
            lower, upper = _vector(bounds, 2, f"{axis} motor limits")
            if lower > upper:
                raise ValueError(f"{axis} minimum must be less than or equal to its maximum")
            limits[axis] = (lower, upper)
        self._motor_limits = limits

    def is_reachable(self, angles) -> bool:
        """Check (th, chi, phi, tth) against the configured motor bounds.

        This checks the supplied motor coordinates directly, with a
        1e-9 degree tolerance at the boundaries.
        """
        settings = Angles(*_vector(angles, 4, "angles"))
        return all(
            lower - _LIMIT_TOL_DEG <= getattr(settings, axis) <= upper + _LIMIT_TOL_DEG
            for axis, (lower, upper) in self._motor_limits.items()
        )

    def split_solutions(self, solutions) -> tuple[list[Angles], list[Angles]]:
        """Partition calculated angles into (reachable, outside_limits)."""
        reachable, outside_limits = [], []
        for angles in solutions:
            (reachable if self.is_reachable(angles) else outside_limits).append(angles)
        return reachable, outside_limits

    def _filter_solutions(self, solutions, reachable):
        if reachable is None:
            return solutions
        return [angles for angles in solutions if self.is_reachable(angles) == reachable]

    def backward(self, angles) -> tuple[float, float, float]:
        """Return (h, k, l) at angles ordered (th, chi, phi, tth)."""
        angles = np.deg2rad(_vector(angles, 4, "angles"))
        transfer = _sample(angles).T @ _q(angles[3], self.wavelength)
        return tuple(map(float, np.linalg.solve(self.ub, transfer)))

    def forward(
        self, hkl, *, mode="bissector", value=None, reference=None, reachable=None
    ) -> list[Angles]:
        """Return motor solutions for an HKL at both accessible detector signs.

        Modes are bissector (th=tth/2), constant_omega, constant_chi,
        constant_phi, psi_constant, double_diffraction, and equal_incidence_exit.
        Other modes are spec_omega (th minus tth/2), constant_alpha,
        constant_beta, and zone. Zone takes two HKLs in reference.
        The fixed surface angles and equal_incidence_exit require surface_normal.
        Equal incidence and exit returns front-face or
        grazing solutions with equal incidence and exit. Supply value
        in degrees for constant motor or psi modes. For psi_constant and
        double_diffraction, supply reference=(h2, k2, l2).

        A geometrically unreachable target returns an empty list. At a
        degeneracy, the result gives representative angles from the
        continuous family. Angles are reported modulo 360° except that
        a constrained motor keeps the supplied value. Results are ordered
        by positive detector branch first, then smaller absolute chi.
        Set reachable=True to keep solutions within the configured motor
        bounds, or reachable=False to keep those outside. The default
        returns all calculated solutions.
        """
        vector = self.ub @ _vector(hkl, 3, "hkl")
        sine = np.linalg.norm(vector) * self.wavelength / (4 * np.pi)
        solver = self._constraint(mode, value, reference)
        if mode == "zone" and abs(vector @ solver[2]) > _TOL * np.linalg.norm(vector):
            raise ValueError("Target HKL is outside the selected zone plane.")
        if sine <= _TOL:
            raise ValueError("Sample angles are undetermined at zero momentum transfer")
        if sine > 1 + _TOL:
            return []
        magnitude = np.rad2deg(2 * np.arcsin(min(sine, 1.0)))
        detector_angles = (magnitude, -magnitude)
        solutions = [
            angles
            for tth in detector_angles
            for angles in self._solve_at_tth(vector, tth, *solver)
        ]
        return self._filter_solutions(solutions, reachable)

    def fixed_tth(
        self, h=None, k=None, tth=None, *, l=None, mode="bissector",
        value=None, reference=None, reachable=None
    ) -> list[tuple[tuple[float, float, float], list[Angles]]]:
        """Solve for one free Miller index at a signed tth in degrees.

        Supply exactly two of h, k, and l. Leave the free index unspecified
        or set it to None, e.g. fixed_tth(h=1, k=None, l=2, tth=90).
        The positional form fixed_tth(h, k, tth) solves for l.

        Return ((h, k, l), list_of_Angles) pairs in increasing
        free-index order. With reachable=True, only roots with at least
        one motor solution within the limits are returned. Otherwise,
        roots may have empty angle lists.
        This calculation uses the full reciprocal metric for any lattice.
        """
        indices = (h, k, l)
        free_axes = [axis for axis, index in enumerate(indices) if index is None]
        if len(free_axes) != 1:
            raise ValueError("Supply exactly two of h, k, and l; the free index must be None")
        free_axis = free_axes[0]
        base_hkl = _vector([0 if index is None else index for index in indices], 3, "hkl")
        tth = _vector([tth], 1, "tth")[0]
        if not 0 < abs(tth) <= 180:
            raise ValueError("Fixed tth must satisfy 0 < abs(tth) <= 180 degrees")
        solver = self._constraint(mode, value, reference)
        origin, direction = self.ub @ base_hkl, self.ub[:, free_axis]
        direction_squared = direction @ direction
        center = -(origin @ direction) / direction_squared
        closest = origin + center * direction
        transfer = _q(np.deg2rad(tth), self.wavelength)
        radius_squared = transfer @ transfer
        closest_squared = closest @ closest
        gap = radius_squared - closest_squared
        tolerance = _TOL * max(radius_squared, closest_squared)
        if gap < -tolerance:
            return []
        if gap <= tolerance:
            roots = [center]
        else:
            offset = np.sqrt(gap / direction_squared)
            roots = [center - offset, center + offset]
        results = []
        for root in roots:
            vector = origin + root * direction
            if mode == "zone" and abs(vector @ solver[2]) > _TOL * np.linalg.norm(vector):
                continue
            angles = self._filter_solutions(
                self._solve_at_tth(origin + root * direction, tth, *solver), reachable
            )
            if angles or not reachable:
                base_hkl[free_axis] = root
                results.append((tuple(map(float, base_hkl)), angles))
        if mode == "zone" and not results and reachable is not True:
            raise ValueError("Target HKL is outside the selected zone plane.")
        return results

    def _constraint(self, mode, value, reference):
        reference_vector = None
        if mode in {"psi_constant", "double_diffraction"}:
            reference_vector = self.ub @ _vector(reference, 3, "reference")
            if not np.any(reference_vector):
                raise ValueError("reference must be nonzero")
        elif mode == "zone":
            first, second = reference
            reference_vector = _basis(self.ub @ _vector(first, 3, "zone HKL 1"),
                                      self.ub @ _vector(second, 3, "zone HKL 2"))[:, 2]
        elif mode in {"equal_incidence_exit", "constant_alpha", "constant_beta"}:
            reference_vector = self._require_surface_normal()
        if mode in {"constant_omega", "constant_chi", "constant_phi", "psi_constant", "constant_alpha", "constant_beta", "spec_omega"}:
            value = _vector([value], 1, "constraint value")[0]
        elif mode in {"bissector", "double_diffraction", "equal_incidence_exit", "zone"}:
            value = None
        else:
            raise ValueError(f"Unknown E4CH mode: {mode!r}")
        if mode in {"constant_alpha", "constant_beta"} and abs(value) > 90:
            raise ValueError("Surface angle must be between -90 and 90 degrees.")
        return mode, value, reference_vector

    def _solve_at_tth(self, vector, tth, mode, value_deg, reference):
        tth_rad = np.deg2rad(tth)
        q = _q(tth_rad, self.wavelength)
        q_hat = q / np.linalg.norm(q)
        if mode == "zone":
            nx, ny, nz = reference
            transverse = np.hypot(nx, ny)
            phi = np.arctan2(nx, ny) if transverse > _TOL else 0
            chi = np.arctan2(transverse, nz)
            solutions = []
            for c, p in ((chi, phi), (chi + np.pi, phi),
                         (-chi, phi + np.pi), (np.pi - chi, phi + np.pi)):
                planar = _rotation(_X, c) @ _rotation(_Z, p) @ vector
                th = np.arctan2(q[1], q[0]) - np.arctan2(planar[1], planar[0])
                candidate = Angles(*np.rad2deg(_wrap(np.array([th, c, p]))), tth)
                if candidate not in solutions:
                    solutions.append(candidate)
            return solutions
        if mode == "spec_omega":
            mode, value_deg = "constant_omega", value_deg + tth / 2
        vector_hat = vector / np.linalg.norm(vector)
        crystal_ref = _Z if abs(vector_hat @ _Z) < 0.9 else _X
        lab_ref = _Z
        axis = {"bissector": 0, "constant_omega": 0, "constant_chi": 1,
                "constant_phi": 2}.get(mode)
        value = None if value_deg is None else np.deg2rad(value_deg)
        if mode == "bissector":
            value_deg = tth / 2
            value = tth_rad / 2
        if mode == "psi_constant":
            crystal_ref = reference
            # libhkl measures psi about +Q from (kf × ki) × Q.
            lab_ref = np.cross(np.cross(_rotation(_Z, tth_rad) @ _X, _X), q_hat)
            if np.linalg.norm(lab_ref) <= _TOL:
                raise ValueError("Azimuth is undefined in exact backscattering")
            if np.linalg.norm(np.cross(vector_hat, reference / np.linalg.norm(reference))) <= _TOL:
                raise ValueError("Azimuth reference must be nonparallel to the target HKL")

        base = _basis(q_hat, lab_ref) @ _basis(vector_hat, crystal_ref).T

        def rotated(spin):
            return _rotation(q_hat, spin) @ base

        if mode == "psi_constant":
            roots = [value]
        elif mode == "equal_incidence_exit":
            # With equal signed angles, Q·n has the sign of both angles.
            if vector_hat @ reference < -_TOL:
                return []
            # Equality of the signed sines requires (ki + kf)·n = 0.
            beam_sum = _X + _rotation(_Z, tth_rad) @ _X
            roots = _harmonic_roots(lambda spin: beam_sum @ rotated(spin) @ reference)
        elif mode in {"constant_alpha", "constant_beta"}:
            beam = -_X if mode == "constant_alpha" else _rotation(_Z, tth_rad) @ _X
            roots = _harmonic_roots(lambda spin: beam @ rotated(spin) @ reference - np.sin(value))
        elif mode == "double_diffraction":
            # The second outgoing wavevector ki + R @ reference must have
            # the incident wavevector's magnitude.
            direction = reference / np.linalg.norm(reference)
            offset = self.wavelength * np.linalg.norm(reference) / (4 * np.pi)
            roots = _harmonic_roots(lambda spin: (rotated(spin) @ direction)[0] + offset)
        else:
            roots = _harmonic_roots(lambda spin: _motor_residual(rotated(spin), axis, value))

        solutions = []
        for spin in roots:
            for branch in _euler(rotated(spin), axis, value):
                motors = np.rad2deg(_wrap(np.array(branch)))
                if axis is not None:
                    if abs(_wrap(branch[axis] - value)) > 1e-8:
                        continue
                    motors[axis] = value_deg
                candidate = Angles(*map(float, motors), float(tth))
                if all(np.max(np.abs(_wrap(np.deg2rad(motors - previous[:3])))) > 1e-8
                       for previous in solutions):
                    solutions.append(candidate)
        return sorted(solutions, key=lambda angles: (abs(angles.chi), abs(angles.th), abs(angles.phi)))
    
    def zone_normal(self, hkl0, hkl1) -> tuple[float, float, float]:
        """Return the zone normal as a reciprocal-space azimuth reference.
    
        The two HKLs must be nonzero and nonparallel. Swapping them
        reverses the returned normal.
        """
        q0 = self.b @ _vector(hkl0, 3, "hkl0")
        q1 = self.b @ _vector(hkl1, 3, "hkl1")
    
        # _basis already checks for zero or parallel vectors.
        normal = _basis(q0, q1)[:, 2]
        reference = np.linalg.solve(self.b, normal)
        reference /= np.max(np.abs(reference))
        return tuple(map(float, reference))
