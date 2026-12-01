"""PyMcaQt widget for offline E4CH calculations.

The calculator is supplied by the id32_diffractometer package.
"""

import ast
import json
import math
import sys
from pathlib import Path

import numpy as np
from PyMca5.PyMcaGui import PyMcaQt as qt

try:
    from .id32_diffractometer import Angles, FourCH, Reflection, wavelength_from_energy
except ImportError:
    from id32_diffractometer import Angles, FourCH, Reflection, wavelength_from_energy



fourc_icon = [
    '64 64 61 1 ',
    '  c None',
    '. c #79532F',
    'X c #1F3857',
    'o c #203957',
    'O c #27415C',
    '+ c #3A4E59',
    '@ c #38546A',
    '# c #4D5D56',
    '$ c #505F58',
    '% c #4F6058',
    '& c #53635B',
    '* c #5A6B63',
    '= c #4F7B67',
    '- c #537A68',
    '; c #506C7A',
    ': c #626D67',
    '> c #68736D',
    ', c #736F59',
    '< c #9D4D12',
    '1 c #A44806',
    '2 c #A5561A',
    '3 c #885328',
    '4 c #A65E24',
    '5 c #A76B35',
    '6 c #A7652E',
    '7 c #967953',
    '8 c #A77847',
    '9 c #54826C',
    '0 c #5A8872',
    'q c #648977',
    'w c #748A7E',
    'e c #66937D',
    'r c #AA8355',
    't c #AC976F',
    'y c #98977C',
    'u c #6B9882',
    'i c #769787',
    'p c #7A958B',
    'a c #74A08A',
    's c #7FA893',
    'd c #819B8D',
    'f c #849E90',
    'g c #86AB98',
    'h c #89B39E',
    'j c #ADA885',
    'k c #ADB496',
    'l c #87A7A2',
    'z c #8EB7A2',
    'x c #95B9A6',
    'c c #9CBEB2',
    'v c #A0BFAD',
    'b c #B0BDA2',
    'n c #A0C0AE',
    'm c #B0C3AA',
    'M c #A8CBB8',
    'N c #B1CDB6',
    'B c #AED1BD',
    'V c #B1D2BE',
    'C c #B2D5C1',
    'Z c #B3D7C3',
    'A c #B2D5C1',
    '                                                                ',
    '                                                                ',
    '                                                                ',
    '                                                                ',
    '                              -=--                              ',
    '                        -=90euiaaiue09=-                        ',
    '                      =0ugxMBVCCCCVBMxgu0=-                     ',
    '                   -9ehMVCCCCCCCCCCCCCZVMhu9-                   ',
    '                 -9uxVCCCCCCCCCZZCCCCCkbCCVxu9-                 ',
    '                =qhVCCCCCCCCCCVllVCCCk4jZCCCVhq=                ',
    '               9iMCCCCCCCCCCCZlOOlZCm51tZCCCCCMi9               ',
    '              0gVCCCCCCCCCCCCZlOOlZN811rCCCCCCCVg0              ',
    '            -0zCCCCCCCCCCCCCCCVllVCVt228VCCCCCCCCz0-            ',
    '            0xCCCCCCCCCCCCCCCCCZZCCZk2jmVCCCCCCCCCx0            ',
    '           0zCCCCCCCCCCCCCCCCCCCCCCCt6NZCCCCCCCCCCCz0           ',
    '          9gCCCCCCCCCCCCCCCCCCCCCCCV5rCCCCCCCCCCCCCCg9          ',
    '         =aVCCCCCCCCCCCCCCCCCCCBBCZb2jZCCCCCCCCCCCCCVi=         ',
    '         qMCCCCCBMVBBCCCCCCCCCB;;BZt4mCCCCCBMVBBCCCCCMq         ',
    '        9hCCVvnx>>xw>dBnVCCCCCB;;MV88VCVcnx>>xw>dBnVCCh9        ',
    '       -uVCCd**       i*iMZCCCCBBCm4tZCd**       i*iMZVu=       ',
    '       9xBfg            $xhBCCCCCZj2kgg            %xhBx9       ',
    '       uBp#               $wBCCCCCr5w#               %wMu       ',
    '      -sx                  *nVCCCN68                  *Mg-      ',
    '      0q&                   *pVcck2.                   :q0      ',
    '     -0*                     &p@@71         ooo         &--     ',
    '     -q                       s@+31         ooo          q=     ',
    '     *#                       *py<1                      &*     ',
    '     &#                       #q71                       #%     ',
    '     :                         i81                        *     ',
    '    &&                         ,21                        *     ',
    '    ##                         .<                         #$    ',
    '    &&           ooo           <1           ooo           ##    ',
    '    ::           ooo           .3           ooo           ##    ',
    '    $#                         ##                         &&    ',
    '    &#                         ##                         :     ',
    '                               #                          $     ',
    '     *                        ###                        #&     ',
    '     &#                        +##                       &*     ',
    '     :&          ooo          +Xo#          ooo          &>     ',
    '       #         ooo         ##Xo #         ooo         #*      ',
    '      >$#                    #    ##                    #>      ',
    '        #                  #       #                  #  >      ',
    '      >> ##               ##        ##               ##         ',
    '       >  ##            #            ##            #    >       ',
    '       >>    ##      # ##               ##      # ##            ',
    '        >     # ### ##         oo        # ### ##      >        ',
    '                               oo                     >         ',
    '         >>                                           >         ',
    '                                                     >          ',
    '           >                                        >           ',
    '            >                                      >            ',
    '             >                                    >             ',
    '             >>                oo                >              ',
    '               >               oo               >               ',
    '                >>                             >                ',
    '                  >>                         >                  ',
    '                    >                      >                    ',
    '                      > >              >>>                      ',
    '                        > > > > > > >>>                         ',
    '                              > >                               ',
    '                                                                ',
    '                                                                ',
    '                                                                ',
    '                                                                ',
]










_Q_MARKER_COLOR = "#b45309"
_Q_CONSTRAINT_LINE = {"color": "#223d73", "linestyle": "-.", "linewidth": 0.8}
_TARGET_HKL_DEFAULT = (0, 0, 1)
_Q_START_HKL = (0.1, 0, 1.2)
_Q_EXPLORER_DEFAULTS = (75, -90, 45, 150)
_AXES = ("th", "chi", "phi", "tth")
_HKL = ("h", "k", "l")
_HKL_LABELS = ("H", "K", "L")
_MODES = (
    ("Bisecting (th = tth / 2)", "bissector"),
    ("Fixed theta", "constant_omega"),
    ("Fixed omega", "spec_omega"),
    ("Zone (fixed chi and phi)", "zone"),
    ("Fixed incidence (alpha)", "constant_alpha"),
    ("Fixed exit (beta)", "constant_beta"),
    ("Fixed chi", "constant_chi"),
    ("Fixed phi", "constant_phi"),
    ("Fixed azimuth (ψ)", "psi_constant"),
    ("Double diffraction", "double_diffraction"),
    ("Equal incidence and exit", "equal_incidence_exit"),
)


class _OrientationAngleSpinBox(qt.QDoubleSpinBox):
    def mousePressEvent(self, event):
        if event.button() == qt.Qt.MouseButton.LeftButton:
            option = qt.QStyleOptionSpinBox()
            self.initStyleOption(option)
            position = event.position().toPoint() if hasattr(event, "position") else event.pos()
            control = self.style().hitTestComplexControl(
                qt.QStyle.ComplexControl.CC_SpinBox, option, position, self,
            )
            if control == qt.QStyle.SubControl.SC_SpinBoxUp:
                self.stepUp()
                event.accept()
                return
            if control == qt.QStyle.SubControl.SC_SpinBoxDown:
                self.stepDown()
                event.accept()
                return
        super().mousePressEvent(event)


def _number(value, minimum=-1e6, maximum=1e6, *, step=1.0, single_click=False):
    field = _OrientationAngleSpinBox() if single_click else qt.QDoubleSpinBox()
    field.setDecimals(4)
    field.setRange(minimum, maximum)
    field.setSingleStep(step)
    field.setValue(value)
    field.setAlignment(qt.Qt.AlignmentFlag.AlignRight | qt.Qt.AlignmentFlag.AlignVCenter)
    return field


def _values(fields):
    return tuple(field.value() for field in fields)


def _tinted_group(title, color):
    group = qt.QGroupBox(title)
    palette = group.palette()
    role = qt.QPalette.ColorRole.Window
    base = palette.color(role)
    tint = qt.QColor(color)
    background = qt.QColor.fromRgbF(
        0.8 * base.redF() + 0.2 * tint.redF(),
        0.8 * base.greenF() + 0.2 * tint.greenF(),
        0.8 * base.blueF() + 0.2 * tint.blueF(),
    )
    palette.setColor(role, background)
    group.setPalette(palette)
    group.setAutoFillBackground(True)
    return group


def _heading(text):
    label = qt.QLabel(text)
    label.setAlignment(qt.Qt.AlignmentFlag.AlignCenter)
    return label


def _fields(layout, labels, values, *, step):
    fields = []
    for col, (name, value) in enumerate(zip(labels, values)):
        field = _number(value, step=step)
        layout.addWidget(_heading(name), 0, col)
        layout.addWidget(field, 1, col)
        fields.append(field)
    return fields


def _number_row(labels, values, *, step=1.0):
    widget = qt.QWidget()
    layout = qt.QGridLayout(widget)
    layout.setContentsMargins(0, 0, 0, 0)
    return widget, _fields(layout, labels, values, step=step)


def _inline_hkl(layout, values):
    fields = []
    for index, (label, value) in enumerate(zip(_HKL_LABELS, values)):
        if index:
            layout.addSpacing(12)
        field = _number(value, step=0.01)
        layout.addWidget(qt.QLabel(label))
        layout.addWidget(field)
        fields.append(field)
    return fields


class _ResultsTable(qt.QTableWidget):
    """Read-only result cells with tab-separated clipboard copying."""

    def keyPressEvent(self, event):
        if not event.matches(qt.QKeySequence.StandardKey.Copy):
            super().keyPressEvent(event)
            return
        selected = {(item.row(), item.column()): item.text() for item in self.selectedItems()}
        if selected:
            rows, columns = zip(*selected)
            text = "\n".join(
                "\t".join(selected.get((row, col), "") for col in range(min(columns), max(columns) + 1))
                for row in range(min(rows), max(rows) + 1)
            )
            qt.QApplication.clipboard().setText(text)
        event.accept()


class _QSpaceCanvases(qt.QWidget):
    """Fit both plot canvases side by side in the available area."""

    _minimum_side = 260
    _spacing = 10

    def __init__(self, scattering, projection, cursor, projection_status):
        super().__init__()
        self._scattering = scattering, cursor
        self._projection = projection, projection_status
        for widget in (*self._scattering, *self._projection):
            widget.setParent(self)
        self._readout_height = 2 * projection_status.fontMetrics().lineSpacing() + 4
        self.setMinimumHeight(self._minimum_side + self._readout_height)
        self.set_projection_visible(True)

    def set_projection_visible(self, visible):
        self._paired = visible
        for widget in self._projection:
            widget.setVisible(visible)
        self.setMinimumWidth(2 * self._minimum_side + self._spacing
                             if visible else self._minimum_side)
        self._position_canvases()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._position_canvases()

    def _position_canvases(self):
        columns = 2 if self._paired else 1
        gap = self._spacing if self._paired else 0
        width = max(0, (self.width() - gap) // columns)
        height = max(0, self.height() - self._readout_height)
        pairs = (self._scattering, self._projection) if self._paired else (self._scattering,)
        for column, (canvas, readout) in enumerate(pairs):
            x = column * (width + gap)
            canvas.setGeometry(x, 0, width, height)
            readout.setGeometry(x, height, width, self._readout_height)


def _table(headers):
    table = _ResultsTable(0, len(headers))
    table.setHorizontalHeaderLabels(headers)
    table.setEditTriggers(qt.QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(qt.QAbstractItemView.SelectionBehavior.SelectItems)
    table.setSelectionMode(qt.QAbstractItemView.SelectionMode.ExtendedSelection)
    table.verticalHeader().hide()
    table.horizontalHeader().setSectionResizeMode(qt.QHeaderView.ResizeMode.Stretch)
    return table


def _fill(table, rows):
    table.setRowCount(len(rows))
    muted = table.palette().brush(qt.QPalette.ColorGroup.Disabled, qt.QPalette.ColorRole.Text)
    red = qt.QBrush(qt.QColor("#e53935"))
    for row, (values, red_columns) in enumerate(rows):
        outside_limits = values[-1] is False
        for column, value in enumerate(values):
            if isinstance(value, bool):
                label = "Yes" if value else "No"
            else:
                label = f"{value:.4f}" if isinstance(value, (int, float)) else str(value)
            item = qt.QTableWidgetItem(label)
            item.setTextAlignment(qt.Qt.AlignmentFlag.AlignCenter)
            if column in red_columns:
                item.setForeground(red)
            elif outside_limits:
                item.setForeground(muted)
            table.setItem(row, column, item)


def _projection_roots(a, b, c):
    """Solve a cos(x) + b sin(x) = c, returning both angular branches."""
    amplitude = np.hypot(a, b)
    valid = (amplitude > 1e-13) & (np.abs(c) <= amplitude + 1e-12)
    ratio = np.divide(c, amplitude, out=np.zeros_like(amplitude), where=valid)
    delta = np.arccos(np.clip(ratio, -1, 1))
    phase = np.arctan2(b, a)
    return np.where(valid[..., None], np.stack((phase - delta, phase + delta), axis=-1), 0)


def _periodic_motor_limit(angle, low, high):
    """Test whether any equivalent sample motor setting is within bounds."""
    tolerance = np.deg2rad(1e-9)
    return (angle - low + tolerance) % (2 * np.pi) <= high - low + 2 * tolerance


def _projection_depths(closest, perpendicular, unit, elastic, detector_limits, constraint):
    """Sample the elastic chord and include exact motor and zone intersections."""
    inside = perpendicular <= elastic * (1 + 1e-12)
    chord = np.sqrt(np.maximum(elastic**2 - perpendicular**2, 0))
    if constraint is not None and constraint[0] == "zone":
        normal = constraint[2]
        slope = unit @ normal
        if abs(slope) > 1e-12:
            depth = -(closest @ normal) / slope
            valid = inside & (np.abs(depth) <= chord + 1e-12 * elastic)
            return depth[:, None], valid[:, None]

    detector_bounds = elastic * np.abs(np.sin(np.clip(detector_limits, -np.pi, np.pi) / 2))
    offsets = np.sqrt(np.maximum(detector_bounds**2 - perpendicular[:, None]**2, 0))
    depths = np.column_stack((
        chord[:, None] * np.linspace(-1, 1, 17), -offsets, offsets,
    ))
    if constraint is not None and constraint[0] == "zone":
        inside &= np.abs(closest @ constraint[2]) <= 1e-12 * elastic
    return depths, np.broadcast_to(inside[:, None], depths.shape)


def _projection_flags(targets, tth, limits, normal, constraint=None):
    """Return filter coverage for unit Q directions, using analytic spin intervals."""
    x_axis, _, z_axis = np.eye(3)
    tth = np.broadcast_to(tth, (len(targets),))
    q = np.sign(tth)[:, None] * np.column_stack((
        -np.sin(tth / 2), np.cos(tth / 2), np.zeros_like(tth),
    ))
    # R(spin) maps target Q to lab Q. Every entry is a first harmonic.
    reference = np.where((np.abs(targets[:, 2]) < 0.9)[:, None], z_axis, x_axis)
    transverse = np.cross(targets, reference)
    transverse /= np.linalg.norm(transverse, axis=1, keepdims=True)
    side = np.cross(transverse, targets)
    lab_side = np.cross(z_axis, q)
    constant = q[:, :, None] * targets[:, None, :]
    cosine = (lab_side[:, :, None] * side[:, None, :] +
              z_axis[None, :, None] * transverse[:, None, :])
    sine = (z_axis[None, :, None] * side[:, None, :] -
            lab_side[:, :, None] * transverse[:, None, :])

    # A filter can change truth value only at these equalities. Include
    # the equality points themselves for tangencies and fixed motor ranges.
    coefficients = np.stack((cosine, sine, constant), axis=-1)
    residuals = []

    def motor_residual(axis, angle):
        c, s = np.cos(angle), np.sin(angle)
        if axis == 0:
            return coefficients[:, 0, 2] * c + coefficients[:, 1, 2] * s
        if axis == 1:
            residual = coefficients[:, 2, 2].copy()
            residual[:, 2] -= c[:, 0] if np.ndim(c) else c
            return residual
        return coefficients[:, 2, 0] * c - coefficients[:, 2, 1] * s

    motor_possible = (limits[3, 0] - 2e-11 <= tth) & (tth <= limits[3, 1] + 2e-11)
    fixed_axis = None
    constraint_residual = None
    constraint_facing = None
    allowed_target = np.ones(len(targets), dtype=bool)
    outgoing = np.column_stack((np.cos(tth), np.sin(tth), np.zeros_like(tth)))
    if constraint is not None:
        mode, value, reference = constraint
        fixed_axis = {"bissector": 0, "constant_omega": 0, "constant_chi": 1,
                      "constant_phi": 2, "spec_omega": 0}.get(mode)
        if fixed_axis is not None:
            fixed_angle = (tth[:, None] / 2 + value if mode == "spec_omega"
                           else tth[:, None] / 2 if mode == "bissector" else value)
            residuals.append(motor_residual(fixed_axis, fixed_angle))
        elif mode == "psi_constant":
            ref = reference - (targets @ reference)[:, None] * targets
            length = np.linalg.norm(ref, axis=1)
            allowed_target &= (length > 1e-12) & (np.abs(tth) < np.pi - 1e-12)
            ref /= np.maximum(length, 1e-15)[:, None]
            lab_ref = -np.sign(np.sin(tth))[:, None] * lab_side
            desired = np.cos(value) * lab_ref + np.sin(value) * np.cross(q, lab_ref)
            constraint_residual = np.einsum("ni,nijc,nj->nc", np.cross(q, desired),
                                             coefficients, ref)
            constraint_facing = np.einsum("ni,nijc,nj->nc", desired, coefficients, ref)
        elif mode == "equal_incidence_exit":
            allowed_target &= targets @ normal >= -1e-12
            constraint_residual = np.einsum("ni,nijc,j->nc", outgoing + x_axis,
                                             coefficients, normal)
        elif mode in ("constant_alpha", "constant_beta"):
            beam = outgoing if mode == "constant_beta" else -np.broadcast_to(x_axis, outgoing.shape)
            constraint_residual = np.einsum("ni,nijc,j->nc", beam, coefficients, normal)
            constraint_residual[:, 2] -= np.sin(value)
        elif mode == "zone":
            allowed_target &= np.abs(targets @ reference) <= 1e-10
            constraint_residual = np.einsum("ni,nijc,j->nc", lab_side, coefficients, reference)
        elif mode == "double_diffraction":
            direction, offset = reference
            constraint_residual = coefficients[:, 0].transpose(0, 2, 1) @ direction
            constraint_residual[:, 2] += offset
        if constraint_residual is not None:
            residuals.append(constraint_residual)

    if motor_possible.any():
        for axis, (low, high) in enumerate(limits[:3]):
            if high - low < 2 * np.pi:
                residuals.extend(motor_residual(axis, edge) for edge in (low, high))
    if motor_possible.any() or fixed_axis is not None:
        # Euler branches meet at chi = 0 or 180 degrees.
        residuals.extend(motor_residual(1, edge) for edge in (0, np.pi))

    if normal is not None:
        incidence = -np.einsum("njc,j->nc", coefficients[:, 0], normal)
        exit_angle = np.einsum("ni,nijc,j->nc", outgoing, coefficients, normal)
        surface = (incidence, exit_angle)
        residuals.extend(surface)
    if residuals:
        a, b, c = np.moveaxis(np.stack(residuals, axis=1), -1, 0)
        cuts = np.sort(_projection_roots(a, b, -c).reshape(len(targets), -1) % (2 * np.pi),
                       axis=1)
        ends = np.column_stack((cuts[:, 1:], cuts[:, 0] + 2 * np.pi))
        spins = np.concatenate((cuts, (cuts + ends) / 2), axis=1)
    else:
        spins = np.zeros((len(targets), 1))

    cos_spin, sin_spin = np.cos(spins), np.sin(spins)

    def element(row, col):
        return (constant[:, None, row, col] + cos_spin * cosine[:, None, row, col] +
                sin_spin * sine[:, None, row, col])

    def harmonic(coeff):
        a, b, c = coeff.T
        return a[:, None] * cos_spin + b[:, None] * sin_spin + c[:, None]

    motor = np.zeros(spins.shape, dtype=bool)
    accepted = np.broadcast_to(allowed_target[:, None], spins.shape).copy()
    if constraint_residual is not None:
        accepted &= np.abs(harmonic(constraint_residual)) <= 2e-11
    if constraint_facing is not None:
        accepted &= harmonic(constraint_facing) > 0
    if motor_possible.any() or fixed_axis is not None:
        chi_sine = np.hypot(element(0, 2), element(1, 2))
        chi_cosine = element(2, 2)
        chi = np.arctan2(chi_sine, chi_cosine)
        th = np.arctan2(element(0, 2), -element(1, 2))
        phi = np.arctan2(element(2, 0), element(2, 1))
        fixed_match = np.zeros(spins.shape, dtype=bool)
        singular = chi_sine < 1e-11
        if singular.any():
            combined = np.arctan2(element(1, 0), element(0, 0))
            sign = np.where(chi_cosine >= 0, 1, -1)
        for branch in ((th, chi, phi), (th + np.pi, -chi, phi + np.pi)):
            branch = list(branch)
            matches = True
            if fixed_axis is not None:
                matches = _periodic_motor_limit(branch[fixed_axis], fixed_angle, fixed_angle)
                if singular.any() and fixed_axis != 1:
                    matches |= singular
                    if fixed_axis == 0:
                        branch[2] = np.where(singular, sign * (combined - fixed_angle), branch[2])
                    else:
                        branch[0] = np.where(singular, combined - sign * fixed_angle, branch[0])
                branch[fixed_axis] = fixed_angle
                fixed_match |= matches
            within = [_periodic_motor_limit(angle, low, high)
                      if axis != fixed_axis else
                      (low - 2e-11 <= angle) & (angle <= high + 2e-11)
                      for axis, (angle, (low, high)) in enumerate(zip(branch, limits))]
            motor |= matches & within[0] & within[1] & within[2]
        if singular.any() and fixed_axis in (None, 1):
            low_th, high_th = limits[0]
            low_phi, high_phi = limits[2]
            low = np.where(sign > 0, low_th + low_phi, low_th - high_phi)
            high = np.where(sign > 0, high_th + high_phi, high_th - low_phi)
            chi_ok = (_periodic_motor_limit(chi, *limits[1]) if fixed_axis is None else
                      fixed_match & (limits[1, 0] - 2e-11 <= fixed_angle) &
                      (fixed_angle <= limits[1, 1] + 2e-11))
            motor[singular] = (_periodic_motor_limit(combined, low, high) & chi_ok)[singular]
        if fixed_axis is not None:
            accepted &= fixed_match
    motor &= motor_possible[:, None]

    passed = motor.astype(np.uint8)
    if normal is not None:
        for bit, coeff in zip((2, 4), surface):
            passed |= bit * (harmonic(coeff) >= -2e-12).astype(np.uint8)
    subsets = np.arange(8, dtype=np.uint8)
    return np.any(accepted[..., None] & ((passed[..., None] & subsets) == subsets), axis=1)


def _plane_pose_flags(points, tth, sample, chi_phi, limits, normal, constraint):
    """Test scattering solutions in the selected plane with chi and phi held."""
    q_direction = tth / 2 + np.sign(tth) * np.pi / 2
    th = q_direction - np.arctan2(points[:, 1], points[:, 0])
    motor = (
        _periodic_motor_limit(th, *limits[0]) &
        np.all((limits[1:3, 0] - 2e-11 <= chi_phi) &
               (chi_phi <= limits[1:3, 1] + 2e-11)) &
        (limits[3, 0] - 2e-11 <= tth) & (tth <= limits[3, 1] + 2e-11)
    )
    passed = motor.astype(np.uint8)
    if normal is not None:
        nx, ny, _ = sample @ normal
        incidence = -nx * np.cos(th) + ny * np.sin(th)
        outgoing = nx * np.cos(th - tth) - ny * np.sin(th - tth)
        passed |= 2 * (incidence >= -2e-12).astype(np.uint8)
        passed |= 4 * (outgoing >= -2e-12).astype(np.uint8)

    accepted = np.ones(len(points), dtype=bool)
    if constraint is not None:
        mode, value, reference = constraint
        fixed = {"bissector": (th, tth / 2), "constant_omega": (th, value),
                 "constant_chi": (chi_phi[0], value), "constant_phi": (chi_phi[1], value)}
        if mode in fixed:
            actual, required = fixed[mode]
            accepted &= _periodic_motor_limit(actual, required, required)
        elif mode == "spec_omega":
            accepted &= _periodic_motor_limit(th - tth / 2, value, value)
        elif mode == "constant_alpha":
            accepted &= np.abs(incidence - np.sin(value)) <= 2e-11
        elif mode == "constant_beta":
            accepted &= np.abs(outgoing - np.sin(value)) <= 2e-11
        elif mode == "zone":
            accepted &= np.linalg.norm((sample @ reference)[:2]) <= 1e-10
        elif mode == "equal_incidence_exit":
            accepted &= (np.abs(incidence - outgoing) <= 2e-11) & (incidence >= -2e-12)
        elif mode == "double_diffraction":
            direction, offset = reference
            rx, ry, _ = sample @ direction
            accepted &= np.abs(rx * np.cos(th) - ry * np.sin(th) + offset) <= 2e-11
        elif mode == "psi_constant":
            rx, ry, rz = sample @ reference
            azimuth = np.arctan2(points[:, 1], points[:, 0])
            along = -rx * np.sin(azimuth) + ry * np.cos(azimuth)
            # libhkl's azimuth zero is opposite the transverse lab
            # direction for positive tth and reverses on the other arm.
            actual = np.arctan2(-np.sign(tth) * rz, -np.sign(tth) * along)
            accepted &= (np.hypot(along, rz) > 1e-12) & (np.abs(tth) < np.pi - 1e-12)
            accepted &= _periodic_motor_limit(actual, value, value)
    subsets = np.arange(8, dtype=np.uint8)
    return accepted[:, None] & ((passed[:, None] & subsets) == subsets)


def _projection_contours(coordinates, coverage, classify, subset):
    """Trace filled regions and refine edge crossings with the coverage predicate."""
    from contourpy import contour_generator
    from matplotlib.path import Path

    x, y = coordinates
    paths, codes = contour_generator(
        x=x, y=y, z=coverage, fill_type="OuterCode").filled(0.5, 1.5)
    if not paths:
        return None
    vertices = np.concatenate(paths)
    codes = np.concatenate(codes)
    # The initial contour vertices lie halfway along a grid edge. Refine
    # each crossed edge without building a finer grid over the whole ellipse.
    step = np.array([x[1] - x[0], y[1] - y[0]])
    origin = np.array([x[0], y[0]])
    grid = (vertices - origin) / step
    low_index = np.floor(grid + 1e-7).astype(int)
    high_index = low_index + (np.abs(grid - low_index) > 0.25)
    low = origin + step * low_index
    high = origin + step * high_index
    low_passes = coverage[low_index[:, 1], low_index[:, 0]]
    for _ in range(7):
        middle = (low + high) / 2
        same = classify(middle)[:, subset] == low_passes
        low[same], high[~same] = middle[same], middle[~same]
    return Path((low + high) / 2, codes)


def _q_sample_rotation(angles):
    th, chi, phi = np.deg2rad(angles)
    ct, st = np.cos(th), np.sin(th)
    cc, sc = np.cos(chi), np.sin(chi)
    cp, sp = np.cos(phi), np.sin(phi)
    return (
        np.array([[ct, -st, 0], [st, ct, 0], [0, 0, 1]])
        @ np.array([[1, 0, 0], [0, cc, -sc], [0, sc, cc]])
        @ np.array([[cp, -sp, 0], [sp, cp, 0], [0, 0, 1]])
    )



def _align_q_plane(ub, vectors, current, bounds):
    """Solve chi and phi that put the requested plane in the lab XY plane."""
    first, second = np.asarray(vectors) @ ub.T
    lengths = np.linalg.norm([first, second], axis=1)
    if not lengths.all():
        raise ValueError("Plane vectors must be nonzero.")
    normal = np.cross(first / lengths[0], second / lengths[1])
    length = np.linalg.norm(normal)
    if length <= 1e-12:
        raise ValueError("Plane vectors must be nonparallel.")
    nx, ny, nz = normal / length
    transverse = np.hypot(nx, ny)
    if transverse <= 1e-12:
        candidates = [(0, current[1]), (180, current[1])]
    else:
        phi = np.rad2deg(np.arctan2(nx, ny))
        chi = np.rad2deg(np.arctan2(transverse, nz))
        candidates = [(chi, phi), (chi + 180, phi),
                      (-chi, phi + 180), (180 - chi, phi + 180)]
    low, high = np.asarray(bounds, dtype=float).T
    angles = np.asarray(candidates)
    min_turn = np.ceil((low - angles - 1e-9) / 360)
    max_turn = np.floor((high - angles + 1e-9) / 360)
    valid = np.all(min_turn <= max_turn, axis=1)
    if not valid.any():
        raise ValueError("No chi and phi settings within the motor limits align this plane.")
    turns = np.clip(np.rint((current - angles) / 360), min_turn, max_turn)
    angles = np.clip((angles + 360 * turns)[valid], low, high)
    return angles[np.argmin(np.linalg.norm(angles - current, axis=1))]


def _q_drag_angles(target, current, bounds, elastic, sample, chi_phi, limits,
                   normal, constraint, subset):
    """Find the outermost feasible Q on the segment from zero to the cursor."""
    length = np.linalg.norm(target)
    if length <= 1e-12 * elastic:
        return None
    azimuth = np.arctan2(target[1], target[0])
    magnitude = 2 * np.arcsin(min(length / elastic, 1))
    th_low, th_high = np.deg2rad(bounds[0])
    tth_low, tth_high = np.deg2rad(bounds[1])
    previous_th, previous_tth = np.deg2rad(current)
    candidates = []

    for sense in (1, -1):
        low, high = (tth_low, tth_high) if sense == 1 else (-tth_high, -tth_low)
        low, high = max(low, 1e-9), min(high, magnitude)
        if low > high + 1e-12:
            continue
        high = max(high, low)
        offset = sense * np.pi / 2 - azimuth
        slope = sense / 2
        cuts = [low, high]

        def add_crossings(intercept, rate, boundaries, period):
            start, end = sorted((intercept + rate * low, intercept + rate * high))
            for boundary in boundaries:
                first = int(np.ceil((start - boundary) / period))
                last = int(np.floor((end - boundary) / period))
                for turn in range(first, last + 1):
                    cuts.append((boundary + period * turn - intercept) / rate)

        add_crossings(offset, slope, (th_low, th_high), 2 * np.pi)
        if normal is not None and (subset & 6):
            nx, ny, _ = sample @ normal
            gamma = np.arctan2(ny, nx)
            if subset & 2:
                add_crossings(offset + gamma, slope, (np.pi / 2,), np.pi)
            if subset & 4:
                add_crossings(offset + gamma, -slope, (np.pi / 2,), np.pi)
        if constraint is not None:
            mode, value, reference = constraint
            if mode == "constant_omega":
                add_crossings(offset, slope, (value,), 2 * np.pi)
            elif mode == "double_diffraction":
                direction, shift = reference
                rx, ry, _ = sample @ direction
                roots = _projection_roots(np.array(rx), -ry, -shift)
                add_crossings(offset, slope, roots, 2 * np.pi)

        cuts = np.unique(np.clip(cuts, low, high))
        midpoints = (cuts[:-1] + cuts[1:]) / 2
        # Include candidates just inside intervals in case the boundary
        # itself is singular or rounding puts the spin box outside it.
        inside_edges = cuts[1:] - np.minimum((cuts[1:] - cuts[:-1]) / 4, 2e-6)
        radii = np.unique(np.concatenate((cuts, midpoints, inside_edges)))
        detector = sense * radii
        points = np.broadcast_to(target, (len(radii), 2))
        allowed = _plane_pose_flags(points, detector, sample, chi_phi, limits,
                                    normal, constraint)[:, subset]
        th = offset + slope * radii
        min_turn = np.ceil((th_low - th - 1e-10) / (2 * np.pi))
        max_turn = np.floor((th_high - th + 1e-10) / (2 * np.pi))
        turns = np.clip(np.rint((previous_th - th) / (2 * np.pi)), min_turn, max_turn)
        th += turns * 2 * np.pi
        for index in np.flatnonzero(allowed & (min_turn <= max_turn)):
            travel = np.hypot(th[index] - previous_th, detector[index] - previous_tth)
            candidates.append((-radii[index], travel, th[index], detector[index]))

    if candidates:
        return np.rad2deg(min(candidates)[2:])
    return None


def _projection_ray_candidates(target, boundary, reachable):
    """Find outermost reachable positions along the finite cursor ray."""
    target = np.asarray(target, dtype=float)
    if not np.any(target):
        return []
    samples = np.linspace(0, 1, 65)
    if boundary is not None:
        vertices = boundary.vertices
        connected = boundary.codes[1:] != boundary.MOVETO
        first = vertices[:-1][connected]
        edges = vertices[1:][connected] - first
        denominator = target[0] * edges[:, 1] - target[1] * edges[:, 0]
        crosses = np.abs(denominator) > 1e-14
        first, edges, denominator = first[crosses], edges[crosses], denominator[crosses]
        along_ray = (first[:, 0] * edges[:, 1] - first[:, 1] * edges[:, 0]) / denominator
        along_edge = (first[:, 0] * target[1] - first[:, 1] * target[0]) / denominator
        crossings = along_ray[(along_edge >= 0) & (along_edge <= 1) &
                              (along_ray > 0) & (along_ray < 1)]
        cuts = np.unique(np.r_[0, crossings, 1])
        samples = np.unique(np.r_[samples, cuts, (cuts[:-1] + cuts[1:]) / 2])

    good = reachable(samples[:, None] * target)
    # A ray can cross several disjoint reachable regions. Refine the
    # outer end of each, then try the regions from the cursor inward.
    ends = np.flatnonzero(good & ~np.r_[good[1:], False])
    begin = samples[ends]
    low = begin.copy()
    high = samples[np.minimum(ends + 1, len(samples) - 1)]
    if len(low):
        for _ in range(12):
            mid = (low + high) / 2
            accepted = reachable(mid[:, None] * target)
            low[accepted], high[~accepted] = mid[accepted], mid[~accepted]
    return [fraction * target for fraction in np.unique(np.r_[low, begin])[::-1]]


class FourCHWidget(qt.QWidget):
    """Shared alignment and forward/backward panels for the FourCH solver."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Four-circle diffraction calculator")
        self.setWindowIcon(qt.QIcon(qt.QPixmap(fourc_icon)))
        self._shared_fields = []
        self._trajectory = []
        self._q_constraint_pending = False
        self._forward_trajectory_points = []
        self._forward_timer = qt.QTimer(self)
        self._forward_timer.setSingleShot(True)
        self._forward_timer.timeout.connect(self._calculate_forward)
        self._backward_timer = qt.QTimer(self)
        self._backward_timer.setSingleShot(True)
        self._backward_timer.timeout.connect(self._calculate_backward)

        layout = qt.QVBoxLayout(self)
        layout.addWidget(self._build_alignment())
        self._tabs = qt.QTabWidget()
        self._tabs.addTab(self._build_forward(), "HKL -> angles")
        self._tabs.addTab(self._build_backward(), "angles -> HKL")
        self._qspace_timer = qt.QTimer(self)
        self._qspace_timer.setSingleShot(True)
        self._qspace_timer.timeout.connect(self._plot_qspace)
        self._tabs.addTab(self._build_qspace(), "Q space")
        for calculation_field, q_field in zip(self._forward_hkl, self._q_target_hkl):
            calculation_field.valueChanged.connect(q_field.setValue)
            q_field.valueChanged.connect(calculation_field.setValue)
        self._tabs.addTab(self._build_trajectory(), "Q-space trajectory")
        self._tabs.currentChanged.connect(self._queue_qspace)
        layout.addWidget(self._tabs, 1)

        # Fit the energy range, decimals, and suffix using the active Qt style.
        spin_boxes = self.findChildren(qt.QDoubleSpinBox)
        width = self._energy.sizeHint().width()
        for field in spin_boxes:
            field.setFixedWidth(width)

        for field in self._shared_fields:
            field.valueChanged.connect(self._queue_calculations)
        for field in (*self._lattice, *(field for row in self._orientation for field in row)):
            field.valueChanged.connect(self._update_zone_angles)
        self._use_surface.toggled.connect(self._update_surface_constraint)
        self._use_surface.toggled.connect(self._queue_calculations)
        self._fixed_tth_mode.toggled.connect(self._update_calculation_type)
        self._free_index.currentIndexChanged.connect(self._update_calculation_type)
        self._tth.valueChanged.connect(self._queue_forward)
        self._tth.valueChanged.connect(self._sync_fixed_q_tth)
        self._energy.valueChanged.connect(self._refresh_wavelength)
        self._wavelength.valueChanged.connect(self._refresh_energy)
        self._update_surface_constraint(self._use_surface.isChecked())
        self._update_calculation_type()
        calculator = self._calculator()
        angles = calculator.forward(_Q_START_HKL, **self._forward_options(calculator))
        candidates = self._q_target_candidates(calculator, [(_Q_START_HKL, angles)])
        self._apply_q_solution(candidates, update_target=False)
        self._queue_backward()

    def _build_alignment(self):
        panel = qt.QWidget()
        layout = qt.QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)

        instrument = _tinted_group("Instrument", "#69a9ee")
        instrument_layout = qt.QVBoxLayout(instrument)
        beam = qt.QHBoxLayout()
        self._energy = _number(930, 0.001, 99_999, step=10.0)
        self._energy.setSuffix(" eV")
        self._wavelength_angstrom = wavelength_from_energy(self._energy.value())
        self._wavelength = _number(
            self._wavelength_angstrom,
            wavelength_from_energy(self._energy.maximum()),
            wavelength_from_energy(self._energy.minimum()),
            step=0.1,
        )
        self._wavelength.setSuffix(" Å")
        beam_fields = qt.QFormLayout()
        beam_fields.addRow("Photon energy", self._energy)
        beam_fields.addRow("Wavelength", self._wavelength)
        beam.addLayout(beam_fields)
        edit_limits = qt.QToolButton()
        edit_limits.setText("Edit motor limits")
        edit_limits.setCheckable(True)
        limit_panel = qt.QWidget()
        limit_grid = qt.QGridLayout(limit_panel)
        limit_grid.setContentsMargins(0, 0, 0, 0)
        self._limits = {}
        for col, (name, bounds) in enumerate(
            zip(_AXES, ((-10, 180), (-135, -45), (-45, 135), (0, 150))), 1
        ):
            limit_grid.addWidget(_heading(f"{name} (°)"), 0, col)
            pair = [_number(value) for value in bounds]
            for row, field in enumerate(pair, 1):
                limit_grid.addWidget(field, row, col)
            self._limits[name] = pair
        limit_grid.addWidget(qt.QLabel("Minimum"), 1, 0)
        limit_grid.addWidget(qt.QLabel("Maximum"), 2, 0)
        edit_limits.toggled.connect(limit_panel.setVisible)
        limit_panel.hide()
        beam.addSpacing(16)
        beam.addWidget(edit_limits, alignment=qt.Qt.AlignmentFlag.AlignTop)
        beam.addStretch()
        instrument_layout.addLayout(beam)
        instrument_layout.addWidget(limit_panel, alignment=qt.Qt.AlignmentFlag.AlignLeft)
        instrument_layout.addStretch()
        lattice = _tinted_group("Lattice", "#e2b451")
        lattice_grid = qt.QGridLayout(lattice)
        self._lattice = []
        for row, (labels, values, step) in enumerate((
            (("a (Å)", "b (Å)", "c (Å)"), (4, 4, 10), 0.1),
            (("α (°)", "β (°)", "γ (°)"), (90, 90, 90), 1.0),
        )):
            for column, (label, value) in enumerate(zip(labels, values)):
                field = _number(value, step=step)
                lattice_grid.addWidget(qt.QLabel(label), row, 2 * column)
                lattice_grid.addWidget(field, row, 2 * column + 1)
                self._lattice.append(field)
        lattice_grid.setColumnStretch(6, 1)
        lattice_grid.setRowStretch(2, 1)

        top = qt.QHBoxLayout()
        top.addWidget(lattice, 1)
        top.addWidget(instrument, 1)
        layout.addLayout(top)

        orientations = _tinted_group("Orientation", "#68bf9c")
        orientation_layout = qt.QVBoxLayout(orientations)
        reflection_rows = qt.QWidget()
        grid = qt.QGridLayout(reflection_rows)
        grid.setContentsMargins(0, 0, 0, 0)
        self._orientation = []
        presets = ((0, 0, 1, 20, -90, 45, 40), (1, 0, 1, 30, -90, 45, 40))
        names = ("Primary reflection or0", "Secondary reflection or1")
        for row, (name, preset) in enumerate(zip(names, presets), 1):
            grid.addWidget(qt.QLabel(name), row, 0)
            fields = []
            for col, (name, value) in enumerate(
                zip((*_HKL_LABELS, "th (°)", "chi (°)", "phi (°)", "tth (°)"), preset), 1
            ):
                if row == 1:
                    grid.addWidget(_heading(name), 0, col)
                is_angle = col > len(_HKL)
                field = _number(value, step=1.0 if is_angle else 0.01, single_click=is_angle)
                grid.addWidget(field, row, col)
                fields.append(field)
            self._orientation.append(fields)
        grid.addWidget(qt.QLabel("Outward surface normal"), 3, 0)
        self._use_surface = qt.QCheckBox("Use surface normal")
        self._use_surface.setChecked(True)
        self._normal = []
        for column, value in enumerate((0, 0, 1), 1):
            field = _number(value, step=0.01)
            grid.addWidget(field, 3, column)
            self._normal.append(field)
            self._use_surface.toggled.connect(field.setEnabled)
        grid.addWidget(self._use_surface, 3, 4, 1, 4, qt.Qt.AlignmentFlag.AlignLeft)
        orientation_layout.addWidget(reflection_rows, alignment=qt.Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(orientations)
        layout.addWidget(self._build_calculation_type())

        self._shared_fields.extend(
            [*self._lattice, *self._normal]
            + [field for row in self._orientation for field in row]
            + [field for pair in self._limits.values() for field in pair]
        )
        return panel

    def _build_calculation_type(self):
        panel = qt.QWidget()
        layout = qt.QHBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        tint = "#c490e3"
        type_group = _tinted_group("Calculation type", tint)
        type_group.setSizePolicy(qt.QSizePolicy.Policy.Fixed, type_group.sizePolicy().verticalPolicy())
        modes = qt.QVBoxLayout(type_group)
        layout.addWidget(type_group)
        hkl_mode = qt.QRadioButton("3D (HKL → angles)")
        self._fixed_tth_mode = qt.QRadioButton("2D (fixed tth)")
        hkl_mode.setChecked(True)
        modes.addWidget(hkl_mode)
        fixed = qt.QHBoxLayout()
        fixed.addWidget(self._fixed_tth_mode)
        fixed.addSpacing(12)
        self._free_index = qt.QComboBox()
        self._free_index.addItems(_HKL_LABELS)
        self._free_index.setCurrentIndex(2)
        self._tth = _number(_Q_EXPLORER_DEFAULTS[3], -180, 180)
        self._tth.setSuffix(" °")
        fixed.addWidget(qt.QLabel("Free index"))
        fixed.addWidget(self._free_index)
        fixed.addSpacing(12)
        fixed.addWidget(qt.QLabel("tth"))
        fixed.addWidget(self._tth)
        modes.addLayout(fixed)
        modes.addStretch()
        self._mode = qt.QComboBox()
        for label, name in _MODES:
            self._mode.addItem(label, name)
        constraint = _tinted_group("Calculation constraint", tint)
        grid = qt.QGridLayout(constraint)
        grid.setAlignment(qt.Qt.AlignmentFlag.AlignTop | qt.Qt.AlignmentFlag.AlignLeft)
        grid.addWidget(qt.QLabel("Constraint"), 0, 0)
        self._mode.setCurrentIndex(self._mode.findData("constant_phi"))
        grid.addWidget(self._mode, 1, 0)

        self._constraint_label = _heading("")
        self._constraint_value = _number(0)
        self._constraint_values = {
            "constant_chi": -90.0, "constant_phi": 45.0,
            "constant_omega": 45.0, "constant_alpha": 45.0, "constant_beta": 45.0,
            "psi_constant": -90.0,
        }
        self._constraint_mode = None
        self._constraint_value.setSuffix(" °")
        grid.addWidget(self._constraint_label, 0, 1)
        grid.addWidget(self._constraint_value, 1, 1)

        self._reference_label = qt.QLabel("Reference HKL")
        grid.addWidget(self._reference_label, 1, 2)
        self._hkl_headings = [_heading(label) for label in _HKL_LABELS]
        for col, heading in enumerate(self._hkl_headings, 3):
            grid.addWidget(heading, 0, col)
        self._reference = [_number(value, step=0.01) for value in (0, 0, 1)]
        for col, field in enumerate(self._reference, 3):
            grid.addWidget(field, 1, col)

        self._zone_vectors = []
        self._zone_labels = []
        for row, hkl in enumerate(((1, 1, 0), (0, 0, 1)), 1):
            label = qt.QLabel(f"HKL {row}")
            self._zone_labels.append(label)
            grid.addWidget(label, row, 2)
            fields = [_number(value, step=0.01) for value in hkl]
            for col, field in enumerate(fields, 3):
                grid.addWidget(field, row, col)
            self._zone_vectors.append(fields)
        self._zone_angles = (qt.QLabel("χ: —"), qt.QLabel("φ: —"))
        for row, label in enumerate(self._zone_angles, 1):
            grid.addWidget(label, row, 6)
        layout.addWidget(constraint, 1)

        return panel

    def _build_forward(self):
        panel = qt.QWidget()
        layout = qt.QVBoxLayout(panel)
        form = qt.QFormLayout()
        form.setFieldGrowthPolicy(qt.QFormLayout.FieldGrowthPolicy.FieldsStayAtSizeHint)
        target = qt.QWidget()
        target_layout = qt.QHBoxLayout(target)
        target_layout.setContentsMargins(0, 0, 0, 0)
        self._forward_hkl = _inline_hkl(target_layout, _TARGET_HKL_DEFAULT)
        form.addRow("Target", target)

        layout.addLayout(form)

        action = qt.QHBoxLayout()
        self._reachable = qt.QCheckBox("Reachable only")
        self._reachable.setChecked(True)
        self._reachable.setToolTip("Uncheck to show solutions outside the motor limits in grey.")
        self._add_forward_to_trajectory = qt.QPushButton("Add selected solutions to Q-space trajectory")
        font = self._add_forward_to_trajectory.font()
        font.setBold(True)
        self._add_forward_to_trajectory.setFont(font)
        self._add_forward_to_trajectory.setEnabled(False)
        self._add_forward_to_trajectory.clicked.connect(self._save_forward_selection)
        action.addWidget(self._reachable)
        action.addWidget(self._add_forward_to_trajectory)
        action.addStretch()
        layout.addLayout(action)

        self._forward_status = qt.QLabel()
        self._forward_status.setWordWrap(True)
        layout.addWidget(self._forward_status)
        self._forward_results = _table(
            (*_HKL_LABELS, "th (°)", "chi (°)", "phi (°)", "tth (°)",
             "Incidence (°)", "Exit (°)", "Within limits")
        )
        self._forward_results.itemSelectionChanged.connect(self._update_forward_trajectory_button)
        layout.addWidget(self._forward_results, 1)

        self._mode.currentIndexChanged.connect(self._update_forward_form)
        for field in self._forward_hkl:
            field.valueChanged.connect(self._queue_forward)
        for field in (self._constraint_value, *self._reference):
            field.valueChanged.connect(self._queue_constraint)
        for row in self._zone_vectors:
            for field in row:
                field.valueChanged.connect(self._queue_constraint)
                field.valueChanged.connect(self._update_zone_angles)
        self._reachable.toggled.connect(self._queue_forward)
        return panel

    def _build_backward(self):
        panel = qt.QWidget()
        layout = qt.QVBoxLayout(panel)
        row, self._backward_angles = _number_row(
            ("th (°)", "chi (°)", "phi (°)", "tth (°)"), (20, -90.5, 45, 40)
        )
        layout.addWidget(row, alignment=qt.Qt.AlignmentFlag.AlignLeft)
        self._backward_status = qt.QLabel()
        self._backward_status.setWordWrap(True)
        layout.addWidget(self._backward_status)
        self._backward_results = _table((*_HKL_LABELS, "Incidence (°)", "Exit (°)", "Within limits"))
        layout.addWidget(self._backward_results, 1)
        for field in self._backward_angles:
            field.valueChanged.connect(self._queue_backward)
        return panel

    def _refresh_wavelength(self, energy):
        self._wavelength_angstrom = wavelength_from_energy(energy)
        blocked = self._wavelength.blockSignals(True)
        self._wavelength.setValue(self._wavelength_angstrom)
        self._wavelength.blockSignals(blocked)
        self._queue_calculations()

    def _refresh_energy(self, wavelength):
        self._wavelength_angstrom = wavelength
        blocked = self._energy.blockSignals(True)
        self._energy.setValue(wavelength_from_energy(1.0) / wavelength)
        self._energy.blockSignals(blocked)
        self._queue_calculations()

    def _update_calculation_type(self):
        fixed = self._fixed_tth_mode.isChecked()
        self._free_index.setEnabled(fixed)
        self._tth.setEnabled(fixed)
        for axis, field in enumerate(self._forward_hkl):
            field.setEnabled(not fixed or axis != self._free_index.currentIndex())
        self._q_detector_angle.setEnabled(not fixed)
        self._sync_q_rotation_limits()
        if not fixed:
            self._q_projection_drag = False
        for axis, field in enumerate(self._q_target_hkl):
            field.setEnabled(not fixed or axis != self._free_index.currentIndex())
        self._update_forward_form()
        self._queue_qspace()

    def _update_surface_constraint(self, enabled):
        for mode in ("equal_incidence_exit", "constant_alpha", "constant_beta"):
            index = self._mode.findData(mode)
            self._mode.model().item(index).setEnabled(enabled)
            if not enabled and self._mode.currentIndex() == index:
                self._mode.setCurrentIndex(self._mode.findData("constant_phi"))

    def _update_forward_form(self):
        mode = self._mode.currentData()
        labels = {
            "constant_omega": "th", "constant_chi": "chi",
            "constant_phi": "phi", "psi_constant": "Azimuth ψ",
            "spec_omega": "omega", "constant_alpha": "alpha", "constant_beta": "beta",
        }
        if mode != self._constraint_mode:
            if self._constraint_mode in labels:
                self._constraint_values[self._constraint_mode] = self._constraint_value.value()
            self._constraint_mode = mode
            if mode in labels:
                self._constraint_value.setValue(self._constraint_values.get(mode, 0.0))
        self._constraint_label.setVisible(mode in labels)
        self._constraint_value.setVisible(mode in labels)
        self._constraint_label.setText(labels.get(mode, ""))
        show_reference = mode in ("psi_constant", "double_diffraction")
        show_zone = mode == "zone"
        for label in self._zone_angles:
            label.setVisible(show_zone)
        for widget in (self._reference_label, *self._reference):
            widget.setVisible(show_reference)
        for widget in self._hkl_headings:
            widget.setVisible(show_reference or show_zone)
        for label, fields in zip(self._zone_labels, self._zone_vectors):
            label.setVisible(show_zone)
            for field in fields:
                field.setVisible(show_zone)
        self._reference_label.setText("Second reflection HKL" if mode == "double_diffraction"
                                      else "Azimuth reference HKL")
        self._update_zone_angles()
        self._queue_constraint()

    def _queue_constraint(self):
        self._queue_forward()
        if self._fixed_tth_mode.isChecked():
            self._q_constraint_pending = True
        self._queue_qspace()

    def _build_qspace(self):
        # Import after PyMcaQt so Matplotlib uses the same Qt binding.
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        panel = qt.QWidget()
        layout = qt.QHBoxLayout(panel)
        sidebar = qt.QWidget()
        sidebar.setMinimumWidth(420)
        controls = qt.QVBoxLayout(sidebar)
        controls.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(sidebar)
        plot = qt.QVBoxLayout()
        layout.addLayout(plot, 3)
        def separator():
            line = qt.QFrame()
            line.setFrameShape(qt.QFrame.Shape.HLine)
            line.setFrameShadow(qt.QFrame.Shadow.Sunken)
            controls.addWidget(line)

        self._q_plane_controls = qt.QWidget()
        vectors = qt.QGridLayout(self._q_plane_controls)
        vectors.setContentsMargins(0, 0, 0, 0)
        for column, label in enumerate(_HKL_LABELS, 1):
            vectors.addWidget(_heading(label), 0, column)
        self._plane_vectors = []
        self._q_plane_pending = False
        for row, values in enumerate(((1, 0, 0), (0, 0, 1)), 1):
            vectors.addWidget(qt.QLabel(f"Plane vector {row}"), row, 0)
            fields = []
            for column, value in enumerate(values, 1):
                field = _number(value, step=0.01)
                field.setKeyboardTracking(False)
                field.valueChanged.connect(self._mark_q_plane_pending)
                vectors.addWidget(field, row, column)
                fields.append(field)
            self._plane_vectors.append(fields)
        self._q_apply_plane = qt.QPushButton("Apply plane")
        self._q_apply_plane.setEnabled(False)
        self._q_apply_plane.setToolTip("Align the entered HKL plane by moving chi and phi.")
        self._q_apply_plane.clicked.connect(self._apply_q_plane)
        vectors.addWidget(self._q_apply_plane, 3, 0, 1, 4, qt.Qt.AlignmentFlag.AlignHCenter)
        controls.addWidget(self._q_plane_controls, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        separator()
        self._q_target_row = qt.QWidget()
        target_controls = qt.QVBoxLayout(self._q_target_row)
        target_controls.setContentsMargins(0, 0, 0, 0)
        target_layout = qt.QHBoxLayout()
        target_controls.addLayout(target_layout)
        target_layout.addWidget(qt.QLabel("Target HKL"), alignment=qt.Qt.AlignmentFlag.AlignBottom)
        target_fields, self._q_target_hkl = _number_row(_HKL_LABELS, _TARGET_HKL_DEFAULT, step=0.01)
        target_layout.addWidget(target_fields)
        for field in self._q_target_hkl:
            field.valueChanged.connect(self._queue_qspace)
            field.setToolTip("Set a fixed index; the free index is solved at the selected tth.")
        move_target = qt.QPushButton("Move Q to target")
        move_target.clicked.connect(self._move_q_to_target)
        target_controls.addWidget(move_target, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        controls.addWidget(self._q_target_row, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        separator()
        self._q_fixed_cache = None
        self._q_fixed_hover = None
        self._q_projection_clip = None
        self._q_projection_point = None
        self._q_projection_drag = False
        self._q_rotation_row, fields = _number_row(_AXES, _Q_EXPLORER_DEFAULTS)
        self._q_rotation_fields = fields[:3]
        self._q_detector_angle = fields[3]
        for field in fields:
            field.setRange(-180, 180)
            field.setSingleStep(1)
            field.setSuffix(" °")
        for field in self._q_rotation_fields:
            field.valueChanged.connect(self._set_q_rotation)
        self._q_detector_angle.valueChanged.connect(self._queue_qspace)
        self._q_detector_angle.setToolTip(
            "Detector angle for the Q arrow. Calculation settings controls the fixed-tth map."
        )
        self._q_rotation_row.setToolTip("Sample motor angles use the UB orientation reflections.")
        controls.addWidget(self._q_rotation_row, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        self._q_reset = qt.QPushButton("Reset rotations")
        self._q_reset.clicked.connect(self._reset_q_rotation)
        controls.addWidget(self._q_reset, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        separator()
        controls.addWidget(qt.QLabel("Restrict accessible Q-space to"),
                           alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        filters = qt.QHBoxLayout()
        self._q_motor_limits = qt.QCheckBox("Motor limits")
        self._q_motor_limits.setChecked(True)
        self._q_incidence = qt.QCheckBox("Incidence ≥ 0°")
        self._q_exit = qt.QCheckBox("Exit ≥ 0°")
        self._q_incidence.setChecked(True)
        self._q_exit.setChecked(True)
        for checkbox in (self._q_motor_limits, self._q_incidence, self._q_exit):
            filters.addWidget(checkbox)
        self._q_motor_limits.toggled.connect(self._sync_q_rotation_limits)
        for checkbox in (self._q_incidence, self._q_exit):
            checkbox.toggled.connect(self._queue_qspace)
            checkbox.setEnabled(self._use_surface.isChecked())
            self._use_surface.toggled.connect(checkbox.setEnabled)
        self._q_apply_constraint = qt.QCheckBox("Calculation constraint")
        filters.addWidget(self._q_apply_constraint)
        self._q_apply_constraint.toggled.connect(self._queue_qspace)
        controls.addLayout(filters)
        controls.setAlignment(filters, qt.Qt.AlignmentFlag.AlignHCenter)
        separator()
        self._q_projection_direction = qt.QComboBox()
        self._q_projection_direction.addItems(_HKL_LABELS)
        self._q_projection_direction.setCurrentIndex(2)
        self._q_projection_direction.currentIndexChanged.connect(self._update_q_projection_direction)
        self._q_show_scattering_plane = qt.QCheckBox("Show scattering plane in projection")
        self._q_show_scattering_plane.setChecked(True)
        self._q_show_scattering_plane.toggled.connect(self._queue_qspace)
        self._qspace_status = qt.QLabel()
        self._qspace_status.setWordWrap(True)
        self._qspace_status.setAlignment(qt.Qt.AlignmentFlag.AlignHCenter)
        controls.addWidget(self._qspace_status)
        projection_figure = Figure()
        projection_figure.subplots_adjust(left=0.22, right=0.94, bottom=0.25, top=0.83)
        self._q_projection_axes = projection_figure.add_subplot()
        self._q_projection_canvas = FigureCanvasQTAgg(projection_figure)
        self._q_projection_status = qt.QLabel()
        self._q_projection_status.setWordWrap(True)
        self._q_projection_canvas.mpl_connect("button_press_event", self._start_projection_drag)
        self._q_projection_canvas.mpl_connect("motion_notify_event", self._move_projection_point)
        self._q_projection_canvas.mpl_connect("motion_notify_event", self._show_projection_hkl)
        self._q_projection_canvas.mpl_connect("figure_leave_event", self._show_projection_hkl)
        self._q_projection_canvas.mpl_connect("button_release_event", self._end_projection_drag)
        add_current = qt.QPushButton("Add to Q-space trajectory")
        font = add_current.font()
        font.setBold(True)
        add_current.setFont(font)
        add_current.clicked.connect(self._add_current_q_to_trajectory)
        controls.addWidget(add_current, alignment=qt.Qt.AlignmentFlag.AlignHCenter)
        controls.addStretch()
        self._q_rotation = _q_sample_rotation(_Q_EXPLORER_DEFAULTS[:3])
        figure = Figure()
        figure.subplots_adjust(left=0.22, right=0.94, bottom=0.25, top=0.83)
        self._qspace_axes = figure.add_subplot()
        self._qspace_canvas = FigureCanvasQTAgg(figure)
        self._qspace_cursor = qt.QLabel("Scattering plane")
        self._q_plot_canvases = _QSpaceCanvases(
            self._qspace_canvas, self._q_projection_canvas,
            self._qspace_cursor, self._q_projection_status,
        )
        self._q_fit_accessible = False
        self._q_view_limits = {}
        self._q_axis_units = {}
        self._q_target_click = None
        self._q_plane_coverage = None
        self._q_pan = None
        navigation = qt.QHBoxLayout()
        navigation.addStretch()
        for label, fit in (("Reset zoom", False), ("Zoom to accessible Q-space", True)):
            button = qt.QPushButton(label)
            button.clicked.connect(lambda checked=False, fit=fit: self._set_q_view(fit))
            navigation.addWidget(button)
        navigation.addSpacing(12)
        navigation.addWidget(qt.QLabel("Project along"))
        navigation.addWidget(self._q_projection_direction)
        navigation.addWidget(self._q_show_scattering_plane)
        navigation.addStretch()
        plot.addLayout(navigation)
        plot.addWidget(self._q_plot_canvases, 1)
        for canvas in (self._qspace_canvas, self._q_projection_canvas):
            canvas.mpl_connect("resize_event", self._queue_qspace)
            canvas.mpl_connect("scroll_event", self._zoom_q_view)
            canvas.mpl_connect("button_press_event", self._start_q_pan)
            canvas.mpl_connect("motion_notify_event", self._move_q_pan)
            canvas.mpl_connect("button_release_event", self._end_q_pan)
            canvas.mpl_connect("button_press_event", self._start_q_target_click)
            canvas.mpl_connect("motion_notify_event", self._cancel_q_target_click_on_drag)
            canvas.mpl_connect("button_release_event", self._finish_q_target_click)
        self._qspace_hkl = None
        self._q_lab_to_plane = None
        self._q_projection_to_plane = None
        self._q_tip_drag = False
        self._q_arrow_state = None
        self._qspace_canvas.mpl_connect("motion_notify_event", self._show_qspace_hkl)
        self._qspace_canvas.mpl_connect("button_press_event", self._start_q_tip_drag)
        self._qspace_canvas.mpl_connect("motion_notify_event", self._move_q_tip)
        self._qspace_canvas.mpl_connect("button_release_event", self._end_q_tip_drag)
        self._qspace_canvas.mpl_connect("figure_leave_event", self._show_qspace_hkl)
        for pair in self._limits.values():
            for field in pair:
                field.valueChanged.connect(self._sync_q_rotation_limits)
        self._sync_q_rotation_limits()
        return panel

    def _set_q_view(self, fit_accessible):
        self._q_fit_accessible = fit_accessible
        self._q_view_limits.clear()
        self._q_pan = None
        self._queue_qspace()

    @staticmethod
    def _q_control_pressed(event):
        return ("ctrl" in (event.key or "").split("+")
                or bool(qt.QApplication.keyboardModifiers() & qt.Qt.KeyboardModifier.ControlModifier))

    def _set_q_view_limits(self, ax, limits):
        self._q_view_limits[ax] = limits
        ax.set(xlim=limits[0], ylim=limits[1])
        ax.figure.canvas.draw_idle()

    def _q_view_links(self, source):
        if self._q_projection_to_plane is None:
            return None, None
        if source is self._qspace_axes:
            _, frame, _ = self._projection_frame()
            return self._q_projection_axes, (self._qspace_hkl @ frame).T
        return self._qspace_axes, self._q_projection_to_plane

    def _zoom_q_view(self, event):
        ax = event.inaxes
        if ax not in (self._qspace_axes, self._q_projection_axes) or not event.step:
            return
        if (ax.get_aspect() == "auto" or event.xdata is None or event.ydata is None
                or self._q_pan is not None or self._q_tip_drag or self._q_projection_drag):
            return
        factor = 1.2 ** -float(np.clip(event.step, -10, 10))
        center = np.array([event.xdata, event.ydata])[:, None]
        limits = np.array([ax.get_xlim(), ax.get_ylim()])
        limits = center + (limits - center) * factor
        self._set_q_view_limits(ax, limits)

        other, transform = self._q_view_links(ax)
        if other is None or not other.get_visible() or other.get_aspect() == "auto":
            return
        shared = np.any(np.abs(transform) > 1e-10, axis=1)
        bounds = np.array([other.get_xlim(), other.get_ylim()])
        midpoint = bounds.mean(axis=1)
        midpoint[shared] = (transform @ limits.mean(axis=1))[shared]
        half_width = np.diff(bounds, axis=1)[:, 0] * factor / 2
        self._set_q_view_limits(other, np.column_stack((midpoint - half_width, midpoint + half_width)))

    def _match_q_plot_scale(self, plots):
        spans = {}
        for ax in plots:
            if ax not in self._q_axis_units or not ax.get_visible():
                continue
            box = ax.get_position(original=True).transformed(ax.figure.transFigure)
            pixels = np.array([box.width, box.height])
            if np.all(pixels > 0):
                spans[ax] = pixels / self._q_axis_units[ax]
        if not spans:
            return

        bounds = {ax: np.array([ax.get_xlim(), ax.get_ylim()]) for ax in spans}
        q_per_pixel = max(np.max(np.diff(bounds[ax], axis=1)[:, 0] / span)
                          for ax, span in spans.items())
        for ax, span in spans.items():
            midpoint = bounds[ax].mean(axis=1)
            half_width = span * q_per_pixel / 2
            limits = np.column_stack((midpoint - half_width, midpoint + half_width))
            ax.set(xlim=limits[0], ylim=limits[1])

    def _align_automatic_q_views(self):
        plane, projection = self._qspace_axes, self._q_projection_axes
        _, forward = self._q_view_links(plane)
        if forward is None:
            return
        reverse = self._q_projection_to_plane
        plane_bounds = np.array([plane.get_xlim(), plane.get_ylim()])
        projection_bounds = np.array([projection.get_xlim(), projection.get_ylim()])
        # A shared axis has a one-to-one mapping in both directions. Use
        # the union so both automatic views still contain their full regions.
        for axis, row in enumerate(forward):
            components = np.flatnonzero(np.abs(row) > 1e-10)
            if len(components) != 1:
                continue
            index = components[0]
            reciprocal = np.zeros(2)
            reciprocal[axis] = 1 / row[index]
            if not np.allclose(reverse[index], reciprocal, atol=1e-10, rtol=0):
                continue
            combined = np.r_[projection_bounds[axis], row[index] * plane_bounds[index]]
            projection_bounds[axis] = combined.min(), combined.max()
            plane_bounds[index] = np.sort(projection_bounds[axis] / row[index])
        plane.set(xlim=plane_bounds[0], ylim=plane_bounds[1])
        projection.set(xlim=projection_bounds[0], ylim=projection_bounds[1])

    def _start_q_pan(self, event):
        ax = event.inaxes
        if event.button != 1 or ax not in (self._qspace_axes, self._q_projection_axes):
            return
        if self._q_control_pressed(event):
            inverse = ax.transData.frozen().inverted()
            origin = inverse.transform((event.x, event.y))
            limits = {
                plot: np.array([plot.get_xlim(), plot.get_ylim()])
                for plot in (self._qspace_axes, self._q_projection_axes)
                if plot.get_visible() and plot.get_aspect() != "auto"
            }
            if ax in limits:
                other, linked = self._q_view_links(ax)
                self._q_pan = ax, inverse, origin, limits, other, linked if other in limits else None

    def _move_q_pan(self, event):
        if self._q_pan is None:
            return
        ax, inverse, origin, limits, other, linked = self._q_pan
        if event.canvas is ax.figure.canvas:
            shift = origin - inverse.transform((event.x, event.y))
            self._set_q_view_limits(ax, limits[ax] + shift[:, None])
            if linked is not None:
                other_shift = linked @ shift
                self._set_q_view_limits(other, limits[other] + other_shift[:, None])

    def _end_q_pan(self, event):
        if event.button == 1:
            self._q_pan = None

    def _start_q_target_click(self, event):
        if (event.button == 1 and event.inaxes in (self._qspace_axes, self._q_projection_axes)
                and not self._q_control_pressed(event)):
            self._q_target_click = event.inaxes, event.x, event.y

    def _cancel_q_target_click_on_drag(self, event):
        if self._q_target_click is not None:
            ax, x, y = self._q_target_click
            if event.canvas is ax.figure.canvas and np.hypot(event.x - x, event.y - y) > 4:
                self._q_target_click = None

    def _finish_q_target_click(self, event):
        if event.button != 1 or self._q_target_click is None:
            return
        self._cancel_q_target_click_on_drag(event)
        click = self._q_target_click
        self._q_target_click = None
        if click is None or event.inaxes is not click[0] or event.xdata is None or event.ydata is None:
            return
        point = np.array([[event.xdata, event.ydata]])
        if event.inaxes is self._qspace_axes:
            if self._q_plane_coverage is None:
                return
            coverage, subset = self._q_plane_coverage
            if not coverage(point)[0, subset]:
                return
            target = (point @ self._qspace_hkl)[0]
            if self._fixed_tth_mode.isChecked():
                calculator = self._q_arrow_state[3]
                radius = 4 * np.pi / calculator.wavelength * abs(np.sin(np.deg2rad(self._tth.value()) / 2))
                target *= radius / np.linalg.norm(calculator.ub @ target)
        else:
            if self._q_fixed_hover is None:
                return
            lift, evaluate, subset = self._q_fixed_hover
            roots, coverage = evaluate(point)
            targets = lift(point, roots)[0, coverage[0, :, subset]]
            if not len(targets):
                return
            # Keep the closest branch when both points project to this position.
            current = _values(self._q_target_hkl)
            target = min(targets, key=lambda hkl: np.linalg.norm(hkl - current))
        self._set_target_hkl(target)
        self._queue_qspace()

    def _show_qspace_hkl(self, event):
        if (event.name == "figure_leave_event" or event.inaxes is not self._qspace_axes
                or event.xdata is None or event.ydata is None):
            self._qspace_cursor.setText("Scattering plane")
            return
        if self._qspace_hkl is None:
            return
        h, k, l = np.array([event.xdata, event.ydata]) @ self._qspace_hkl
        self._qspace_cursor.setText(f"H  {h:.4f}    K  {k:.4f}    L  {l:.4f}")

    def _show_projection_hkl(self, event):
        if self._q_projection_drag or self._q_fixed_hover is None:
            return
        if event.inaxes is not self._q_projection_axes or event.xdata is None or event.ydata is None:
            self._q_projection_status.setText(self._q_projection_note)
            return
        if not self._fixed_tth_mode.isChecked():
            free = self._q_projection_direction.currentIndex()
            labels = [label for axis, label in enumerate(_HKL_LABELS) if axis != free]
            self._q_projection_status.setText(
                f"{labels[0]} {event.xdata:.4f}    {labels[1]} {event.ydata:.4f}"
            )
            return
        lift, evaluate, subset = self._q_fixed_hover
        point = np.array([[event.xdata, event.ydata]])
        roots, coverage = evaluate(point)
        hkls = lift(point, roots)[0, coverage[0, :, subset]]
        labels = dict.fromkeys(
            "  ".join(f"{label} {value:.4f}" for label, value in zip(_HKL_LABELS, hkl))
            for hkl in hkls
        )
        self._q_projection_status.setText(" / ".join(labels) or "No reachable HKL")

    def _update_q_projection_direction(self):
        self._q_projection_drag = False
        self._q_pan = None
        self._q_view_limits.clear()
        self._queue_qspace()

    def _projection_frame(self):
        free = self._q_projection_direction.currentIndex()
        axes = np.eye(3)
        return axes[free], axes[:, [axis for axis in range(3) if axis != free]], free

    def _projection_tth(self):
        return self._tth.value() if self._fixed_tth_mode.isChecked() else self._q_detector_angle.value()

    def _queue_qspace(self, *_):
        if self._tabs.currentIndex() == 2:
            # Coalesce edits while the projection controls are changing.
            self._qspace_timer.start(90)

    def _plot_qspace(self):
        constraint_note = ""
        if self._q_constraint_pending and self._fixed_tth_mode.isChecked():
            constraint_note = self._refit_q_projection_constraint()
        self._q_constraint_pending = False
        ax = self._qspace_axes
        self._qspace_hkl = None
        self._q_lab_to_plane = None
        self._q_projection_to_plane = None
        self._q_axis_units.clear()
        self._q_plane_coverage = None
        self._q_arrow_state = None
        self._qspace_cursor.setText("Scattering plane")
        ax.clear()
        try:
            note = self._draw_qspace_explorer(ax)
        except ValueError as error:
            note = str(error)
        self._qspace_status.setText(note)
        self._qspace_status.setVisible(bool(note))
        self._style_q_axes(ax)
        projection = self._q_projection_axes
        projection.clear()
        self._q_fixed_hover = None
        self._q_projection_clip = None
        self._q_projection_point = None
        try:
            self._q_projection_note = self._draw_fixed_q_projection(projection)
        except ValueError as error:
            self._q_projection_note = str(error)
        if constraint_note:
            self._q_projection_note += f"\n{constraint_note}"
        if not self._q_projection_drag:
            self._q_projection_status.setText(self._q_projection_note)
        self._style_q_axes(projection)
        if not self._q_view_limits:
            self._align_automatic_q_views()
        for plot, limits in self._q_view_limits.items():
            plot.set(xlim=limits[0], ylim=limits[1])
        self._match_q_plot_scale((ax, projection))
        for plot in (ax, projection):
            plot.figure.canvas.draw_idle()


    @staticmethod
    def _style_q_axes(ax):
        ax.tick_params(labelsize=8)
        ax.xaxis.label.set_size(9)
        ax.yaxis.label.set_size(9)

    def _mark_q_plane_pending(self):
        self._q_plane_pending = True
        self._q_apply_plane.setEnabled(True)

    def _apply_q_plane(self):
        vectors = [_values(fields) for fields in self._plane_vectors]
        fields = self._q_rotation_fields[1:]
        current = _values(fields)
        bounds = [(field.minimum(), field.maximum()) for field in fields]
        try:
            angles = _align_q_plane(self._calculator().ub, vectors, current, bounds)
        except ValueError as error:
            qt.QMessageBox.warning(self, "Apply plane", str(error))
            return
        self._q_plane_pending = False
        self._q_apply_plane.setEnabled(False)
        for field, angle in zip(fields, angles):
            blocked = field.blockSignals(True)
            field.setValue(float(angle))
            field.blockSignals(blocked)
        self._set_q_rotation()

    def _set_q_plane_values(self, directions):
        if self._q_plane_pending:
            return
        for fields, vector in zip(self._plane_vectors, directions):
            for field, value in zip(fields, vector):
                blocked = field.blockSignals(True)
                field.setValue(float(value))
                field.blockSignals(blocked)

    def _detector_q(self, wavelength):
        half = np.deg2rad(self._q_detector_angle.value() / 2)
        radius = (4 * np.pi / wavelength) * np.sin(half)
        return radius * np.array([-np.sin(half), np.cos(half), 0.0])

    @staticmethod
    def _draw_q_arrow(ax, tip, *, expand_view=True):
        arrow = ax.annotate("", xy=tip, xytext=(0, 0),
                            arrowprops={"arrowstyle": "-|>", "color": _Q_MARKER_COLOR, "linewidth": 1.5},
                            zorder=6)
        if not expand_view:
            return arrow
        for limits, set_limits, value in zip((ax.get_xlim(), ax.get_ylim()),
                                             (ax.set_xlim, ax.set_ylim), tip):
            low, high = limits
            pad = 0.035 * (high - low)
            if value < low + pad or value > high - pad or not low <= 0 <= high:
                set_limits(min(low, value - pad, 0), max(high, value + pad, 0))
        return arrow

    def _update_q_title(self, ax, calculator, have_normal):
        angles = Angles(*_values(self._q_rotation_fields), self._q_detector_angle.value())
        hkl = calculator.backward(angles)
        peak = ", ".join(f"{value:.3g}" for value in np.where(np.abs(hkl) < 1e-12, 0, hkl))
        if have_normal:
            alpha, beta = calculator.surface_angles(angles)
            surface = f"α {alpha:.2f}°    β {beta:.2f}°"
        else:
            surface = "α —    β —"
        ax.set_title(f"Q = ({peak})\n{surface}", fontsize="medium")

    def _start_q_tip_drag(self, event):
        if (event.button != 1 or event.inaxes is not self._qspace_axes
                or self._q_arrow_state is None or self._q_control_pressed(event)):
            return
        arrow = self._q_arrow_state[0]
        tip_pixels = self._qspace_axes.transData.transform(arrow.xy)
        self._q_tip_drag = np.linalg.norm(tip_pixels - [event.x, event.y]) <= 12

    def _move_q_tip(self, event):
        if not self._q_tip_drag or self._q_arrow_state is None:
            return
        if event.inaxes is not self._qspace_axes or event.xdata is None or event.ydata is None:
            return
        arrow, basis, scale, calculator, have_normal, ray_context, target_marker = self._q_arrow_state
        to_sample_plane, sample, chi_phi, limits, normal, constraint, subset = ray_context
        target = (np.array([event.xdata, event.ydata]) / scale) @ to_sample_plane
        th_field, detector = self._q_rotation_fields[0], self._q_detector_angle
        detector_limits = ((self._tth.value(),) * 2 if self._fixed_tth_mode.isChecked()
                           else (detector.minimum(), detector.maximum()))
        allowed = _q_drag_angles(
            target, (th_field.value(), detector.value()),
            ((th_field.minimum(), th_field.maximum()), detector_limits),
            4 * np.pi / calculator.wavelength, sample, chi_phi, limits, normal, constraint, subset,
        )
        if allowed is None:
            return
        for field, value in zip((th_field, detector), allowed):
            blocked = field.blockSignals(True)
            field.setValue(value)
            field.blockSignals(blocked)
        self._q_rotation = _q_sample_rotation(_values(self._q_rotation_fields))
        delta = np.deg2rad(th_field.value() - _Q_EXPLORER_DEFAULTS[0])
        c, s = np.cos(delta), np.sin(delta)
        unrotate_th = np.array([[c, s], [-s, c]])
        transfer = unrotate_th @ self._detector_q(calculator.wavelength)[:2]
        arrow.xy = (basis @ transfer) * scale
        if not self._fixed_tth_mode.isChecked():
            angles = Angles(*_values(self._q_rotation_fields), detector.value())
            hkl = calculator.backward(angles)
            self._set_target_hkl(hkl)
            x, y = arrow.xy
            target_marker.set_data([x], [y])
            target_marker.set_alpha(1.0)
        self._update_q_title(self._qspace_axes, calculator, have_normal)
        if self._q_projection_point is not None:
            self._queue_qspace()
        self._qspace_canvas.draw_idle()

    def _end_q_tip_drag(self, event):
        if event.button == 1 and self._q_tip_drag:
            self._q_tip_drag = False
            self._queue_qspace()

    @staticmethod
    def _q_constraint_legend_label(mode):
        name = next(label for label, key in _MODES if key == mode)
        return f"{name.split(' (')[0]} constraint"

    @staticmethod
    def _draw_q_legend(ax, handles=None):
        if handles is None:
            handles, _ = ax.get_legend_handles_labels()
        if handles:
            ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.94, 0.015),
                      bbox_transform=ax.figure.transFigure, borderaxespad=0,
                      fontsize="x-small", frameon=False, ncol=len(handles),
                      columnspacing=1.1)

    def _draw_fixed_q_projection(self, ax):
        from matplotlib.patches import PathPatch

        calculator = self._calculator()
        direction_hkl, frame, free = self._projection_frame()
        fixed = self._fixed_tth_mode.isChecked()
        detector = np.deg2rad(self._projection_tth())
        elastic = 4 * np.pi / calculator.wavelength
        if fixed and detector == 0:
            raise ValueError("Set a nonzero tth to show the projection.")
        trace_radius = elastic * abs(np.sin(detector / 2))
        limits = np.deg2rad([_values(self._limits[axis]) for axis in _AXES])
        normal = None
        if self._use_surface.isChecked():
            normal = calculator.ub @ _values(self._normal)
            normal /= np.linalg.norm(normal)
        subset = self._qspace_filter_subset(normal is not None)
        constrained = self._q_apply_constraint.isChecked()
        constraint_note = ""
        try:
            selected = self._qspace_constraint(calculator, force=True)
        except ValueError as error:
            if constrained:
                raise
            selected = None
            constraint_note = str(error)
        active_constraint = selected if constrained else None
        direction = calculator.ub @ direction_hkl
        direction_length = np.linalg.norm(direction)
        unit = direction / direction_length
        basis = calculator.ub @ frame
        offset = unit @ basis
        projected = basis - np.outer(unit, offset)
        # Map a projection drag back through its physical reciprocal-space plane.
        if self._q_lab_to_plane is not None:
            self._q_projection_to_plane = self._q_lab_to_plane @ projected
        _, scales, axes = np.linalg.svd(projected, full_matrices=False)
        ellipse_map = axes.T * (elastic / scales)
        bounds = np.linalg.norm(ellipse_map, axis=1)

        def lift(points, roots):
            return (points @ frame.T)[:, None, :] + roots[..., None] * direction_hkl

        def evaluate(points, constraint=active_constraint):
            closest = points @ projected.T
            perpendicular = np.linalg.norm(closest, axis=1)
            if fixed:
                gap = trace_radius**2 - perpendicular**2
                depth = np.sqrt(np.maximum(gap, 0))
                depths = np.column_stack((-depth, depth))
                valid = np.broadcast_to((gap >= -1e-12 * elastic**2)[:, None], depths.shape)
            else:
                depths, valid = _projection_depths(
                    closest, perpendicular, unit, elastic, limits[3], constraint,
                )
            roots = (depths - (points @ offset)[:, None]) / direction_length
            vectors = closest[:, None, :] + depths[..., None] * unit
            magnitude = np.hypot(perpendicular[:, None], depths)
            valid = valid & (magnitude > 1e-12 * elastic)
            flags = np.zeros((*roots.shape, 8), dtype=bool)
            indices = np.flatnonzero(valid)
            flat_vectors = vectors.reshape(-1, 3)
            flat_magnitude = magnitude.ravel()
            flat_flags = flags.reshape(-1, 8)
            for start in range(0, len(indices), 256):
                batch = indices[start:start + 256]
                directions = flat_vectors[batch] / flat_magnitude[batch, None]
                if fixed:
                    flat_flags[batch] = _projection_flags(directions, detector, limits, normal, constraint)
                else:
                    tth = 2 * np.arcsin(np.minimum(flat_magnitude[batch] / elastic, 1))
                    flat_flags[batch] = (
                        _projection_flags(directions, tth, limits, normal, constraint)
                        | _projection_flags(directions, -tth, limits, normal, constraint)
                    )
            return roots, flags

        angle = np.linspace(0, 2 * np.pi, 721)
        outline = (ellipse_map @ np.array([np.cos(angle), np.sin(angle)])).T
        ax.plot(*outline.T, color="0.35", linestyle=":", linewidth=0.8)
        if fixed and trace_radius < elastic:
            ax.plot(*(outline * (trace_radius / elastic)).T,
                    color="0.35", linewidth=0.8, alpha=0.6)
        grid_size = 121 if fixed else 65
        coordinates = [np.linspace(-1.025 * extent, 1.025 * extent, grid_size) for extent in bounds]
        key = (tuple(calculator.ub.flat), elastic, tuple(direction_hkl), detector if fixed else None,
               tuple(limits.flat), None if normal is None else tuple(normal))
        if self._q_fixed_cache is None or self._q_fixed_cache[0] != key:
            self._q_fixed_cache = key, {}
        _, layers = self._q_fixed_cache

        def contour(bit, constraint=active_constraint):
            def classify(points):
                return evaluate(points, constraint)[1].any(axis=1)

            if constraint not in layers:
                # Keep the unconstrained layer and the most recently used constraint.
                if constraint is not None:
                    for previous in tuple(layers):
                        if previous is not None:
                            del layers[previous]
                xx, yy = np.meshgrid(*coordinates)
                coverage = classify(np.column_stack((xx.ravel(), yy.ravel())))
                layers[constraint] = coverage.reshape(*xx.shape, 8), {}
            coverage, paths = layers[constraint]
            if bit not in paths:
                paths[bit] = _projection_contours(coordinates, coverage[:, :, bit], classify, bit)
            return paths[bit]

        fill = contour(subset)
        if fill is not None:
            ax.add_patch(PathPatch(fill, facecolor="#8bc3a3", edgecolor="none", alpha=0.60, zorder=1))
        for bit, style in ((1, "-"), (2, "--"), (4, "--")):
            path = contour(bit)
            if path is not None:
                ax.add_patch(PathPatch(path, facecolor="none", edgecolor="0.35",
                                       linestyle=style, linewidth=0.8, zorder=3))
        if fill is not None:
            ax.add_patch(PathPatch(fill, facecolor="none", edgecolor="#35845d",
                                   linewidth=1.0, zorder=3.5))

        if selected is not None:
            boundary = contour(subset, selected)
            self._q_projection_clip = (
                boundary, lambda points: evaluate(points, selected)[1][:, :, subset].any(axis=1),
            )
            if boundary is not None:
                ax.add_patch(PathPatch(boundary, fill=False, zorder=4.5,
                                       label=self._q_constraint_legend_label(selected[0]),
                                       **_Q_CONSTRAINT_LINE))
            else:
                constraint_note = "No area passes the calculation constraint and active filters."

        quarter = np.floor(4 * bounds).astype(int)
        if np.prod(2 * quarter + 1, dtype=float) <= 200_000:
            mesh = np.meshgrid(*(np.arange(-n, n + 1) for n in quarter), indexing="ij")
            grid = np.stack(mesh, axis=-1).reshape(-1, 2)
            inside = np.linalg.norm(np.linalg.solve(ellipse_map, grid.T / 4), axis=0) <= 1 + 1e-12
            integer = np.all(grid % 4 == 0, axis=1)
            half = np.all(grid % 2 == 0, axis=1)
            for mask, size in ((~half, 1.6), (half & ~integer, 3.5), (integer, 5)):
                ax.plot(*(grid[mask & inside].T / 4), marker="o", color="black",
                        linestyle="none", markersize=size, zorder=4)

        if self._q_show_scattering_plane.isChecked() and trace_radius > 0:
            # Overlay the scattering-plane trace at the current detector
            # angle independently of the projected accessible volume.
            chi, phi = _values(self._q_rotation_fields[1:])
            sample = _q_sample_rotation((0, chi, phi))
            plane_hkl = np.linalg.solve(calculator.ub, sample[:2].T)
            circle = trace_radius * np.array([np.cos(angle), np.sin(angle)])
            trace = frame.T @ plane_hkl @ circle
            mid_angles = (angle[:-1] + angle[1:]) / 2
            midpoints = trace_radius * np.column_stack((np.cos(mid_angles), np.sin(mid_angles)))
            reachable = _plane_pose_flags(
                midpoints, detector, sample, np.deg2rad((chi, phi)), limits, normal,
                active_constraint,
            )[:, subset]
            breaks = np.flatnonzero(reachable[1:] != reachable[:-1]) + 1
            edges = np.r_[0, breaks, len(reachable)]
            for start, stop in zip(edges[:-1], edges[1:]):
                ax.plot(*trace[:, start:stop + 1], color="#5d4069", linewidth=0.8,
                        linestyle="-" if reachable[start] else "--", zorder=4.6,
                        label="Scattering plane" if start == 0 else "_nolegend_")
        self._draw_q_legend(ax)

        target = np.asarray(_values(self._q_target_hkl)) @ frame
        ax.plot(*target, marker="x", color=_Q_MARKER_COLOR, markersize=7, zorder=5)
        lower, upper = -1.04 * bounds, 1.04 * bounds
        fit = self._q_fit_accessible and fill is not None
        if fit:
            pad = 0.04 * bounds
            lower, upper = fill.vertices.min(axis=0) - pad, fill.vertices.max(axis=0) + pad
        self._q_axis_units[ax] = np.linalg.norm(projected, axis=0)
        labels = [f"{label} (r.l.u.)" for axis, label in enumerate(_HKL_LABELS) if axis != free]
        ax.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]),
               aspect=np.linalg.norm(projected[:, 1]) / np.linalg.norm(projected[:, 0]),
               xlabel=labels[0], ylabel=labels[1])
        angles = Angles(*_values(self._q_rotation_fields), self._q_detector_angle.value())
        hkl = np.asarray(calculator.backward(angles))
        current = hkl @ frame
        self._q_projection_point, = ax.plot(
            *current, marker="o", color=_Q_MARKER_COLOR, markersize=7, linestyle="none", zorder=6)
        trajectory, selected = self._trajectory_plot_data()
        self._draw_trajectory(ax, trajectory @ frame, selected=selected)
        self._update_q_title(ax, calculator, normal is not None)
        if not fit:
            for axis, (low, high) in enumerate(zip(lower, upper)):
                pad = 0.04 * bounds[axis]
                setter = ax.set_xlim if axis == 0 else ax.set_ylim
                setter(min(low, current[axis] - pad), max(high, current[axis] + pad))
        self._q_fixed_hover = (lift, evaluate, subset)
        along = _HKL_LABELS[free]
        caption = f"Projection along {along}"
        if fixed:
            caption += f" at tth = {np.rad2deg(detector):.4f}°"
        return " ".join(filter(None, (caption, constraint_note)))

    def _start_projection_drag(self, event):
        if not self._fixed_tth_mode.isChecked():
            return
        if (event.button != 1 or event.inaxes is not self._q_projection_axes
                or self._q_projection_point is None or self._q_control_pressed(event)):
            return
        point = self._q_projection_point.get_xydata()[0]
        pixels = self._q_projection_axes.transData.transform(point)
        self._q_projection_drag = np.linalg.norm(pixels - [event.x, event.y]) <= 12

    def _move_projection_point(self, event):
        if not self._fixed_tth_mode.isChecked():
            return
        if (not self._q_projection_drag or event.inaxes is not self._q_projection_axes
                or event.xdata is None or event.ydata is None):
            return
        self._solve_projection_target((event.xdata, event.ydata))

    def _refit_q_projection_constraint(self):
        fixed = [axis for axis in range(3) if axis != self._free_index.currentIndex()]
        fields = (*self._q_rotation_fields, self._q_detector_angle)
        try:
            calculator = self._calculator()
            hkl = calculator.backward(Angles(*_values(fields)))
            indices = {_HKL[axis]: hkl[axis] for axis in fixed}
            roots = calculator.fixed_tth(
                **indices, tth=self._tth.value(), **self._forward_options(calculator),
            )
            candidates = self._q_target_candidates(calculator, roots)
        except ValueError as error:
            return str(error)
        if not candidates:
            return "Current Q has no solution under the selected constraint and enabled filters."
        self._apply_q_solution(candidates, update_target=False)
        return ""

    def _solve_projection_target(self, target):
        try:
            calculator = self._calculator()
            options = self._forward_options(calculator)
            _, frame, free = self._projection_frame()
            detector = self._projection_tth()
            def solutions_at(point):
                try:
                    indices = {_HKL[axis]: value for axis, value in
                               zip((i for i in range(3) if i != free), point)}
                    roots = calculator.fixed_tth(**indices, tth=detector, **options)
                except ValueError:
                    # Azimuth can be undefined at a particular HKL.
                    return []
                return self._q_target_candidates(calculator, roots)

            candidates = solutions_at(target)
            if not candidates and self._q_projection_drag and self._q_projection_clip is not None:
                boundary, reachable = self._q_projection_clip
                for point in _projection_ray_candidates(target, boundary, reachable):
                    candidates = solutions_at(point)
                    if candidates:
                        break
        except ValueError as error:
            self._q_projection_status.setText(str(error))
            return
        if not candidates:
            self._q_projection_status.setText("No reachable point on this ray under the active settings.")
            return

        hkl, _ = self._apply_q_solution(candidates)
        fields = (*self._q_rotation_fields, self._q_detector_angle)
        if self._q_projection_point is not None:
            achieved = calculator.backward(Angles(*_values(fields)))
            x, y = np.asarray(achieved) @ frame
            self._q_projection_point.set_data([x], [y])
            self._update_q_title(self._q_projection_axes, calculator, self._use_surface.isChecked())
        self._q_projection_status.setText(self._q_projection_note if not self._q_projection_drag else
                                         "  ".join(f"{label} {value:.4f}" for label, value in zip(_HKL_LABELS, hkl)))
        self._q_projection_canvas.draw_idle()
        if not self._qspace_timer.isActive():
            self._queue_qspace()

    def _q_target_candidates(self, calculator, roots):
        motor_limits = self._q_motor_limits.isChecked()
        surface = self._use_surface.isChecked()
        incidence = surface and self._q_incidence.isChecked()
        exit_angle = surface and self._q_exit.isChecked()
        candidates = []
        for hkl, solutions in roots:
            for angles in solutions:
                if motor_limits and not calculator.is_reachable(angles):
                    continue
                if incidence or exit_angle:
                    alpha, beta = calculator.surface_angles(angles)
                    if (incidence and alpha < -1e-9) or (exit_angle and beta < -1e-9):
                        continue
                candidates.append((hkl, angles))
        return candidates

    def _closest_q_solution(self, candidates):
        fields = (*self._q_rotation_fields, self._q_detector_angle)
        current = np.asarray(_values(fields))
        motor_limits = self._q_motor_limits.isChecked()

        def travel(candidate):
            change = np.asarray(candidate[1]) - current
            if not motor_limits:
                change[:3] = (change[:3] + 180) % 360 - 180
            return np.linalg.norm(change)

        return min(candidates, key=travel)

    def _set_target_hkl(self, hkl):
        for fields in (self._forward_hkl, self._q_target_hkl):
            for field, value in zip(fields, hkl):
                blocked = field.blockSignals(True)
                field.setValue(value)
                field.blockSignals(blocked)
        self._queue_forward()

    def _apply_q_solution(self, candidates, *, update_target=True):
        fields = (*self._q_rotation_fields, self._q_detector_angle)
        hkl, angles = self._closest_q_solution(candidates)
        for field, value in zip(fields, angles):
            blocked = field.blockSignals(True)
            field.setValue(value)
            field.blockSignals(blocked)
        self._q_rotation = _q_sample_rotation(_values(self._q_rotation_fields))
        if update_target:
            self._set_target_hkl(hkl)
        return hkl, angles

    def _move_q_to_target(self):
        try:
            calculator = self._calculator()
            options = self._forward_options(calculator)
            target = _values(self._q_target_hkl)
            if self._fixed_tth_mode.isChecked():
                free = self._free_index.currentIndex()
                indices = {_HKL[axis]: value for axis, value in enumerate(target) if axis != free}
                roots = calculator.fixed_tth(**indices, tth=self._tth.value(), **options)
            else:
                roots = [(target, calculator.forward(target, **options))]
            candidates = self._q_target_candidates(calculator, roots)
        except ValueError as error:
            qt.QMessageBox.information(self, "Move Q to target", str(error))
            return
        if not candidates:
            qt.QMessageBox.information(
                self, "Move Q to target",
                "The target cannot be reached with the selected constraint and enabled filters.",
            )
            return
        self._apply_q_solution(candidates)
        self._queue_qspace()

    def _end_projection_drag(self, event):
        if event.button == 1 and self._q_projection_drag:
            self._q_projection_drag = False
            self._queue_qspace()

    def _draw_qspace_explorer(self, flat):
        from matplotlib.lines import Line2D
        from matplotlib.patches import PathPatch

        calculator = self._calculator()
        elastic = 4 * np.pi / calculator.wavelength
        fixed = self._fixed_tth_mode.isChecked()
        tth = np.deg2rad(self._tth.value()) if fixed else None
        radius = elastic * abs(np.sin(tth / 2)) if fixed else elastic

        rotation = self._q_rotation
        delta_th = np.deg2rad(self._q_rotation_fields[0].value() - _Q_EXPLORER_DEFAULTS[0])
        c, s = np.cos(delta_th), np.sin(delta_th)
        unrotate_th = np.array([[c, s], [-s, c]])
        display_rotation = rotation.copy()
        display_rotation[:2] = unrotate_th @ rotation[:2]

        limits = np.deg2rad([_values(self._limits[axis]) for axis in _AXES])
        normal = None
        if self._use_surface.isChecked():
            normal = calculator.ub @ _values(self._normal)
            normal /= np.linalg.norm(normal)
        subset = self._qspace_filter_subset(normal is not None)
        constraint = self._qspace_constraint(calculator)
        selected = constraint
        if selected is None:
            try:
                selected = self._qspace_constraint(calculator, force=True)
            except ValueError:
                # An incomplete optional constraint should leave the base plot usable.
                pass

        theta = np.linspace(0, 2 * np.pi, 721)
        circle = radius * np.column_stack((np.cos(theta), np.sin(theta)))
        # Keep the default H/L axis order, and let the display frame
        # follow th around the plane normal so the lattice stays put.
        initial = _q_sample_rotation(_Q_EXPLORER_DEFAULTS[:3])
        initial_axes = calculator.ub.T @ initial.T
        unit_axes = initial_axes / np.linalg.norm(initial_axes, axis=1, keepdims=True)
        # Anchor to projected H even when L is slightly closer to the plane.
        projected = unit_axes[:, :2]
        lengths = np.linalg.norm(projected, axis=1)
        anchor = 0 if lengths[0] > 1e-8 else np.argmax(lengths)
        horizontal = projected[anchor] / lengths[anchor]
        vertical = np.array([-horizontal[1], horizontal[0]])
        offsets = projected @ vertical
        vertical_reference = offsets[2] if abs(offsets[2]) > 1e-8 else offsets[np.argmax(np.abs(offsets))]
        vertical *= np.sign(vertical_reference)
        plane_basis = np.stack((horizontal, vertical))
        transform = plane_basis @ display_rotation[:2]
        hkl_plane = np.linalg.solve(calculator.ub, transform.T)
        scale = np.linalg.norm(hkl_plane, axis=0)
        directions = (hkl_plane / scale).T
        self._qspace_hkl = directions
        self._q_lab_to_plane = scale[:, None] * transform
        self._set_q_plane_values(directions)

        reciprocal = display_rotation @ calculator.ub
        markers_shown = self._draw_q_lattice_points(
            flat, reciprocal, elastic, plane_basis, scale,
        )

        transfer = unrotate_th @ self._detector_q(calculator.wavelength)[:2]
        # Evaluate coverage on the current chi/phi branch.
        chi_phi = np.deg2rad(_values(self._q_rotation_fields[1:]))
        sample = _q_sample_rotation((0, *_values(self._q_rotation_fields[1:])))
        to_sample_plane = plane_basis @ _q_sample_rotation((_Q_EXPLORER_DEFAULTS[0], 0, 0))[:2, :2]

        def in_plane(points, active_constraint=constraint):
            planar_q = (points / scale) @ to_sample_plane
            length = np.linalg.norm(planar_q, axis=1)
            valid = (length > 1e-12 * radius) & (length <= radius * (1 + 1e-12))
            if fixed:
                branches = (np.full(len(points), tth),)
            else:
                magnitude = 2 * np.arcsin(np.minimum(length / elastic, 1))
                branches = (magnitude, -magnitude)
            coverage = np.zeros((len(points), 8), dtype=bool)
            for detector in branches:
                coverage[valid] |= _plane_pose_flags(planar_q[valid], detector[valid], sample,
                                                     chi_phi, limits, normal, active_constraint)
            return coverage

        def click_coverage(points):
            flags = in_plane(points)
            if fixed:
                lengths = np.linalg.norm((points / scale) @ to_sample_plane, axis=1)
                # The fixed-tth circle is a line on screen. Allow four pixels
                # of picking tolerance, then use the exact circle radius.
                center = flat.transData.transform((0, 0))
                step = flat.transData.inverted().transform(center + (4, 0))
                tolerance = abs(step[0] / scale[0])
                near = (lengths > 0) & (np.abs(lengths - radius) <= tolerance)
                flags[:] = False
                flags[near] = in_plane(points[near] * (radius / lengths[near, None]))
            return flags

        self._q_plane_coverage = click_coverage, subset

        trace_constraint = False
        if selected is not None:
            mode, value, reference = selected
            trace_constraint = mode in ("bissector", "constant_omega", "spec_omega", "constant_alpha", "constant_beta")
            if mode in ("constant_alpha", "constant_beta"):
                trace_constraint = (np.linalg.norm((sample @ normal)[:2]) > 1e-13
                                    or abs(np.sin(value)) > 2e-11)
            elif mode == "equal_incidence_exit":
                trace_constraint = np.linalg.norm((sample @ normal)[:2]) > 1e-12
            elif mode == "double_diffraction":
                trace_constraint = np.linalg.norm((sample @ reference[0])[:2]) > 1e-12

        outline = circle * scale
        elastic_outline = elastic * np.column_stack((np.cos(theta), np.sin(theta))) * scale
        flat.plot(*elastic_outline.T, color="0.35", linestyle=":", linewidth=0.8)
        visible = None
        motor_contour = False
        grazing_contour = False
        constraint_overlay = False
        if fixed:
            coverage = in_plane(outline)
            if coverage[:, 1].any():
                motor_contour = True
                motor_arc = np.where(coverage[:, 1, None], outline, np.nan)
                flat.plot(*motor_arc.T, color="0.35", linewidth=0.8, zorder=3)
            allowed = coverage[:, subset]
            if allowed.any() and not (trace_constraint and constraint is not None):
                arc = np.where(allowed[:, None], outline, np.nan)
                flat.plot(*arc.T, color="#35845d", linewidth=2.4, zorder=3.5)
                visible = outline[allowed]
            if selected is not None and constraint is None and not trace_constraint:
                constrained = in_plane(outline, selected)[:, subset]
                if constrained.any():
                    arc = np.where(constrained[:, None], outline, np.nan)
                    flat.plot(*arc.T, zorder=4.5, **_Q_CONSTRAINT_LINE)
                    constraint_overlay = True
        else:
            coordinates = [np.linspace(-1.025 * radius * factor, 1.025 * radius * factor, 83)
                           for factor in scale]
            xx, yy = np.meshgrid(*coordinates)
            coverage = in_plane(np.column_stack((xx.ravel(), yy.ravel()))).reshape(*xx.shape, 8)
            paths = {bit: _projection_contours(coordinates, coverage[:, :, bit], in_plane, bit)
                     for bit in dict.fromkeys((subset, 1))}
            region = None if trace_constraint and constraint is not None else paths[subset]
            if region is not None:
                flat.add_patch(PathPatch(region, facecolor="#8bc3a3", edgecolor="none",
                                         alpha=0.60, zorder=1))
                flat.add_patch(PathPatch(region, facecolor="none", edgecolor="#35845d",
                                         linewidth=1.0, zorder=3.5))
                visible = region.vertices
            if paths[1] is not None:
                motor_contour = True
                flat.add_patch(PathPatch(paths[1], facecolor="none", edgecolor="0.35",
                                         linewidth=0.8, zorder=3))
            if selected is not None and constraint is None and not trace_constraint:
                def classify(points):
                    return in_plane(points, selected)

                constrained = classify(np.column_stack((xx.ravel(), yy.ravel()))).reshape(*xx.shape, 8)
                boundary = _projection_contours(coordinates, constrained[:, :, subset], classify, subset)
                if boundary is not None:
                    flat.add_patch(PathPatch(boundary, fill=False, zorder=4.5, **_Q_CONSTRAINT_LINE))
                    constraint_overlay = True
        if trace_constraint:
            mode, value, reference = selected
            # These equalities can reduce the reachable area to curves.
            # Parameterize them directly so a sampling grid cannot miss them.
            senses = (np.sign(tth),) if fixed else (1, -1)
            for sense in senses:
                detector = np.array([tth]) if fixed else sense * np.linspace(1e-9, np.pi, 1001)
                if mode == "bissector":
                    theta_curves = (detector / 2,)
                elif mode == "constant_omega":
                    theta_curves = (np.full_like(detector, value),)
                elif mode == "spec_omega":
                    theta_curves = (detector / 2 + value,)
                elif mode in ("constant_alpha", "constant_beta"):
                    nx, ny, _ = sample @ normal
                    sign = -1 if mode == "constant_alpha" else 1
                    if np.hypot(nx, ny) <= 1e-13 and abs(np.sin(value)) <= 2e-11:
                        theta_curves = ()
                    else:
                        roots = _projection_roots(np.array(sign * nx), -sign * ny, np.sin(value))
                        shift = detector if mode == "constant_beta" else np.zeros_like(detector)
                        theta_curves = (shift + root for root in roots)
                elif mode == "equal_incidence_exit":
                    nx, ny, _ = sample @ normal
                    theta_curves = (detector / 2 + sense * np.pi / 2 - np.arctan2(ny, nx),)
                else:
                    direction, offset = reference
                    nx, ny, _ = sample @ direction
                    theta_curves = (np.full_like(detector, th)
                                    for th in _projection_roots(np.array(nx), -ny, -offset))
                for th in theta_curves:
                    direction = detector / 2 + sense * np.pi / 2 - th
                    vectors = (elastic * np.abs(np.sin(detector / 2)))[:, None] * np.column_stack(
                        (np.cos(direction), np.sin(direction))
                    )
                    accepted = _plane_pose_flags(vectors, detector, sample, chi_phi,
                                                 limits, normal, selected)[:, subset]
                    if accepted.any():
                        xy = (vectors @ to_sample_plane.T) * scale
                        curve = np.where(accepted[:, None], xy, np.nan)
                        if constraint is None:
                            flat.plot(*curve.T, zorder=4.5, marker="." if fixed else None,
                                      **_Q_CONSTRAINT_LINE)
                            constraint_overlay = True
                        else:
                            flat.plot(*curve.T, color="#35845d", linewidth=1.6, zorder=3.5,
                                      marker="." if fixed else None)
                            visible = xy[accepted] if visible is None else np.vstack((visible, xy[accepted]))
        if normal is not None:
            normal_in_plane = transform @ normal
            length = np.linalg.norm(normal_in_plane)
            if length > 1e-12:
                grazing_contour = True
                tangent = np.array([-normal_in_plane[1], normal_in_plane[0]]) / length
                # At grazing, the incident or outgoing wavevector is
                # parallel to either surface tangent in the scattering plane.
                wavevector = elastic / 2
                unit_circle = np.column_stack((np.cos(theta), np.sin(theta)))
                for sign in (-1, 1):
                    grazing = wavevector * (unit_circle + sign * tangent)
                    flat.plot(*(grazing * scale).T, color="0.35", linestyle="--",
                              linewidth=0.8, zorder=3)
        tip = (plane_basis @ transfer) * scale
        labels = ["× (" + ", ".join(f"{value:.3f}" for value in direction) + ")"
                  for direction in np.where(np.abs(directions) < 0.0005, 0.0, directions)]
        lower, upper = -1.04 * elastic * scale, 1.04 * elastic * scale
        fit = self._q_fit_accessible and visible is not None
        if fit:
            pad = 0.04 * elastic * scale
            lower, upper = visible.min(axis=0) - pad, visible.max(axis=0) + pad
        target_q = reciprocal @ _values(self._q_target_hkl)
        target = (plane_basis @ target_q[:2]) * scale
        # Bound how much rounding each displayed HKL can move Q normal to the plane.
        hkl_rounding = np.array([0.5 * 10.0**(-field.decimals()) for field in self._q_target_hkl])
        normal_tolerance = np.abs(reciprocal[2]) @ hkl_rounding + 1e-8 * elastic
        target_off_plane = abs(target_q[2]) > normal_tolerance
        target_marker, = flat.plot(*target, marker="x", color=_Q_MARKER_COLOR, markersize=7,
                                   alpha=0.45 if target_off_plane else 1.0, zorder=5)
        self._q_axis_units[flat] = 1 / scale
        flat.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]),
                 aspect=scale[0] / scale[1], xlabel=labels[0], ylabel=labels[1])
        hkl, selected_trajectory = self._trajectory_plot_data()
        trajectory = hkl @ reciprocal.T
        self._draw_trajectory(flat, (trajectory[:, :2] @ plane_basis.T) * scale,
                              self._plane_opacity(trajectory), selected=selected_trajectory)
        arrow = self._draw_q_arrow(flat, tip, expand_view=not fit)
        ray_context = (to_sample_plane, sample, chi_phi, limits, normal, constraint, subset)
        self._q_arrow_state = (arrow, plane_basis, scale, calculator, normal is not None, ray_context, target_marker)
        self._update_q_title(flat, calculator, normal is not None)
        handles = []
        if constraint is not None and visible is not None:
            handles.append(Line2D([], [], color="#35845d",
                                  label=self._q_constraint_legend_label(constraint[0])))
        else:
            if motor_contour:
                handles.append(Line2D([], [], color="0.35", linewidth=0.8, label="Motor limits"))
            if grazing_contour:
                handles.append(Line2D([], [], color="0.35", linewidth=0.8,
                                      linestyle="--", label="Incidence / exit limit"))
        if constraint_overlay:
            handles.append(Line2D([], [], **_Q_CONSTRAINT_LINE,
                                  label=self._q_constraint_legend_label(selected[0])))
        self._draw_q_legend(flat, handles)
        notes = []
        if visible is None:
            notes.append("No reachable intersection with the scattering plane.")
        if target_off_plane:
            notes.append("Target HKL is off the scattering plane; × shows its projection.")
        if not markers_shown:
            notes.append("The HKL grid is too dense to display at this energy.")
        return " ".join(notes)

    @staticmethod
    def _plane_opacity(points):
        angle = np.arctan2(np.abs(points[:, 2]), np.hypot(points[:, 0], points[:, 1]))
        fraction = np.minimum(angle / np.deg2rad(5), 1)
        # Smoothstep from opaque in the plane to invisible at five degrees.
        return (1 - fraction)**2 * (1 + 2 * fraction)

    @staticmethod
    def _draw_q_lattice_points(flat, reciprocal, radius, plane_basis, scale):
        bounds = np.floor(4 * radius * np.linalg.norm(np.linalg.inv(reciprocal), axis=1)).astype(int)
        if np.prod(2 * bounds + 1, dtype=float) > 200_000:
            return False
        grid = np.meshgrid(*(np.arange(-n, n + 1) for n in bounds), indexing="ij")
        hkl4 = np.stack(grid, axis=-1).reshape(-1, 3)
        points = hkl4 @ reciprocal.T / 4
        inside = np.linalg.norm(points, axis=1) <= radius * (1 + 1e-12)
        opacity = FourCHWidget._plane_opacity(points)
        visible = inside & (opacity > 0)
        hkl4, points, opacity = hkl4[visible], points[visible], opacity[visible]
        colors = np.zeros((len(points), 4))
        colors[:, 3] = opacity
        integer = np.all(hkl4 % 4 == 0, axis=1)
        half = np.all(hkl4 % 2 == 0, axis=1)
        for mask, size in ((~half, 1.6), (half & ~integer, 3.5), (integer, 5.0)):
            if not mask.any():
                continue
            selected = np.flatnonzero(mask)
            selected = selected[np.argsort(opacity[selected])]
            xy = (points[selected, :2] @ plane_basis.T) * scale
            flat.scatter(*xy.T, s=size**2, color=colors[selected], linewidths=0, zorder=4)
        return True

    def _sync_q_rotation_limits(self):
        apply_limits = self._q_motor_limits.isChecked()
        fields = (*self._q_rotation_fields, self._q_detector_angle)
        for axis, field in zip(_AXES, fields):
            low, high = _values(self._limits[axis]) if apply_limits else (-180, 180)
            if axis == "tth":
                low, high = ((-180, 180) if self._fixed_tth_mode.isChecked()
                             else (max(-180, low), min(180, high)))
            # The calculator reports reversed bounds separately.
            if low > high:
                low, high = -180, 180
            blocked = field.blockSignals(True)
            field.setRange(low, high)
            field.blockSignals(blocked)
        self._sync_fixed_q_tth()
        self._q_rotation = _q_sample_rotation(_values(self._q_rotation_fields))

    def _sync_fixed_q_tth(self):
        if self._fixed_tth_mode.isChecked():
            blocked = self._q_detector_angle.blockSignals(True)
            self._q_detector_angle.setValue(self._tth.value())
            self._q_detector_angle.blockSignals(blocked)
        self._queue_qspace()

    def _set_q_rotation(self):
        self._q_rotation = _q_sample_rotation(_values(self._q_rotation_fields))
        self._queue_qspace()

    def _reset_q_rotation(self):
        self._q_plane_pending = False
        self._q_apply_plane.setEnabled(False)
        defaults = (*_Q_EXPLORER_DEFAULTS[:3], self._tth.value() if self._fixed_tth_mode.isChecked()
                    else _Q_EXPLORER_DEFAULTS[3])
        for field, value in zip((*self._q_rotation_fields, self._q_detector_angle), defaults):
            blocked = field.blockSignals(True)
            field.setValue(value)
            field.blockSignals(blocked)
        self._set_q_rotation()

    def _qspace_constraint(self, calculator, *, force=False):
        if not force and not self._q_apply_constraint.isChecked():
            return None
        options = self._forward_options(calculator)
        mode = options["mode"]
        reference = None
        if mode in ("psi_constant", "double_diffraction"):
            direction = calculator.ub @ options["reference"]
            length = np.linalg.norm(direction)
            if not length:
                raise ValueError("Reference must be nonzero.")
            reference = tuple(direction / length)
            if mode == "double_diffraction":
                reference = (reference, calculator.wavelength * length / (4 * np.pi))
        if mode in ("equal_incidence_exit", "constant_alpha", "constant_beta") and not self._use_surface.isChecked():
            raise ValueError("This constraint requires a surface normal.")
        if mode == "zone":
            normal_hkl = calculator.zone_normal(*options["reference"])
            direction = calculator.ub @ normal_hkl
            reference = tuple(direction / np.linalg.norm(direction))
        return mode, np.deg2rad(options["value"]), reference

    def _qspace_filter_subset(self, surface):
        return (int(self._q_motor_limits.isChecked()) +
                2 * int(surface and self._q_incidence.isChecked()) +
                4 * int(surface and self._q_exit.isChecked()))

    def _orientation_reflections(self):
        orientation = []
        for row in self._orientation:
            values = _values(row)
            orientation.append(Reflection(values[:3], Angles(*values[3:])))
        return orientation

    def _update_zone_angles(self):
        if self._mode.currentData() != "zone":
            return
        try:
            geometry = FourCH(_values(self._lattice), *self._orientation_reflections(),
                              wavelength=1.0)
            chi, phi = _align_q_plane(
                geometry.ub, [_values(row) for row in self._zone_vectors],
                _Q_EXPLORER_DEFAULTS[1:3], ((-180.0, 180.0), (-180.0, 180.0)),
            )
            values = (f"χ: {chi:.4f}°", f"φ: {phi:.4f}°")
            detail = "Zone orientation closest to the default χ and φ."
        except ValueError as error:
            values = ("χ: —", "φ: —")
            detail = str(error)
        for label, value in zip(self._zone_angles, values):
            label.setText(value)
            label.setToolTip(detail)

    def _calculator(self):
        limits = {name: _values(pair) for name, pair in self._limits.items()}
        return FourCH(
            _values(self._lattice), *self._orientation_reflections(),
            wavelength=self._wavelength_angstrom,
            surface_normal=_values(self._normal) if self._use_surface.isChecked() else None,
            motor_limits=limits,
        )

    def _surface_values(self, calculator, angles):
        if self._use_surface.isChecked():
            return calculator.surface_angles(angles)
        return ("", "")

    def _motor_warning_columns(self, angles):
        columns = set()
        for column, (axis, value) in enumerate(zip(_AXES, angles), 3):
            lower, upper = _values(self._limits[axis])
            # Match FourCH.is_reachable() at a motor-limit boundary.
            if not lower - 1e-9 <= value <= upper + 1e-9:
                columns.add(column)
        return columns

    def _forward_options(self, calculator):
        mode = self._mode.currentData()
        return dict(mode=mode, value=self._constraint_value.value(),
                    reference=(tuple(_values(row) for row in self._zone_vectors)
                               if mode == "zone" else _values(self._reference)))

    def _clear_forward(self):
        self._forward_trajectory_points = []
        self._forward_results.setRowCount(0)
        self._forward_status.clear()
        self._update_forward_trajectory_button()

    def _clear_backward(self):
        self._backward_results.setRowCount(0)
        self._backward_status.clear()

    def _queue_forward(self):
        self._forward_timer.start(0)

    def _queue_backward(self):
        self._backward_timer.start(0)

    def _queue_calculations(self):
        self._queue_forward()
        self._queue_backward()
        self._queue_qspace()

    def _calculate_forward(self):
        self._clear_forward()
        try:
            calculator = self._calculator()
            options = self._forward_options(calculator)
            hkl = _values(self._forward_hkl)
            if self._fixed_tth_mode.isChecked():
                indices = dict(zip(_HKL, hkl))
                indices[_HKL[self._free_index.currentIndex()]] = None
                roots = calculator.fixed_tth(**indices, tth=self._tth.value(), **options)
            else:
                roots = [(hkl, calculator.forward(hkl, **options))]

            rows = []
            count = 0
            filter_limits = self._reachable.isChecked()
            for hkl, solutions in roots:
                for angles in solutions:
                    count += 1
                    within = calculator.is_reachable(angles)
                    if filter_limits and not within:
                        continue
                    surface = self._surface_values(calculator, angles)
                    red_columns = self._motor_warning_columns(angles)
                    red_columns.update(col for col, angle in enumerate(surface, 7)
                                       if angle != "" and angle < 0)
                    rows.append(((*hkl, *angles, *surface, within), red_columns))
                    self._forward_trajectory_points.append(self._trajectory_point(
                        calculator, hkl, angles, self._use_surface.isChecked(),
                    ))
        except ValueError as error:
            self._forward_status.setText(str(error))
            return
        _fill(self._forward_results, rows)
        if not count:
            self._forward_status.setText("No geometric solution for this target and constraint.")
        elif not rows:
            self._forward_status.setText("All calculated solutions are outside the motor limits.")
        else:
            self._forward_status.setText(f"Showing {len(rows)} of {count} solutions.")

    def _calculate_backward(self):
        self._clear_backward()
        try:
            calculator = self._calculator()
            angles = Angles(*_values(self._backward_angles))
            hkl = calculator.backward(angles)
            surface = self._surface_values(calculator, angles)
            red_columns = {col for col, angle in enumerate(surface, 3) if angle != "" and angle < 0}
            _fill(self._backward_results, [
                ((*hkl, *surface, calculator.is_reachable(angles)), red_columns)
            ])
        except ValueError as error:
            self._backward_status.setText(str(error))

    def _update_forward_trajectory_button(self):
        self._add_forward_to_trajectory.setEnabled(bool(self._forward_results.selectedIndexes()))

    def _save_forward_selection(self):
        rows = sorted({index.row() for index in self._forward_results.selectedIndexes()})
        self._add_trajectory_points([self._forward_trajectory_points[row].copy() for row in rows])

    def _build_trajectory(self):
        panel = qt.QWidget()
        layout = qt.QVBoxLayout(panel)
        entry = qt.QHBoxLayout()
        self._trajectory_input = _inline_hkl(entry, (0.1, 0.1, 1))
        add = qt.QPushButton("Add to Q-space trajectory")
        font = add.font()
        font.setBold(True)
        add.setFont(font)
        add.clicked.connect(self._add_trajectory_hkl)
        entry.addWidget(add)
        entry.addStretch()
        import_button = qt.QPushButton("Import trajectory…")
        import_button.setToolTip("Append points from a saved trajectory.")
        import_button.clicked.connect(self._import_trajectory_file)
        entry.addWidget(import_button)
        self._trajectory_save_file = qt.QPushButton("Export trajectory…")
        self._trajectory_save_file.setEnabled(False)
        self._trajectory_save_file.clicked.connect(self._export_trajectory_file)
        entry.addWidget(self._trajectory_save_file)
        layout.addLayout(entry)
        self._trajectory_status = qt.QLabel()
        self._trajectory_status.setWordWrap(True)
        layout.addWidget(self._trajectory_status)
        self._trajectory_table = _table(
            ("#", *_HKL_LABELS, "th (°)", "chi (°)", "phi (°)", "tth (°)",
             "Incidence (°)", "Exit (°)", "Energy (eV)", "Enabled")
        )
        self._trajectory_table.setSelectionBehavior(qt.QAbstractItemView.SelectionBehavior.SelectRows)
        layout.addWidget(self._trajectory_table, 1)

        actions = qt.QHBoxLayout()
        self._trajectory_actions = []
        for label, callback in (
            ("Move up", lambda: self._move_trajectory_rows(-1)),
            ("Move down", lambda: self._move_trajectory_rows(1)),
            ("Enable / disable", self._toggle_trajectory_rows),
            ("Remove", self._remove_trajectory_rows),
            ("Recalculate", self._recalculate_trajectory),
        ):
            button = qt.QPushButton(label)
            button.clicked.connect(callback)
            button.setEnabled(False)
            self._trajectory_actions.append(button)
            actions.addWidget(button)
        self._trajectory_table.itemSelectionChanged.connect(self._update_trajectory_actions)
        actions.addStretch()
        self._trajectory_export = qt.QPushButton("Make Python list from selected")
        export = self._trajectory_export
        export.setEnabled(False)
        export.clicked.connect(self._show_trajectory_export)
        actions.addWidget(export)
        self._trajectory_export_all = qt.QPushButton("Make Python list from all")
        self._trajectory_export_all.setEnabled(False)
        self._trajectory_export_all.clicked.connect(
            lambda: self._show_trajectory_export(all_rows=True)
        )
        actions.addWidget(self._trajectory_export_all)
        layout.addLayout(actions)
        self._trajectory_table.setContextMenuPolicy(qt.Qt.ContextMenuPolicy.CustomContextMenu)
        self._trajectory_table.customContextMenuRequested.connect(
            self._show_trajectory_menu
        )
        return panel

    def _show_trajectory_menu(self, position):
        table = self._trajectory_table
        index = table.indexAt(position)
        if index.isValid() and index.row() not in self._selected_trajectory_rows():
            table.selectRow(index.row())

        menu = qt.QMenu(table)
        buttons = {}
        for group in (self._trajectory_actions, (self._trajectory_export, self._trajectory_export_all)):
            if buttons:
                menu.addSeparator()
            for button in group:
                action = menu.addAction(button.text())
                action.setEnabled(button.isEnabled())
                buttons[action] = button
        run = getattr(menu, "exec", None) or menu.exec_
        chosen = run(table.viewport().mapToGlobal(position))
        if chosen in buttons:
            buttons[chosen].click()

    @staticmethod
    def _trajectory_point(calculator, hkl, angles, surface):
        alpha, beta = map(float, calculator.surface_angles(angles)) if surface else (None, None)
        return dict(zip((*_HKL, *_AXES, "incidence", "exit", "energy", "enabled"),
                        (*map(float, hkl), *map(float, angles), alpha, beta,
                         wavelength_from_energy(1.0) / calculator.wavelength, True)))

    def _add_trajectory_points(self, points):
        if not points:
            return
        first = len(self._trajectory)
        self._trajectory.extend(points)
        self._refresh_trajectory(range(first, len(self._trajectory)))
        count = len(points)
        self._trajectory_status.setText(f"Added {count} {'point' if count == 1 else 'points'}.")

    def _add_current_q_to_trajectory(self):
        try:
            calculator = self._calculator()
            angles = Angles(*_values(self._q_rotation_fields), self._q_detector_angle.value())
            hkl = calculator.backward(angles)
            point = self._trajectory_point(
                calculator, hkl, angles, self._use_surface.isChecked(),
            )
        except ValueError as error:
            qt.QMessageBox.information(self, "Add Q to trajectory", str(error))
            return
        self._add_trajectory_points([point])

    def _solve_trajectory_hkl(self, hkl, previous=None):
        calculator = self._calculator()
        angles = calculator.forward(hkl, **self._forward_options(calculator))
        if self._fixed_tth_mode.isChecked():
            angles = [pose for pose in angles if abs(pose.tth - self._tth.value()) <= 5e-5]
        candidates = self._q_target_candidates(calculator, [(hkl, angles)])
        if not candidates:
            raise ValueError("No solution with the current calculation settings and filters.")
        if previous is None:
            _, pose = self._closest_q_solution(candidates)
        else:
            old = np.array([previous[axis] for axis in _AXES])
            _, pose = min(candidates, key=lambda item: np.linalg.norm(np.asarray(item[1]) - old))
        return self._trajectory_point(calculator, hkl, pose, self._use_surface.isChecked())

    def _add_trajectory_hkl(self):
        try:
            point = self._solve_trajectory_hkl(_values(self._trajectory_input))
        except ValueError as error:
            qt.QMessageBox.information(self, "Add to Q-space trajectory", str(error))
            return
        self._add_trajectory_points([point])

    def _recalculate_trajectory(self):
        selected = self._selected_trajectory_rows()
        errors = []
        for row in selected:
            old = self._trajectory[row]
            hkl = tuple(old[key] for key in _HKL)
            try:
                point = self._solve_trajectory_hkl(hkl, previous=old)
            except ValueError as error:
                errors.append(f"{hkl}: {error}")
                continue
            point["enabled"] = old["enabled"]
            self._trajectory[row] = point
        self._refresh_trajectory(selected)
        self._trajectory_status.setText(f"Recalculated {len(selected) - len(errors)} points.")
        if errors:
            qt.QMessageBox.information(self, "Recalculate", "\n".join(errors))

    def _selected_trajectory_rows(self):
        return sorted({index.row() for index in self._trajectory_table.selectedIndexes()})

    def _update_trajectory_actions(self):
        selected = self._selected_trajectory_rows()
        up, down, toggle, remove, recalculate = self._trajectory_actions
        up.setEnabled(bool(selected) and selected[0] > 0)
        down.setEnabled(bool(selected) and selected[-1] < len(self._trajectory) - 1)
        toggle.setEnabled(bool(selected))
        remove.setEnabled(bool(selected))
        recalculate.setEnabled(bool(selected))
        self._trajectory_export.setEnabled(bool(selected))
        self._trajectory_export_all.setEnabled(bool(self._trajectory))
        self._trajectory_save_file.setEnabled(bool(self._trajectory))
        self._queue_qspace()

    def _refresh_trajectory(self, selected=()):
        table = self._trajectory_table
        blocked = table.blockSignals(True)
        keys = (*_HKL, *_AXES, "incidence", "exit", "energy", "enabled")
        table.setRowCount(0)
        rows = []
        enabled_count = 0
        for point in self._trajectory:
            enabled_count += int(point["enabled"])
            number = str(enabled_count) if point["enabled"] else ""
            values = tuple("" if point[key] is None else point[key] for key in keys)
            rows.append(((number, *values), set()))
        _fill(table, rows)
        flags = (qt.QItemSelectionModel.SelectionFlag.Select |
                 qt.QItemSelectionModel.SelectionFlag.Rows)
        for row in selected:
            table.selectionModel().select(table.model().index(row, 0), flags)
        table.blockSignals(blocked)
        self._update_trajectory_actions()

    def _move_trajectory_rows(self, step):
        rows = self._selected_trajectory_rows()
        if not rows or rows[0] + step < 0 or rows[-1] + step >= len(self._trajectory):
            return
        for row in rows if step < 0 else reversed(rows):
            other = row + step
            self._trajectory[row], self._trajectory[other] = self._trajectory[other], self._trajectory[row]
        self._refresh_trajectory([row + step for row in rows])

    def _toggle_trajectory_rows(self):
        rows = self._selected_trajectory_rows()
        for row in rows:
            point = self._trajectory[row]
            point["enabled"] = not point["enabled"]
        self._refresh_trajectory(rows)

    def _remove_trajectory_rows(self):
        for row in reversed(self._selected_trajectory_rows()):
            del self._trajectory[row]
        self._refresh_trajectory()

    @staticmethod
    def _parse_trajectory_file(text):
        try:
            rows = json.loads(text)
        except json.JSONDecodeError:
            # Accept the Python list produced by the existing Copy list button.
            statements = ast.parse(text.strip()).body
            if len(statements) != 1:
                raise ValueError("Expected a trajectory list or a q_points assignment.")
            statement = statements[0]
            if isinstance(statement, ast.Expr):
                rows = ast.literal_eval(statement.value)
            elif (isinstance(statement, ast.Assign) and len(statement.targets) == 1
                  and isinstance(statement.targets[0], ast.Name)
                  and statement.targets[0].id == "q_points"):
                rows = ast.literal_eval(statement.value)
            else:
                raise ValueError("Expected a trajectory list or a q_points assignment.")

        if not isinstance(rows, list):
            raise ValueError("Expected a list of trajectory points.")
        points = []
        optional_angles = ("incidence", "exit")
        for index, row in enumerate(rows, start=1):
            if not isinstance(row, dict):
                raise ValueError(f"Point {index} must be a mapping.")
            row = {key.lower(): value for key, value in row.items() if isinstance(key, str)}
            point = {}
            for key in (*_HKL, *_AXES, *optional_angles, "energy"):
                value = row.get(key)
                if value is None and key in optional_angles:
                    point[key] = None
                elif type(value) in (int, float) and math.isfinite(value):
                    point[key] = float(value)
                else:
                    raise ValueError(f"Point {index} needs a finite value for {key}.")
            enabled = row.get("enabled", True)
            if not isinstance(enabled, bool):
                raise ValueError(f"Point {index} needs a boolean enabled flag.")
            point["enabled"] = enabled
            points.append(point)
        return points

    def _import_trajectory_file(self):
        filename, _ = qt.QFileDialog.getOpenFileName(
            self, "Import Q-space trajectory", "",
            "Trajectory files (*.json *.py *.txt);;All files (*)",
        )
        if not filename:
            return
        try:
            points = self._parse_trajectory_file(Path(filename).read_text(encoding="utf-8-sig"))
        except (OSError, ValueError, SyntaxError, OverflowError, RecursionError) as error:
            qt.QMessageBox.warning(self, "Import Q-space trajectory", str(error))
            return
        self._add_trajectory_points(points)
        count = len(points)
        self._trajectory_status.setText(f"Imported {count} trajectory {'point' if count == 1 else 'points'}.")

    def _export_trajectory_file(self):
        filename, _ = qt.QFileDialog.getSaveFileName(
            self, "Export Q-space trajectory", "trajectory.json", "JSON files (*.json)",
        )
        if not filename:
            return
        try:
            data = (json.dumps(self._trajectory, indent=2, allow_nan=False) + "\n").encode("utf-8")
            output = qt.QSaveFile(filename)
            if not output.open(qt.QIODevice.OpenModeFlag.WriteOnly):
                raise OSError(output.errorString())
            if output.write(data) != len(data):
                output.cancelWriting()
                raise OSError(output.errorString())
            if not output.commit():
                raise OSError(output.errorString())
        except (OSError, ValueError) as error:
            qt.QMessageBox.warning(self, "Export Q-space trajectory", str(error))
            return
        count = len(self._trajectory)
        self._trajectory_status.setText(f"Exported {count} trajectory {'point' if count == 1 else 'points'}.")

    def _trajectory_export_text(self, *, all_rows=False):
        indices = range(len(self._trajectory)) if all_rows else self._selected_trajectory_rows()
        if not indices:
            return "[]"
        rows = []
        for row in indices:
            point = self._trajectory[row]
            fields = []
            for key, value in point.items():
                if key in _HKL:
                    key = key.upper()
                    formatted = f"{value:.4f}"
                elif key == "energy":
                    formatted = f"{value:.4f}"
                elif key in (*_AXES, "incidence", "exit") and value is not None:
                    formatted = f"{value:.3f}"
                else:
                    formatted = repr(value)
                fields.append(f"{key!r}: {formatted}")
            rows.append("    {" + ", ".join(fields) + "},")
        return "\n".join(("[", *rows, "]"))

    def _show_trajectory_export(self, *, all_rows=False):
        text = "q_points = " + self._trajectory_export_text(all_rows=all_rows)
        dialog = qt.QDialog(self)
        dialog.setWindowTitle("Q-space trajectory – Python list")
        dialog.resize(660, 420)
        layout = qt.QVBoxLayout(dialog)
        content = qt.QPlainTextEdit()
        content.setReadOnly(True)
        content.setLineWrapMode(qt.QPlainTextEdit.LineWrapMode.NoWrap)
        content.setPlainText(text)
        layout.addWidget(content)
        buttons = qt.QDialogButtonBox(qt.QDialogButtonBox.StandardButton.Close)
        copy = buttons.addButton("Copy list", qt.QDialogButtonBox.ButtonRole.ActionRole)
        copy.clicked.connect(lambda: qt.QApplication.clipboard().setText(text))
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        run = getattr(dialog, "exec", None) or dialog.exec_
        run()

    def _trajectory_plot_data(self):
        enabled = [row for row, point in enumerate(self._trajectory) if point["enabled"]]
        selected = set(self._selected_trajectory_rows())
        hkl = np.array([[self._trajectory[row][key] for key in _HKL]
                        for row in enabled]).reshape(-1, 3)
        highlighted = np.array([row in selected for row in enabled], dtype=bool)
        return hkl, highlighted

    @staticmethod
    def _draw_trajectory(ax, points, opacity=None, *, selected):
        if not len(points):
            return
        from matplotlib.collections import LineCollection
        from matplotlib.colors import to_rgba

        line_color = "#a13d70"
        if opacity is None:
            ax.plot(*points.T, color=line_color, linewidth=1.15, zorder=5.5)
            opacity = np.ones(len(points))
        else:
            segments = np.stack((points[:-1], points[1:]), axis=1)
            segment_colors = np.tile(to_rgba(line_color), (len(segments), 1))
            segment_colors[:, 3] = np.minimum(opacity[:-1], opacity[1:])
            visible = segment_colors[:, 3] > 0
            ax.add_collection(LineCollection(segments[visible], colors=segment_colors[visible],
                                             linewidths=1.15, zorder=5.5))

        for is_selected, zorder in ((False, 5.6), (True, 5.7)):
            visible = (selected == is_selected) & (opacity > 0)
            if visible.any():
                edgecolors = [to_rgba("#68204f", alpha) for alpha in opacity[visible]]
                facecolors = edgecolors if is_selected else [
                    to_rgba("#e5c6da", alpha) for alpha in opacity[visible]
                ]
                ax.scatter(*points[visible].T, s=16, facecolors=facecolors,
                           edgecolors=edgecolors, linewidths=0.85, zorder=zorder)


def main():
    app = qt.QApplication(sys.argv)
    widget = FourCHWidget()
    widget.resize(1050, 830)
    widget.show()
    run = getattr(app, "exec", None) or app.exec_
    return run()


if __name__ == "__main__":
    sys.exit(main())
