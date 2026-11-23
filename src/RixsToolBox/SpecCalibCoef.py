#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
from PyMca5.PyMcaGui import PyMcaQt as qt
from PyMca5.PyMcaGui.pymca import ScanWindow
from PyMca5.PyMcaMath import SpecArithmetic
from PyMca5.PyMcaMath.fitting.Specfit import Specfit

from . import SpecSum as SpecSumGUI
from .Icons import RtbIcons




class MainWindow(SpecSumGUI.MainWindow):
    def __init__(self, parent=None):
        SpecSumGUI.MainWindow.__init__(self)
        self.setWindowTitle("RixsToolBox - Find energy calibration")
        self.setWindowIcon(qt.QIcon(qt.QPixmap(RtbIcons["Logo"])))
        self.alignButton.setText("Find energy\ncalibration")
        self.alignButton.setEnabled(True)
        self.methodWidget.hide()
        self.calcButton.hide()
        self.sumButton.hide()
        self.saveButton.hide()
        self.trendWidget.hide()
        self._exportWidget.hide()
        self.groupWidget.hide()
        self._plotShiftsWindow.setMaximumHeight(10000)
        self._plotShiftsWindow.toolBar.show()
        self.methodComboBox.setCurrentIndex(1)

        self.linearCheckBox = qt.QCheckBox(self, text="Force linear energy calibration")
        self.alignmentLayout.addWidget(self.linearCheckBox, 3, 0, 1, 1)
        self.alignmentLayout.setSpacing(12)
        
        
        self.alignmentWidget.setLayout(self.alignmentLayout)
        self.alignmentWidget.setTitle("Settings for energy calibration")
        
        self.alignButton.clicked.disconnect(self.alignButtonClicked)
        self.alignButton.clicked.connect(self.getCalibration)
        self.linearCheckBox.stateChanged.connect(self.getCalibration)
        
        self._sourceWidget.sigAddSelection.connect(self.getCalibration)
        self._sourceWidget.sigRemoveSelection.connect(self.getCalibration)
        self._sourceWidget.sigReplaceSelection.connect(self.getCalibration)
        
        self._minSpinBox.valueChanged.connect(self.getCalibration)
        self._maxSpinBox.valueChanged.connect(self.getCalibration)
        
        self._plotSpectraWindow.sigPlotSignal.connect(self._onPlotSignal)
    
        
    def _onPlotSignal(self, event):
        if event.get("event") == "markerMoved":
            self.getCalibration()
            

    def plottedSpectraChanged(self):
        return

    def getCalibration(self):
        curves = self._plotSpectraWindow.getAllCurves()
        
        if len(curves) < 2:
            return
        
        xmin = self._minSpinBox.value()
        xmax = self._maxSpinBox.value()
        
        calib = []
        for curve in curves:
            x, y, legend, info = curve
            center, peak, idx = SpecArithmetic.search_peak(x, y)
            if center < xmin or center > xmax:
                continue
            motor_idx = info["MotorNames"].index("energy")
            energy = info["MotorValues"][motor_idx]
            xlabel = info["xlabel"]
            calib.append([center, energy])
        
        if not calib:
            return
        
        calib = np.asarray(calib)
        n_points = len(calib)
        if n_points < 2:
            return
        
        calib = calib[np.argsort(calib[:,0])]
        pixel, energy = calib[:,0], calib[:,1]
        
        
        detector_size = 2048    
        last_row = detector_size-1
        mid = detector_size / 2 - 1
        
        
        linear = self.linearCheckBox.isChecked() or n_points < 3
        if linear:
            coeffs = np.polyfit(pixel, energy, 1)
            def evaluate(pixel_value):
                x = np.asarray(pixel_value)
                return np.polyval(coeffs, x)
        else:
            x = (pixel - mid) / mid
            coeffs = np.polyfit(x, 1.0 / energy, 2, w=energy**2)
            def evaluate(pixel_value):
                x = (np.asarray(pixel_value) - mid) / mid
                return 1.0 / np.polyval(coeffs, x)
            
        
        E0, Emid, Emax = evaluate([0, mid, last_row])
        
    
        # Plot fit result
        title = f"$E_0$, $E_{{{mid}}}$, $E_{{{last_row}}}$ / eV = {E0:.2f}, {Emid:.2f}, {Emax:.2f}"
        if linear:
            title += f"     \u2192 {1e3*coeffs[0]:.3f} meV/px"
        self._plotShiftsWindow.setGraphTitle(title)
        
        
        e0, e1 = pixel[0], pixel[-1]
        margin = 0.1 * (e1 - e0)
        xfit = np.linspace(e0 - margin, e1 + margin, 101)

        self._plotShiftsWindow.addCurve(
            pixel,
            energy,
            "Peak positions",
            xlabel=xlabel,
            ylabel="Energy (eV)",
            symbol="o",
            linestyle="",
        )

        self._plotShiftsWindow.addCurve(
            xfit,
            evaluate(xfit),
            "Fit",
            xlabel=xlabel,
            ylabel="Energy (eV)",
            symbol="",
            linestyle="-",
        )

        self._plotShiftsWindow.addCurve(
            pixel,
            evaluate(pixel) - energy,
            "Residuals",
            xlabel=xlabel,
            ylabel="Residuals (eV)",
            symbol="+",
            linestyle=":",
            yaxis="right",
        )

        self._plotShiftsWindow.setActiveCurve("Residuals")
        
        
        
        
        
        



if __name__ == "__main__":
    app = qt.QApplication([])
    app.lastWindowClosed.connect(app.quit)

    w = MainWindow()
    w.show()
    app.exec_()
