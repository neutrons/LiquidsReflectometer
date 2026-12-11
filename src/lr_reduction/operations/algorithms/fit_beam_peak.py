"""
Beam-peak localisation: the fitted y-pixel centroid of a beam on the BL4B area detector.

The ROI-extracted events are collapsed into a transient y-profile, summed over x and over the
whole X range, and the profile is fitted with Mantid's ``Fit``: a super-Gaussian (or Gaussian)
peak plus a linear (or constant, or no) background. The super-Gaussian is not in Mantid's function
library, so this module also registers it, as `SuperGaussian`.
"""

import numpy as np
from mantid.api import (
    CompositeFunction,
    FunctionFactory,
    IEventWorkspace,
    IFunction1D,
    MatrixWorkspaceProperty,
    PropertyMode,
    PythonAlgorithm,
)
from mantid.kernel import Direction, StringListValidator
from mantid.simpleapi import CreateWorkspace, Fit, Integration, logger

from lr_reduction.operations.algorithms.roi_extraction import detector_shape
from lr_reduction.utils.registration import register

#: Mantid peak function for each `PeakFunction` choice.
PEAK_FUNCTIONS = {"supergauss": "SuperGaussian", "gauss": "Gaussian"}

#: Mantid background function for each `BackgroundFunction` choice.
BACKGROUND_FUNCTIONS = {"linear": "LinearBackground", "constant": "FlatBackground", "none": None}

EXPONENT_BOUNDS = (2.0, 10.0)

#: Fit statuses of the Levenberg-Marquardt minimizer that mean it converged.
CONVERGED = ("success", "Changes in function value are too small", "Changes in parameter value are too small")


class SuperGaussian(IFunction1D):
    """``Height * exp(-|(x - PeakCentre) / Sigma| ** Exponent)``, with ``2 <= Exponent <= 10``.

    No factor of two in the exponent: at ``Exponent = 2`` its ``Sigma`` is √2 times the
    ``Sigma`` of Mantid's ``Gaussian``.
    """

    def category(self):
        return "Peak"

    def init(self):
        self.declareParameter("Height", 1.0, "Peak height")
        self.declareParameter("PeakCentre", 0.0, "Peak centre")
        self.declareParameter("Sigma", 1.0, "Peak width")
        self.declareParameter("Exponent", 2.0, "Shape exponent; 2 is a Gaussian, larger is flatter-topped")
        self.addConstraints(f"{EXPONENT_BOUNDS[0]} < Exponent < {EXPONENT_BOUNDS[1]}")
        self.addConstraints("1e-6 < Sigma")

    def function1D(self, xvals):  # noqa: N802
        height = self.getParameterValue("Height")
        centre = self.getParameterValue("PeakCentre")
        sigma = self.getParameterValue("Sigma")
        exponent = self.getParameterValue("Exponent")
        return height * np.exp(-(np.abs((xvals - centre) / sigma) ** exponent))


def y_profile(detector_ids, counts, errors, n_y):
    """Sum per-pixel counts over x into a y-profile, errors in quadrature.

    Pixels map to ``y = detector_id mod n_y``. A y pixel with no counts gets the error of one event,
    so it neither dominates nor drops out of a weighted fit: 1 for raw counts, and the mean event
    weight ``Σ E² / Σ Y`` once the events are weighted (by proton-charge normalization, for one).

    Returns
    -------
    ``(y_pixels, counts, errors)``, with `y_pixels` sorted.
    """
    y_pixels, inverse = np.unique(np.asarray(detector_ids) % n_y, return_inverse=True)
    summed = np.bincount(inverse, weights=counts, minlength=y_pixels.size)
    summed_errors = np.sqrt(np.bincount(inverse, weights=np.square(errors), minlength=y_pixels.size))
    if summed.any():
        summed_errors[summed == 0] = np.sum(np.square(errors)) / np.sum(counts)
    return y_pixels.astype(float), summed, summed_errors


def starting_function(y_pixels, counts, peak_function, background_function):
    """Mantid function string for the fit: the starting values and bounds of the prototype's
    ``nr_tools.fit_peak`` (``exp`` branch).

    The peak starts at the profile's maximum, centred on its count-weighted mean with its standard
    deviation as width, and the background at zero. The super-Gaussian holds ``Height`` within a
    factor of 10 of its start.

    Two departures. ``PeakCentre`` is held inside the window, as the design asks; the prototype
    leaves it free. And the prototype starts ``Exponent`` at its lower bound, 2, which is safe with the hard
    bounds of ``curve_fit``. Mantid's bounds are only penalties, and from 2 the minimizer can cross
    below the bound into a false minimum (a synthetic Exponent-4 peak then fitted Exponent 2), so the
    fit starts inside the range, at 3.
    """
    height = counts.max()
    mean = np.average(y_pixels, weights=counts)
    # The floor only matters for a single lit pixel, where the width would otherwise start at zero.
    sigma = max(np.sqrt(np.average((y_pixels - mean) ** 2, weights=counts)), 0.5)

    peak = f"name={PEAK_FUNCTIONS[peak_function]},Height={height},PeakCentre={mean},Sigma={sigma}"
    constraints = f"{y_pixels[0]}<PeakCentre<{y_pixels[-1]}"
    if peak_function == "supergauss":
        peak += ",Exponent=3"
        constraints += f",{height / 10}<Height<{height * 10}"
    peak += f",constraints=({constraints})"

    background = BACKGROUND_FUNCTIONS[background_function]
    if background == "LinearBackground":
        return f"{peak};name=LinearBackground,A0=0,A1=0"
    if background == "FlatBackground":
        return f"{peak};name=FlatBackground,A0=0"
    return peak


class FitBeamPeak(PythonAlgorithm):
    def category(self):
        return "Reflectometry\\SNS"

    def name(self):
        return "FitBeamPeak"

    def version(self):
        return 1

    def summary(self):
        return (
            "Fit the y-profile of an ROI-extracted beam, summed over x and the whole X range, with a peak "
            "plus background, and return the fitted centroid in pixels."
        )

    def PyInit(self):  # noqa: N802
        self.declareProperty(
            MatrixWorkspaceProperty("InputWorkspace", "", Direction.Input),
            "ROI-extracted workspace with one detector pixel per spectrum; every y pixel in it is fitted",
        )
        self.declareProperty("PeakFunction", "supergauss", StringListValidator(list(PEAK_FUNCTIONS)), "Peak model")
        self.declareProperty(
            "BackgroundFunction", "linear", StringListValidator(list(BACKGROUND_FUNCTIONS)), "Background model"
        )
        for name, doc in (
            ("PeakCentre", "Fitted centroid, in y pixels"),
            ("PeakCentreError", "Fit uncertainty of PeakCentre, not scaled by ChiSquaredOverDoF"),
            ("PeakWidth", "|Sigma| of the fitted peak function"),
            ("ChiSquaredOverDoF", "Goodness of fit"),
        ):
            self.declareProperty(name, 0.0, doc, direction=Direction.Output)
        self.declareProperty("Function", "", "The fitted function with its final parameters", Direction.Output)
        self.declareProperty(
            MatrixWorkspaceProperty("OutputWorkspace", "", Direction.Output, PropertyMode.Optional),
            "The fitted profile: spectra Data, Calc and Diff, X in y pixels",
        )

    def validateInputs(self):  # noqa: N802
        issues = {}
        input_ws = self.getProperty("InputWorkspace").value
        if input_ws is None:
            return issues

        _, n_y = detector_shape(input_ws)
        if n_y is None:
            issues["InputWorkspace"] = "The instrument must define number-of-y-pixels"
            return issues

        detector_ids = self._detector_ids(input_ws)
        if detector_ids is None:
            issues["InputWorkspace"] = "Every spectrum must hold exactly one detector pixel"
            return issues

        peak = self.getProperty("PeakFunction").value
        background = self.getProperty("BackgroundFunction").value
        n_parameters = sum(
            FunctionFactory.createFunction(name).nParams()
            for name in (PEAK_FUNCTIONS[peak], BACKGROUND_FUNCTIONS[background])
            if name is not None
        )
        n_pixels = np.unique(detector_ids % n_y).size
        if n_pixels < n_parameters + 2:
            issues["InputWorkspace"] = (
                f"InputWorkspace holds {n_pixels} y pixels, but fitting {peak} + {background} "
                f"needs at least {n_parameters + 2}"
            )
        return issues

    def PyExec(self):  # noqa: N802
        input_ws = self.getProperty("InputWorkspace").value
        peak = self.getProperty("PeakFunction").value
        background = self.getProperty("BackgroundFunction").value
        _, n_y = detector_shape(input_ws)
        detector_ids = self._detector_ids(input_ws)
        # Integration cannot bin an event workspace without events.
        if isinstance(input_ws, IEventWorkspace) and input_ws.getNumberEvents() == 0:
            raise RuntimeError("no events in InputWorkspace")

        # Transient histogram: one bin per pixel over the whole X range; the input is untouched.
        # Without an explicit range, Integration drops some events of an event workspace (Mantid 6.16 and 7.0).
        integrated = Integration(InputWorkspace=input_ws, RangeLower=-1e300, RangeUpper=1e300, StoreInADS=False)

        y_pixels, counts, errors = y_profile(
            detector_ids, integrated.extractY()[:, 0], integrated.extractE()[:, 0], n_y
        )
        if not np.any(counts):
            raise RuntimeError(f"no counts in the {y_pixels.size} y pixels of InputWorkspace")

        profile = CreateWorkspace(DataX=y_pixels, DataY=counts, DataE=errors, UnitX="Empty", StoreInADS=False)

        start = starting_function(y_pixels, counts, peak, background)
        fit, function, peak_function = self._fit(start, profile, start)
        if peak == "supergauss":
            # Mantid constraints are only penalties: a peak with heavier tails than a Gaussian fitted
            # Exponent 1.70. The bounded optimum is then on the bound, so refit with Exponent fixed there;
            # a penalty strong enough to hold the bound stalls the minimizer instead.
            exponent = peak_function.getParameterValue("Exponent")
            bounded = float(np.clip(exponent, *EXPONENT_BOUNDS))
            if bounded != exponent:
                peak_function.setParameter("Exponent", bounded)
                peak_function.fixParameter("Exponent")
                fit, function, peak_function = self._fit(function, profile, start)
        centre = peak_function.getParameterValue("PeakCentre")
        centre_error = peak_function.getError("PeakCentre")
        # Both peak functions depend on Sigma only through its square or absolute value.
        sigma = abs(peak_function.getParameterValue("Sigma"))
        height = peak_function.getParameterValue("Height")
        window = y_pixels[-1] - y_pixels[0]
        # A converged status does not make a valid fit, and the constraints are only penalties. A centre
        # whose uncertainty spans the window says nothing about where the beam is.
        if (
            not y_pixels[0] <= centre <= y_pixels[-1]
            or not np.isfinite(centre_error)
            or 2 * centre_error > window
            or not height > 0
        ):
            raise RuntimeError(
                f"The beam-peak fit is invalid: PeakCentre {centre} ± {centre_error} (window "
                f"[{y_pixels[0]}, {y_pixels[-1]}]), Height {height}, Sigma {sigma}. Fitted function: "
                f"{function}. Starting function: {start}"
            )
        self.setProperty("PeakCentre", centre)
        self.setProperty("PeakCentreError", centre_error)
        self.setProperty("PeakWidth", sigma)
        self.setProperty("ChiSquaredOverDoF", fit.OutputChi2overDoF)
        self.setProperty("Function", str(function))
        if not self.getProperty("OutputWorkspace").isDefault:
            self.setProperty("OutputWorkspace", fit.OutputWorkspace)

        if peak == "supergauss":
            exponent = peak_function.getParameterValue("Exponent")
            if not EXPONENT_BOUNDS[0] + 1e-3 < exponent < EXPONENT_BOUNDS[1] - 1e-3:
                logger.warning(f"FitBeamPeak: the fitted Exponent {exponent} is at a bound of {EXPONENT_BOUNDS}")
        if centre - y_pixels[0] < 1 or y_pixels[-1] - centre < 1:
            logger.warning(
                f"FitBeamPeak: the fitted centre {centre} is within a pixel of the window "
                f"[{y_pixels[0]}, {y_pixels[-1]}]"
            )
        logger.information(f"FitBeamPeak: centre {centre}, function {function}")

    @staticmethod
    def _fit(function, profile, start):
        """Run Fit on the profile; return its outputs, the fitted function and its peak component."""
        fit = Fit(
            Function=function,
            InputWorkspace=profile,
            Minimizer="Levenberg-Marquardt",
            CreateOutput=True,
            Output="beam_peak_fit",
            StoreInADS=False,
        )
        if fit.OutputStatus not in CONVERGED:
            raise RuntimeError(f"The beam-peak fit failed: {fit.OutputStatus}. Starting function: {start}")
        fitted = fit.Function.fun  # simpleapi wraps the IFunction in a mantid.fitfunctions wrapper
        return fit, fitted, fitted.getFunction(0) if isinstance(fitted, CompositeFunction) else fitted

    @staticmethod
    def _detector_ids(workspace):
        """The single detector ID of each spectrum, or None when a spectrum holds other than one."""
        ids = [workspace.getSpectrum(index).getDetectorIDs() for index in range(workspace.getNumberHistograms())]
        if any(len(spectrum_ids) != 1 for spectrum_ids in ids):
            return None
        return np.array([spectrum_ids[0] for spectrum_ids in ids])


register(FitBeamPeak)
FunctionFactory.subscribe(SuperGaussian)
