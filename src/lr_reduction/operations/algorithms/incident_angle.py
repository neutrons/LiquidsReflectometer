"""
Determine a reflected run's incident angle θ and the reference pixel y_ref
"""

import numpy as np
from mantid.api import IEventWorkspaceProperty, MatrixWorkspaceProperty, PythonAlgorithm
from mantid.kernel import Direction, FloatMandatoryValidator, Property, PythonObjectProperty, StringListValidator

from lr_reduction.exceptions import LogNotFoundError, LogValueError
from lr_reduction.models.algorithms import IncidentAngleResults
from lr_reduction.utils.registration import register
from lr_reduction.utils.sample_logs import SampleLogs


class CalculateIncidentAngle(PythonAlgorithm):
    def category(self):
        return "Reflectometry\\SNS"

    def name(self):
        return "CalculateIncidentAngle"

    def version(self):
        return 1

    def summary(self):
        return "Determine a reflected run's incident angle and the reference pixel"

    def PyInit(self):  # noqa: N802
        # Inputs
        self.declareProperty(
            IEventWorkspaceProperty("InputWorkspace", "", Direction.Input),
            "Reflected run workspace to determine the incident angle and reference pixel for",
        )
        self.declareProperty(
            MatrixWorkspaceProperty("DirectBeamWorkspace", "", Direction.Input),
            "Composite direct beam workspace associated with the reflected run",
        )
        self.declareProperty(
            "AngleSource",
            "motor",
            StringListValidator(["motor", "detector", "sample"]),
            doc="Which angle reading is trusted for the incident angle calculation ('motor', 'detector', or 'sample')",
        )
        self.declareProperty("ThetaOffset", 0.0, "Angle offset in degrees to add to the motor angle reading")
        self.declareProperty(
            "SpecularPixel",
            Property.EMPTY_DBL,
            FloatMandatoryValidator(),
            doc="`RBpixel`, the fitted specular centroid (continuous pixel coordinate) from the reflected run",
        )
        # Outputs
        self.declareProperty(
            PythonObjectProperty("IncidentAngle", None, direction=Direction.Output),
            "Results of incident angle calculation, as an IncidentAngleResults.",
        )

    def validateInputs(self):  # noqa: N802
        issues = {}

        try:
            self._get_coordinate_mode(SampleLogs(self.getProperty("InputWorkspace").value))
        except LogValueError as e:
            issues["InputWorkspace"] = f"Invalid coordinate mode: {e}"

        ref_ws = self.getProperty("InputWorkspace").value
        ref_logs = SampleLogs(ref_ws)
        db_ws = self.getProperty("DirectBeamWorkspace").value
        db_logs = SampleLogs(db_ws)

        # Reflected run has the required logs
        for log in ["tthd", "thi", "ths"]:
            try:
                ref_logs.property(log)
            except LogNotFoundError:
                issues[f"refl_{log}"] = f"Reflected run is missing required log '{log}'"

        # Reflected run's instrument carries the geometry ApplyInstrumentSettings puts in force
        instrument = ref_ws.getInstrument()
        for parameter in ["pixel-width", "sample-det-distance"]:
            if not instrument.hasParameter(parameter):
                issues[f"refl_{parameter}"] = f"Reflected run's instrument is missing parameter '{parameter}'"

        # Composite direct beam has the logs the direct beam operation writes
        for log in ["db_pixel", "tthd"]:
            try:
                db_logs.property(log)
            except LogNotFoundError:
                issues[f"db_{log}"] = f"Composite direct beam is missing required log '{log}'"

        return issues

    def _get_coordinate_mode(self, logs: SampleLogs) -> tuple[str, str]:
        """Determine the coordinate mode and motor angle source from a reflected run's sample logs."""
        if "BL4B:CS:Mode:Coordinates" in logs:
            coordinate_mode = logs["BL4B:CS:Mode:Coordinates"]
            match coordinate_mode:
                case 0:
                    return "earth", "thi"
                case 1:
                    return "beam", "ths"
                case _:
                    raise LogValueError(f"Unexpected coordinate mode value: {coordinate_mode}")
        if "BL4B:CS:ExpPl:OperatingMode" in logs:
            coordinate_mode = logs["BL4B:CS:ExpPl:OperatingMode"]
            match coordinate_mode:
                case "Free Liquid":
                    return "earth", "thi"
                case _:
                    return "beam", "ths"
        raise LogValueError("Could not determine coordinate mode from sample logs")

    def PyExec(self):  # noqa: N802
        ### Context

        # Reflected run metadata
        input_workspace = self.getProperty("InputWorkspace").value
        refl_logs = SampleLogs(input_workspace)
        refl_pixel = self.getProperty("SpecularPixel").value
        coordinate_mode, motor_log = self._get_coordinate_mode(refl_logs)
        refl_tthd = refl_logs.time_average("tthd")  # can be scalar or array
        refl_thi = refl_logs["thi"]
        refl_ths = refl_logs.property("ths").value[0]  # TODO (glass): just use time_average?

        # Direct beam metadata
        db_ws = self.getProperty("DirectBeamWorkspace").value
        db_logs = SampleLogs(db_ws)
        db_pixel = db_logs["db_pixel"]
        db_tthd = db_logs["tthd"]

        # Instrument geometry, misc.
        instrument = input_workspace.getInstrument()
        pixel_width = instrument.getNumberParameter("pixel-width")[0] / 1000.0  # mm -> m
        sample_det_distance = instrument.getNumberParameter("sample-det-distance")[0]  # m
        theta_offset = self.getProperty("ThetaOffset").value

        ### Calculations and outputs

        # Calculate the incident angle θ
        delta_pix = refl_pixel - db_pixel
        delta_tthd = refl_tthd - db_tthd  # degrees
        alpha = np.degrees(np.arctan(delta_pix * pixel_width / sample_det_distance))  # convert to degrees
        theta_calc = (alpha + delta_tthd) / 2.0

        # Motor angle/pixel and source log name
        motor_theta = (refl_thi + theta_offset) if motor_log == "thi" else (refl_ths + theta_offset)
        y_motor = db_pixel - np.tan(np.radians(delta_tthd - 2 * motor_theta)) * (sample_det_distance / pixel_width)

        # Central angle and reference pixel
        angle_source = self.getProperty("AngleSource").value
        match angle_source:
            case "motor":
                theta_central = motor_theta
                y_ref = y_motor
            case "detector":
                theta_central = theta_calc
                y_ref = refl_pixel
            case "sample":
                theta_central = refl_ths
                y_ref = refl_pixel

        results = IncidentAngleResults(
            theta_central=theta_central,
            y_ref=y_ref,
            theta_calc=theta_calc,
            coordinate_mode=coordinate_mode,
            motor_theta=motor_theta,
            y_motor=y_motor,
            motor_log=motor_log,
        )
        self.setProperty("IncidentAngle", results)


register(CalculateIncidentAngle)
