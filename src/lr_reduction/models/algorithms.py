"""Module containing data models for algorithms used in LR reduction."""

from typing import Literal

from pydantic.dataclasses import dataclass


@dataclass
class IncidentAngleResults:
    """Incident angle of a reflected run.

    Attributes
    ----------
    coordinate_mode : {"earth", "beam"}
        Coordinate mode of the incident angle calculation.
    motor_log : {"thi", "ths"}
        Motor log name from which ``theta_motor`` is read.
    theta_central : float
        Incident angle in degrees.
    theta_calc : float
        Calculated angle in degrees, from the per-pixel angle model.
    theta_motor : float
        Motor angle in degrees (log value + ``ThetaOffset``).
    y_ref : float
        Reference y-pixel for the per-pixel angle model.
    y_motor : float
        y-pixel where the motor points to the specular peak.
    """

    coordinate_mode: Literal["earth", "beam"]
    motor_log: Literal["thi", "ths"]
    theta_central: float
    theta_calc: float
    theta_motor: float
    y_ref: float
    y_motor: float
