"""Module containing data models for algorithms used in LR reduction."""

from typing import Literal

from pydantic.dataclasses import dataclass


@dataclass
class IncidentAngleResults:
    """Incident angle of a reflected run.

    Attributes
    ----------
    theta_central : float
        Incident angle in degrees.
    y_ref : float
        Reference y-pixel for the per-pixel angle model.
    theta_calc : float
        Calculated angle in degrees, from the per-pixel angle model.
    coordinate_mode : {"earth", "beam"}
        Coordinate mode of the incident angle calculation.
    motor_theta : float
        Motor angle in degrees (log value + ``ThetaOffset``).
    y_motor : float
        y-pixel where the motor points to the specular peak.
    motor_log : {"thi", "ths"}
        Motor log name from which ``motor_theta`` is read.
    """

    theta_central: float
    y_ref: float
    theta_calc: float
    coordinate_mode: Literal["earth", "beam"]
    motor_log: Literal["thi", "ths"]
    motor_theta: float
    y_motor: float
