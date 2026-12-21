"""Unit tests for the CalculateIncidentAngle Mantid algorithm."""

import os
import re

import mantid.simpleapi as simpleapi
import numpy as np
import pytest
from mantid.kernel import FloatTimeSeriesProperty, Int32TimeSeriesProperty, StringTimeSeriesProperty
from mantid.simpleapi import (
    CreateSampleWorkspace,
    CreateWorkspace,
    DeleteWorkspace,
    LoadEventNexus,
    SetInstrumentParameter,
    mtd,
)

from lr_reduction.operations.algorithms import incident_angle  # noqa: F401 -- registers CalculateIncidentAngle
from lr_reduction.utils.sample_logs import SampleLogs

# Instrument geometry: pixel width in mm, sample-detector distance in m (as legacy settings.json).
PIXEL_WIDTH_MM = 0.7
SAMPLE_DET_DISTANCE = 1.355

DB_PIXEL = 145.0
DB_TTHD = 0.5

#: A reflected run in earth coordinates (Free Liquid), whose motors put the specular peak on DB_PIXEL.
REFLECTED_LOGS = {
    "BL4B:CS:Mode:Coordinates": 0,
    "thi": 1.2,
    "ths": 1.1,
    "tthd": DB_TTHD + 2 * 1.2,
}

#: Geometry on the reflected run's instrument, as ApplyInstrumentSettings will put it in force.
INSTRUMENT_PARAMETERS = {
    "pixel-width": PIXEL_WIDTH_MM,
    "sample-det-distance": SAMPLE_DET_DISTANCE,
}

DIRECT_BEAM_LOGS = {
    "db_pixel": DB_PIXEL,
    "tthd": DB_TTHD,
}


#: Encoder noise on ``ths``, as on REF_L_234266 (64 entries spread over ~1e-5 deg).
THS_JITTER = 2e-6


def das_series(name, value):
    """``value`` as the DAS records it: a time series. ``ths`` jitters about ``value``, starting below it,
    so reading it with ``SampleLogs[...]`` raises AmbiguousLogError and its first sample differs from its
    average; every other log holds one value throughout."""
    series_type = {int: Int32TimeSeriesProperty, str: StringTimeSeriesProperty}.get(
        type(value), FloatTimeSeriesProperty
    )
    series = series_type(name)
    values = [value - THS_JITTER, value + THS_JITTER, value] if name == "ths" else [value, value]
    for second, entry in enumerate(values):
        series.addValue(f"2026-01-01T00:00:0{second}", entry)
    return series


def first_sample(name):
    """The first entry ``das_series`` records for reflected log ``name``; the algorithm reads ``ths`` from it."""
    return REFLECTED_LOGS[name] - THS_JITTER if name == "ths" else REFLECTED_LOGS[name]


@pytest.fixture
def make_workspaces():
    """Factory for a (reflected, direct beam) workspace pair carrying the given sample logs.

    ``reflected``/``direct_beam`` override the default logs, and ``instrument`` the reflected run's
    instrument parameters; a value of None drops that log or parameter.
    Deletes each workspace on teardown.
    """
    names = []

    def make(reflected=None, direct_beam=None, instrument=None):
        refl_name, db_name = mtd.unique_hidden_name(), mtd.unique_hidden_name()
        CreateSampleWorkspace(WorkspaceType="Event", NumBanks=1, BankPixelWidth=2, OutputWorkspace=refl_name)
        CreateWorkspace(DataX=[0.0, 1.0], DataY=[1.0], OutputWorkspace=db_name)
        names.extend([refl_name, db_name])
        run = mtd[refl_name].getRun()
        for name, value in {**REFLECTED_LOGS, **(reflected or {})}.items():
            if value is not None:
                run.addProperty(name, das_series(name, value), True)
        for name, value in {**INSTRUMENT_PARAMETERS, **(instrument or {})}.items():
            if value is not None:
                SetInstrumentParameter(
                    Workspace=refl_name, ParameterName=name, ParameterType="Number", Value=str(value)
                )
        db_logs = SampleLogs(db_name)  # written by the direct beam reduction, as scalars
        for name, value in {**DIRECT_BEAM_LOGS, **(direct_beam or {})}.items():
            if value is not None:
                db_logs.insert(name, value)
        return mtd[refl_name], mtd[db_name]

    yield make
    for name in names:
        if mtd.doesExist(name):
            DeleteWorkspace(name)


def run_algorithm(reflected, direct_beam, **properties):
    """Call `mantid.simpleapi.CalculateIncidentAngle`, returning its IncidentAngle output.

    Only reduces repetition across tests: it takes the workspace pair `make_workspaces` returns and
    defaults SpecularPixel to DB_PIXEL; ``properties`` are passed through unchanged.
    """
    properties.setdefault("SpecularPixel", DB_PIXEL)
    return simpleapi.CalculateIncidentAngle(InputWorkspace=reflected, DirectBeamWorkspace=direct_beam, **properties)


class TestCoordinateMode:
    @pytest.mark.parametrize(
        "logs, mode, motor_log",
        [
            ({"BL4B:CS:Mode:Coordinates": 0}, "earth", "thi"),
            ({"BL4B:CS:Mode:Coordinates": 1}, "beam", "ths"),
            ({"BL4B:CS:Mode:Coordinates": None, "BL4B:CS:ExpPl:OperatingMode": "Free Liquid"}, "earth", "thi"),
            ({"BL4B:CS:Mode:Coordinates": None, "BL4B:CS:ExpPl:OperatingMode": "Solid"}, "beam", "ths"),
        ],
        ids=["coordinates-earth", "coordinates-beam", "operating-mode-free-liquid", "operating-mode-other"],
    )
    def test_mode_and_motor_log(self, make_workspaces, logs, mode, motor_log):
        result = run_algorithm(*make_workspaces(reflected=logs))
        assert result.coordinate_mode == mode
        assert result.motor_log == motor_log
        assert result.theta_motor == pytest.approx(first_sample(motor_log))

    def test_coordinates_log_takes_precedence_over_operating_mode(self, make_workspaces):
        logs = {"BL4B:CS:Mode:Coordinates": 1, "BL4B:CS:ExpPl:OperatingMode": "Free Liquid"}
        result = run_algorithm(*make_workspaces(reflected=logs))
        assert result.coordinate_mode == "beam"


class TestThetaCalc:
    def test_peak_on_direct_beam_pixel_is_half_the_arm_rotation(self, make_workspaces):
        """ThetaOffset corrects the motor reading only, so the detector-derived angle ignores it."""
        result = run_algorithm(*make_workspaces(), AngleSource="detector", SpecularPixel=DB_PIXEL, ThetaOffset=0.05)
        assert result.theta_calc == pytest.approx((REFLECTED_LOGS["tthd"] - DB_TTHD) / 2.0)
        assert result.theta_central == pytest.approx(result.theta_calc)

    def test_fixed_arm_is_half_the_scattering_angle(self, make_workspaces):
        """With the detector arm unmoved, θ is half the angle the peak's pixel offset subtends at the sample."""
        pixel = DB_PIXEL + 60.0
        result = run_algorithm(
            *make_workspaces(reflected={"tthd": DB_TTHD}), AngleSource="detector", SpecularPixel=pixel
        )
        expected = np.degrees(np.arctan(60.0 * PIXEL_WIDTH_MM / 1000.0 / SAMPLE_DET_DISTANCE)) / 2.0
        assert result.theta_calc == pytest.approx(expected)


class TestMotor:
    def test_theta_offset_is_added_to_motor_angle(self, make_workspaces):
        result = run_algorithm(*make_workspaces(), ThetaOffset=0.05)
        assert result.theta_motor == pytest.approx(REFLECTED_LOGS["thi"] + 0.05)

    @pytest.mark.parametrize("mode", [0, 1])
    def test_y_motor_inverts_theta_calc(self, make_workspaces, mode):
        """A peak found at y_motor has a calculated angle equal to the motor angle."""
        refl_tthd, theta_offset = 2.9, 0.12
        workspaces = make_workspaces(reflected={"BL4B:CS:Mode:Coordinates": mode, "tthd": refl_tthd})
        motor = run_algorithm(*workspaces, ThetaOffset=theta_offset)
        detector = run_algorithm(
            *workspaces, AngleSource="detector", SpecularPixel=motor.y_motor, ThetaOffset=theta_offset
        )
        assert detector.theta_calc == pytest.approx(motor.theta_motor)


def test_reflect_down_angles_stay_negative(make_workspaces):
    """Reflect Down logs negative ths/tthd (e.g. REF_L_198409); θ keeps its sign, abs() is left to the Q conversion."""
    ths = -0.6
    logs = {"BL4B:CS:Mode:Coordinates": 1, "ths": ths, "tthd": DB_TTHD + 2 * ths}
    result = run_algorithm(*make_workspaces(reflected=logs), SpecularPixel=DB_PIXEL)
    assert result.theta_central == pytest.approx(ths - THS_JITTER)  # first ths sample
    assert result.theta_calc == pytest.approx(ths)
    assert result.y_ref == pytest.approx(DB_PIXEL, abs=1e-3)  # motors point the peak at the direct beam pixel


class TestAngleSource:
    SPECULAR_PIXEL = 162.5

    def test_motor(self, make_workspaces):
        result = run_algorithm(*make_workspaces(), ThetaOffset=0.02, SpecularPixel=self.SPECULAR_PIXEL)
        assert result.theta_central == pytest.approx(result.theta_motor)
        assert result.y_ref == pytest.approx(result.y_motor)

    def test_detector(self, make_workspaces):
        result = run_algorithm(*make_workspaces(), AngleSource="detector", SpecularPixel=self.SPECULAR_PIXEL)
        assert result.theta_central == pytest.approx(result.theta_calc)
        assert result.y_ref == pytest.approx(self.SPECULAR_PIXEL)

    def test_sample(self, make_workspaces):
        """The sample angle is the raw ``ths`` reading: ThetaOffset applies to the motor angle only."""
        result = run_algorithm(
            *make_workspaces(), AngleSource="sample", SpecularPixel=self.SPECULAR_PIXEL, ThetaOffset=0.05
        )
        assert result.theta_central == pytest.approx(first_sample("ths"))
        assert result.y_ref == pytest.approx(self.SPECULAR_PIXEL)


class TestValidateInputs:
    @staticmethod
    def assert_rejected(workspaces, prop, problem):
        """execute() refuses to run, reporting ``problem`` against the declared property ``prop``."""
        with pytest.raises(RuntimeError, match=f"{prop}: .*{re.escape(problem)}"):
            run_algorithm(*workspaces)

    def test_unknown_angle_source(self, make_workspaces):
        """Rejected by the property's list validator as soon as it is set."""
        with pytest.raises(ValueError, match="AngleSource"):
            run_algorithm(*make_workspaces(), AngleSource="encoder")

    def test_specular_pixel_required(self, make_workspaces):
        """Mandatory for every angle source; `mantid.simpleapi` refuses the call before the algorithm runs."""
        reflected, direct_beam = make_workspaces()
        with pytest.raises(TypeError, match="missing required arguments: 'SpecularPixel'"):
            simpleapi.CalculateIncidentAngle(InputWorkspace=reflected, DirectBeamWorkspace=direct_beam)

    @pytest.mark.parametrize("missing", ["tthd", "thi", "ths"])
    def test_missing_reflected_log(self, make_workspaces, missing):
        self.assert_rejected(make_workspaces(reflected={missing: None}), "InputWorkspace", f"log '{missing}'")

    @pytest.mark.parametrize("missing", ["pixel-width", "sample-det-distance"])
    def test_missing_instrument_parameter(self, make_workspaces, missing):
        self.assert_rejected(make_workspaces(instrument={missing: None}), "InputWorkspace", f"parameter '{missing}'")

    @pytest.mark.parametrize("missing", ["db_pixel", "tthd"])
    def test_missing_direct_beam_log(self, make_workspaces, missing):
        self.assert_rejected(make_workspaces(direct_beam={missing: None}), "DirectBeamWorkspace", f"log '{missing}'")

    @pytest.mark.parametrize(
        "logs",
        [{"BL4B:CS:Mode:Coordinates": 7}, {"BL4B:CS:Mode:Coordinates": None}],
        ids=["unexpected-coordinates", "no-mode-logs"],
    )
    def test_bad_coordinate_mode(self, make_workspaces, logs):
        self.assert_rejected(make_workspaces(reflected=logs), "InputWorkspace", "Invalid coordinate mode")


# Real-run expectations against the synthetic direct beam, with the peak 20 pixels above its pixel. Each run's
# sample-det-distance, in metres, is the one in force at its start: 1.362 m for the 2022 runs and 1.86 m from
# 2026-08-06. The test sets it on the loaded run, so the expectations do not depend on which REF_L parameter
# file Mantid finds; pixel-width is 0.7 mm in all of them.
# TODO: load the runs with the local REF_L instrument definition once RunLoader puts it in force.
REAL_RUN_PEAK_OFFSET = 20.0


@pytest.mark.parametrize(
    "run, sample_det_distance, first_ths, theta_calc, y_motor",
    [
        (198409, 1.362, -0.6003825, -0.55568857, 161.96419218),
        (198389, 1.362, -4.6390557, -4.5954486, 162.03801251),
        (235880, 1.86, -0.28010786, -0.31445013, 168.18551776),
    ],
    ids=["reflect-down-operating-mode", "jittering-tthd", "coordinates-log"],
)
def test_real_reflected_run(nexus_dir, make_workspaces, run, sample_det_distance, first_ths, theta_calc, y_motor):
    """Real reflected runs, against a synthetic composite direct beam: their logs, jitter and instrument
    parameters validate and execute. All are beam mode, so the motor angle is the first ``ths`` sample."""
    name = mtd.unique_hidden_name()
    reflected = LoadEventNexus(
        Filename=os.path.join(nexus_dir, f"REF_L_{run}.nxs.h5"), MetaDataOnly=True, OutputWorkspace=name
    )
    SetInstrumentParameter(
        Workspace=name, ParameterName="sample-det-distance", ParameterType="Number", Value=str(sample_det_distance)
    )
    try:
        _, direct_beam = make_workspaces()
        result = run_algorithm(reflected, direct_beam, SpecularPixel=DB_PIXEL + REAL_RUN_PEAK_OFFSET)
    finally:
        DeleteWorkspace(name)
    assert result.coordinate_mode == "beam"
    assert result.motor_log == "ths"
    assert result.theta_central == pytest.approx(first_ths)
    assert result.theta_calc == pytest.approx(theta_calc)
    assert result.y_motor == pytest.approx(y_motor)
