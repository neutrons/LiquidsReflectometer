"""Unit tests for resolving instrument settings from the Mantid IDF and config overrides.

The expected defaults are those of the REF_L IDF and parameter files shipped with Mantid 7.0.
When those files are corrected, these numbers change with them.
"""

from datetime import date, datetime
from pathlib import Path

import pytest
from mantid.api import ExperimentInfo

from lr_reduction.exceptions import LrValidationError
from lr_reduction.models.config import InstrumentSettingsOverride
from lr_reduction.properties import instrument_settings
from lr_reduction.properties.instrument_settings import SettingSource, resolve_instrument_settings

# REF_L_Definition.xml, valid from 2024-08-26: moderator at z = -13.685 m, panel at z = 1.362 m.
CURRENT = date(2025, 1, 1)
# REF_L_Definition_before_08252024.xml, valid 2023-04-01 to 2024-08-25: panel at z = 1.83 m.
BEFORE_08252024 = date(2024, 1, 1)

FUNCTION = "name=UserFunction, Formula=L - A * exp(-k * x), L=0.0756, A=0.1309, k=0.3492"


def test_defaults_come_from_idf():
    settings = resolve_instrument_settings(CURRENT, InstrumentSettingsOverride())

    assert settings.source_detector_distance == pytest.approx(15.047)
    assert settings.sample_detector_distance == pytest.approx(1.362)
    assert (settings.number_of_x_pixels, settings.number_of_y_pixels) == (256, 304)
    assert settings.pixel_width == pytest.approx(0.7)
    assert settings.xi_reference == pytest.approx(445)
    assert settings.s1_sample_distance == pytest.approx(1.485)
    assert settings.wavelength_resolution_function is None
    assert settings.sources == {
        "source_detector_distance": SettingSource.IDF,
        "sample_detector_distance": SettingSource.IDF,
        "number_of_x_pixels": SettingSource.IDF,
        "number_of_y_pixels": SettingSource.IDF,
        "pixel_width": SettingSource.IDF,
        "xi_reference": SettingSource.PARAMETERS,
        "s1_sample_distance": SettingSource.PARAMETERS,
        "wavelength_resolution_function": SettingSource.UNSET,
    }


def test_idf_is_chosen_by_date():
    settings = resolve_instrument_settings(BEFORE_08252024, InstrumentSettingsOverride())
    assert settings.sample_detector_distance == pytest.approx(1.83)
    # Positions win over the parameter file's source-det-distance of 15.75 m.
    assert settings.source_detector_distance == pytest.approx(13.685 + 1.83)


def test_idf_boundary_uses_time_of_day():
    before = resolve_instrument_settings(datetime(2024, 8, 25, 23, 0), InstrumentSettingsOverride())
    after = resolve_instrument_settings(datetime(2024, 8, 26, 1, 0), InstrumentSettingsOverride())
    assert before.sample_detector_distance == pytest.approx(1.83)
    assert after.sample_detector_distance == pytest.approx(1.362)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("source_detector_distance", 15.75),
        ("sample_detector_distance", 1.83),
        ("pixel_width", 1.4),
        ("xi_reference", 400.0),
        ("s1_sample_distance", 1.5),
        ("wavelength_resolution_function", FUNCTION),
    ],
)
def test_each_override_alone(field, value):
    defaults = resolve_instrument_settings(CURRENT, InstrumentSettingsOverride())
    settings = resolve_instrument_settings(CURRENT, InstrumentSettingsOverride(**{field: value}))

    assert getattr(settings, field) == value
    assert settings.sources[field] == SettingSource.CONFIGURATION
    others = set(InstrumentSettingsOverride.model_fields) - {field}
    for other in others:
        assert getattr(settings, other) == getattr(defaults, other)
        assert settings.sources[other] == defaults.sources[other]


def test_sample_distance_not_less_than_source_distance_is_rejected():
    with pytest.raises(LrValidationError, match="must be less than"):
        resolve_instrument_settings(CURRENT, InstrumentSettingsOverride(sample_detector_distance=16.0))


@pytest.mark.parametrize(
    "function",
    [
        "garbage",  # Mantid raises ValueError
        "name=NoSuchFunction",  # Mantid raises RuntimeError
    ],
)
def test_invalid_resolution_function_is_rejected(function):
    with pytest.raises(LrValidationError, match="from configuration is not a valid Mantid function"):
        resolve_instrument_settings(CURRENT, InstrumentSettingsOverride(wavelength_resolution_function=function))


def test_tube_detector_is_rejected():
    with pytest.raises(LrValidationError, match="before 2018-06-01"):
        resolve_instrument_settings(date(2016, 1, 1), InstrumentSettingsOverride())


@pytest.fixture
def idf_with_parameters(tmp_path, monkeypatch):
    """Make the resolver load today's IDF with a parameter file holding only the given parameters.

    Mantid takes the parameter file from the IDF's own directory first, so both go in `tmp_path`.
    Mantid also caches instruments by their IDF's content, parameters included, so the copy gets
    a unique comment: an unchanged copy would bring back the parameters of an earlier load.
    """

    def make(**parameters: str) -> None:
        current_idf = Path(ExperimentInfo.getInstrumentFilename("REF_L", "2025-01-01 00:00:00"))
        idf = tmp_path / current_idf.name
        idf.write_text(f"{current_idf.read_text()}<!-- {tmp_path} -->")

        entries = "".join(
            f'<parameter name="{name}" type="{"string" if name == "wavelength-resolution-function" else "number"}">'
            f'<value val="{value}"/></parameter>'
            for name, value in parameters.items()
        )
        (tmp_path / "REF_L_Parameters.xml").write_text(
            '<parameter-file instrument="REF_L" valid-from="2014-10-10 00:00:02" valid-to="2100-01-31 23:59:59">'
            f'<component-link name="REF_L">{entries}</component-link></parameter-file>'
        )
        monkeypatch.setattr(instrument_settings, "_idf_path", lambda _run_date: str(idf))

    return make


REQUIRED_PARAMETERS = {"xi-reference": "445", "s1-sample-distance": "1.485"}


def test_missing_parameter_is_rejected(idf_with_parameters):
    idf_with_parameters(**{"s1-sample-distance": "1.485"})
    with pytest.raises(LrValidationError, match="no xi-reference parameter; set xi_reference"):
        resolve_instrument_settings(CURRENT, InstrumentSettingsOverride())


def test_missing_parameter_can_be_overridden(idf_with_parameters):
    idf_with_parameters(**{"s1-sample-distance": "1.485"})
    settings = resolve_instrument_settings(CURRENT, InstrumentSettingsOverride(xi_reference=445))
    assert settings.xi_reference == 445
    assert settings.sources["xi_reference"] == SettingSource.CONFIGURATION


def test_resolution_function_from_parameter_file(idf_with_parameters):
    idf_with_parameters(**REQUIRED_PARAMETERS, **{"wavelength-resolution-function": FUNCTION})
    settings = resolve_instrument_settings(CURRENT, InstrumentSettingsOverride())
    assert settings.wavelength_resolution_function == FUNCTION
    assert settings.sources["wavelength_resolution_function"] == SettingSource.PARAMETERS


def test_invalid_resolution_function_from_parameter_file_is_rejected(idf_with_parameters):
    idf_with_parameters(**REQUIRED_PARAMETERS, **{"wavelength-resolution-function": "garbage"})
    with pytest.raises(LrValidationError, match="from parameters is not a valid Mantid function"):
        resolve_instrument_settings(CURRENT, InstrumentSettingsOverride())
