"""Instrument settings: the geometry values a reduction uses for one run.

The defaults come from the REF_L instrument definition (IDF) and parameter file that Mantid holds
for the run's date. The reduction configuration's `instrument_settings` block overrides any of
them, one field at a time.

Where the IDF describes a value twice, the component positions win over the parameter file,
because they are what Mantid's own flight-path arithmetic uses:

- the two distances come from the `moderator`, `sample-position` and `detector1` positions;
- the pixel counts and pitch come from the `detector1` rectangular panel;
- `xi-reference`, `s1-sample-distance` and `wavelength-resolution-function`, which have no
  counterpart in the component tree, come from the parameter file.
"""

from datetime import date
from enum import StrEnum
from functools import cache
from pathlib import Path

from mantid.api import ExperimentInfo, FunctionFactory
from mantid.geometry import RectangularDetector
from mantid.simpleapi import LoadEmptyInstrument
from pydantic import BaseModel, ConfigDict

from lr_reduction.exceptions import LrValidationError
from lr_reduction.models.config import InstrumentSettingsOverride

#######################################################################################
### Constants

INSTRUMENT = "REF_L"
DETECTOR = "detector1"

# Settings read from the parameter file, by field name.
_NUMBER_PARAMETERS = {"xi_reference": "xi-reference", "s1_sample_distance": "s1-sample-distance"}
_FUNCTION_PARAMETER = "wavelength-resolution-function"


class SettingSource(StrEnum):
    """Where a resolved instrument setting came from."""

    IDF = "idf"  # component positions and the detector panel
    PARAMETERS = "parameters"  # the IDF's parameter file
    CONFIGURATION = "configuration"
    UNSET = "unset"  # neither the parameter file nor the configuration gives a value


class InstrumentSettings(BaseModel):
    """The eight resolved values, plus where each one came from."""

    model_config = ConfigDict(frozen=True)
    source_detector_distance: float  # m
    sample_detector_distance: float  # m
    number_of_x_pixels: int
    number_of_y_pixels: int
    pixel_width: float  # mm
    xi_reference: float  # mm
    s1_sample_distance: float  # m
    wavelength_resolution_function: str | None  # Mantid function string
    sources: dict[str, SettingSource]  # per field


#######################################################################################
### Private helpers


def _idf_path(run_date: date) -> str:
    """Return the path of the REF_L IDF that Mantid holds for `run_date`.

    Mantid never returns an empty path: a date before the earliest IDF gets the current one.
    """
    return ExperimentInfo.getInstrumentFilename(INSTRUMENT, run_date.strftime("%Y-%m-%d %H:%M:%S"))


@cache
def _load_idf_defaults(idf_path: str) -> tuple[dict, dict[str, SettingSource]]:
    """Read the default settings from one IDF and its parameter file.

    Returns the values and their sources by field. A parameter the file lacks is `None` and
    `unset`; `resolve_instrument_settings` decides whether that is an error, after the overrides.

    Cached by file, since loading an instrument takes about a second and every run of a sequence
    usually shares one IDF. A failed load raises and is not cached. Callers must not mutate the
    returned dicts.
    """
    instrument = LoadEmptyInstrument(Filename=idf_path, StoreInADS=False).getInstrument()
    idf_name = Path(idf_path).name

    panel = instrument.getComponentByName(DETECTOR)
    if not isinstance(panel, RectangularDetector):
        raise LrValidationError(
            f"{idf_name} has no rectangular '{DETECTOR}' panel; runs before 2018-06-01 are not supported"
        )
    panel_position = panel.getPos()

    values = {
        "source_detector_distance": instrument.getSource().getPos().distance(panel_position),
        "sample_detector_distance": instrument.getSample().getPos().distance(panel_position),
        "number_of_x_pixels": panel.xpixels(),
        "number_of_y_pixels": panel.ypixels(),
        "pixel_width": abs(panel.xstep()) * 1e3,  # m -> mm
    }
    sources = dict.fromkeys(values, SettingSource.IDF)

    for field, name in _NUMBER_PARAMETERS.items():
        parameter = instrument.getNumberParameter(name)
        values[field] = parameter[0] if parameter else None
    function = instrument.getStringParameter(_FUNCTION_PARAMETER)
    values["wavelength_resolution_function"] = function[0] if function else None

    for field in [*_NUMBER_PARAMETERS, "wavelength_resolution_function"]:
        sources[field] = SettingSource.UNSET if values[field] is None else SettingSource.PARAMETERS
    return values, sources


#######################################################################################
### Public API


def resolve_instrument_settings(run_date: date, overrides: InstrumentSettingsOverride) -> InstrumentSettings:
    """Resolve the eight instrument settings for a run.

    Loads the IDF Mantid holds for the run's date, then replaces every value the reduction
    configuration sets.

    Parameters
    ----------
    run_date
        When the run started. A `datetime` picks the IDF to the second; a `date` means midnight.
    overrides
        The reduction configuration's `instrument_settings` block

    Returns
    -------
    InstrumentSettings
        Resolved values and where each one came from (IDF, parameter file, configuration, or unset).
    """
    idf_path = _idf_path(run_date)
    default_values, default_sources = _load_idf_defaults(idf_path)
    overridden = overrides.model_dump(exclude_none=True)

    values = default_values | overridden
    sources = default_sources | dict.fromkeys(overridden, SettingSource.CONFIGURATION)

    missing = [field for field in _NUMBER_PARAMETERS if values[field] is None]
    if missing:
        raise LrValidationError(
            f"{Path(idf_path).name} has no {', '.join(_NUMBER_PARAMETERS[f] for f in missing)} parameter; "
            f"set {', '.join(missing)} in instrument_settings"
        )
    settings = InstrumentSettings(**values, sources=sources)

    if settings.sample_detector_distance >= settings.source_detector_distance:
        raise LrValidationError(
            f"sample_detector_distance ({settings.sample_detector_distance} m) must be less than "
            f"source_detector_distance ({settings.source_detector_distance} m)"
        )

    function = settings.wavelength_resolution_function
    if function is not None:
        try:
            FunctionFactory.createInitialized(function)
        except (ValueError, RuntimeError) as e:
            raise LrValidationError(
                f"wavelength_resolution_function from {settings.sources['wavelength_resolution_function']} "
                f"is not a valid Mantid function: {function!r}"
            ) from e

    return settings
