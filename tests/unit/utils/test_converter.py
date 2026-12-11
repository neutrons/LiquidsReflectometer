from pathlib import Path

import pytest

from lr_reduction.models.config import InstrumentSettingsOverride
from lr_reduction.utils.converter import get_legacy_instrument_settings


@pytest.mark.skip(reason="Function not implemented yet")
def test_xml_to_yaml():
    pass


def _write_template(tmp_path: Path, settings: str) -> str:
    """Write a one-run legacy template whose <RefLData> holds `settings`."""
    path = tmp_path / "template.xml"
    path.write_text(f"<Reduction><DataSeries><RefLData>{settings}</RefLData></DataSeries></Reduction>")
    return str(path)


def test_legacy_instrument_settings_from_template(template_dir):
    settings = get_legacy_instrument_settings(f"{template_dir}/template_with_instrument_settings.xml")

    assert settings == InstrumentSettingsOverride(
        source_detector_distance=2.0,
        sample_detector_distance=3.0,
        pixel_width=6.0,
        xi_reference=7.0,
        s1_sample_distance=8.0,
        wavelength_resolution_function="name=UserFunction, Formula=A*x, A=1",
    )


@pytest.mark.parametrize(
    "apply_tag",
    [
        "<apply_instrument_settings>False</apply_instrument_settings>",
        "<apply_instrument_settings/>",
        "",  # missing
    ],
    ids=["false", "empty", "missing"],
)
def test_legacy_instrument_settings_not_applied(tmp_path, apply_tag):
    template = _write_template(tmp_path, f"{apply_tag}<xi_reference>400</xi_reference>")
    assert get_legacy_instrument_settings(template) == InstrumentSettingsOverride()


def test_legacy_instrument_settings_missing_or_empty_field_is_not_overridden(tmp_path):
    template = _write_template(
        tmp_path,
        "<apply_instrument_settings>True</apply_instrument_settings>"
        "<xi_reference>400</xi_reference>"
        "<pixel_width></pixel_width>",
    )
    assert get_legacy_instrument_settings(template) == InstrumentSettingsOverride(xi_reference=400.0)
