import logging
import xml.etree.ElementTree as ET

from lr_reduction.models.config import InstrumentSettingsOverride

logger = logging.getLogger(__name__)


# TODO: Reference - https://github.com/neutrons/LiquidsReflectometer/blob/new_workflow/src/lr_reduction/new_reduction_from_template.py#L147
def xml_to_yaml() -> str:
    """Convert an XML file to a YAML string."""
    ...


def get_legacy_instrument_settings(filename: str) -> InstrumentSettingsOverride:
    """Extract InstrumentSettingsOverride from a legacy XML template file.

    Arguments
    ---------
    filename : str
        Path to the XML template file.

    Returns
    -------
    InstrumentSettingsOverride
        The extracted instrument settings override.
    """
    root = ET.parse(filename).getroot()
    apply_instrument_settings = root.findtext(".//apply_instrument_settings", default="")
    overrides = {}
    if apply_instrument_settings.lower() != "true":
        logger.info(f"Instrument settings not applied in {filename}.")
    else:
        for field in [
            "source_detector_distance",
            "sample_detector_distance",
            "pixel_width",
            "xi_reference",
            "s1_sample_distance",
            "wavelength_resolution_function",
        ]:
            if text := root.findtext(f".//{field}"):
                overrides[field] = text
    return InstrumentSettingsOverride(**overrides)
