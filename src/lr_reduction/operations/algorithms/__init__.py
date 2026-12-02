"""Mantid algorithms of the reduction, each registered by `lr_reduction.utils.registration.register` on import.

Importing this package registers all of them, so they can be called through `mantid.simpleapi`.
"""

from lr_reduction.operations.algorithms import (
    apply_dead_time_correction,
    calculate_dead_time_correction,
    cd_attenuation_correction,
    convert_tof_to_wavelength,
    incident_angle,
    merge_direct_beam_segments,
    roi_extraction,
    slit_scan_correction,
    trim_direct_beam_tof,
)

__all__ = [
    "apply_dead_time_correction",
    "calculate_dead_time_correction",
    "cd_attenuation_correction",
    "convert_tof_to_wavelength",
    "incident_angle",
    "merge_direct_beam_segments",
    "roi_extraction",
    "slit_scan_correction",
    "trim_direct_beam_tof",
]
