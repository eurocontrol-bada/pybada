# -*- coding: utf-8 -*-
"""
pyBADA
Family-agnostic verification test for PTD and PTF table generation (BADA3, BADA4, BADAH)
"""

from pathlib import Path

import pytest

from pyBADA import configuration
from pyBADA.badaAircraft import BadaAircraft

FAMILIES = ("BADA3", "BADA4", "BADAH")
BADA_VERSION = "DUMMY"
DELTA_TEMP = 0.0


def _generate_tables(
    bada_family: str,
    bada_version: str = BADA_VERSION,
    delta_temp: float = DELTA_TEMP,
    base_output_dir: Path | None = None,
) -> list[Path]:
    """Generate PTD and PTF files in per-aircraft subfolders for a BADA family."""
    version_path = configuration.getBadaVersionPath(
        badaFamily=bada_family, badaVersion=bada_version
    )
    ac_names = configuration.getAircraftList(
        badaFamily=bada_family, badaVersion=bada_version
    )
    assert ac_names, f"No aircraft found for {bada_family}/{bada_version}"

    root = base_output_dir or Path(__file__).resolve().parent
    generated_files: list[Path] = []

    for ac_name in ac_names:
        aircraft = BadaAircraft(
            badaFamily=bada_family,
            badaVersion=bada_version,
            acName=ac_name,
            filePath=version_path,
        )

        # BADA3 pads short aircraft codes with '_' to 6 characters in output filenames
        file_stem = (
            aircraft.acName.ljust(6, "_")
            if bada_family == "BADA3"
            else aircraft.acName
        )

        ptd_dir = root / f"PTD_{bada_family}" / ac_name
        aircraft.PTD.create(saveToPath=str(ptd_dir), deltaTemp=delta_temp)
        ptd_file = ptd_dir / f"{file_stem}_ISA.PTD"
        assert ptd_file.is_file() and ptd_file.stat().st_size > 0
        generated_files.append(ptd_file)

        ptf_dir = root / f"PTF_{bada_family}" / ac_name
        aircraft.PTF.create(saveToPath=str(ptf_dir), deltaTemp=delta_temp)
        ptf_file = ptf_dir / f"{file_stem}_ISA.PTF"
        assert ptf_file.is_file() and ptf_file.stat().st_size > 0
        generated_files.append(ptf_file)

    return generated_files


@pytest.mark.parametrize("bada_family", FAMILIES)
def test_ptd_ptf_generation(bada_family: str, tmp_path: Path) -> None:
    """Verify PTD and PTF creation across BADA3, BADA4, and BADAH."""
    _generate_tables(bada_family=bada_family, base_output_dir=tmp_path)


if __name__ == "__main__":
    TARGET_FAMILIES = ("BADA4", "BADAH", "BADA3")

    for family in TARGET_FAMILIES:
        print(f"=== Generating PTD & PTF for {family} ({BADA_VERSION}) ===")
        files = _generate_tables(bada_family=family)
        for f in files:
            print(f"  Created: {f}")
