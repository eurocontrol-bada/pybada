"""Regression tests for step climb heading propagation in constantSpeedLevel."""

import pytest

from pyBADA import configuration, trajectorySegments
from pyBADA.badaAircraft import BadaAircraft


def _load_dummy_bada3_aircraft() -> BadaAircraft:
    version_path = configuration.getBadaVersionPath(
        badaFamily="BADA3", badaVersion="DUMMY"
    )
    ac_names = configuration.getAircraftList(
        badaFamily="BADA3", badaVersion="DUMMY"
    )
    return BadaAircraft(
        badaFamily="BADA3",
        badaVersion="DUMMY",
        acName=ac_names[0],
        filePath=version_path,
    )


@pytest.mark.parametrize(
    "initial_heading",
    [
        {"true": 90.0, "constantHeading": True},
        {"true": 90.0, "constantHeading": False},
        {"magnetic": 90.0, "constantHeading": True},
    ],
)
def test_constant_speed_level_step_climb_with_gps_heading(
    initial_heading: dict,
) -> None:
    """Step climb with GPS coordinates passes only the active heading type."""
    ac = _load_dummy_bada3_aircraft()
    seg = trajectorySegments.constantSpeedLevel(
        AC=ac,
        lengthType="DISTANCE",
        length=200.0,
        speedType="M",
        v=0.78,
        Hp_init=28000.0,
        m_init=ac.MREF,
        deltaTemp=0.0,
        maxRFL=36000.0,
        stepClimb=True,
        Lat=48.0,
        Lon=2.0,
        initialHeading=initial_heading,
        step_length=10.0,
        HpStep=2000.0,
    )
    assert len(seg) > 0
    assert any("_stepClimb" in str(c) for c in seg["comment"])
