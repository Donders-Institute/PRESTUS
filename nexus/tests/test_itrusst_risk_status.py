"""itrusst_report.risk_status mirrors risk_color.m: absolute temperatures (maxT_*) fill and colour
from the 37 °C baseline, so 37 °C against the 39 °C limit is 'within', not 'near'."""

import pytest

from prestus_nexus import itrusst_report as ir


@pytest.mark.parametrize("key", list(ir.LIMITS_LAYERED) + list(ir.LIMITS_WATER))
def test_floor_is_baseline_only_for_absolute_temperatures(key):
    assert ir.risk_floor(key) == (37.0 if key.startswith("maxT") else 0.0)


def test_absolute_temperature_from_baseline():
    assert ir.risk_status(37.0, 39.0, 37.0) == "within"
    assert ir.risk_status(37.9, 39.0, 37.0) == "within"
    assert ir.risk_status(38.0, 39.0, 37.0) == "near"
    assert ir.risk_status(39.5, 39.0, 37.0) == "above"


def test_floor_zero_keeps_old_rule():
    # negative control: without a floor, 50 % of the limit is 'near' as before
    assert ir.risk_status(37.0, 39.0) == "near"
    assert ir.risk_status(0.9, 2.0) == "within"
    assert ir.risk_status(1.0, 2.0) == "near"
    assert ir.risk_status(None, 2.0) == ""
