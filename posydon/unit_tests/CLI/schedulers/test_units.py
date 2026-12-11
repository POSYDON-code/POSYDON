"""Unit tests of posydon/CLI/schedulers/units.py"""

__authors__ = [
    "Seth Gossage <seth.gossage@northwestern.edu>",
]

import pytest

import posydon.CLI.schedulers.units as totest


class TestWalltime:

    @pytest.mark.parametrize("walltime, seconds", [
        ("30", 1800), ("30:15", 1815), ("23:00:00", 82800),
        ("2-00:00:00", 172800), ("1-12", 129600), ("1-01:30", 91800),
        ("'2-00:00:00'", 172800), ('"48:00:00"', 172800), (90, 5400)])
    def test_walltime_to_seconds(self, walltime, seconds):
        assert totest.walltime_to_seconds(walltime) == seconds

    def test_walltime_errors(self):
        with pytest.raises(ValueError, match="Cannot interpret walltime"):
            totest.walltime_to_seconds("one day")
        with pytest.raises(TypeError, match="walltime must be a string"):
            totest.walltime_to_seconds(None)
        with pytest.raises(TypeError, match="walltime must be a string"):
            totest.walltime_to_seconds(True)

    @pytest.mark.parametrize("walltime, expected", [
        ("2-00:00:00", "48:00:00"), ("23:00:00", "23:00:00"),
        ("14", "00:14:00"), ("0-00:00:05", "00:00:05")])
    def test_walltime_to_hms(self, walltime, expected):
        assert totest.walltime_to_hms(walltime) == expected


class TestMemory:

    @pytest.mark.parametrize("memory, gb", [
        ("4G", 4.0), ("9g", 9.0), ("4GB", 4.0), ("2048M", 2.0),
        ("1T", 1024.0), ("1048576K", 1.0), ("1024", 1.0), (2048, 2.0),
        ("'4G'", 4.0)])
    def test_memory_to_gb(self, memory, gb):
        assert totest.memory_to_gb(memory) == pytest.approx(gb)

    def test_memory_errors(self):
        with pytest.raises(ValueError, match="Cannot interpret memory"):
            totest.memory_to_gb("lots")
        with pytest.raises(TypeError, match="memory must be a string"):
            totest.memory_to_gb(None)
