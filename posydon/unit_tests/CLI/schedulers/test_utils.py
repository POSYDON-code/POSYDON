"""Unit tests of posydon/CLI/schedulers/utils.py"""

__authors__ = [
    "Seth Gossage <seth.gossage@northwestern.edu>",
]

import pytest

import posydon.CLI.schedulers.utils as totest


class TestPlaceholders:

    def test_replace_values_and_callables(self):
        text = "run {task_id} log_{task_id:04d}_{job_id}.out end={job_end}"
        assert totest.replace_placeholders(
            text, task_id=7, job_id="42", job_end="$END") == \
            "run 7 log_0007_42.out end=$END"
        assert totest.replace_placeholders(
            "{task_id:04d}", task_id=lambda spec: f"<{spec}>") == "<:04d>"

    def test_other_braces_untouched(self):
        text = "chgrp ${FILE} {other} {task_id}"
        assert totest.replace_placeholders(text, job_id=1) == text
        assert totest.replace_placeholders(text, task_id=3) == \
            "chgrp ${FILE} {other} 3"


@pytest.mark.parametrize("value, expected", [
    ("True", True), ("yes", True), ("1", True), ("false", False),
    ("no", False), (True, True), (0, False)])
def test_to_bool(value, expected):
    assert totest.to_bool(value) is expected
