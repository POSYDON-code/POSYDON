"""Helpers shared by the job scheduler backends."""

__authors__ = [
    "Seth Gossage <seth.gossage@northwestern.edu>",
]

import re

# Placeholders that tools may use in commands and log file names. Each
# scheduler backend replaces them with its own mechanism, e.g. SLURM uses
# $SLURM_ARRAY_TASK_ID in commands and %a in log file names.
PLACEHOLDER_NAMES = ('task_id', 'job_id', 'job_end')
PLACEHOLDER_RE = re.compile(r'\{(' + '|'.join(PLACEHOLDER_NAMES)
                            + r')(:[^{}]*)?\}')


def replace_placeholders(text, **replacements):
    """Replace "{task_id}", "{job_id}" and "{job_end}" placeholders.

    Only the given placeholders are replaced; everything else, including
    shell constructs like "${VAR}", is left untouched.

    Parameters
    ----------
    text : str
        The text containing placeholders, e.g. "log_{task_id:04d}.out".
    **replacements
        For each placeholder name either a value, which is formatted with the
        placeholder's format spec (e.g. "{task_id:04d}" -> "0007"), or a
        callable taking the format spec (e.g. ":04d" or "") and returning
        the replacement string.

    Returns
    -------
    str
        The text with the placeholders replaced.
    """
    def substitute(match):
        name, spec = match.group(1), match.group(2) or ''
        if name not in replacements:
            return match.group(0)
        value = replacements[name]
        if callable(value):
            return value(spec)
        return format(value, spec[1:])
    return PLACEHOLDER_RE.sub(substitute, text)


def to_bool(value):
    """Interpret a configuration value as boolean."""
    if isinstance(value, str):
        return value.strip().lower() in ('1', 'true', 'yes', 'y', 'on')
    return bool(value)
