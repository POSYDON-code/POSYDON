"""Conversions of walltimes and memory sizes used by the scheduler backends."""

__authors__ = [
    "Seth Gossage <seth.gossage@northwestern.edu>",
]

import re


def walltime_to_seconds(walltime):
    """Convert a walltime to seconds.

    Accepted are the formats of SLURM's `--time` option: "MM", "MM:SS",
    "HH:MM:SS", "D-HH", "D-HH:MM" and "D-HH:MM:SS", where hours may exceed
    24 (PBS style "HH:MM:SS"). Surrounding quotes are ignored.

    Parameters
    ----------
    walltime : str or int
        The walltime. A number is interpreted as minutes (as in SLURM).

    Returns
    -------
    int
        The walltime in seconds.
    """
    if isinstance(walltime, (int, float)) and not isinstance(walltime, bool):
        return int(walltime * 60)
    if not isinstance(walltime, str):
        raise TypeError(f"walltime must be a string, got {type(walltime)}")
    text = walltime.strip().strip('"').strip("'")
    match = re.fullmatch(r'(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?', text)
    if match is None:
        raise ValueError(f"Cannot interpret walltime '{walltime}'")
    days, first, second, third = match.groups()
    first = int(first)
    if days is not None:
        # D-HH, D-HH:MM, D-HH:MM:SS
        return ((int(days) * 24 + first) * 60 + int(second or 0)) * 60 \
            + int(third or 0)
    if second is None:      # MM
        return first * 60
    if third is None:       # MM:SS
        return first * 60 + int(second)
    return (first * 60 + int(second)) * 60 + int(third)  # HH:MM:SS


def walltime_to_hms(walltime):
    """Convert a walltime to "HH:MM:SS" (hours may exceed 24)."""
    total = walltime_to_seconds(walltime)
    hours, rest = divmod(total, 3600)
    minutes, seconds = divmod(rest, 60)
    return f"{hours:02d}:{minutes:02d}:{seconds:02d}"


def memory_to_gb(memory):
    """Convert a memory specification like "4G", "4000M" or "1T" to GB.

    Numbers without unit are interpreted as MB (SLURM's default).
    """
    if isinstance(memory, (int, float)) and not isinstance(memory, bool):
        return float(memory) / 1024.0
    if not isinstance(memory, str):
        raise TypeError(f"memory must be a string, got {type(memory)}")
    match = re.fullmatch(r'\s*([0-9]*\.?[0-9]+)\s*([KMGT]?)B?\s*',
                         memory.strip('"').strip("'"), flags=re.IGNORECASE)
    if match is None:
        raise ValueError(f"Cannot interpret memory '{memory}'")
    value, unit = float(match.group(1)), match.group(2).upper()
    factor = {'K': 1.0 / 1024**2, '': 1.0 / 1024, 'M': 1.0 / 1024,
              'G': 1.0, 'T': 1024.0}[unit]
    return value * factor
