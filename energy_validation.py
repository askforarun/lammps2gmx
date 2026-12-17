"""Compare single-point energy components from two MD engines.

The module deliberately accepts normalized component dictionaries instead of
parsing engine-specific command output.  Callers can parse LAMMPS/GROMACS
reports with their existing workflow, then use this API for one consistent
comparison and machine-readable report.
"""

from dataclasses import dataclass
import json
import math
from typing import Dict, Iterable, Mapping, Optional, Tuple


@dataclass(frozen=True)
class EnergyComponentResult:
    """Comparison result for one named energy component."""

    name: str
    reference: Optional[float]
    converted: Optional[float]
    difference: Optional[float]
    relative_difference: Optional[float]
    passed: bool

    def as_dict(self) -> dict:
        """Return a JSON-serializable representation."""
        return {
            "name": self.name,
            "reference": self.reference,
            "converted": self.converted,
            "difference": self.difference,
            "relative_difference": self.relative_difference,
            "passed": self.passed,
        }


@dataclass(frozen=True)
class EnergyValidationReport:
    """Complete comparison report for normalized energy components."""

    components: Tuple[EnergyComponentResult, ...]
    absolute_tolerance: float
    relative_tolerance: float

    @property
    def passed(self) -> bool:
        """Whether every requested component satisfies the tolerances."""
        return all(component.passed for component in self.components)

    def as_dict(self) -> dict:
        """Return a JSON-serializable report."""
        return {
            "passed": self.passed,
            "absolute_tolerance": self.absolute_tolerance,
            "relative_tolerance": self.relative_tolerance,
            "components": [component.as_dict() for component in self.components],
        }

    def to_json(self, path: Optional[str] = None) -> str:
        """Serialize the report and optionally write it to *path*."""
        payload = json.dumps(self.as_dict(), indent=2, sort_keys=True) + "\n"
        if path is not None:
            with open(path, "w") as stream:
                stream.write(payload)
        return payload


def _normalize_values(values: Mapping[str, float], label: str) -> Dict[str, float]:
    normalized = {}
    for name, value in values.items():
        if not isinstance(name, str) or not name:
            raise ValueError("Energy component names must be non-empty strings")
        numeric_value = float(value)
        if not math.isfinite(numeric_value):
            raise ValueError("{} energy '{}' must be finite".format(label, name))
        normalized[name] = numeric_value
    return normalized


def compare_energy_components(
    reference: Mapping[str, float],
    converted: Mapping[str, float],
    *,
    absolute_tolerance: float = 1.0e-3,
    relative_tolerance: float = 1.0e-3,
    required_components: Optional[Iterable[str]] = None,
) -> EnergyValidationReport:
    """Compare normalized energy components.

    ``reference`` is normally the LAMMPS result and ``converted`` the GROMACS
    result, both expressed in the same units.  ``relative_tolerance`` is a
    fraction, so ``0.01`` means 1 percent.  A component passes when either its
    absolute or relative difference is within tolerance.  Missing required
    components always fail.
    """
    absolute_tolerance = float(absolute_tolerance)
    relative_tolerance = float(relative_tolerance)
    if absolute_tolerance < 0 or relative_tolerance < 0:
        raise ValueError("Energy tolerances must be non-negative")

    reference_values = _normalize_values(reference, "Reference")
    converted_values = _normalize_values(converted, "Converted")
    names = set(required_components) if required_components is not None else (
        set(reference_values) | set(converted_values)
    )
    if not all(isinstance(name, str) and name for name in names):
        raise ValueError("Required energy component names must be non-empty strings")

    results = []
    for name in sorted(names):
        reference_value = reference_values.get(name)
        converted_value = converted_values.get(name)
        if reference_value is None or converted_value is None:
            results.append(
                EnergyComponentResult(
                    name,
                    reference_value,
                    converted_value,
                    None,
                    None,
                    False,
                )
            )
            continue

        difference = converted_value - reference_value
        scale = max(abs(reference_value), 1.0e-12)
        relative_difference = difference / scale
        passed = (
            abs(difference) <= absolute_tolerance
            or abs(relative_difference) <= relative_tolerance
        )
        results.append(
            EnergyComponentResult(
                name,
                reference_value,
                converted_value,
                difference,
                relative_difference,
                passed,
            )
        )

    return EnergyValidationReport(
        tuple(results), absolute_tolerance, relative_tolerance
    )
