"""Patterns: where a uniform state of a reaction-diffusion system gives way, and to what.

Module 1, onset: from the equations, the control value and the wavelength at which the uniform state first becomes
unstable, whether the pattern grows smoothly or by a jump, and whether stripes or hexagons are stable beside the onset.
"""
from .spec import SCHEMA, SpecError, load

__all__ = ["SCHEMA", "SpecError", "load"]
