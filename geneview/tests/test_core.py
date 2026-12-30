"""Tests for the public base plotting engine package."""
from .. import core
from ..core.canvas import get_or_create_axes as canvas_get_or_create_axes
from ..core.colors import color_cycle as colors_color_cycle
from ..core.colors import resolve_colors as colors_resolve_colors
from ..core.decorators import styled_plot as decorators_styled_plot


def test_core_public_exports():
    assert core.__all__ == [
        "styled_plot",
        "get_or_create_axes",
        "color_cycle",
        "resolve_colors",
    ]
    assert core.styled_plot is decorators_styled_plot
    assert core.get_or_create_axes is canvas_get_or_create_axes
    assert core.color_cycle is colors_color_cycle
    assert core.resolve_colors is colors_resolve_colors


def test_core_implementation_modules_use_public_package_name():
    assert core.styled_plot.__module__ == "geneview.core.decorators"
    assert core.get_or_create_axes.__module__ == "geneview.core.canvas"
    assert core.color_cycle.__module__ == "geneview.core.colors"
    assert core.resolve_colors.__module__ == "geneview.core.colors"
