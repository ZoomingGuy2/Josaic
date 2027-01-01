"""The colours of the pictures: cardinal and gold as in the banner, on white and on its dark background."""

import pathlib
from typing import NamedTuple

import matplotlib.pyplot as plt


class Colors(NamedTuple):
    suffix: str  # of the file names
    surface: str
    ink: str
    muted: str
    grid: str
    edge: str
    band: str  # an area behind curves
    first: str  # cardinal
    second: str  # gold; on white a darker one, which has enough contrast
    third: str
    pale: str  # a weaker cardinal
    shades: tuple[str, str, str, str]  # of cardinal, for steps of one thing


LIGHT = Colors("", surface="#ffffff", ink="#1a1012", muted="#6b5a5d", grid="#e9e2e2", edge="#c4b6b7", band="#f3ecec",
               first="#990000", second="#cc8f00", third="#1a1012", pale="#d08a8a", shades=("#e0a0a0", "#cc5c5c", "#990000", "#520008"))
DARK = Colors("-dark", surface="#140a0b", ink="#fff8f0", muted="#bcaaa8", grid="#352527", edge="#6b5558", band="#2a1a1c",
              first="#e8344c", second="#ffcc00", third="#fff8f0", pale="#8c2a39", shades=("#a82a42", "#d8304a", "#f58591", "#ffd9da"))


def use(colors: Colors) -> None:
    """Make these colours the ones of the next figures. The font is the same on every computer."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.5, "svg.hashsalt": "josaic", "lines.markeredgecolor": colors.surface,
        "figure.facecolor": colors.surface, "savefig.facecolor": colors.surface, "axes.facecolor": colors.surface,
        "text.color": colors.ink, "axes.titlecolor": colors.ink, "axes.labelcolor": colors.muted, "axes.edgecolor": colors.edge,
        "xtick.color": colors.muted, "ytick.color": colors.muted})


def path(picture: pathlib.Path, colors: Colors) -> pathlib.Path:
    """noise.png is the picture for light pages, noise-dark.png the one for dark pages."""
    return picture.with_stem(picture.stem + colors.suffix)
