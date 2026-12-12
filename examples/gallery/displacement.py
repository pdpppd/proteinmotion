"""A ribbon of B factors (1PGA).

Color and thicken the backbone of protein G by its deposited Cα B factors. Warmer, wider
sections carry larger values.
"""

from pathlib import Path

from proteinmotion import (
    ColorByProperty,
    ColorLegend,
    ColorScale,
    Protein,
    ProteinScene,
    ResidueValues,
    StudioLook,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Displacement(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#c7d7e4")
        c = self.camera
        c.theta, c.phi = -0.42, 0.21
        c.frame(p, margin=0.89, screen_position=(0.61, 0.5))
        self.add(p)

        values = ResidueValues.b_factors(p)
        scale = ColorScale(6, 32)
        self.add(ColorLegend(scale, title="B factor", unit="Å²", position=(0.045, 0.80)))
        self.play(
            ColorByProperty(p, values, scale=scale, thickness=(0.6, 2.1), stagger=0.65),
            c.animate.orbit(0.63),
            run_time=3.6,
        )
        self.play(c.animate.orbit(1.21, -0.28), run_time=3.5)
