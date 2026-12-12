"""A family resemblance (1UBQ · PF00240).

Color the ubiquitin backbone using the Pfam seed alignment. Carry those conservation values onto
the molecular surface.
"""

from pathlib import Path

from proteinmotion import (
    ColorByProperty,
    ColorLegend,
    Protein,
    ProteinScene,
    Representation,
    ResidueValues,
    StudioLook,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Family(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ubq.cif").center().cartoon(color="#bdcddc")
        c = self.camera
        c.theta, c.phi = -0.5, 0.44
        c.frame(p, margin=0.96, screen_position=(0.58, 0.5))
        self.add(p)

        score = ResidueValues.conservation(p, DATA / "pf00240-seed.sto")
        self.add(ColorLegend(score, position=(0.05, 0.8)))
        self.play(ColorByProperty(p, score, stagger=0.7), c.animate.orbit(0.68), run_time=3)
        self.play(Representation(p, "surface", kind="ses", grid_spacing=0.52), run_time=2)
        self.play(c.animate.orbit(1.42, -0.36), run_time=3)
