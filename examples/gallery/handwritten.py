"""The fold in letters (1PGA).

Write a title beside protein G. A second line identifies the helix, then unravels as the model
turns.
"""

from pathlib import Path

from proteinmotion import Colorize, Protein, ProteinScene, StudioLook, Text, Unwrite, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Handwritten(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#53d3bb")
        c = self.camera
        c.theta, c.phi = 0.55, 0.31
        c.frame(p, margin=1.1, screen_position=(0.68, 0.5))
        self.add(p)

        a = Text("Protein G", position=(0.07, 0.35), font_size=100, font="semibold")
        b = Text("Helix   /   23–36", position=(0.073, 0.5), font_size=53, color="#ffc585")
        self.play(Write(a), c.animate.orbit(0.3), run_time=2)
        self.play(Write(b), Colorize(p.select(residues=(23, 36)), "#ffc585"), run_time=1.5)
        self.play(c.animate.orbit(0.94), run_time=2.5)
        self.play(Unwrite(a), Unwrite(b), c.animate.orbit(0.45), run_time=1.5)
