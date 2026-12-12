"""The space a protein occupies (1PGA).

Compare the path of a ribbon with the solvent-excluded surface enclosing the same protein G
coordinates.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Outline(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#53d3bb")
        c = self.camera

        q = p.copy()
        p.cartoon(color="#64d4ce")
        q.surface(kind="ses", grid_spacing=0.51, color="#f4a45d")
        p.shift((-26, 0, 0))
        q.shift((26, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.68, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Backbone", 0.248, "#7be1dc"), ("Solvent surface", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
