"""Sequence versus structure (1AKE).

Two copies of the closed kinase rotate together. One follows sequence order while the other uses
helix, strand and loop colors.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Maps(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ake.cif", chains="A").center().cartoon(color="rainbow")
        c = self.camera

        q = p.copy()
        p.cartoon(color="rainbow")
        q.cartoon(color="secondary")
        p.shift((-39, 0, 0))
        q.shift((39, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.7, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Sequence", 0.248, "#7be1dc"), ("Secondary structure", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
