"""A fold and its shadow (1PGA).

A second copy slides away from the first. Counter-rotation lets you compare the helical face
with the sheet on the back.
"""

from pathlib import Path

from proteinmotion import FadeIn, FadeOut, Protein, ProteinScene, Rotate, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Twins(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#17132b")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#53d3bb")
        c = self.camera

        q = p.copy().cartoon(color="#ff9863")
        c.frame(p, margin=1.16)
        self.add(p)
        self.play(FadeIn(q), p.animate.shift((-18, 0, 0)), q.animate.shift((18, 0, 0)), run_time=2)
        self.play(Rotate(q, 3.14), Rotate(p, -1.57), run_time=4)
        self.play(FadeOut(q), p.animate.shift((18, 0, 0)), run_time=2)
