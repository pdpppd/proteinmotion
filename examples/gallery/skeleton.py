"""Under the bases (1EHZ).

RNA rods expose the relative directions of the bases. The neighboring model has just the traced
backbone, making the elbow easy to follow.
"""

from pathlib import Path

from proteinmotion import NucleicAcid, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Skeleton(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1ehz.cif").cartoon(bases="slabs").center()
        c = self.camera
        p.select(ions=True).hide_atoms()

        q = p.copy()
        p.cartoon(bases="ladder", color="#41c8b8")
        q.cartoon(bases="none", color="#ff996e", backbone_radius=0.83)
        p.shift((-48, 0, 0))
        q.shift((48, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.66, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Base rods", 0.248, "#7be1dc"), ("Backbone", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
