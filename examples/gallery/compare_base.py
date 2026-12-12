"""Rods beside rings (1BNA).

Turn two synchronized copies of the same DNA duplex. The ladder emphasizes strand pairing while
filled rings preserve the base planes.
"""

from pathlib import Path

from proteinmotion import NucleicAcid, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class CompareBase(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1bna.cif").cartoon(bases="slabs").center()
        c = self.camera
        p.rotate(1.5, axis=(1, 0, 0))

        q = p.copy()
        p.cartoon(bases="ladder", color="#4dd0cf")
        q.cartoon(bases="rings", color="#faab6f")
        p.shift((-27, 0, 0))
        q.shift((27, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.68, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Ladder", 0.248, "#7be1dc"), ("Rings", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
