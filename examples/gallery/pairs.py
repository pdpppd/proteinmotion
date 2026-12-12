"""Two subunits in isolation (4HHB).

Compare the alpha and beta chains of a single hemoglobin dimer in their deposited orientations.
The unselected partner remains faintly visible.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Pairs(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4hhb.cif", chains=["A", "B"]).center().cartoon(color="#5bc5cd")
        c = self.camera

        q = p.copy()
        p.select(chain="B").set_opacity(0.09)
        q.select(chain="A").set_opacity(0.09)
        q.select(chain="B", polymer=True).set_color("#ff925b")
        p.shift((-36, 0, 0))
        q.shift((36, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.68, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Alpha   /   A", 0.248, "#7be1dc"), ("Beta   /   B", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
