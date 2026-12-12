"""One helix in two languages (1UBQ).

Strip away the surrounding fold. Compare the helix in a ribbon drawing with the same residues
drawn atom by atom.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class FinePrint(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ubq.cif").center().cartoon(color="#ff9d76")
        c = self.camera

        q = p.copy()
        p.select(residues=(23, 34)).set_color("#52cbd3")
        (~p.select(residues=(23, 34))).set_opacity(0.045)
        q.ball_and_stick(atom_scale=0.27, bond_radius=0.102)
        (~q.select(residues=(23, 34))).set_opacity(0.045)
        p.shift((-23, 0, 0))
        q.shift((23, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.61, screen_position=(0.5, 0.46))
        self.add(p, q)
        for word, x, shade in (("Helix 23–34", 0.248, "#7be1dc"), ("Atomic model", 0.752, "#ffba74")):
            self.add(
                Text(word, position=(x, 0.84), font_size=49, align="center", font="semibold", color=shade)
            )
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
        self.play(Rotate(p, 3.14), Rotate(q, 3.14), run_time=6)
