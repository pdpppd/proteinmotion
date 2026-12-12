"""Four suspended hemes (4HHB).

The globin ribbons fade in pairs. Four iron-bearing heme groups remain in their original
positions before the protein returns.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, SetOpacity, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class NegativeSpace(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4hhb.cif").center().cartoon(color="#59b7c8")
        c = self.camera

        alpha = p.select(chain=["A", "C"], polymer=True)
        beta = p.select(chain=["B", "D"], polymer=True)
        beta.set_color("#a796db")
        p.select(resname="HEM", element="C").set_color("#ff8543")
        c.theta, c.phi = 0.6, 0.5
        c.frame(p, margin=0.92, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(SetOpacity(alpha, 0.075), c.animate.orbit(0.44), run_time=1.6)
        self.play(SetOpacity(beta, 0.075), c.animate.orbit(0.5), run_time=1.6)
        self.play(c.animate.orbit(1.2).zoom(1.45), run_time=3)
        self.play(SetOpacity(p, 1, scope="residues"), c.animate.zoom(0.7), run_time=1.6)
