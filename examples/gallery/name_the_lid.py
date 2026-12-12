"""A lid over Ap5A (1AKE).

An anchored callout tracks the warm-colored lid of adenylate kinase. The second line points to
the ligand inside.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, SetOpacity, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class NameTheLid(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ake.cif", chains="A").center().cartoon(color="#678fae")
        c = self.camera

        lid = p.select(residues=(122, 159))
        lid.set_color("#ffc062")
        ap = p.select(resname="AP5")
        ap.filter(element="C").set_color("#57dfcb")
        c.theta, c.phi = -0.5, 0.12
        c.frame(p, margin=0.99, screen_position=(0.61, 0.5))
        self.add(p)

        a = lid.callout(
            "Lid",
            subtitle="Residues 122–159",
            font_size=60,
            position=(0.07, 0.23),
            tip="arrow",
            color="#ffc062",
        )
        b = ap.callout("Ap5A", position=(0.1, 0.71), font_size=55, color="#57dfcb")
        self.play(Write(a), run_time=1)
        self.play(c.animate.orbit(0.7), run_time=2.5)
        self.play(SetOpacity(lid, 0.28), Write(b), run_time=1.4)
        self.play(c.animate.orbit(0.7, -0.3), run_time=3)
