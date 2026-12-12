"""Magnesium beside ADP (1AON).

Move from a GroEL subunit to the deposited magnesium site. The nucleotide remains in view as the
camera changes angle.
"""

from pathlib import Path

from proteinmotion import (
    FadeOut,
    Focus,
    Protein,
    ProteinScene,
    SetOpacity,
    ShowSideChains,
    StudioLook,
    Text,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Magnesium(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1aon.cif", chains="B").center().cartoon(color="#53799b")
        c = self.camera

        a = p.select(resname="MG")
        a.set_color("#88f3a2")
        p.select(resname="ADP", element="C").set_color("#ffb454")
        shell = p.select(within=4.5, of=a, polymer=True)
        context = shell | a | p.select(resname="ADP")
        c.theta, c.phi = c.clearest_view(a)
        c.frame(p, margin=1.13, screen_position=(0.68, 0.5))
        self.add(p)

        title = Text("Magnesium", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("GroEL    /    1AON", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.play(
            Focus(c, a, margin=4.7, screen_position=(0.59, 0.5)), SetOpacity(~context, 0.12), run_time=2.8
        )

        note = a.callout("Magnesium", font_size=50, position=(0.056, 0.19), color="#88f3a2")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)

        self.play(ShowSideChains(shell, residue_delay=0.04), c.animate.orbit(0.72, -0.15), run_time=2.4)
        self.play(c.animate.orbit(-0.72, 0.29), run_time=2.2)
