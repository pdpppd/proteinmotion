"""Beyond the active site (1CJK).

Trace forskolin in the adenylyl cyclase complex. The side chains shown around it belong to the
two catalytic fragments.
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


class Forskolin(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cjk.cif", chains=["A", "B"]).center().cartoon(color="#53799b")
        c = self.camera

        a = p.select(resname="FOK")
        a.set_color("#ffbe63")

        shell = p.select(within=4.5, of=a, polymer=True)
        context = shell | a
        c.theta, c.phi = c.clearest_view(a)
        c.frame(p, margin=1.13, screen_position=(0.68, 0.5))
        self.add(p)

        title = Text("Forskolin", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Cyclase    /    1CJK", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.play(
            Focus(c, a, margin=1.76, screen_position=(0.59, 0.5)), SetOpacity(~context, 0.12), run_time=2.8
        )

        note = a.callout("Forskolin", font_size=50, position=(0.056, 0.19), color="#ffbe63")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)

        self.play(ShowSideChains(shell, residue_delay=0.04), c.animate.orbit(0.48, -0.15), run_time=2.4)
        self.play(c.animate.orbit(-0.48, 0.29), run_time=2.2)
