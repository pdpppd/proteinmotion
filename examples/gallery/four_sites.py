"""Calcium in pairs (1CLL).

Visit the two lobes of calcium-bound calmodulin. Each shot measures the separation between the
two deposited ions in that lobe.
"""

from pathlib import Path

from proteinmotion import (
    Colorize,
    Distance,
    FadeOut,
    Focus,
    HideSideChains,
    Protein,
    ProteinScene,
    ShowSideChains,
    StudioLook,
    Text,
    Unwrite,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class FourSites(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#8697cf")
        c = self.camera

        p.select(ions=True).set_color("#ffe46c")
        c.theta, c.phi = 0.12, 0.24
        c.frame(p, margin=1.12, screen_position=(0.67, 0.5))
        self.add(p)

        title = Text("Two pairs", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Calmodulin    /    1CLL", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        for pair in ([149, 150], [151, 152]):
            ions = p.select(ions=True, residues=pair)
            region = p.select(polymer=True, within=3, of=ions)
            a, b = [p.select(ions=True, residues=i) for i in pair]
            ruler = Distance(a, b, font_size=50, color="#ffdd6c", line_width=3.6)
            self.play(Focus(c, region | ions, margin=1.08), Colorize(region, "#6adcc4"), run_time=2)
            self.play(ShowSideChains(region), Write(ruler), run_time=1.3)
            self.play(c.animate.orbit(0.82, -0.15), run_time=2.5)
            self.play(Unwrite(ruler), HideSideChains(region), run_time=0.8)
        self.focus(p, margin=0.94, run_time=2.3)
