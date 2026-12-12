"""The ribose gate (2DRI).

Open a window in a golden shell, switch to the ribbon model beneath it, then identify four
residues at the binding site.
"""

from pathlib import Path

from proteinmotion import (
    Conceal,
    FadeOut,
    Focus,
    Protein,
    ProteinScene,
    Representation,
    Reveal,
    SetOpacity,
    ShowSideChains,
    StudioLook,
    Text,
    Write,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Gate(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2dri.cif", chains="A").center().surface(color="#d58a58")
        c = self.camera

        a = p.select(resname="RIP")
        a.filter(element="C").set_color("#58e9d3")
        c.theta, c.phi = 1.18, 0.26
        c.frame(p, margin=1.15, screen_position=(0.67, 0.5))
        self.add(p)

        title = Text("The gate", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Ribose    /    2DRI", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.play(Reveal(c, a, padding=2, window=1.88, surface_keep=0), Focus(c, a, margin=3.7), run_time=2.5)
        self.play(c.animate.orbit(-0.28), run_time=1.7)
        self.play(Representation(p, "cartoon", color="#839ab4"), Conceal(c), run_time=1.8)
        sites = p.select(residues=[89, 141, 190, 215])
        labels = p.label_residues(residues=[89, 141, 190, 215], font_size=41, color="#ffca70")
        self.play(SetOpacity(~(sites | a), 0.14), ShowSideChains(sites), Write(labels), run_time=2)
        self.play(c.animate.orbit(0.68, -0.24), run_time=3.3)
