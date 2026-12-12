"""The sevenfold cap (1AON).

View GroES along its ring axis. A wave of color picks out the seven subunits, then the camera
singles out chain O.
"""

from pathlib import Path

from proteinmotion import Colorize, FadeOut, Focus, Protein, ProteinScene, SetOpacity, StudioLook, Text, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Heptagon(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = (
            Protein.from_file(DATA / "1aon.cif", chains=["O", "P", "Q", "R", "S", "T", "U"])
            .center()
            .cartoon(color="#597ca7")
        )
        c = self.camera

        a = p.select(chain="O")
        c.theta, c.phi = -0.43, 0.11
        c.frame(p, margin=1.08, screen_position=(0.66, 0.5))
        self.add(p)

        title = Text("Seven chains", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("GroES    /    1AON", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        self.focus(p, margin=1.03, run_time=1.4)
        for chain, shade in zip(
            "OPQRSTU", ["#ffc258", "#ff8e68", "#df7797", "#9c97f4", "#4bbcec", "#49d5c8", "#abe479"]
        ):
            self.play(Colorize(p.select(chain=chain), shade), run_time=0.46)
        self.play(SetOpacity(~a, 0.09), Focus(c, a, margin=1.21, screen_position=(0.62, 0.5)), run_time=2.5)

        note = a.callout("Chain O", font_size=50, position=(0.065, 0.29), color="#ffd480")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)
