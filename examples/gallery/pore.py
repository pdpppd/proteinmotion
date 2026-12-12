"""Inside a GroEL ring (1AON).

Circle the seven subunits of the ADP-bearing GroEL ring. A top view reveals the central opening
before the camera finds one bound nucleotide.
"""

from pathlib import Path

from proteinmotion import FadeOut, Focus, Protein, ProteinScene, SetOpacity, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Pore(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = (
            Protein.from_file(DATA / "1aon.cif", chains=["A", "B", "C", "D", "E", "F", "G"])
            .center()
            .cartoon(color="#5393ac")
        )
        c = self.camera

        for chain, shade in zip(
            "ABCDEFG", ["#f99167", "#f9c875", "#a2da8b", "#6edcbe", "#57a2c5", "#968ce0", "#d787b6"]
        ):
            p.select(chain=chain, polymer=True).set_color(shade)
        a = p.select(chain="A", resname="ADP")
        c.theta, c.phi = 1.4, 0.18
        c.frame(p, margin=1.13, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(-1.4, -0.18), run_time=4)
        self.play(c.animate.orbit(0.46, 0.16), run_time=2.6)
        self.play(
            SetOpacity(~p.select(chain="A"), 0.08),
            Focus(c, p.select(chain="A"), margin=1.2, screen_position=(0.62, 0.52)),
            run_time=3,
        )

        note = a.callout("ADP", font_size=50, position=(0.065, 0.29), color="#ffd480")
        self.play(Write(note), run_time=1)
        self.play(c.animate.orbit(0.35, 0.08), run_time=2.35)
        self.play(FadeOut(note), run_time=0.55)
