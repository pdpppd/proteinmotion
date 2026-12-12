"""Five angstrom intervals (2DRI).

Fly down a ringed viewing tunnel to ribose and arc back out. The rings mark five-angstrom
intervals from the surface.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, Reveal, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class RiboseDepth(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2dri.cif", chains="A").center().surface(color="#976dbb")
        c = self.camera

        sugar = p.select(resname="RIP")
        sugar.filter(element="C").set_color("#ffbe46")
        c.theta, c.phi = -1.14, -0.28
        c.frame(p, margin=1.11, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(
            Reveal(c, sugar, window=1.87, padding=2, shape="tunnel", rings=5, surface_keep=0.04),
            Focus(c, sugar, margin=5.4),
            run_time=3,
        )
        self.play(c.animate.orbit(0.31, 0.12).zoom(1.4), run_time=2.4)
        self.play(c.animate.orbit(-0.3, -0.15).zoom(0.57), run_time=2.6)
