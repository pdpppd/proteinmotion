"""From ladder to rings (1BNA).

Rebuild the central A–T stretch of a DNA duplex in place, progressing from ladder rods to slabs,
filled rings and sticks.
"""

from pathlib import Path

from proteinmotion import BaseStyle, NucleicAcid, ProteinScene, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class BaseStack(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = NucleicAcid.from_file(DATA / "1bna.cif").cartoon(bases="ladder").center()
        c = self.camera

        p.rotate(1.48, axis=(1, 0, 0)).rotate(-0.8, axis=(0, 0, 1))
        p.select(resname="DA").set_color("#ff8758")
        p.select(resname="DT").set_color("#ffda62")
        c.theta, c.phi = -0.38, 0.31
        c.frame(p, margin=0.76, screen_position=(0.5, 0.5))
        self.add(p)

        for style in ("slabs", "rings", "sticks"):
            self.play(BaseStyle(p, style), c.animate.orbit(0.42, -0.18), run_time=1.8)
            self.play(c.animate.orbit(0.28), run_time=1.1)
