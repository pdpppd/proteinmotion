"""Four lights on a helix (4HHB).

Watch the same helical bundle under studio, soft, dramatic and flat lighting. Identical camera
paths isolate the shadow changes.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class LightingStudy(ProteinScene):
    renderer = "base"
    caption = ""

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4hhb.cif", chains="A").center().cartoon(color="#ea927b")
        c = self.camera
        c.theta, c.phi = 0.2, 0.37
        c.frame(p, margin=1.09, screen_position=(0.5, 0.56))
        self.add(p)

        self.add(Text(self.caption, font="semibold", font_size=64, position=(0.05, 0.055)))
        self.play(c.animate.orbit(2.13, -0.55), run_time=7)


class StudioLight(LightingStudy):
    caption = "Studio"
    look = StudioLook(lighting="studio")


class SoftLight(LightingStudy):
    caption = "Soft"
    look = StudioLook(lighting="soft")


class DramaticLight(LightingStudy):
    caption = "Dramatic"
    look = StudioLook(lighting="dramatic")


class FlatLight(LightingStudy):
    caption = "Flat"
    look = StudioLook(lighting="flat")
