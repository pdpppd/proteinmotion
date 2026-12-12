"""From matte to gloss (1PGA).

Compare three surface finishes and a warm film treatment on the same blue and gold domain.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class FinishStudy(ProteinScene):
    renderer = "base"
    caption = ""

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().surface(color="#3f94c6")
        c = self.camera
        p.select(residues=(23, 36)).set_color("#ffc454")
        c.theta, c.phi = 0.2, 0.37
        c.frame(p, margin=1.09, screen_position=(0.5, 0.56))
        self.add(p)

        self.add(Text(self.caption, font="semibold", font_size=64, position=(0.05, 0.055)))
        self.play(c.animate.orbit(2.13, -0.55), run_time=7)


class RoughFinish(FinishStudy):
    caption = "Rough"
    look = StudioLook(material="rough")


class MediumFinish(FinishStudy):
    caption = "Medium"
    look = StudioLook(material="medium")


class GlossyFinish(FinishStudy):
    caption = "Glossy"
    look = StudioLook(material="glossy")


class FilmFinish(FinishStudy):
    caption = "Film"
    look = StudioLook(material="glossy", effects="film", halation="warm")
