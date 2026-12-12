"""Seven above fourteen (1AON).

Separate the seven GroES chains from the two GroEL rings by color. The fourteen chains below
fade to leave the cap in view.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, SetOpacity, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Crown(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1aon.cif").center().cartoon(color="#6297bf")
        c = self.camera

        cap = p.select(chain=list("OPQRSTU"))
        cap.set_color("#ffc55e")
        p.select(chain=list("HIJKLMN")).set_color("#41c9b4")
        c.theta, c.phi = 1.08, 0.14
        c.frame(p, margin=0.91, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(c.animate.orbit(1.04, 0.28), run_time=3.5)
        self.play(SetOpacity(~cap, 0.1), Focus(c, cap, margin=1.06), run_time=2.5)
        self.play(c.animate.orbit(1.2, -0.4), run_time=3.5)
