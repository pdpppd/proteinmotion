"""Drawing an EF-hand (1NCX).

A glowing wire follows the backbone of troponin C before the ribbon settles around its two
cadmium sites.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StudioLook, Thread
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class LuminousLoop(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ncx.cif").center().cartoon(color="#a8a3ee")
        c = self.camera

        c.theta, c.phi = 0.82, -0.35
        c.frame(p, margin=0.9)
        self.play(Thread(p, c, mode="wire", easing="smooth", swirl=0.65, seed=12, glow=11), run_time=5.5)
        self.play(c.animate.orbit(1.32, 0.56), run_time=3)
