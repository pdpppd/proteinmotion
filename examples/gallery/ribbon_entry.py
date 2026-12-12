"""Unspooling a kinase (4AKE).

Follow the N-to-C rainbow as an extended ribbon threads into the open kinase model. The entrance
illustrates geometry rather than folding.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, StudioLook, Thread
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class RibbonEntry(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4ake.cif", chains="A").center().cartoon(color="rainbow")
        c = self.camera

        c.theta, c.phi = 0.82, -0.35
        c.frame(p, margin=0.9)
        self.play(Thread(p, c, mode="geometry", easing="smooth", swirl=0.65, seed=12, glow=0), run_time=5.5)
        self.play(c.animate.orbit(1.32, 0.56), run_time=3)
