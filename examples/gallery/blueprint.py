"""A lid in wire and ribbon (4AKE).

Trace the kinase in wire, let the ribbon take over and pick out the lid as an atomic model. The
threaded entrance is a drawing effect.
"""

from pathlib import Path

from proteinmotion import Focus, Protein, ProteinScene, SetOpacity, ShowAtoms, StudioLook, Thread
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Blueprint(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4ake.cif", chains="A").center().cartoon(color="#589ecc")
        c = self.camera

        a = p.select(residues=(122, 159))
        a.set_color("#ffb45a")
        c.theta, c.phi = -0.51, 0.27
        c.frame(p, margin=0.93)
        self.play(Thread(p, c, mode="wire", swirl=1.27, glow=16, seed=23), run_time=6.5)
        self.play(c.animate.orbit(0.84, -0.25), run_time=2)
        self.play(
            ShowAtoms(a, residue_delay=0.035), SetOpacity(~a, 0.15), Focus(c, a, margin=1.18), run_time=3
        )
        self.play(c.animate.orbit(1.22), run_time=3)
