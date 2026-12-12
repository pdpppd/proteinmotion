"""Two folds enter the frame (1PGA · 1UBQ).

Thread two small proteins into position in succession. A shared rotation shows the beta sheets
and helices in each fold. The entrance is illustrative.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Rotate, StudioLook, Text, Thread
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Arrival(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#56c7c8")
        c = self.camera

        q = Protein.from_file(DATA / "1ubq.cif").cartoon(color="#ff9c67").center()
        p.shift((-24, 0, 0))
        q.shift((24, 0, 0))
        c.theta, c.phi = 0, 0
        c.frame(p, q, margin=0.7, screen_position=(0.5, 0.46))
        self.play(Thread(p, c, glow=0, swirl=0.48, seed=9), run_time=3.6)
        self.play(Thread(q, c, glow=0, swirl=0.65, seed=19), run_time=3.6)
        for name, x in (("Protein G", 0.25), ("Ubiquitin", 0.75)):
            self.add(Text(name, position=(x, 0.84), align="center", font_size=45))
        self.play(Rotate(p, 4.9), Rotate(q, 4.9), run_time=6.6)
