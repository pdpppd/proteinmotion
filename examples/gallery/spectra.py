"""Reading the chain (1NCX).

A sequence rainbow sweeps through troponin C. The second pass maps hydropathy, then switches to
secondary structure.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, Representation, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Spectra(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ncx.cif").center().cartoon(color="#bfbcff")
        c = self.camera
        c.theta, c.phi = 0.4, 0.2
        c.frame(p, margin=0.88, screen_position=(0.5, 0.5))
        self.add(p)

        for palette in ("rainbow", "hydropathy", "secondary"):
            self.play(Representation(p, "cartoon", color=palette), c.animate.orbit(0.61, -0.12), run_time=1.6)
            self.play(c.animate.orbit(0.19), run_time=0.9)
