"""A window onto iron (4HHB).

A circular cut through the alpha subunit reveals its porphyrin ring. Closing the window restores
the molecular surface.
"""

from pathlib import Path

from proteinmotion import Conceal, Focus, Protein, ProteinScene, Reveal, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ThroughTheShell(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4hhb.cif", chains="A").center().surface(color="#48bdb9")
        c = self.camera

        lig = p.select(resname="HEM")
        lig.filter(element="C").set_color("#ff905a")
        c.theta, c.phi = c.clearest_view(lig)
        c.frame(p, margin=1.1)
        self.add(p)
        self.play(
            Reveal(c, lig, padding=1, window=1.32, surface_keep=0), Focus(c, lig, margin=1.44), run_time=3
        )
        self.play(c.animate.orbit(0.51, -0.15), run_time=3)
        self.play(Conceal(c), Focus(c, p, margin=1.06), run_time=2)
