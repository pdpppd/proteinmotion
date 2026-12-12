"""One site at a time (1CLL).

A translucent marker passes between the four calcium positions of calmodulin. Each marker stays
registered as the camera moves.
"""

from pathlib import Path

from proteinmotion import FadeIn, FadeOut, Protein, ProteinScene, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Beacon(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#5bb1cb")
        c = self.camera
        c.theta, c.phi = 0.3, -0.35
        c.frame(p, margin=1.02, screen_position=(0.6, 0.5))
        self.add(p)

        for i in range(149, 153):
            ion = p.select(ions=True, residues=i)
            marker = ion.highlight(style="sphere", color="#ffb447", padding=3, opacity=0.58)
            label = ion.callout(f"Ca²⁺   /   {i}", position=(0.065, 0.12), font_size=51, color="#ffcf78")
            self.play(FadeIn(marker), Write(label), run_time=0.65)
            self.play(c.animate.orbit(0.27, 0.13), run_time=1.15)
            self.play(FadeOut(marker), FadeOut(label), run_time=0.42)
