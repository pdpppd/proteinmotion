"""Attraction and repulsion (1CLL).

Track formal charge contacts across calmodulin. Blue and red lines encode the sign of a screened
Coulomb estimate.
"""

from pathlib import Path

from proteinmotion import Electrostatics, Protein, ProteinScene, ShowSideChains, StudioLook, Text, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Polarity(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#99b5bb")
        c = self.camera

        residues = p.select(resname=["LYS", "ARG", "ASP", "GLU"])
        lines = Electrostatics(p, charges="formal", cutoff=6, min_energy=0.12).highlight(
            mode="3d", max_pairs=21, radius=0.2
        )
        c.theta, c.phi = 0.85, 0.24
        c.frame(p, margin=0.98, screen_position=(0.59, 0.5))
        self.add(p)

        self.add(
            Text("Attraction", font_size=45, position=(0.06, 0.7), color="#72b8ff"),
            Text("Repulsion", font_size=45, position=(0.06, 0.78), color="#fa7587"),
        )
        self.play(ShowSideChains(residues, residue_delay=0.028), run_time=1.8)
        self.play(Write(lines), c.animate.orbit(0.27), run_time=2)
        self.play(c.animate.orbit(0.92, -0.37).zoom(1.15), run_time=3.8)
