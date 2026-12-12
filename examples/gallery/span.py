"""Across the two lobes (1CFC).

A ruler follows Cα atoms 20 and 130 through 25 calmodulin NMR models. The order illustrates
variation within the ensemble.
"""

from pathlib import Path

from proteinmotion import Distance, PlayTrajectory, Protein, ProteinScene, StudioLook, Write, linear
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Span(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cfc.cif").center().cartoon(color="#65cbbc")
        c = self.camera

        p.trajectory = p.trajectory.aligned(indices=p.select(residues=(5, 72), atoms="CA").atom_indices)
        a, b = [p.select(residues=i, atoms="CA") for i in (20, 130)]
        dim = Distance(a, b, color="#ffd57a", font_size=53, line_width=3.2)
        c.theta, c.phi = 0.24, 0.12
        c.frame(p, margin=1.11, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(Write(dim), run_time=1)
        self.play(PlayTrajectory(p, end=24), c.animate.orbit(0.48), run_time=8, rate_func=linear)
