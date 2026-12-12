"""Contacts at a hairpin (2K39).

An animated contact map samples the first sixteen residues of ubiquitin. The highlighted hairpin
moves through successive models in the NMR ensemble.
"""

from pathlib import Path

from proteinmotion import (
    ContactMap,
    FadeIn,
    FadeOut,
    Focus,
    PlayTrajectory,
    Protein,
    ProteinScene,
    SetOpacity,
    StudioLook,
    linear,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Tensor(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2k39.cif").center().cartoon(color="#80cabb")
        c = self.camera

        core = p.select(residues=(1, 70), atoms="CA")
        p.trajectory = p.trajectory.aligned(indices=core.atom_indices)

        a = p.select(residues=(1, 16))
        a.set_color("#ff984f")
        panel = ContactMap(p, selection=a, position=(0.565, 0.15), size=(0.38, 0.68)).with_panel()
        c.theta, c.phi = 0.57, -0.19
        c.frame(p, margin=1.05, screen_position=(0.28, 0.5))
        self.add(p)

        self.play(FadeIn(panel), run_time=1.6)
        self.play(Focus(c, a, margin=1.23, screen_position=(0.28, 0.48)), SetOpacity(~a, 0.17), run_time=2)
        self.play(
            PlayTrajectory(p, start=20, end=88), c.animate.orbit(-1.29, 0.48), rate_func=linear, run_time=8.3
        )
        self.play(FadeOut(panel), SetOpacity(~a, 1), Focus(c, p, margin=0.97), run_time=1.8)
