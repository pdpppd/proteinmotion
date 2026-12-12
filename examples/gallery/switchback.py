"""The last eight residues (2K39).

Follow ubiquitin’s C-terminus through the last 36 deposited NMR models. Tracking keeps the
flexible tail near the center of the screen.
"""

from pathlib import Path

from proteinmotion import PlayTrajectory, Protein, ProteinScene, StudioLook, linear
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Switchback(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2k39.cif").center().cartoon(color="#80cabb")
        c = self.camera

        core = p.select(residues=(1, 70), atoms="CA")
        p.trajectory = p.trajectory.aligned(indices=core.atom_indices)

        tail = p.select(residues=(69, 76))
        tail.set_color("#fda659")
        tail.show_atoms()
        (~tail).set_opacity(0.12)
        c.focus(tail, margin=1.24)
        c.theta, c.phi = -0.76, 0.3
        self.add(p)
        self.play(PlayTrajectory(p, start=80, end=115), c.animate.orbit(0.84), run_time=8, rate_func=linear)
