"""Measuring a mobile tail (2K39).

Follow the Cα distance from Leu69 to Gly76 across 46 aligned ubiquitin NMR models. The plotted
marker advances with the selected model.
"""

from pathlib import Path

from proteinmotion import Distance, PlayTrajectory, Protein, ProteinScene, SequenceTrack, StudioLook, linear
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class LoopMonitor(ProteinScene):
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
        tail.set_color("#ffab53")
        ruler = Distance(
            p.select(residues=69, atoms="CA"),
            p.select(residues=76, atoms="CA"),
            show_distance=False,
            color="#ffdf7c",
            line_width=3,
        )
        trace = ruler.plot(title="Leu69 – Gly76", position=(0.55, 0.24), size=(0.42, 0.44)).with_panel()
        c.theta, c.phi = 0.88, -0.2
        c.frame(p, margin=1.12, screen_position=(0.265, 0.46))
        self.add(p)

        self.add(
            trace,
            ruler,
            SequenceTrack(
                p, selection=tail, title="C-terminal tail", position=(0.06, 0.82), size=(0.89, 0.14)
            ),
        )
        self.play(PlayTrajectory(p, start=10, end=55), c.animate.orbit(0.58), run_time=8, rate_func=linear)
