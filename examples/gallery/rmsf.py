"""Variation along the chain (2K39).

Map the RMS fluctuation of the aligned ubiquitin ensemble onto the ribbon. Side chains at the
tail make local differences easier to see.
"""

from pathlib import Path

from proteinmotion import (
    ColorLegend,
    ColorScale,
    PlayTrajectory,
    Protein,
    ProteinScene,
    ResidueValues,
    ShowSideChains,
    StudioLook,
    linear,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Rmsf(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "2k39.cif").center().cartoon(color="#80cabb")
        c = self.camera

        core = p.select(residues=(1, 70), atoms="CA")
        p.trajectory = p.trajectory.aligned(indices=core.atom_indices)

        scale = ColorScale(0, 5)
        p.color_by(ResidueValues.rmsf(p, align=False), scale=scale)
        tail = p.select(residues=(68, 76))
        c.theta, c.phi = 1.76, -0.12
        c.frame(p, margin=0.97, screen_position=(0.56, 0.5))
        self.add(p)

        self.add(ColorLegend(scale, title="Ensemble RMSF", unit="Å", position=(0.045, 0.83)))
        self.play(ShowSideChains(tail, residue_delay=0.08), run_time=1.5)
        self.play(
            PlayTrajectory(p, start=38, end=87), c.animate.orbit(-0.96, 0.34), run_time=7, rate_func=linear
        )
