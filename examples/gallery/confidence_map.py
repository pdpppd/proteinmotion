"""Two views of confidence (AF-P0DP23-F1).

Pair calmodulin pLDDT colors with predicted aligned error for the N-terminal lobe. Look for
differences within and between the lobes. AlphaFold DB v6, CC BY 4.0.
"""

from pathlib import Path

from proteinmotion import (
    ColorLegend,
    FadeIn,
    Focus,
    Heatmap,
    Protein,
    ProteinScene,
    ResidueValues,
    SetOpacity,
    StudioLook,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ConfidenceMap(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "AF-P0DP23-F1-model_v6.cif").center().cartoon()
        p.color_by("plddt")
        n = p.select(residues=(1, 75))
        map_view = Heatmap.pae(
            p,
            DATA / "AF-P0DP23-F1-predicted_aligned_error_v6.json",
            highlight=n,
            position=(0.57, 0.16),
            size=(0.39, 0.67),
        ).with_panel()
        c = self.camera
        c.theta, c.phi = -0.7, -0.24
        c.frame(p, margin=0.97, screen_position=(0.285, 0.46))
        self.add(p)

        self.play(
            FadeIn(map_view),
            FadeIn(ColorLegend(ResidueValues.plddt(p), position=(0.055, 0.84))),
            run_time=1.2,
        )
        self.play(c.animate.orbit(1.72, 0.33), run_time=4)
        self.play(Focus(c, n, margin=1.33, screen_position=(0.28, 0.44)), SetOpacity(~n, 0.12), run_time=2.8)
