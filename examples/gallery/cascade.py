"""Three overlapping cues (4AKE).

The NMP region changes color, the lid flashes amber and the core dims. Each cue starts at a
different point in one camera move.
"""

from pathlib import Path

from proteinmotion import HideSideChains, Protein, ProteinScene, SetOpacity, ShowSideChains, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Cascade(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4ake.cif", chains="A").center().cartoon(color="#b5c7e4")
        c = self.camera

        lid = p.select(residues=(122, 159))
        nmp = p.select(residues=(30, 59))
        c.theta, c.phi = 0.35, -0.17
        c.frame(p, margin=0.82, screen_position=(0.5, 0.5))
        self.add(p)

        self.play(
            nmp.animate.set_color("#45edc1").during(2),
            lid.animate.set_color("#ffac47").during(2, delay=1.3),
            (~(lid | nmp)).animate.set_opacity(0.19).during(1.7, delay=2.7),
            c.animate.orbit(1.13, 0.37).during(5),
        )
        self.play(ShowSideChains(lid, residue_delay=0.026), c.animate.orbit(0.5), run_time=2)
        self.play(HideSideChains(lid), SetOpacity(~(lid | nmp), 1), run_time=1.5)
