"""Around tryptophan 43 (1PGA).

Reveal the aromatic side chains of Trp43, Tyr45 and Phe52 on the C-terminal hairpin of protein
G. Labels track each residue through the turn.
"""

from pathlib import Path

from proteinmotion import Protein, ProteinScene, SetOpacity, ShowSideChains, StudioLook, Write
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class ThreeLoops(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1pga.cif").center().cartoon(color="#778da9")
        c = self.camera

        patch = p.select(residues=[43, 45, 52])
        for residue, shade in zip([43, 45, 52], ["#ff9547", "#e8d365", "#71e9ce"]):
            p.select(residues=residue).set_color(shade)
        labels = p.label_residues(residues=[43, 45, 52], font_size=40)
        c.theta, c.phi = c.clearest_view(patch)
        c.frame(patch, margin=1.01)
        self.add(p)
        self.play(ShowSideChains(patch, residue_delay=0.37), SetOpacity(~patch, 0.19), run_time=2.3)
        self.play(Write(labels), run_time=1.2)
        self.play(c.animate.orbit(1.48, -0.15), run_time=4.6)
