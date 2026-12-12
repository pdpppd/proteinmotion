"""Matching two calcium sensors (1CLL → 1NCX).

A contact-based alignment links 114 Cα positions in calmodulin and troponin C. This illustrative
morph connects two different proteins.
"""

from pathlib import Path

from proteinmotion import BackboneMorph, ContactMatch, Protein, ProteinScene, StudioLook
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class PairedFolds(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1cll.cif").center().cartoon(color="#5adcca")
        c = self.camera

        q = Protein.from_file(DATA / "1ncx.cif", chains="A").cartoon(color="#ff9b6a").center()
        match = ContactMatch.load(DATA / "calmodulin-troponin-match.json")
        p.select(ions=True).hide_atoms()
        q.select(ions=True).hide_atoms()
        c.theta, c.phi = -0.6, 0.12
        c.frame(p, q, margin=1)
        self.add(p)
        self.play(c.animate.orbit(0.4), run_time=1.2)
        self.play(BackboneMorph(p, q, match=match, residue_delay=0.012), run_time=5.4)
        self.play(c.animate.orbit(1.1, 0.2), run_time=2.5)
