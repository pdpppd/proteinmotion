"""A calcium ion in the first EF-hand of calmodulin (PDB 1CLL).

Residues within 3 Å of the deposited ion gain side chains. This is a
change in representation on a fixed structure.
"""

from pathlib import Path

from proteinmotion import FocusPull, Protein, ProteinScene, ShowSideChains, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Calcium(ProteinScene):
    renderer = "cinematic"
    trace = TraceOptions(samples=24, roughness=0.31, key=1.9, rim=2.9, sky=0.62)

    def construct(self):
        p = Protein.from_file(DATA / "1cll.cif").cartoon(color="#749be7", atom_scale=0.36).center()
        ion = p.select(ions=True, residues=149)
        site = p.select(within=3.0, of=ion, polymer=True)
        site.set_color("#f49d85")
        site.filter(element="O").set_color("#ff475d")
        ion.set_color("#d4ff64")
        self.add(p)
        self.background = color("#0b1226")
        self.camera.theta, self.camera.phi = 1.4, 0.23
        self.camera.frame(site | ion, margin=1.12)
        self.camera.set_focus(site, fstop=11)
        self.play(
            ShowSideChains(site, residue_delay=0.1),
            self.camera.animate.orbit(-0.51).zoom(1.51),
            FocusPull(self.camera, ion, fstop=13),
            run_time=4,
        )
        self.play(self.camera.animate.orbit(-0.31, 0.14), run_time=2)
