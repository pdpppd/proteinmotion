"""Travel across the base planes of the B-DNA dodecamer, PDB 1BNA.

The two backbone tubes trace C4′ atoms. Rings follow the deposited planes.
This is a camera move around a fixed structure.
"""

from pathlib import Path

from proteinmotion import FocusPull, NucleicAcid, ProteinScene, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Duplex(ProteinScene):
    renderer = "cinematic"
    trace = TraceOptions(samples=24, roughness=0.27, key=1.95, rim=3, sky=0.56)

    def construct(self):
        dna = NucleicAcid.from_file(DATA / "1bna.cif").center()
        dna.cartoon(bases="rings", backbone_radius=0.67, base_thickness=0.64)
        dna.rotate(1.47, axis=(1, 0, 0)).rotate(-1.27, axis=(0, 0, 1))
        for base, shade in zip(("DC", "DG", "DA", "DT"), ("#009fbb", "#63e9be", "#f58357", "#ffd385")):
            dna.select(resname=base).set_color(shade)
        self.add(dna)
        self.background = color("#0a1226")
        self.camera.theta, self.camera.phi = -0.46, 0.18
        self.camera.frame(dna, margin=0.61)
        self.camera.set_focus(dna.select(chain="A", residues=4), fstop=9)
        self.play(
            self.camera.animate.orbit(1.1, -0.32).zoom(1.32),
            FocusPull(self.camera, dna.select(chain="B", residues=18), fstop=13),
            run_time=7,
        )
