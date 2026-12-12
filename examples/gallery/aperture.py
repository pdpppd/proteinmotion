"""Open a viewing window onto ribose in the 2DRI crystal structure.

The solvent-excluded surface is sampled on a 0.55 Å grid. The aperture
clips the drawing, leaving the protein coordinates unchanged.
"""

from pathlib import Path

from proteinmotion import Focus, FocusPull, Protein, ProteinScene, Reveal, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Aperture(ProteinScene):
    renderer = "cinematic"
    trace = TraceOptions(samples=20, key=1.7, rim=2.8, sky=0.92, softness=0.36)

    def construct(self):
        p = Protein.from_file(DATA / "2dri.cif", chains="A").center()
        p.surface(kind="ses", grid_spacing=0.55, color="#50afa7")
        ligand = p.select(resname="RIP")
        ligand.filter(element="C").set_color("#ffbe55")
        ligand.filter(element="O").set_color("#ff4453")
        backbone = Protein.from_file(DATA / "2dri.cif", chains="A").center().cartoon(color="#83b0d6")
        backbone.select(resname="RIP").hide_atoms()
        self.add(backbone, p)
        self.background = color("#071c24")
        self.camera.theta, self.camera.phi = 1.5, 0.25
        self.camera.frame(p, margin=1.14)
        self.camera.set_focus(p, fstop=18)
        self.play(
            Reveal(self.camera, ligand, window=1.9, padding=2, surface_keep=0, softness=0.08),
            Focus(self.camera, ligand, margin=2.8),
            FocusPull(self.camera, ligand, fstop=11),
            run_time=4,
        )
        self.play(self.camera.animate.orbit(0.37, 0.12).zoom(1.7), run_time=3)
