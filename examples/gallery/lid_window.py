"""Beneath the kinase lid (1AKE).

An opening in the solvent-excluded surface exposes Ap5A. Shift focus down the ligand as it spans
the closed adenylate kinase cleft.
"""

from pathlib import Path

from proteinmotion import Focus, FocusPull, Protein, ProteinScene, Reveal, StudioLook, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class LidWindow(ProteinScene):
    renderer = "cinematic"
    look = StudioLook(lighting="soft", material="medium", effects="clean")
    trace = TraceOptions(samples=20, bounces=1, roughness=0.32, key=1.86, rim=2.65, sky=0.70, softness=0.34)

    def construct(self):
        self.background = color("#0b1429")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ake.cif", chains="A").center()
        p.surface(kind="ses", grid_spacing=0.57, color="#6882c7")
        p.select(residues=(122, 159)).set_color("#51cec2")
        p.select(residues=(30, 59)).set_color("#f59275")
        ap = p.select(resname="AP5")
        ap.filter(element="C").set_color("#ffce59")
        ap.filter(element="O").set_color("#ff5564")
        self.add(p)
        c = self.camera
        c.theta, c.phi = c.clearest_view(ap)
        c.frame(p, margin=1.06)
        c.set_focus(p, fstop=17)
        self.play(c.animate.orbit(0.27, 0.09), run_time=2)
        self.play(
            Reveal(c, ap, window=1.25, padding=2, softness=0.09, surface_keep=0),
            Focus(c, ap, margin=1.55),
            FocusPull(c, ap, fstop=16),
            run_time=4,
        )
        self.play(c.animate.orbit(-0.56, 0.17).zoom(1.75), run_time=4)
        self.play(c.animate.orbit(0.18, -0.14), run_time=2)
