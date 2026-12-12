"""Cadmium in the loop (1NCX).

Two EF-hands in troponin C hold cadmium in this crystal. Glide from the pair into site IV as the
nearby side chains appear.
"""

from pathlib import Path

from proteinmotion import Focus, FocusPull, Protein, ProteinScene, ShowSideChains, StudioLook, TraceOptions
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Cadmium(ProteinScene):
    renderer = "cinematic"
    look = StudioLook(lighting="soft", material="medium", effects="clean")
    trace = TraceOptions(samples=20, bounces=1, roughness=0.32, key=1.86, rim=2.65, sky=0.70, softness=0.34)

    def construct(self):
        self.background = color("#0a1320")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ncx.cif").center().cartoon(color="#5388d2", atom_scale=0.40)
        ions = p.select(ions=True)
        ion = ions.filter(residues=164)
        site = p.select(within=3, of=ion, polymer=True)
        site.set_color("#fbad72")
        site.filter(element="O").set_color("#fc435c")
        ions.set_color("#c3ff83")
        self.add(p)
        c = self.camera
        c.theta, c.phi = c.clearest_view(ion)
        c.frame(ions, margin=1.55)
        c.set_focus(ions, fstop=15)
        self.play(c.animate.orbit(-0.46, 0.13), run_time=2)
        self.play(
            Focus(c, site | ion, margin=1.02),
            FocusPull(c, ion, fstop=12),
            ShowSideChains(site, residue_delay=0.12),
            run_time=4,
        )
        self.play(c.animate.orbit(0.76, -0.15).zoom(1.38), run_time=4)
