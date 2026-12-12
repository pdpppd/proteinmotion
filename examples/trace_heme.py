"""A six-second orbit and focus pull around a heme in the bundled 4HHB structure.

proteinmotion render examples/trace_heme.py --fps 30 -o heme.mp4
proteinmotion still examples/trace_heme.py --time 4 --samples 128 -o heme.png
"""

from pathlib import Path

from proteinmotion import FocusPull, Protein, ProteinScene, TraceOptions

DATA = Path(__file__).resolve().parent / "data"


class HemeFocus(ProteinScene):
    renderer = "cinematic"
    trace = TraceOptions(samples=32, bounces=2, roughness=0.33, softness=0.29, key=1.8, rim=2.7, sky=0.52)

    def construct(self):
        p = Protein.from_file(DATA / "4hhb.cif", chains="A").center()
        p.cartoon(color="#6597ac", atom_scale=0.30, bond_radius=0.14)
        p.select(secondary="H", polymer=True).set_color("#62bcb1")
        heme = p.select(resname="HEM")
        heme.filter(element="C").set_color("#ff773b")
        heme.filter(element="Fe").set_color("#ffc656")
        heme.filter(element="N").set_color("#728afa")
        heme.filter(element="O").set_color("#ff5764")
        self.background = self.background * 0.5
        self.add(p)
        self.camera.frame(heme, margin=0.75)
        self.camera.theta, self.camera.phi = -1.91, 0.12
        self.camera.depth_cue = 0.14
        self.camera.set_focus(p.select(residues=(85, 91)), fstop=15)
        self.play(
            self.camera.animate.orbit(theta=0.56, phi=0.115),
            FocusPull(self.camera, heme.filter(element="Fe"), fstop=14),
            run_time=4,
        )
        self.play(self.camera.animate.orbit(theta=0.10).zoom(1.12), run_time=2)
