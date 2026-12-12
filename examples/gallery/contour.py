"""An island of density (1UBQ).

Follow the contour enclosing the aromatic ring of Phe45 in ubiquitin. Increasing the threshold
retains only the denser parts of the map.
"""

from pathlib import Path

from proteinmotion import DensityMap, FadeIn, FadeOut, Protein, ProteinScene, StudioLook, Text
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class Contour(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "1ubq.cif").center().ball_and_stick(atom_scale=0.23, bond_radius=0.093)
        a = p.select(residues=45)
        (~a).set_opacity(0.035)
        m = DensityMap.from_file(DATA / "1ubq.ccp4").crop(a, padding=1.5)
        contour = m.isosurface(1.25, opacity=0.42, color="#7e99ef", follow=p)
        c = self.camera
        c.theta, c.phi = 0.16, 0.3
        c.frame(a, margin=1.37, screen_position=(0.65, 0.5))
        self.add(p)

        title = Text("Phe45", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("Density    /    1UBQ", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        level = Text("1.25 σ", font_size=62, position=(0.08, 0.41), color="#bac6ff")
        self.play(FadeIn(level), FadeIn(contour), run_time=1.4)
        self.play(c.animate.orbit(0.92), run_time=2.5)
        self.play(FadeOut(level), run_time=0.5)
        self.play(contour.animate.set_level(2.2), c.animate.orbit(0.55), run_time=3)
        self.play(
            FadeIn(Text("2.20 σ", font_size=62, position=(0.08, 0.41), color="#bac6ff")),
            c.animate.orbit(0.35),
            run_time=2,
        )
