"""The angle of closure (4AKE · 1AKE).

Estimate the turn of the lid relative to the CORE, then view an illustrative morph along the
fitted rotation axis. The number describes the two endpoints.
"""

from pathlib import Path

from proteinmotion import (
    FadeIn,
    FadeOut,
    Protein,
    ProteinScene,
    StructureMorph,
    StudioLook,
    Text,
    domain_motion,
)
from proteinmotion.math3d import color

DATA = Path(__file__).resolve().parents[1] / "data"


class HingeAngle(ProteinScene):
    renderer = "base"
    look = StudioLook(lighting="soft", material="medium", effects="clean")

    def construct(self):
        self.background = color("#071323")
        self.camera.depth_cue = 0.22
        p = Protein.from_file(DATA / "4ake.cif", chains="A").center().cartoon(color="#6086ba")
        c = self.camera

        end = Protein.from_file(DATA / "1ake.cif", chains="A").cartoon()
        lid = p.select(residues=(122, 159))
        core = p.select(residues=[*range(1, 30), *range(60, 122), *range(160, 215)])
        lid.set_color("#ff9863")
        p.select(residues=(30, 59)).set_color("#66d4bd")
        motion = domain_motion(p, end, moving=lid, fixed=core)
        c.look_along(motion.axis, p)
        c.frame(p, margin=1.03, screen_position=(0.66, 0.5))
        self.add(p)

        title = Text("The hinge", font_size=76, font="semibold", position=(0.054, 0.37), color="#fafafa")
        credit = Text("4AKE   →   1AKE", font_size=38, position=(0.057, 0.50), color="#83dbd6")
        self.add(title, credit)
        self.play(c.animate.orbit(0.43, -0.11), run_time=2.65)
        self.play(FadeOut(title), FadeOut(credit), run_time=0.65)

        c.look_along(motion.axis, p)
        measure = Text(
            f"{motion.angle:.1f}°", font_size=115, font="semibold", position=(0.069, 0.35), color="#ffaf6d"
        )
        subtitle = Text("Lid rotation", font_size=49, position=(0.071, 0.52))
        self.play(FadeIn(measure), FadeIn(subtitle), run_time=1)
        self.play(StructureMorph(p, end, align=core), run_time=5)
        self.play(c.animate.orbit(0.93, -0.24), run_time=3)
