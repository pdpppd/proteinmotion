import Link from "next/link";
import { ArrowRightIcon, PlayIcon } from "@radix-ui/react-icons";
import HeroPlayer from "@/components/HeroPlayer";
import { codeHTML } from "@/lib/content";
import { pypi } from "@/lib/config";
const snippet = `class MyFilm(ProteinScene):
    def construct(self):
        p = Protein.from_file("protein.cif").cartoon()
        self.add(p)
        self.camera.frame(p)

        helix = p.select(residues=(23, 34))
        self.play(Colorize(helix, "#50e0d0"), run_time=1.5)
        self.play(Write(helix.callout("α helix")))
        self.focus(helix, run_time=1.5)
        self.play(PlayTrajectory(p), run_time=8)`;
export default function Home() {
  return (
    <main id="main" className="mx-auto max-w-[1400px] px-4 sm:px-5 md:px-10">
      <section className="grid grid-cols-1 items-center gap-5 pb-10 pt-6 sm:gap-6 sm:pt-8 lg:grid-cols-[.85fr_1.15fr] lg:gap-x-14 lg:gap-y-6 lg:pb-20 lg:pt-20">
        <div className="min-w-0">
          <h1 className="max-w-lg text-[clamp(1.875rem,8.5vw,3rem)] font-medium leading-[1.05] tracking-[-.055em] sm:text-[3.7rem]">
            Molecular animation <br />
            <span className="text-muted">in Python</span>
          </h1>
          <p className="mt-4 max-w-md text-base leading-relaxed text-muted sm:mt-5 sm:text-[17px]">
            Animate proteins, DNA and RNA from real structures and trajectories.
            Direct the camera, reveal a binding site and track residues with
            callouts. One Rust renderer takes the scene from a quick draft to a
            ray-traced film.
          </p>
          <div className="mt-5 flex flex-wrap gap-2 sm:mt-6 sm:gap-3">
            <Link
              href="/gallery/"
              className="button-primary max-sm:px-3 max-[360px]:w-full"
            >
              <PlayIcon /> Explore the gallery
            </Link>
            <Link
              href="/docs/getting-started/#install-the-rust-renderer"
              className="button-secondary max-sm:px-3 max-[360px]:w-full"
            >
              Get started <ArrowRightIcon />
            </Link>
          </div>
        </div>
        <div className="min-w-0 lg:col-start-2 lg:row-start-1 lg:row-span-2">
          <HeroPlayer />
        </div>
        <div className="min-w-0 lg:col-start-1 lg:row-start-2">
          <div className="code-block flex max-w-md items-center gap-2 py-2 pl-3 pr-1 sm:pl-4">
            <code className="min-w-0 flex-1 text-xs leading-5 wrap-anywhere">
              git clone https://github.com/pdpppd/proteinmotion.git
            </code>
            <button
              type="button"
              className="copy-code shrink-0"
              aria-label="Copy clone command"
            >
              Copy
            </button>
          </div>
          <p className="mt-3 max-w-md text-xs leading-6 text-muted">
            The gallery uses the{" "}
            <Link
              href="/docs/getting-started/#install-the-rust-renderer"
              className="text-accent underline underline-offset-4"
            >
              source build
            </Link>
            . The current{" "}
            <a href={pypi} className="text-accent underline underline-offset-4">
              PyPI release
            </a>{" "}
            predates the three render modes.
          </p>
          <p className="mt-5 font-mono text-[11px] text-muted">
            Python 3.11+ · macOS · Linux · Windows · MIT
          </p>
        </div>
      </section>
      <section
        aria-label="Render modes"
        className="grid gap-x-10 gap-y-6 border-y border-line py-8 md:grid-cols-3"
      >
        {[
          [
            "Preview",
            "Check timing, labels and camera moves at 360p. Export a storyboard with timestamps and JSON for review.",
          ],
          [
            "Base",
            "Render smooth cartoons and surfaces with studio lighting and 4× MSAA. Export H.264 with NVENC or VideoToolbox.",
          ],
          [
            "Cinematic",
            "Move the focus between atoms. Trace light, shadows and reflections on a GPU with Metal or Vulkan ray queries.",
          ],
        ].map(([title, detail]) => (
          <div key={title}>
            <h2 className="text-xl font-medium tracking-tight">{title}</h2>
            <p className="mt-2 text-sm leading-6 text-muted">{detail}</p>
          </div>
        ))}
      </section>
      <section className="grid grid-cols-1 gap-10 py-16 lg:grid-cols-[.8fr_1.2fr] lg:gap-24 lg:py-24">
        <div>
          <h2 className="max-w-sm text-3xl font-medium leading-tight tracking-[-.035em]">
            Define each animation <br />
            in a Python script.
          </h2>
          <p className="mt-5 max-w-sm text-sm leading-7 text-muted">
            Create a protein object, add it to a scene, and call play() to
            animate it. The API follows Manim’s scene syntax. Set the duration
            of each animation and combine animations in one call to run them
            together.
          </p>
          <Link
            href="/docs/molecular-example/"
            className="mt-6 inline-flex items-center gap-2 text-sm font-medium text-accent"
          >
            Read a complete script <ArrowRightIcon />
          </Link>
          <p className="mt-6 max-w-sm text-xs leading-6 text-muted">
            ProteinMotion runs as a standalone package. Use the exported videos
            in Manim, presentations, or a video editor.
          </p>
        </div>
        <div className="min-w-0">
          <div className="mb-3 flex justify-between font-mono text-[11px] text-muted">
            <span>scene.py</span>
          </div>
          <div dangerouslySetInnerHTML={{ __html: codeHTML(snippet) }} />
        </div>
      </section>
      <section className="grid gap-8 border-t border-line py-10 md:grid-cols-2 lg:grid-cols-4">
        {[
          [
            "DNA and RNA",
            "Draw bases as slabs, rings, sticks, or ladder rods. Highlight selected nucleotides and show molecular surfaces.",
            "dna-rna",
          ],
          [
            "Numerical properties",
            "Color residues by B factors, RMSF, or custom values. Use cartoon thickness and a color scale to show the range.",
            "numerical-properties",
          ],
          [
            "Plots that follow the movie",
            "Show distance traces, contact maps, and a sequence strip alongside trajectory playback.",
            "synchronized-plots",
          ],
          [
            "Density maps and slices",
            "Load an MRC or CCP4 map, change its contour level, and move a slice through the volume.",
            "density-maps",
          ],
        ].map(([title, description, slug]) => (
          <div key={slug}>
            <h2 className="text-xl font-medium tracking-tight">{title}</h2>
            <p className="mt-3 text-sm leading-7 text-muted">{description}</p>
            <Link
              href={`/docs/${slug}/`}
              className="mt-4 inline-flex items-center gap-2 text-sm font-medium text-accent"
            >
              View code and output <ArrowRightIcon />
            </Link>
          </div>
        ))}
      </section>
      <section className="border-t border-line py-10">
        <h2 className="text-xl font-medium tracking-tight">
          Depth of field with EEVEE
        </h2>
        <p className="mt-3 max-w-2xl text-sm leading-7 text-muted">
          Set lens focus on selected residues and animate focus changes as the
          camera moves. The separate calmodulin film uses EEVEE for helix
          close-ups, transparent surroundings, and molecular surfaces. Install
          Blender separately to render the scene.
        </p>
        <Link
          href="/docs/calmodulin-in-focus/"
          className="mt-4 inline-flex items-center gap-2 text-sm font-medium text-accent"
        >
          View the film and full script <ArrowRightIcon />
        </Link>
      </section>
      <section className="border-t border-line py-10">
        <h2 className="text-xl font-medium tracking-tight">
          Use with an AI agent
        </h2>
        <p className="mt-3 max-w-2xl text-sm leading-7 text-muted">
          The ProteinMotion Movies skill provides instructions and examples for
          writing scenes, rendering videos, and checking the results. Use it
          with an agent that can read local files and run Python commands.
        </p>
        <Link
          href="/docs/agent-skill/"
          className="mt-4 inline-flex items-center gap-2 text-sm font-medium text-accent"
        >
          Set up the skill <ArrowRightIcon />
        </Link>
      </section>
      <section className="mt-6 flex flex-wrap items-center justify-between gap-6 rounded-xl bg-accent-soft px-7 py-8">
        <div>
          <h2 className="text-lg font-medium tracking-tight">
            Example structures and scripts
          </h2>
          <p className="mt-2 text-sm text-muted">
            Protein, DNA double-helix, and transfer RNA examples include their
            input structures and full scripts.
          </p>
        </div>
        <Link href="/gallery/" className="button-secondary bg-white">
          View examples <ArrowRightIcon />
        </Link>
      </section>
    </main>
  );
}
