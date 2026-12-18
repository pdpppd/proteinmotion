---
name: proteinmotion-movies
description: Create, revise, preview and render protein, DNA and RNA movies with ProteinMotion. Use for molecular animation from PDB/mmCIF files, trajectories or sequences, including camera tours, cutaways, callouts, conformational morphs and ray-traced depth of field. Deliver editable Python scenes, review frames or videos as requested.
---

# ProteinMotion Movies

Keep the user's structure, scientific question, timing and requested output in view. For a new film, provide the runnable scene alongside the video. For a framing check or storyboard, the review frames may be the whole deliverable.

## Choose an environment and mode

Check `proteinmotion --version` and `proteinmotion doctor --check-encoders` in the environment that will run the scene. Version 0.16.0 introduced the three Rust modes and headless inspection. Respect existing project pins. For a fresh project, use a virtual environment with CPython 3.11 or later.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install "proteinmotion>=0.16.0"
proteinmotion doctor --check-encoders
```

On Windows use `py -3 -m venv .venv` and `.\.venv\Scripts\python.exe -m proteinmotion` for the CLI. Match the interpreter to the machine architecture. Prebuilt wheels include Rust. The `md` extra adds trajectory readers and the `preview` extra adds a window. Headless drafts and contact sheets work with the base installation.

Choose from the modes that have an adapter in `render_modes`. The [rendering reference](references/rendering.md) covers GPU selection, focus pulls, performance, and optional Blender output.

| Goal | Mode | What to check |
| --- | --- | --- |
| Iterate quickly or share a draft | Preview | Camera, pacing, labels, selections and cuts. Surfaces and shading are simplified. |
| Produce smooth shaded video | Base | Studio lighting, opacity, fine geometry and edges. Default for exports unless the scene specifies a mode. |
| Show lens focus or ray-traced light | Cinematic | Requires hardware ray queries. Set the focus plane explicitly for depth of field. Check noise and blur in motion. |

If a requested mode is unavailable, report the limitation and identify any fallback output by its actual mode. CPU encoding still needs a GPU for rendering.

## Build the scene

- `proteinmotion init movie` creates [film.py](assets/film.py) and [1ubq.cif](assets/1ubq.cif). Use ubiquitin for a demo when the user has no specific input. Adapt both the structure **and** the selections and labels for a different molecule. Resolve data files relative to `Path(__file__).parent`.
- Inspect chain IDs, author residue numbers, atoms, ligands, ions, secondary structure and state counts before naming a site. Check `p.topology.residue_categories` and `p.secondary_structure`. Cartoons can include loaded waters and crystallization additives. Hide irrelevant ones deliberately.
- Implement `ProteinScene.construct()` with `add`, `play` and `wait`. Set topology and secondary structure before animation. Frame the camera before the first timed clip. After adding an object, a direct setter records a change at the current time. Use an animation for a transition.
- Combine simultaneous actions in one `play(..., run_time=...)`. Give an individual action its own timing with `animation.during(seconds, delay=...)`. Add successive durations to check the requested runtime. Use ångströms for coordinates, radians for camera and scene rotations, and degrees for torsions.
- `p.select(chain="A", residue_range=(23, 34))` uses inclusive author numbering. Combine regions with `|`, `&` and `~`. `SetOpacity(p, 1)` changes global opacity. To restore individual residue opacities use `SetOpacity(p, 1, scope="residues")`.
- For an explanatory tour, establish the relevant anatomy, guide the eye to the selection and allow time to read each label. A close-up that pulls back through a cutaway can also establish context. See the [20-second cyclase scene](https://pdpppd.github.io/proteinmotion/gallery/#two-metals) and [film gallery](https://pdpppd.github.io/proteinmotion/gallery/). Gallery scripts use the repository's `examples/data` directory. Keep that layout or adapt paths to the user's files.

Read the relevant guide for the shot.

- [Animation and state changes](references/animation.md) covers styles, trajectories, deformations, assemblies, structure morphs and domain motion.
- [Annotations and interactions](references/annotations-and-interactions.md) covers selectors, text, focus, measurements, hydrogen bonds and electrostatics.
- [Cutaways and threading](references/cutaways-and-threading.md) covers depth tunnels, hidden selections, wire and geometry entrances.
- [Ligands, ions and side chains](references/ligands-and-side-chains.md) covers binding sites, distance selectors and atom overlays.
- [DNA and RNA](references/nucleic-acids.md) covers base styles, modified residues and mixed complexes.
- [Torsions and secondary structure](references/torsions-and-secondary-structure.md) covers peptides, angle markers, Ramachandran plots and DSSP.
- [Numerical values, plots and density](references/data-visualization.md) covers residue values, confidence, conservation, heatmaps and map slices.

## Review and deliver

For the bundled scene, run these from the parent of `movie/`. Substitute the actual file, class and times for another scene.

```bash
proteinmotion inspect movie/film.py ProteinMovie --times 1 5 8 12 17 --columns 3 -o movie/review.png
proteinmotion render movie/film.py ProteinMovie --mode preview -o movie/draft.mp4
proteinmotion render movie/film.py ProteinMovie --mode base --width 1920 --height 1080 --fps 60 -o movie/film.mp4
```

Use the contact sheet to spot clipped regions, label collisions and camera jumps. The matching `review.json` reports times, pixel boxes, geometry and annotation counts, cutaways and uniform frames. A blank frame can be an intentional fade. For quick revisions, sample just before, during and after the edited transition. Omit `--times` for six evenly spaced shots.

Check pacing with a draft and inspect critical frames in the intended final mode. Confirm duration, frame rate and successful decoding with PyAV or ffprobe. Provide the requested media and source, identify required inputs and record PDB IDs, trajectory origin, selections and visual approximations. Distinguish interpolated morphs or NMR models from simulated dynamics. Use the [API reference](https://pdpppd.github.io/proteinmotion/reference/) for additional methods.
