export const base = process.env.NEXT_PUBLIC_BASE_PATH ?? "/proteinmotion";
export const repo = "https://github.com/pdpppd/proteinmotion";
export const pypi = "https://pypi.org/project/proteinmotion/";
export const site = "https://pdpppd.github.io/proteinmotion";
const assetRevisions: Record<string, string> = {
  "downloads/showcase.png": "2",
  "downloads/alpha-helix.png": "0.6.2",
};
export const asset = (path: string) => {
  const clean = path.replace(/^\//, "");
  const revision = assetRevisions[clean];
  return `${base}/${clean}${revision ? `?v=${revision}` : ""}`;
};
export const guideAliases: Record<string, string> = {
  "codex-skill": "agent-skill",
};
export const guides = [
  {
    slug: "getting-started",
    file: "getting-started.md",
    title: "Get started",
    group: "START HERE",
    description: "Install on macOS, Linux or Windows and render a video.",
  },
  {
    slug: "agent-skill",
    file: "agent-skill.md",
    title: "AI agent skill",
    group: "START HERE",
    description: "Set up the movie-making skill for your AI agent.",
  },
  {
    slug: "readable-authoring",
    file: "readable-authoring.md",
    title: "Readable authoring",
    group: "AUTHORING",
    description:
      "Shared styles, selections, animation timing, and renderer settings.",
  },
  {
    slug: "studio",
    file: "studio.md",
    title: "Base lighting and materials",
    group: "AUTHORING",
    description:
      "Lighting presets, materials and film effects in the Rust Base renderer.",
  },
  {
    slug: "scenes",
    file: "scenes.md",
    title: "Scenes & motion",
    group: "AUTHORING",
    description: "Load a protein, choose a representation, and animate it.",
  },
  {
    slug: "dna-rna",
    file: "dna-rna.md",
    title: "DNA & RNA",
    group: "AUTHORING",
    description:
      "Draw base slabs, rings, sticks, and surfaces. Animate nucleotide colors and opacity.",
  },
  {
    slug: "regions",
    file: "regions.md",
    title: "Regions & focus",
    group: "AUTHORING",
    description:
      "Select residues, add 3D highlights, and follow moving regions.",
  },
  {
    slug: "eevee",
    file: "eevee.md",
    title: "EEVEE & depth of field",
    group: "AUTHORING",
    description: "Render with Blender EEVEE and focus on selected residues.",
  },
  {
    slug: "text",
    file: "text.md",
    title: "Text & labels",
    group: "AUTHORING",
    description:
      "Add text, amino acid labels, and lines that point to selected regions.",
  },
  {
    slug: "styling",
    file: "styling.md",
    title: "Colors & surfaces",
    group: "AUTHORING",
    description:
      "Set residue colors and transparency, and render molecular surfaces.",
  },
  {
    slug: "ligands-and-side-chains",
    file: "ligands-and-side-chains.md",
    title: "Ligands & side chains",
    group: "AUTHORING",
    description:
      "Show ligands, ions, and side chains as ball-and-stick over a cartoon.",
  },
  {
    slug: "tunnels",
    file: "tunnels.md",
    title: "Cutaways & tunnels",
    group: "AUTHORING",
    description:
      "Open a window onto a hidden selection and show how deep it lies.",
  },
  {
    slug: "threading",
    file: "threading.md",
    title: "Threading",
    group: "AUTHORING",
    description:
      "Bring chains into view as wires that trace the backbone from C to N terminus.",
  },
  {
    slug: "torsions",
    file: "torsions.md",
    title: "Torsions & secondary structure",
    group: "AUTHORING",
    description:
      "Build peptides, animate φ, ψ, and χ angles, plot Ramachandran diagrams, and assign DSSP.",
  },
  {
    slug: "numerical-properties",
    file: "numerical-properties.md",
    title: "Numerical properties",
    group: "AUTHORING",
    description:
      "Map B factors, RMSF, and custom residue values to color and thickness.",
  },
  {
    slug: "confidence-and-conservation",
    file: "confidence-and-conservation.md",
    title: "Heatmaps & conservation",
    group: "AUTHORING",
    description:
      "Show AlphaFold PAE and pLDDT, distance matrices, hydropathy, and sequence conservation.",
  },
  {
    slug: "synchronized-plots",
    file: "synchronized-plots.md",
    title: "Plots & sequence tracks",
    group: "AUTHORING",
    description:
      "Add distance traces, live contact maps, and sequence strips to a movie.",
  },
  {
    slug: "density-maps",
    file: "density-maps.md",
    title: "Density maps & slices",
    group: "AUTHORING",
    description: "Load MRC/CCP4 maps and animate contours and slices.",
  },
  {
    slug: "interactions",
    file: "interactions.md",
    title: "Distances & interactions",
    group: "AUTHORING",
    description:
      "Add distance labels, detect hydrogen bonds, and estimate electrostatic interactions.",
  },
  {
    slug: "morphing",
    file: "morphing.md",
    title: "Morphs & matching",
    group: "AUTHORING",
    description:
      "Deform structures and morph different proteins using contact maps.",
  },
  {
    slug: "trajectories",
    file: "trajectories.md",
    title: "NMR & trajectories",
    group: "AUTHORING",
    description:
      "Animate NMR ensembles and read MD trajectories one frame at a time.",
  },
  {
    slug: "full-example",
    file: "full-example.md",
    title: "Complete NMR script",
    group: "EXAMPLES",
    description:
      "Animate a ubiquitin NMR ensemble with camera focus and region highlights.",
  },
  {
    slug: "calmodulin-in-focus",
    file: "calmodulin-in-focus.md",
    title: "Calmodulin in focus",
    group: "EXAMPLES",
    description:
      "A 68-second Cinematic film with helix close-ups, focus pulls, and molecular surfaces.",
  },
  {
    slug: "showcase",
    file: "showcase.md",
    title: "Feature demo",
    group: "EXAMPLES",
    description:
      "A calmodulin and troponin C video with chapter times and source code.",
  },
  {
    slug: "alpha-helix",
    file: "alpha-helix.md",
    title: "Alpha-helix H bonds",
    group: "EXAMPLES",
    description:
      "Show the i-to-i+4 hydrogen bonds in an idealized alpha helix.",
  },
  {
    slug: "molecular-example",
    file: "molecular-example.md",
    title: "Molecular tools script",
    group: "EXAMPLES",
    description:
      "Scripts for residue colors, surfaces, distance labels, and interactions.",
  },
  {
    slug: "api",
    file: "api.md",
    title: "API quick reference",
    group: "REFERENCE",
    description: "The public Python API, parameters, and command-line tools.",
  },
  {
    slug: "rendering",
    file: "rendering.md",
    title: "Rendering",
    group: "REFERENCE",
    description: "How the renderer, transparency, and video export work.",
  },
  {
    slug: "validation",
    file: "VALIDATION.md",
    title: "Tests & benchmarks",
    group: "REFERENCE",
    description:
      "Test results, Apple M3 Max and NVIDIA RTX rendering times, and input data.",
  },
  {
    slug: "contributing",
    file: "contributing.md",
    title: "Contributing",
    group: "PROJECT",
    description: "Set up development tools, build the website, and run checks.",
  },
];
