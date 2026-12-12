import fs from "node:fs";
import path from "node:path";
import { asset, demoCommand, demos, repo } from "./config";
import { codeHTML } from "./content";

type Category = { id: string; title: string; description: string };
export type Mode = "preview" | "base" | "cinematic";
type Clip = {
  width: number;
  height: number;
  fps: number;
  video: string;
  poster: string;
  video_sha256: string;
  poster_sha256: string;
  render_seconds: number;
  device: string;
};
type Rendered = Omit<Clip, "render_seconds" | "device"> & {
  mode: Mode;
  variants?: Record<Mode, Clip>;
  id: string;
  category: string;
  file: string;
  scene: string | string[];
  title: string;
  summary: string;
  tags: string[];
  pdb: string;
  source: string;
  duration: number;
  code: string;
};

/** One card in the gallery, ready for the client browser. */
export type GalleryItem = {
  id: string;
  category: string;
  title: string;
  summary: string;
  tags: string[];
  pdb: string;
  duration: number;
  video: string;
  poster: string;
  variants?: Record<
    Mode,
    Omit<Clip, "video_sha256" | "poster_sha256"> & { commandHTML: string }
  >;
  script?: string;
  fps?: number;
  sourceUrl: string;
  sourceLabel: string;
  codeHTML: string;
  commandHTML: string;
  search: string;
};
export type GalleryCategory = Category & { count: number };

const root = path.join(process.cwd(), "..");
const read = <T>(file: string): T =>
  JSON.parse(fs.readFileSync(path.join(root, file), "utf8"));

export const FILMS: Category = {
  id: "films",
  title: "Films",
  description:
    "Longer examples from the archive, combining multiple techniques in one story.",
};

/** Names a scene imports from proteinmotion, so API names find their examples. */
const imports = (code: string) =>
  (code.match(/from proteinmotion import \(?([^)]*?)\)?\n(?!\s)/)?.[1] ?? "")
    .split(/[\s,]+/)
    .filter(Boolean);

const command = (
  item: Rendered,
  mode = item.mode,
  clip: Pick<Clip, "width" | "height" | "fps"> = item,
) => {
  if (Array.isArray(item.scene))
    return `python scripts/render_gallery.py --only ${item.id}`;
  return `proteinmotion render ${item.source} ${item.scene} \\\n  --mode ${mode} --width ${clip.width} --height ${clip.height} --fps ${clip.fps} -o ${item.id}-${mode}.mp4`;
};

export function galleryData() {
  const catalog = read<{ categories: Category[] }>(
    "examples/gallery/catalog.json",
  );
  const rendered = Object.values(
    read<Record<string, Rendered>>(
      "website/public/media/gallery/manifest.json",
    ),
  );
  const media = (file: string, sha: string) =>
    `${asset(file)}?v=${sha.slice(0, 12)}`;
  const variant = (item: Rendered, mode: Mode, clip: Clip) => ({
    video: media(clip.video, clip.video_sha256),
    poster: media(clip.poster, clip.poster_sha256),
    width: clip.width,
    height: clip.height,
    fps: clip.fps,
    render_seconds: clip.render_seconds,
    device: clip.device,
    commandHTML: codeHTML(command(item, mode, clip), "bash"),
  });
  const focused: GalleryItem[] = rendered.map((item) => ({
    id: item.id,
    category: item.category,
    title: item.title,
    summary: item.summary,
    tags: item.tags,
    pdb: item.pdb,
    duration: item.duration,
    video: media(item.video, item.video_sha256),
    poster: media(item.poster, item.poster_sha256),
    fps: item.fps,
    script: asset("downloads/gallery/" + path.basename(item.source)),
    variants: item.variants && {
      preview: variant(item, "preview", item.variants.preview),
      base: variant(item, "base", item.variants.base),
      cinematic: variant(item, "cinematic", item.variants.cinematic),
    },
    sourceUrl: `${repo}/blob/main/${item.source}`,
    sourceLabel: item.source,
    codeHTML: codeHTML(item.code.trimEnd()),
    commandHTML: codeHTML(command(item), "bash"),
    search: [
      item.title,
      item.summary,
      item.pdb,
      item.id,
      item.category,
      item.variants ? "cinematic base preview ray tracing" : "base",
      ...item.tags,
      ...imports(item.code),
    ]
      .join(" ")
      .toLowerCase(),
  }));
  const films: GalleryItem[] = demos.map((demo) => ({
    id: `film-${demo.id}`,
    category: FILMS.id,
    title: demo.title,
    summary: demo.detail,
    tags: demo.label
      .split("·")
      .map((tag) => tag.trim().toLowerCase())
      .filter(Boolean),
    pdb: demo.pdb,
    duration: Number.parseFloat(demo.duration),
    video: asset(`media/${demo.file}.mp4`),
    poster: asset(`media/${demo.file}.jpg`),
    sourceUrl: `${repo}/blob/main/${demo.source}`,
    sourceLabel: demo.source,
    codeHTML: "",
    commandHTML: codeHTML(demoCommand(demo), "bash"),
    search: [demo.title, demo.detail, demo.label, demo.pdb, demo.scene]
      .join(" ")
      .toLowerCase(),
  }));
  const items = [...focused, ...films];
  const categories: GalleryCategory[] = [...catalog.categories, FILMS].map(
    (category) => ({
      ...category,
      count: items.filter((item) => item.category === category.id).length,
    }),
  );
  return { items, categories };
}

/** Header search entries that open a gallery example. */
export const gallerySearch = () =>
  galleryData()
    .items.filter((item) => item.category !== FILMS.id)
    .map((item) => ({
      title: `${item.title} (gallery)`,
      href: `/gallery/#${item.id}`,
      description: item.summary,
      text: item.tags.join(" "),
    }));
