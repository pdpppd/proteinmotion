import fs from "node:fs";
import path from "node:path";

export type DocExample = {
  title: string;
  caption: string;
  source: string;
  scene: string;
  duration: number;
  fps: number;
  video: string;
  poster: string;
  code?: string;
  line?: number;
  video_sha256?: string;
};
const rendered: Record<string, DocExample> = JSON.parse(
  fs.readFileSync(
    path.join(process.cwd(), "public/media/docs/manifest.json"),
    "utf8",
  ),
);

export function docExample(id: string, code: string): DocExample {
  // Guide commands and excerpts use the same validated documentation media.
  if (id.startsWith("command-")) {
    const example = rendered[id.slice("command-".length)];
    if (!example || !code.includes(example.scene))
      throw new Error(`The guide command doesn't match scene ${id}`);
    return example;
  }
  const example = rendered[id];
  if (!example) throw new Error(`Unknown rendered example: ${id}`);
  if (example.code && example.code.trim() !== code.trim())
    throw new Error(
      `The ${id} snippet differs from its rendered source. Run scripts/render_docs_examples.py.`,
    );
  return example;
}
