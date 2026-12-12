import type { Metadata } from "next";
import Link from "next/link";
import { ArrowRightIcon } from "@radix-ui/react-icons";
import GalleryBrowser from "@/components/GalleryBrowser";
import { galleryData } from "@/lib/gallery";

export const metadata: Metadata = {
  title: "Molecular film gallery",
  description:
    "Compare Preview, Base and Cinematic on the same molecular scenes. Explore camera moves, cutaways, trajectories, annotations and the Python code behind each movie.",
};

export default function Gallery() {
  const { items, categories } = galleryData();
  return (
    <main
      id="main"
      className="mx-auto max-w-[1400px] px-5 pb-12 pt-8 md:px-10 md:pt-12"
    >
      <div className="mb-7 flex flex-wrap items-end justify-between gap-4">
        <div>
          <h1 className="text-4xl font-medium tracking-[-.05em] md:text-5xl">
            Molecular film gallery
          </h1>
          <p className="mt-3 text-[15px] text-muted">
            Choose a scene, then switch render modes at the same moment in the
            film.
          </p>
        </div>
        <Link
          href="/docs/getting-started/#install-the-rust-renderer"
          className="inline-flex items-center gap-1.5 text-sm font-medium text-accent"
        >
          Run the examples <ArrowRightIcon />
        </Link>
      </div>
      <GalleryBrowser items={items} categories={categories} />
      <p className="max-w-3xl text-sm leading-6 text-muted">
        Morphs interpolate between measured structures. Threading and cutaways
        change the view. These animations do not simulate molecular dynamics.
        Export times include frame rendering and encoding after scene setup.
      </p>
    </main>
  );
}
