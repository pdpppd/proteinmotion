import Link from "next/link";
import { ArrowRightIcon } from "@radix-ui/react-icons";
import Video from "./Video";

export default function HeroPlayer() {
  return (
    <div>
      <Video
        file="gallery/cyclase-cinematic"
        title="Adenylyl cyclase with a surface cutaway and metal ion callouts"
        autoplay
      />
      <div className="mt-2 flex flex-wrap items-center justify-between gap-x-3 text-[13px] sm:mt-4 sm:text-xs text-muted">
        <span>Adenylyl cyclase · Cinematic · 20 s</span>
        <Link
          href="/gallery/#cyclase"
          className="inline-flex items-center gap-1.5 max-sm:min-h-11 font-medium text-accent"
        >
          View scene and code <ArrowRightIcon />
        </Link>
      </div>
    </div>
  );
}
