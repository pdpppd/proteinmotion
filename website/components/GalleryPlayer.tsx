"use client";
import { useEffect, useRef, useState } from "react";
import { ArrowRightIcon, CodeIcon } from "@radix-ui/react-icons";
import type { GalleryItem, Mode } from "@/lib/gallery";

const modes: Mode[] = ["preview", "base", "cinematic"];
const descriptions = {
  preview: "A low-resolution draft for checking timing and framing.",
  base: "Smooth edges and studio lighting for fast exports.",
  cinematic: "Ray-traced light, soft shadows and lens focus.",
};

export function ModeSwitch({
  value,
  change,
}: {
  value: Mode;
  change: (mode: Mode) => void;
}) {
  return (
    <div
      role="group"
      aria-label="Render mode"
      className="flex gap-0.5 rounded-lg border border-current/15 bg-current/5 p-1 text-sm"
    >
      {modes.map((mode) => (
        <button
          key={mode}
          type="button"
          aria-pressed={value === mode}
          onClick={() => change(mode)}
          className="flex-1 rounded-md px-2.5 py-2 text-[13px] font-medium capitalize opacity-75 hover:opacity-100 aria-pressed:bg-[#adf0ce] aria-pressed:text-[#123226] aria-pressed:opacity-100"
        >
          {mode}
        </button>
      ))}
    </div>
  );
}

/** Preserve the playhead and pause state when the user changes render mode. */
export function Player({
  item,
  mode,
  suspended = false,
}: {
  item: GalleryItem;
  mode: Mode;
  suspended?: boolean;
}) {
  const ref = useRef<HTMLVideoElement>(null);
  const clip = item.variants?.[mode] ?? item;
  const [failed, setFailed] = useState(false);
  const position = useRef(0);
  const paused = useRef(false);
  useEffect(() => {
    const video = ref.current!;
    const reduced = window.matchMedia("(prefers-reduced-motion: reduce)");
    let visible = false;
    let active = true;
    const update = () => {
      if (!visible || suspended || reduced.matches || document.hidden)
        video.pause();
      else if (!paused.current) video.play().catch(() => {});
    };
    const ready = () => {
      if (position.current > 0)
        video.currentTime = Math.min(position.current, video.duration);
      update();
    };
    const observer = new IntersectionObserver(
      ([entry]) => {
        visible = entry.isIntersecting;
        update();
      },
      { threshold: 0.2 },
    );
    const onPause = () => {
      if (
        active &&
        visible &&
        !document.hidden &&
        !suspended &&
        !reduced.matches
      )
        paused.current = true;
    };
    const onPlay = () => {
      paused.current = false;
    };
    video.addEventListener("pause", onPause);
    video.addEventListener("play", onPlay);
    video.addEventListener("loadedmetadata", ready);
    if (video.readyState >= 1) ready();
    observer.observe(video);
    reduced.addEventListener("change", update);
    document.addEventListener("visibilitychange", update);
    return () => {
      active = false;
      observer.disconnect();
      reduced.removeEventListener("change", update);
      document.removeEventListener("visibilitychange", update);
      video.removeEventListener("pause", onPause);
      video.removeEventListener("play", onPlay);
      video.removeEventListener("loadedmetadata", ready);
      if (video.readyState >= 1) position.current = video.currentTime;
      video.pause();
    };
  }, [clip.video, suspended]);
  return (
    <div className="relative aspect-video w-full overflow-hidden bg-[#070d18]">
      <video
        ref={ref}
        key={clip.video}
        controls
        playsInline
        muted
        loop
        preload="metadata"
        aria-label={item.variants ? item.title + " in " + mode : item.title}
        src={clip.video}
        poster={clip.poster}
        className="h-full w-full"
        onError={() => setFailed(true)}
        onLoadedData={() => setFailed(false)}
      />
      {failed && (
        <a
          href={clip.video}
          className="absolute left-4 top-4 rounded bg-black/80 p-3 text-sm text-white underline"
        >
          Open the MP4 directly
        </a>
      )}
    </div>
  );
}

export default function Showcase({
  items,
  open,
  suspended,
  mode,
  change,
}: {
  items: GalleryItem[];
  open: (id: string) => void;
  suspended: boolean;
  mode: Mode;
  change: (mode: Mode) => void;
}) {
  const [index, setIndex] = useState(0);
  const item = items[index];
  const clip = item.variants![mode]!;
  return (
    <section
      aria-label="Compare the three render modes"
      className="mb-10 overflow-hidden rounded-2xl bg-[#0d1b20] text-white"
    >
      <div className="grid items-center lg:grid-cols-[minmax(0,2.2fr)_minmax(322px,1fr)]">
        <Player key={item.id} item={item} mode={mode} suspended={suspended} />
        <div className="flex min-w-0 flex-col gap-5 px-5 py-6 sm:px-8 lg:gap-4 lg:px-7 xl:gap-6 xl:px-9">
          <div aria-live="polite">
            <p className="font-mono text-[11px] uppercase tracking-[.1em] text-[#a2e7c3]">
              PDB {item.pdb} <span className="mx-2 text-white/35">/</span>{" "}
              {item.duration} sec
            </p>
            <h2 className="mt-3 text-[28px] font-medium leading-[1.08] tracking-[-.04em] xl:text-[34px]">
              {item.title}
            </h2>
            <p className="mt-3 max-w-xl text-sm leading-relaxed text-white/75">
              {item.summary}
            </p>
          </div>
          <div className="max-w-md">
            <ModeSwitch value={mode} change={change} />
            <div aria-live="polite">
              <p className="mt-3 text-[13px] text-white/80">
                {descriptions[mode]}
              </p>
              <p className="mt-2 font-mono text-[11px] leading-5 text-white/60">
                {clip.width} × {clip.height} · {clip.fps} fps
                <br />
                {clip.render_seconds.toFixed(2)} s export · {clip.device}
              </p>
            </div>
          </div>
          <button
            type="button"
            onClick={() => open(item.id)}
            className="inline-flex w-fit items-center gap-2 text-sm font-medium text-[#adf0ce] hover:underline"
          >
            <CodeIcon className="size-4" /> View scene and code{" "}
            <ArrowRightIcon />
          </button>
        </div>
      </div>
      <div className="grid grid-cols-3 gap-2 border-t border-white/10 p-3 sm:grid-cols-6 sm:gap-3 sm:p-4">
        {items.map((film, i) => (
          <button
            type="button"
            key={film.id}
            onClick={() => setIndex(i)}
            aria-pressed={i === index}
            aria-label={"Watch " + film.title}
            className="group relative aspect-video overflow-hidden rounded-md border-2 border-transparent text-left opacity-65 transition hover:opacity-100 aria-pressed:border-[#a2e7c3] aria-pressed:opacity-100"
          >
            <img
              className="absolute inset-0 size-full object-cover"
              src={film.poster}
              alt=""
            />
            <span className="absolute inset-x-0 bottom-0 hidden bg-gradient-to-t from-black/90 to-transparent px-2 pb-1.5 pt-6 text-[11px] font-medium lg:block">
              {film.title}
            </span>
          </button>
        ))}
      </div>
    </section>
  );
}
