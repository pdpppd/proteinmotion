"use client";
import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  ArrowLeftIcon,
  ArrowRightIcon,
  Cross2Icon,
  DownloadIcon,
  ExternalLinkIcon,
  MagnifyingGlassIcon,
} from "@radix-ui/react-icons";
import Showcase, { ModeSwitch, Player } from "./GalleryPlayer";
import type { GalleryCategory, GalleryItem, Mode } from "@/lib/gallery";

const ALL = "all";
const seconds = (value: number) =>
  value >= 60
    ? `${Math.floor(value / 60)}:${String(Math.round(value % 60)).padStart(2, "0")}`
    : `${value.toFixed(value < 10 ? 1 : 0)} s`;

export default function GalleryBrowser({
  items,
  categories,
}: {
  items: GalleryItem[];
  categories: GalleryCategory[];
}) {
  const [category, setCategory] = useState(ALL);
  const [query, setQuery] = useState("");
  const [openId, setOpenId] = useState<string | null>(null);
  const search = useRef<HTMLInputElement>(null);
  const library = useRef<HTMLDivElement>(null);
  const [mode, setMode] = useState<Mode>("cinematic");
  const featured = items.filter((item) => item.variants);
  const titles = useMemo(
    () => Object.fromEntries(categories.map((c) => [c.id, c.title])),
    [categories],
  );
  const terms = query.toLowerCase().trim().split(/\s+/).filter(Boolean);
  const matching = useMemo(
    () =>
      items.filter((item) => terms.every((term) => item.search.includes(term))),
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [items, query],
  );
  const counts = useMemo(() => {
    const result: Record<string, number> = { [ALL]: matching.length };
    for (const item of matching)
      result[item.category] = (result[item.category] ?? 0) + 1;
    return result;
  }, [matching]);
  const visible =
    category === ALL
      ? matching
      : matching.filter((item) => item.category === category);
  const active = categories.find((c) => c.id === category);

  // Restore ?category= and #example from the URL, and follow back/forward.
  useEffect(() => {
    const sync = () => {
      const params = new URLSearchParams(window.location.search);
      const wanted = params.get("category");
      setCategory(
        wanted && categories.some((c) => c.id === wanted) ? wanted : ALL,
      );
      const hash = window.location.hash.slice(1);
      const id = items.some((i) => i.id === hash)
        ? hash
        : items.some((i) => i.id === `film-${hash}`)
          ? `film-${hash}`
          : null;
      setOpenId(id);
    };
    sync();
    window.addEventListener("popstate", sync);
    window.addEventListener("hashchange", sync);
    return () => {
      window.removeEventListener("popstate", sync);
      window.removeEventListener("hashchange", sync);
    };
  }, [items, categories]);

  const chooseCategory = (id: string) => {
    // A category link can be far down the unfiltered list.
    library.current?.scrollIntoView({ block: "start", behavior: "instant" });
    setCategory(id);
    const url = new URL(window.location.href);
    if (id === ALL) url.searchParams.delete("category");
    else url.searchParams.set("category", id);
    url.hash = "";
    window.history.replaceState(null, "", url);
  };
  const open = useCallback((id: string | null) => {
    setOpenId(id);
    const url = new URL(window.location.href);
    url.hash = id ?? "";
    // A gallery visit owns a single history entry, even after Next/Previous.
    // A shared link can open directly in a dialog without such an entry.
    if (id && !window.location.hash) {
      window.history.pushState({ sceneDialog: true }, "", url);
    } else if (!id && window.history.state?.sceneDialog) {
      window.history.back();
    } else {
      window.history.replaceState(
        { sceneDialog: !!id && !!window.history.state?.sceneDialog },
        "",
        url,
      );
    }
  }, []);

  // "/" focuses the search box unless the visitor is typing elsewhere.
  useEffect(() => {
    const handle = (event: KeyboardEvent) => {
      const target = event.target as HTMLElement;
      if (
        event.key === "/" &&
        !openId &&
        !/^(INPUT|TEXTAREA|SELECT)$/.test(target.tagName) &&
        !target.isContentEditable
      ) {
        event.preventDefault();
        search.current?.focus();
      }
    };
    window.addEventListener("keydown", handle);
    return () => window.removeEventListener("keydown", handle);
  }, [openId]);

  const sections =
    category === ALL && !terms.length
      ? categories
          .map((c) => ({
            category: c,
            items: visible.filter((item) => item.category === c.id),
          }))
          .filter((section) => section.items.length)
      : [{ category: active, items: visible }];
  const openIndex = visible.findIndex((item) => item.id === openId);
  const current = items.find((item) => item.id === openId) ?? null;
  const step = (offset: number) => {
    if (openIndex < 0) return;
    open(visible[(openIndex + offset + visible.length) % visible.length].id);
  };

  return (
    <>
      {featured.length > 0 && (
        <Showcase
          items={featured}
          open={open}
          suspended={!!current}
          mode={mode}
          change={setMode}
        />
      )}
      <div
        ref={library}
        className="z-20 -mx-4 border-b border-line bg-paper/95 px-4 py-3 backdrop-blur-sm sm:-mx-5 sm:px-5 md:-mx-10 md:px-10 lg:sticky lg:top-(--header-height) lg:py-4"
      >
        <div className="flex flex-wrap items-center gap-3">
          <h2 className="mr-auto text-2xl font-medium tracking-[-.04em] sm:text-3xl">
            Scene library
          </h2>
          <p className="text-xs text-muted" role="status" aria-live="polite">
            {visible.length} {visible.length === 1 ? "example" : "examples"}
          </p>
          <div className="grid w-full min-w-0 grid-cols-1 gap-2 sm:grid-cols-2 lg:max-w-[610px] lg:flex-1">
            <select
              aria-label="Gallery category"
              value={category}
              onChange={(e) => chooseCategory(e.target.value)}
              className="min-h-11 w-full min-w-0 rounded-lg border border-line bg-white px-2 text-base font-medium text-ink lg:text-sm"
            >
              {[{ id: ALL, title: "All categories" }, ...categories].map(
                (tab) => (
                  <option key={tab.id} value={tab.id}>
                    {tab.title} ({counts[tab.id] ?? 0})
                  </option>
                ),
              )}
            </select>
            <label className="relative flex min-w-0 items-center">
              <span className="sr-only">Search examples</span>
              <MagnifyingGlassIcon className="pointer-events-none absolute left-3 h-4 w-4 text-muted" />
              <input
                ref={search}
                type="search"
                value={query}
                onChange={(event) => setQuery(event.target.value)}
                placeholder="Feature, API or PDB ID"
                className="min-h-11 w-full min-w-0 rounded-lg border border-line bg-white py-2 pl-9 pr-3 text-base outline-none transition focus:border-accent sm:pr-9 lg:text-sm"
              />
              {!query && (
                <kbd className="pointer-events-none absolute right-3 hidden font-mono text-xs text-muted/70 sm:inline">
                  /
                </kbd>
              )}
            </label>
          </div>
        </div>
      </div>
      <div id="gallery-results" className="mt-8">
        {active && (
          <p className="mb-8 max-w-2xl text-sm leading-7 text-muted">
            {active.description}
          </p>
        )}
        {!visible.length && (
          <div className="wrap-anywhere rounded-xl border border-dashed border-line px-4 py-10 text-center">
            <p className="text-sm text-muted">
              No examples match “{query.trim()}”
              {category !== ALL ? ` in ${active?.title}` : ""}.
            </p>
            <div className="mt-4 flex flex-wrap justify-center gap-3">
              {category !== ALL && counts[ALL] > 0 && (
                <button
                  className="button-secondary py-2"
                  onClick={() => chooseCategory(ALL)}
                >
                  Search all categories
                </button>
              )}
              <button
                className="button-secondary py-2"
                onClick={() => setQuery("")}
              >
                Clear search
              </button>
            </div>
          </div>
        )}
        {sections.map(({ category: section, items: list }) => (
          <section
            key={section?.id ?? "results"}
            aria-label={section?.title ?? "Results"}
            className="mb-14"
          >
            {category === ALL && !terms.length && section && (
              <div className="mb-5 flex items-baseline justify-between gap-4 border-b border-line pb-3">
                <h2 className="text-xl font-medium tracking-tight">
                  {section.title}
                </h2>
                <button
                  onClick={() => chooseCategory(section.id)}
                  className="inline-flex min-h-11 shrink-0 items-center gap-1.5 text-[13px] font-medium text-accent"
                >
                  {section.count} examples <ArrowRightIcon />
                </button>
              </div>
            )}
            <ul className="grid grid-cols-1 gap-x-6 gap-y-9 sm:grid-cols-2 lg:grid-cols-3">
              {list.map((item) => (
                <li key={item.id} id={item.id} className="min-w-0 scroll-mt-48">
                  <Card
                    item={item}
                    label={
                      category === ALL && terms.length
                        ? titles[item.category]
                        : undefined
                    }
                    onOpen={() => open(item.id)}
                  />
                </li>
              ))}
            </ul>
          </section>
        ))}
      </div>

      {current && (
        <Detail
          mode={mode}
          change={setMode}
          item={current}
          category={titles[current.category]}
          position={
            openIndex >= 0 ? `${openIndex + 1} of ${visible.length}` : ""
          }
          onClose={() => open(null)}
          onStep={openIndex >= 0 && visible.length > 1 ? step : undefined}
        />
      )}
    </>
  );
}

function Card({
  item,
  label,
  onOpen,
}: {
  item: GalleryItem;
  label?: string;
  onOpen: () => void;
}) {
  const video = useRef<HTMLVideoElement>(null);
  const [preview, setPreview] = useState(false);
  const start = () => {
    if (window.matchMedia("(prefers-reduced-motion: reduce)").matches) return;
    if (!window.matchMedia("(hover: hover)").matches) return;
    setPreview(true);
    requestAnimationFrame(() => video.current?.play().catch(() => {}));
  };
  const stop = () => {
    video.current?.pause();
    setPreview(false);
  };
  return (
    <button
      type="button"
      onClick={onOpen}
      onMouseEnter={start}
      onMouseLeave={stop}
      onFocus={start}
      onBlur={stop}
      className="group block w-full text-left"
      aria-label={`${item.title}: open video and code`}
    >
      <div className="relative aspect-video overflow-hidden rounded-lg bg-[#0b1220] ring-1 ring-black/5 transition group-hover:ring-accent/40">
        {/* eslint-disable-next-line @next/next/no-img-element */}
        <img
          src={item.poster}
          alt=""
          loading="lazy"
          decoding="async"
          className="absolute inset-0 h-full w-full object-cover transition duration-500 group-hover:scale-[1.02]"
        />
        {preview && (
          <video
            ref={video}
            src={item.video}
            muted
            loop
            playsInline
            preload="auto"
            className="absolute inset-0 h-full w-full object-cover"
          />
        )}
        {item.variants && (
          <span className="absolute left-3 top-3 rounded bg-black/60 px-2 py-1 font-mono text-[10px] text-white">
            3 modes
          </span>
        )}
        <span className="absolute bottom-2.5 right-2.5 rounded bg-black/55 px-1.5 py-0.5 font-mono text-[10px] text-white/90 backdrop-blur-sm">
          {seconds(item.duration)}
        </span>
      </div>
      <div className="mt-3 flex flex-wrap items-start justify-between gap-x-3 gap-y-1">
        <h3 className="text-[17px] font-medium leading-snug tracking-tight group-hover:text-accent">
          {item.title}
        </h3>
        {item.pdb && (
          <span className="mt-0.5 font-mono text-xs text-muted wrap-anywhere">
            {item.pdb}
          </span>
        )}
      </div>
      {label && (
        <p className="mt-1 text-[11px] font-medium uppercase tracking-wide text-accent/80">
          {label}
        </p>
      )}
      <p className="mt-1.5 text-sm leading-6 text-muted sm:line-clamp-2">
        {item.summary}
      </p>
    </button>
  );
}

function Detail({
  mode,
  change,
  item,
  category,
  position,
  onClose,
  onStep,
}: {
  item: GalleryItem;
  category: string;
  position: string;
  mode: Mode;
  change: (mode: Mode) => void;
  onClose: () => void;
  onStep?: (offset: number) => void;
}) {
  const dialog = useRef<HTMLDialogElement>(null);
  const clip = item.variants?.[mode];
  useEffect(() => {
    const element = dialog.current;
    if (element && !element.open) {
      element.showModal();
      element.focus(); // Arrow keys step through examples; no control starts focused.
    }
  }, []);
  useEffect(() => {
    const handle = (event: KeyboardEvent) => {
      const target = event.target as HTMLElement;
      if (target.tagName === "VIDEO" || !onStep) return;
      if (event.key === "ArrowRight") onStep(1);
      if (event.key === "ArrowLeft") onStep(-1);
    };
    window.addEventListener("keydown", handle);
    return () => window.removeEventListener("keydown", handle);
  }, [onStep]);
  return (
    <dialog
      ref={dialog}
      aria-labelledby="gallery-detail-title"
      onClose={onClose}
      onClick={(event) => {
        if (event.target === event.currentTarget) dialog.current?.close();
      }}
      tabIndex={-1}
      className="gallery-dialog outline-none"
    >
      <div className="flex shrink-0 items-center justify-between gap-2 border-b border-line px-3 py-1 sm:px-5 sm:py-2">
        <p className="min-w-0 text-xs leading-5 text-muted wrap-anywhere">
          <span className="block font-medium text-accent sm:inline">
            {category}
          </span>
          {position && (
            <span>
              <span className="hidden sm:inline"> · </span>
              {position}
            </span>
          )}
        </p>
        <div className="flex items-center gap-1">
          {onStep && (
            <>
              <button
                onClick={() => onStep(-1)}
                className="flex size-11 items-center justify-center rounded hover:bg-paper active:bg-accent-soft"
                aria-label="Previous example"
              >
                <ArrowLeftIcon />
              </button>
              <button
                onClick={() => onStep(1)}
                className="flex size-11 items-center justify-center rounded hover:bg-paper active:bg-accent-soft"
                aria-label="Next example"
              >
                <ArrowRightIcon />
              </button>
            </>
          )}
          <button
            onClick={() => dialog.current?.close()}
            className="flex size-11 items-center justify-center rounded hover:bg-paper active:bg-accent-soft"
            aria-label="Close"
          >
            <Cross2Icon />
          </button>
        </div>
      </div>
      <div
        key={item.id}
        className="grid min-h-0 flex-1 grid-cols-1 content-start overflow-y-auto overscroll-contain lg:content-stretch lg:grid-cols-[minmax(0,1.25fr)_minmax(0,1fr)] lg:overflow-hidden"
      >
        <div className="min-w-0 p-4 sm:p-5 lg:overflow-y-auto">
          <div className="overflow-hidden rounded-lg">
            <Player key={item.id} item={item} mode={mode} />
          </div>
          {clip && (
            <div className="mt-3 flex flex-wrap items-center justify-between gap-2">
              <ModeSwitch value={mode} change={change} />
              <span className="font-mono text-[11px] text-muted">
                {clip.height}p · {clip.render_seconds.toFixed(2)} s export
              </span>
            </div>
          )}
          <h2
            id="gallery-detail-title"
            className="mt-5 text-2xl font-medium tracking-[-.025em]"
          >
            {item.title}
          </h2>
          <p className="mt-2 max-w-2xl text-sm leading-7 text-muted">
            {item.summary}
          </p>
          <div className="mt-4 flex flex-wrap gap-1.5">
            {item.tags.map((tag) => (
              <span
                key={tag}
                className="wrap-anywhere rounded border border-line bg-paper px-1.5 py-0.5 font-mono text-[11px] text-muted"
              >
                {tag}
              </span>
            ))}
          </div>
          <div className="mt-4 flex flex-wrap items-center gap-x-4 gap-y-1 text-[13px] [&>a]:min-h-11">
            <a
              href={item.sourceUrl}
              className="inline-flex items-center gap-1.5 font-medium text-accent"
            >
              View source <ExternalLinkIcon />
            </a>
            <a
              href={clip?.video ?? item.video}
              download
              className="inline-flex items-center gap-1.5 text-muted hover:text-ink"
            >
              <DownloadIcon /> Download MP4
            </a>
            <span className="font-mono text-[10px] text-muted">
              {item.pdb && `${item.pdb} · `}
              {seconds(item.duration)}
              {item.fps ? " · " + (clip?.fps ?? item.fps) + " fps" : ""}
            </span>
          </div>
        </div>
        <div className="min-w-0 border-t border-line bg-paper/60 p-4 sm:p-5 lg:overflow-y-auto lg:border-l lg:border-t-0">
          <p className="example-label">
            Render <span>From a source checkout</span>
          </p>
          <div
            className="mb-5"
            dangerouslySetInnerHTML={{
              __html: clip?.commandHTML ?? item.commandHTML,
            }}
          />
          {item.codeHTML && (
            <>
              <p className="example-label">
                Scene{" "}
                {item.script && (
                  <a
                    href={item.script}
                    download
                    className="inline-flex min-h-11 items-center gap-1 text-accent"
                  >
                    <DownloadIcon /> Download Python
                  </a>
                )}
              </p>
              <div
                className="gallery-code"
                dangerouslySetInnerHTML={{ __html: item.codeHTML }}
              />
            </>
          )}
        </div>
      </div>
    </dialog>
  );
}
