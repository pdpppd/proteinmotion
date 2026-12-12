"use client";
import { useEffect, useRef, useState } from "react";
import { asset } from "@/lib/config";
import Link from "next/link";
import {
  Cross2Icon,
  MagnifyingGlassIcon,
  ArrowRightIcon,
} from "@radix-ui/react-icons";
type Item = { title: string; href: string; description: string; text: string };
export default function Search() {
  const [items, setItems] = useState<Item[]>([]);
  const [failed, setFailed] = useState(false);
  const [requested, setRequested] = useState(false);
  useEffect(() => {
    if (!requested || items.length) return;
    const controller = new AbortController();
    fetch(asset("search-index.json"), { signal: controller.signal })
      .then((response) => {
        if (!response.ok) throw new Error(response.statusText);
        return response.json();
      })
      .then(setItems)
      .catch(() => {
        if (!controller.signal.aborted) setFailed(true);
      });
    return () => controller.abort();
  }, [requested, items.length]);
  const modal = useRef<HTMLDialogElement>(null);
  // The software keyboard can shrink the visual viewport without changing dvh.
  useEffect(() => {
    const viewport = window.visualViewport;
    const dialog = modal.current;
    if (!requested || !viewport || !dialog) return;
    const resize = () => {
      dialog.style.setProperty("--search-height", viewport.height + "px");
      dialog.style.setProperty("--search-offset", viewport.offsetTop + "px");
    };
    resize();
    viewport.addEventListener("resize", resize);
    viewport.addEventListener("scroll", resize);
    return () => {
      viewport.removeEventListener("resize", resize);
      viewport.removeEventListener("scroll", resize);
      dialog.style.removeProperty("--search-height");
      dialog.style.removeProperty("--search-offset");
    };
  }, [requested]);
  const [query, setQuery] = useState("");
  const open = () => {
    setQuery("");
    setRequested(true);
    modal.current?.showModal();
  };
  const close = () => modal.current?.close();
  useEffect(() => {
    const handle = (event: KeyboardEvent) => {
      if ((event.metaKey || event.ctrlKey) && event.key.toLowerCase() === "k") {
        event.preventDefault();
        open();
      }
    };
    window.addEventListener("keydown", handle);
    return () => window.removeEventListener("keydown", handle);
  }, []);
  const terms = query.toLowerCase().trim().split(/\s+/).filter(Boolean);
  const results = items
    .filter((item) =>
      terms.every((term) =>
        (item.title + " " + item.description + " " + item.text)
          .toLowerCase()
          .includes(term),
      ),
    )
    .sort((a, b) => {
      const needle = query.toLowerCase().trim();
      const score = (title: string) => {
        const value = title.toLowerCase();
        return value === needle
          ? 3
          : value.startsWith(needle)
            ? 2
            : value.includes(needle)
              ? 1
              : 0;
      };
      return terms.length ? score(b.title) - score(a.title) : 0;
    })
    .slice(0, 12);
  return (
    <>
      <button
        className="flex size-11 items-center justify-center gap-2 rounded-lg text-sm text-ink sm:h-auto sm:w-auto sm:border sm:border-line sm:bg-white sm:px-3 sm:py-2 sm:text-muted transition hover:border-ink/30 active:scale-[.98]"
        onClick={open}
        aria-label="Search documentation"
      >
        <MagnifyingGlassIcon className="size-5 sm:size-4" />
        <span className="hidden sm:inline">Search docs</span>
        <kbd className="ml-5 hidden font-mono text-xs text-muted/70 md:inline">
          ⌘ K
        </kbd>
      </button>
      <dialog
        ref={modal}
        onClose={() => {
          setFailed(false);
          setRequested(false);
        }}
        aria-labelledby="search-title"
        className="search-dialog"
        onClick={(e) => {
          if (e.target === e.currentTarget) close();
        }}
      >
        <div className="shrink-0 border-b border-line px-4 pb-3 pt-1 sm:p-5">
          <div className="mb-1 flex items-center justify-between sm:mb-3">
            <h2 id="search-title" className="font-semibold">
              Search documentation
            </h2>
            <button
              onClick={close}
              className="-mr-2 flex size-11 items-center justify-center rounded hover:bg-paper"
              aria-label="Close search"
            >
              <Cross2Icon />
            </button>
          </div>
          <label htmlFor="docs-search" className="sr-only">
            Search by concept or API name
          </label>
          <input
            id="docs-search"
            autoFocus
            value={query}
            onChange={(e) => setQuery(e.target.value)}
            placeholder="Search guides and API…"
            className="w-full rounded-lg border border-line bg-paper px-4 py-3 text-base outline-none focus:border-accent"
          />
        </div>
        <div className="min-h-0 max-h-[60dvh] overflow-y-auto overscroll-contain p-2">
          <p className="px-3 py-2 text-xs text-muted" role="status">
            {failed
              ? "Search could not load. Reopen the dialog to retry."
              : !items.length
                ? "Loading search…"
                : terms.length
                  ? `${results.length} matching pages`
                  : "Browse the documentation"}
          </p>
          {!items.length ? null : results.length ? (
            results.map((item) => (
              <Link
                onClick={close}
                key={item.href}
                href={item.href}
                className="group flex items-center justify-between rounded-lg wrap-anywhere px-3 py-3 hover:bg-paper focus:bg-paper"
              >
                <div>
                  <div className="text-sm font-semibold">{item.title}</div>
                  <p className="mt-1 text-sm leading-relaxed text-muted">
                    {item.description}
                  </p>
                </div>
                <ArrowRightIcon className="ml-4 shrink-0 text-muted group-hover:text-accent" />
              </Link>
            ))
          ) : (
            <div className="px-3 py-8 wrap-anywhere">
              <p className="font-medium">No matching pages</p>
              <p className="mt-2 text-sm text-muted">
                Try an API name such as “Focus”, or a broader term such as
                “animation”.
              </p>
            </div>
          )}
        </div>
      </dialog>
    </>
  );
}
