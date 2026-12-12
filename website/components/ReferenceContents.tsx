"use client";
import { useRef } from "react";

export default function ReferenceContents({
  items,
}: {
  items: { id: string; title: string }[];
}) {
  const panel = useRef<HTMLDetailsElement>(null);
  return (
    <details
      ref={panel}
      className="sticky top-[calc(var(--header-height)+0.5rem)] [@media(max-height:32rem)]:static z-20 mb-7 rounded-lg border border-line bg-paper px-4 py-3 shadow-sm"
    >
      <summary className="text-sm text-muted">On this page</summary>
      <nav
        aria-label="On this page"
        className="mt-4 grid max-h-[50dvh] grid-cols-1 gap-3 overflow-y-auto overscroll-contain text-sm sm:grid-cols-3 sm:text-xs"
      >
        {items.map((item) => (
          <a
            key={item.id}
            className="wrap-anywhere text-accent"
            href={`#${item.id}`}
            onClick={() => {
              if (panel.current) panel.current.open = false;
            }}
          >
            {item.title}
          </a>
        ))}
      </nav>
    </details>
  );
}
