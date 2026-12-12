"use client";

import Link from "next/link";
import { useEffect, useRef } from "react";
import { Cross2Icon, HamburgerMenuIcon } from "@radix-ui/react-icons";
import { repo } from "@/lib/config";

export default function MobileNav() {
  const menu = useRef<HTMLDetailsElement>(null);
  useEffect(() => {
    const panel = menu.current!;
    function dismiss(event: Event) {
      if (panel.open && !panel.contains(event.target as Node))
        panel.open = false;
    }
    document.addEventListener("pointerdown", dismiss);
    document.addEventListener("focusin", dismiss);
    return () => {
      document.removeEventListener("pointerdown", dismiss);
      document.removeEventListener("focusin", dismiss);
    };
  }, []);

  return (
    <details
      ref={menu}
      className="group sm:hidden"
      onKeyDown={(event) => {
        if (event.key === "Escape") {
          event.currentTarget.open = false;
          event.currentTarget.querySelector("summary")?.focus();
        }
      }}
    >
      <summary className="flex size-11 list-none items-center justify-center rounded-lg hover:bg-accent-soft [&::-webkit-details-marker]:hidden">
        <span className="sr-only">Navigation menu</span>
        <HamburgerMenuIcon className="size-5 group-open:hidden" />
        <Cross2Icon className="hidden size-5 group-open:block" />
      </summary>
      <div
        className="absolute inset-x-0 top-full grid max-h-[calc(100dvh-var(--header-height))] overflow-y-auto border-y border-line bg-paper px-5 py-2 text-base shadow-sm [&>a]:py-3"
        onClick={(event) => {
          if ((event.target as Element).closest("a"))
            menu.current!.open = false;
        }}
      >
        <Link href="/gallery/">Gallery</Link>
        <Link href="/docs/getting-started/">Documentation</Link>
        <Link href="/reference/">Reference</Link>
        <a href={repo}>GitHub</a>
      </div>
    </details>
  );
}
