import Link from "next/link";
import { GitHubLogoIcon } from "@radix-ui/react-icons";
import Search from "./Search";
import MobileNav from "./MobileNav";
import { repo } from "@/lib/config";
import { version } from "../package.json";
export default function Header() {
  return (
    <header className="sticky top-0 z-30 h-(--header-height) border-b border-line bg-paper/95 backdrop-blur-sm">
      <div className="mx-auto flex h-full max-w-[1400px] items-center justify-between gap-2 px-4 sm:px-5 md:px-10">
        <Link
          href="/"
          className="flex min-w-0 items-center gap-2 text-lg font-semibold tracking-[-.035em] sm:gap-2.5 sm:text-xl"
        >
          <span className="brand-mark shrink-0" aria-hidden="true">
            <i />
            <i />
            <i />
          </span>
          ProteinMotion
          <span className="ml-1 hidden rounded border border-line px-1.5 py-1 font-mono text-[10px] font-normal tracking-normal text-muted lg:inline">
            v{version}
          </span>
        </Link>
        <nav
          aria-label="Main navigation"
          className="flex shrink-0 items-center gap-1 sm:gap-4 md:gap-7"
        >
          <Link
            href="/docs/getting-started/"
            className="hidden text-sm text-muted transition hover:text-ink sm:block"
          >
            Docs
          </Link>
          <Link
            href="/reference/"
            className="hidden text-sm text-muted transition hover:text-ink sm:block"
          >
            Reference
          </Link>
          <Link
            href="/gallery/"
            className="hidden min-h-11 items-center text-sm font-medium text-accent transition hover:text-ink min-[380px]:inline-flex max-sm:px-2"
          >
            Gallery
          </Link>
          <Search />
          <MobileNav />
          <a
            href={repo}
            aria-label="ProteinMotion on GitHub"
            className="hidden text-ink/80 transition hover:text-accent sm:block"
          >
            <GitHubLogoIcon className="h-5 w-5" />
          </a>
        </nav>
      </div>
    </header>
  );
}
