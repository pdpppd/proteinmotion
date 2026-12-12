import type { Metadata } from "next";
import Link from "next/link";
import { notFound } from "next/navigation";
import {
  ArrowLeftIcon,
  ArrowRightIcon,
  ExternalLinkIcon,
} from "@radix-ui/react-icons";
import { guides, guideAliases } from "@/lib/config";
import { compile, readGuide, editLink } from "@/lib/content";
export const dynamicParams = false;
export function generateStaticParams() {
  return [
    ...guides.map((g) => ({ slug: g.slug })),
    ...Object.keys(guideAliases).map((slug) => ({ slug })),
  ];
}
export async function generateMetadata({
  params,
}: {
  params: Promise<{ slug: string }>;
}): Promise<Metadata> {
  const { slug: requestedSlug } = await params;
  const slug = guideAliases[requestedSlug] ?? requestedSlug;
  const guide = guides.find((g) => g.slug === slug);
  return {
    title: guide?.title,
    description: guide?.description,
    alternates: {
      canonical: `https://pdpppd.github.io/proteinmotion/docs/${slug}/`,
    },
  };
}
export default async function Guide({
  params,
}: {
  params: Promise<{ slug: string }>;
}) {
  const { slug: requestedSlug } = await params;
  const slug = guideAliases[requestedSlug] ?? requestedSlug;
  const index = guides.findIndex((g) => g.slug === slug);
  if (index < 0) notFound();
  const guide = guides[index];
  const { html, toc } = compile(readGuide(guide.file));
  const menu = (
    <nav aria-label="Documentation">
      <Link
        href="/reference/"
        className="mb-5 block rounded-md border border-line px-3 py-3 text-sm font-medium text-accent hover:bg-accent-soft"
      >
        Reference manual →
      </Link>
      {guides.map((g, i) => (
        <div key={g.slug}>
          {(i === 0 || g.group !== guides[i - 1].group) && (
            <p className="mb-2 mt-7 px-3 font-mono text-[10px] tracking-widest text-muted first:mt-0">
              {g.group}
            </p>
          )}
          <Link
            href={`/docs/${g.slug}/`}
            aria-current={slug === g.slug ? "page" : undefined}
            className={`my-0.5 block rounded-md px-3 py-3 text-sm transition lg:py-2 lg:text-[13px] ${slug === g.slug ? "bg-accent-soft font-medium text-accent" : "text-muted hover:bg-ink/5 hover:text-ink"}`}
          >
            {g.title}
          </Link>
        </div>
      ))}
    </nav>
  );
  return (
    <main
      id="main"
      className="mx-auto grid max-w-[1600px] grid-cols-1 gap-10 px-4 py-5 sm:px-5 sm:py-8 md:px-10 lg:grid-cols-[190px_minmax(0,1fr)] lg:gap-10 lg:py-12"
    >
      <aside className="hidden lg:block">
        <div className="sticky top-28 max-h-[calc(100dvh-140px)] overflow-y-auto pb-8">
          {menu}
        </div>
      </aside>
      <article className="min-w-0 wrap-anywhere">
        <details
          key={slug}
          className="mb-7 rounded-lg border border-line p-4 lg:hidden"
        >
          <summary className="cursor-pointer text-sm font-medium">
            Documentation · {guide.title}
          </summary>
          <div className="pt-4">{menu}</div>
        </details>
        <h1 className="text-3xl font-medium leading-tight sm:text-4xl tracking-[-.045em]">
          {guide.title}
        </h1>
        <p className="mt-4 border-b border-line pb-8 text-base leading-relaxed text-muted">
          {guide.description}
        </p>
        <details className="doc-toc mt-6 rounded-lg border border-line px-4 py-3">
          <summary className="text-sm text-muted">On this page</summary>
          <nav
            aria-label="On this page"
            className="mt-4 grid grid-cols-1 gap-3 text-sm sm:grid-cols-2"
          >
            {toc
              .filter((item) => item.depth <= 3)
              .map((item) => (
                <a
                  key={item.id}
                  href={`#${item.id}`}
                  className="text-accent hover:underline"
                >
                  {item.title}
                </a>
              ))}
          </nav>
        </details>
        <div
          className="prose-doc mt-8"
          dangerouslySetInnerHTML={{ __html: html }}
        />
        <a
          href={editLink(guide.file)}
          className="mt-12 inline-flex items-center gap-2 text-xs text-muted hover:text-accent"
        >
          View this page on GitHub <ExternalLinkIcon />
        </a>
        <div className="mt-8 grid grid-cols-2 gap-4 border-t border-line pt-6">
          {index > 0 ? (
            <Link href={`/docs/${guides[index - 1].slug}/`} className="text-sm">
              <span className="mb-2 flex items-center gap-2 text-xs text-muted">
                <ArrowLeftIcon /> Previous
              </span>
              {guides[index - 1].title}
            </Link>
          ) : (
            <span />
          )}
          {index < guides.length - 1 && (
            <Link
              href={`/docs/${guides[index + 1].slug}/`}
              className="text-right text-sm"
            >
              <span className="mb-2 flex items-center justify-end gap-2 text-xs text-muted">
                Next <ArrowRightIcon />
              </span>
              {guides[index + 1].title}
            </Link>
          )}
        </div>
      </article>
    </main>
  );
}
