import Link from "next/link";
export default function NotFound() {
  return (
    <main id="main" className="mx-auto max-w-3xl px-4 py-12 sm:px-5 sm:py-24">
      <h1 className="text-3xl font-medium tracking-tight sm:text-4xl">
        Page not found
      </h1>
      <p className="mt-5 text-muted">
        Browse the documentation or use search to find the API or example you
        need.
      </p>
      <Link className="button-primary mt-8" href="/docs/getting-started/">
        Open the documentation
      </Link>
    </main>
  );
}
