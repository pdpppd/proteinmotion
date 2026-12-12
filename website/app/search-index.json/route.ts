import { searchData } from "@/lib/content";
import { referenceSearch } from "@/lib/reference";
import { gallerySearch } from "@/lib/gallery";

// Keep the full-text index out of every guide and reference page.
export const dynamic = "force-static";

export function GET() {
  return Response.json([
    ...searchData(),
    ...gallerySearch(),
    ...referenceSearch(),
  ]);
}
