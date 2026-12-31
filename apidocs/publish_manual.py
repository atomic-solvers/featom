"""Add stable URLs and link previews to the rendered Doxygen reference."""

import json
import re
from html import escape, unescape
from pathlib import Path

BASE = "https://atomic-solvers.github.io/featom/"
ROOT = Path("html")
IMAGE = BASE + "og-card.png"
SOURCE = "https://github.com/atomic-solvers/featom"
DESCRIPTION = (
    "Solve the radial Schrodinger and Dirac equations with finite elements. "
    "Compare meshes, build the Fortran library and run the atomic structure tests."
)


def headings(page):
    """Give the Doxygen title precedence over Markdown section headings."""
    title = r'<div class="title">((?:(?!</?div\b).)+?)</div>'
    if not re.search(title, page, flags=re.S):
        return page
    page = re.sub(
        r"<(/?h)([1-5])(?=[ >])",
        lambda match: f"<{match[1]}{int(match[2]) + 1}",
        page,
    )
    return re.sub(title, r'<h1 class="title">\1</h1>', page, count=1, flags=re.S)


def metadata(title, url):
    name = title.removeprefix("featom: ")
    description = (
        DESCRIPTION if url == BASE else
        f"{name} in the featom Fortran reference for radial finite element calculations."
    )
    tags = [f'<link rel="canonical" href="{escape(url)}">']
    for namespace, fields in (
        ("name", {
            "description": description,
            "twitter:card": "summary_large_image",
            "twitter:title": title,
            "twitter:description": description,
            "twitter:image": IMAGE,
        }),
        ("property", {
            "og:site_name": "featom",
            "og:type": "website" if url == BASE else "article",
            "og:url": url,
            "og:title": title,
            "og:description": description,
            "og:image": IMAGE,
            "og:image:width": "1200",
            "og:image:height": "630",
            "og:image:alt": "featom radial finite elements for atomic structure calculations",
        }),
    ):
        for field, value in fields.items():
            tags.append(f'<meta {namespace}="{field}" content="{escape(value)}">')
    if url == BASE:
        software = {
            "@context": "https://schema.org",
            "@type": "SoftwareSourceCode",
            "name": "featom",
            "url": BASE,
            "description": DESCRIPTION,
            "codeRepository": SOURCE,
            "programmingLanguage": "Fortran",
            "image": IMAGE,
        }
        payload = json.dumps(software).replace("</", "<\\/")
        tags.append(f'<script type="application/ld+json">{payload}</script>')
    return "\n".join(tags)


def publish():
    locations = []
    for path in sorted(ROOT.rglob("*.html")):
        rel = path.relative_to(ROOT)
        if "search" in rel.parts:
            continue
        page = path.read_text(encoding="utf-8")
        # Doxygen writes search fragments alongside the full HTML documents.
        if "<title>" not in page or "</head>" not in page:
            continue
        name = rel.as_posix()
        url = BASE if name == "index.html" else BASE + name
        page = page.replace("<title>featom: featom: ", "<title>featom: ")
        page = re.sub(r"<html(?![^>]*\blang=)", '<html lang="en"', page, count=1)
        title = unescape(page.split("<title>", 1)[1].split("</title>", 1)[0]).strip()
        if not title:
            continue
        if 'rel="canonical"' in page:
            raise ValueError(f"Duplicate canonical link on {name}")
        page = headings(page).replace("</head>", metadata(title, url) + "\n</head>", 1)
        path.write_text(page, encoding="utf-8")
        locations.append(f"  <url><loc>{escape(url)}</loc></url>")
    if not (ROOT / "index.html").is_file() or len(locations) < 2:
        raise ValueError("Missing the manual or the Fortran reference")

    if not (ROOT / "og-card.png").is_file():
        raise ValueError("Missing the share image")
    (ROOT / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "\n".join(locations) + "\n</urlset>\n", encoding="utf-8",
    )
    (ROOT / "robots.txt").write_text(
        f"User-agent: *\nAllow: /\n\nSitemap: {BASE}sitemap.xml\n", encoding="utf-8",
    )
    (ROOT / "llms.txt").write_text(
        f"# featom\n\n> {DESCRIPTION}\n\n"
        f"- [Installation, accuracy and convergence examples]({BASE})\n"
        f"- [Fortran source and tests]({SOURCE})\n"
        f"- [Reference pages]({BASE}sitemap.xml)\n", encoding="utf-8",
    )


if __name__ == "__main__":
    publish()
