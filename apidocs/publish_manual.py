"""Add stable URLs, link previews, and discovery endpoints to rendered Doxygen docs."""

import hashlib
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
SKILL_DESC = (
    "Navigate and use the featom Fortran finite-element radial Schrodinger "
    "and Dirac atomic solver API documentation."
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


def write_discovery():
    """Emit static discovery endpoints (.nojekyll, robots.txt, llms.txt, agent-skills)."""
    (ROOT / ".nojekyll").touch()
    (ROOT / "robots.txt").write_text(
        "User-agent: *\n"
        "Content-Signal: ai-train=yes, search=yes, ai-input=yes\n"
        "Allow: /\n\n"
        f"Sitemap: {BASE}sitemap.xml\n",
        encoding="utf-8",
    )
    (ROOT / "llms.txt").write_text(
        "# featom\n\n"
        "> Finite Element Solvers for Atomic Structure Calculations in Fortran.\n\n"
        "Implements high-order radial Schrodinger and Dirac finite element solvers\n"
        "for general potentials and meshes (uniform, exponential, or custom),\n"
        "including a squared-Hamiltonian Dirac formulation free of spurious states.\n\n"
        "## Documentation\n\n"
        f"- [API Reference]({BASE}index.html)\n"
        f"- [Modules]({BASE}namespaces.html)\n"
        f"- [Files]({BASE}files.html)\n"
        f"- [Sitemap]({BASE}sitemap.xml)\n\n"
        "## References\n\n"
        f"- [Source Repository]({SOURCE})\n"
        "- [CPC 2024 Article (DOI 10.1016/j.cpc.2023.109051)](https://doi.org/10.1016/j.cpc.2023.109051)\n"
        "- [Open Preprint](https://arxiv.org/abs/2307.05856)\n",
        encoding="utf-8",
    )
    skill_dir = ROOT / ".well-known" / "agent-skills" / "featom"
    skill_dir.mkdir(parents=True, exist_ok=True)
    skill_path = skill_dir / "SKILL.md"
    skill_path.write_text(
        "---\n"
        "name: featom\n"
        f"description: {SKILL_DESC}\n"
        "---\n\n"
        "# featom Documentation Skill\n\n"
        "Use this skill when inspecting Fortran modules, mesh routines, quadrature,\n"
        "or radial Schrodinger/Dirac solver APIs for `featom`.\n\n"
        "## Entry Points\n\n"
        f"- Site index: `{BASE}llms.txt`\n"
        f"- HTML API home: `{BASE}index.html`\n"
        f"- Modules list: `{BASE}namespaces.html`\n"
        f"- Source repository: `{SOURCE}`\n",
        encoding="utf-8",
    )
    digest = "sha256:" + hashlib.sha256(skill_path.read_bytes()).hexdigest()
    index = {
        "$schema": "https://schemas.agentskills.io/discovery/0.2.0/schema.json",
        "skills": [
            {
                "name": "featom",
                "type": "skill-md",
                "description": SKILL_DESC,
                "url": "/featom/.well-known/agent-skills/featom/SKILL.md",
                "digest": digest,
            }
        ],
    }
    (ROOT / ".well-known" / "agent-skills" / "index.json").write_text(
        json.dumps(index, indent=2) + "\n", encoding="utf-8"
    )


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
    write_discovery()


if __name__ == "__main__":
    publish()
