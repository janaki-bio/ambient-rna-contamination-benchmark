"""Check that every relative link, image and section link in the repository's markdown files resolves.

Usage (from the project root): python3 scripts/check_links.py
Exits 1 and lists the broken links if any are found.
"""
import glob
import os
import re
import sys


def slug(heading):
    heading = re.sub(r"`", "", heading)
    heading = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading).replace("*", "")
    heading = re.sub(r"[^\w\- ]", "", heading.strip().lower())
    return heading.replace(" ", "-")


files = [f for f in glob.glob("**/*.md", recursive=True) if not f.startswith(".git")]
anchors = {}
for f in files:
    seen, found = {}, set()
    text = open(f, encoding="utf-8").read()
    # Markdown headings, and HTML headings (used inside <summary> for fold-out sections)
    heads = re.findall(r"^#{1,6}\s+(.*)$|<h[1-6][^>]*>(.*?)</h[1-6]>", text, re.M)
    for h in (m or html for m, html in heads):
        b = slug(h)
        n = seen.get(b, 0)
        seen[b] = n + 1
        found.add(b if n == 0 else f"{b}-{n}")
    anchors[os.path.normpath(f)] = found

bad = []
for f in files:
    for m in re.finditer(r'\]\(([^)\s]+)\)|src="([^"]+)"', open(f, encoding="utf-8").read()):
        url = m.group(1) or m.group(2)
        if url.startswith(("http://", "https://", "mailto:")):
            continue
        path, _, frag = url.partition("#")
        target = os.path.normpath(os.path.join(os.path.dirname(f), path)) if path else os.path.normpath(f)
        if path and not os.path.exists(target):
            bad.append(f"{f}: {url} (missing file)")
        elif frag and target.endswith(".md") and frag not in anchors.get(target, set()):
            bad.append(f"{f}: {url} (missing section)")

print(f"{len(files)} markdown files checked, {len(bad)} broken links")
for b in bad:
    print("  " + b)
sys.exit(1 if bad else 0)
