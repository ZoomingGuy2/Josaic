"""Part of the MkDocs build: let the pictures follow the light/dark switch of the manual.

The pages hold <picture> elements, which GitHub shows as they are. They follow the setting of the system, but the manual
has its own switch. Here each one becomes two Markdown images, and the theme hides the one that doesn't fit.
"""

import re
from html import unescape

PICTURE = re.compile(r'<picture>\s*<source media="\(prefers-color-scheme: dark\)" srcset="([^"]+)">\s*'
                     r'<img class="([^"]+)" src="([^"]+)" alt="([^"]*)"[^>]*>\s*</picture>')


def images(match: re.Match[str]) -> str:
    dark, classes, light, text = match.groups()
    attributes = " ".join(f".{name}" for name in classes.split()) + " loading=lazy"
    return "\n".join(f"![{unescape(text)}]({source}#only-{scheme}){{ {attributes} }}"
                     for source, scheme in ((light, "light"), (dark, "dark")))


def on_page_markdown(markdown: str, page, **_) -> str:
    result = PICTURE.sub(images, markdown)
    if "<picture>" in result:
        raise ValueError(f"{page.file.src_path}: write <picture> like the others, with a dark source, a class and a text")
    return result
