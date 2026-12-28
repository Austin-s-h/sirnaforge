"""Check the generated HTML with the same Mermaid scripts as Pages."""

from pathlib import Path

from playwright.sync_api import sync_playwright

root = Path("docs/_build/html").resolve()
with sync_playwright() as playwright:
    browser = playwright.chromium.launch(channel="chrome")
    page = browser.new_page()
    total = 0
    for path in sorted(root.rglob("*.html")):
        if "mermaid" not in path.read_text(encoding="utf-8"):
            continue
        print(f"Checking {path.relative_to(root)}", flush=True)
        page.goto(path.as_uri())
        diagrams = page.locator(".mermaid")
        for diagram in diagrams.all():
            diagram.locator("svg").first.wait_for(state="attached", timeout=15000)
            if diagram.locator(".error-icon, .error-text").count() or "Syntax error" in diagram.inner_text():
                raise RuntimeError(f"Mermaid failed in {path}")
            total += 1
    browser.close()
    if not total:
        raise RuntimeError("No Mermaid diagrams found in generated documentation")
    print(f"Rendered {total} diagrams")
