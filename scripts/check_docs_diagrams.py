"""Check the generated HTML with the same Mermaid scripts as Pages."""

from pathlib import Path

from playwright.sync_api import sync_playwright

root = Path("docs/_build/html").resolve()
with sync_playwright() as playwright:
    browser = playwright.chromium.launch(channel="chrome")
    page = browser.new_page()
    page.goto((root / "cli_reference.html").as_uri())
    help_blocks = page.locator("pre").filter(has_text="Usage:").all_text_contents()
    if not help_blocks:
        raise RuntimeError("No generated CLI help found")
    for index, block in enumerate(help_blocks, start=1):
        for line in block.splitlines():
            if "…" in line and line.lstrip().startswith("│"):
                raise RuntimeError(f"Rich truncated CLI help block {index}: {line.strip()}")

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
