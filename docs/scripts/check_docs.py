"""Check mdBook links and execute marked Python tutorial examples."""

from __future__ import annotations

import os
import re
import tempfile
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "docs/src"
RUN_ORDER = (
    "quickstart.md",
    "guide/quality-control.md",
    "guide/sample-aware-qc.md",
    "guide/custom-metrics.md",
    "guide/diagnostics.md",
)
RUNNABLE = re.compile(r"<!-- docs-run -->\s*```python\s*\n(.*?)```", re.DOTALL)
LINK = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)|(?:href|src)=\"([^\"]+)\"")


def _without_fences(text: str) -> str:
    return re.sub(r"```.*?```", "", text, flags=re.DOTALL)


def _slug(value: str) -> str:
    value = re.sub(r"<[^>]+>", "", value)
    value = re.sub(r"[`*_~]", "", value)
    value = value.lower().strip()
    value = re.sub(r"[^\w\-\s]", "", value)
    value = re.sub(r"\s+", "-", value)
    return re.sub(r"-+", "-", value)


def _anchors(path: Path) -> set[str]:
    text = path.read_text(encoding="utf-8")
    anchors = set(re.findall(r"\bid=[\"']([^\"']+)[\"']", text))
    seen: dict[str, int] = {}
    for heading in re.findall(r"^#{1,6}\s+(.+?)\s*#*\s*$", text, re.MULTILINE):
        base = _slug(heading)
        count = seen.get(base, 0)
        anchors.add(base if count == 0 else f"{base}-{count}")
        seen[base] = count + 1
    return anchors


def check_links() -> int:
    pages = sorted(SRC.rglob("*.md"))
    errors = []
    summary = SRC / "SUMMARY.md"
    navigated = set()
    for source in pages:
        text = _without_fences(source.read_text(encoding="utf-8"))
        for image in re.findall(r"<img\b([^>]+)>", text, re.IGNORECASE):
            if not re.search(r"\balt=\"[^\"]*\"", image, re.IGNORECASE):
                errors.append(f"{source.relative_to(ROOT)}: HTML images must include alt text")
        for match in LINK.finditer(text):
            destination = (match.group(1) or match.group(2) or "").strip()
            if not destination or destination.startswith(
                ("http://", "https://", "mailto:", "tel:", "data:")
            ):
                continue
            parsed = urlsplit(destination)
            target = (
                (source.parent / unquote(parsed.path)).resolve()
                if parsed.path
                else source.resolve()
            )
            if not target.is_file() and target.suffix == ".html":
                target = target.with_suffix(".md")
            if not target.is_file():
                errors.append(f"{source.relative_to(ROOT)}: missing link target {destination}")
                continue
            if parsed.fragment and parsed.fragment not in _anchors(target):
                errors.append(f"{source.relative_to(ROOT)}: missing anchor {destination}")
            if source == summary:
                navigated.add(target)
    expected_pages = {
        path.resolve() for path in pages if path.name != "_version.md" and path != summary
    }
    missing_nav = expected_pages - navigated
    if missing_nav:
        errors.extend(
            f"SUMMARY.md: page is not in navigation: {path.relative_to(ROOT)}"
            for path in sorted(missing_nav)
        )
    if errors:
        raise SystemExit("Documentation link check failed:\n- " + "\n- ".join(errors))
    print(f"Checked links and navigation across {len(pages)} Markdown pages.")
    return len(pages)


def run_tutorials() -> int:
    os.environ.setdefault("MPLBACKEND", "Agg")
    examples = []
    counts = {}
    for relative in RUN_ORDER:
        path = SRC / relative
        if not path.exists():
            raise SystemExit(f"Missing tutorial page: {path.relative_to(ROOT)}")
        source = path.read_text(encoding="utf-8")
        matches = RUNNABLE.findall(source)
        counts[relative] = len(matches)
        examples.extend((path, code) for code in matches)
    missing = [relative for relative, count in counts.items() if count == 0]
    if missing:
        raise SystemExit("Tutorial pages without executed examples: " + ", ".join(missing))
    if not examples:
        raise SystemExit("No runnable documentation examples were marked.")
    namespace = {"__name__": "__main__"}
    old_directory = Path.cwd()
    with tempfile.TemporaryDirectory(prefix="verymadpy-docs-") as temporary:
        try:
            os.chdir(temporary)
            for index, (path, code) in enumerate(examples, 1):
                # Run curated, repository-authored examples to catch stale documentation.
                exec(compile(code, f"{path.relative_to(ROOT)}:{index}", "exec"), namespace)  # noqa: S102
                try:
                    import matplotlib.pyplot as plt

                    plt.close("all")
                except ImportError:
                    pass
        finally:
            os.chdir(old_directory)
    print(f"Executed {len(examples)} marked Python tutorial examples.")
    return len(examples)


if __name__ == "__main__":
    check_links()
    run_tutorials()
