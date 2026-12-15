"""Generate the API reference from public exports and docstrings."""

from __future__ import annotations

import argparse
import inspect
import json
import re
import sys
import types
from pathlib import Path
from typing import Union, get_args, get_origin

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # plot_examples sits beside this file

from plot_examples import CASES as GALLERY

import verymadpy as vm

EXPECTED = {
    "pp": ("flag_mad_outliers", "filter", "summarize_mad", "mad_scale"),
    "pl": ("qc_summary", "violin", "raincloud", "outlier_summary"),
}
REQUIRED_SECTIONS = {"Parameters", "Returns", "Raises", "Notes", "See Also", "Examples"}


def sections(doc: str) -> tuple[list[str], dict[str, list[str]]]:
    lines = inspect.cleandoc(doc).splitlines()
    starts = []
    for index in range(len(lines) - 1):
        if lines[index].strip() and re.fullmatch(r"-{3,}", lines[index + 1].strip()):
            starts.append((index, lines[index].strip()))
    if not starts:
        return lines, {}
    opening = lines[: starts[0][0]]
    result = {}
    for position, (index, name) in enumerate(starts):
        end = starts[position + 1][0] if position + 1 < len(starts) else len(lines)
        result[name] = lines[index + 2 : end]
    return opening, result


def parameter_docs(lines: list[str]) -> dict[str, str]:
    result: dict[str, str] = {}
    current: list[str] = []
    description: list[str] = []

    def save() -> None:
        if not current:
            return
        text = " ".join(part.strip() for part in description if part.strip())
        for name in current:
            result[name] = text

    for line in [*lines, ""]:
        if line and not line[0].isspace():
            save()
            current = [name.strip().strip("`") for name in line.split(",")]
            if len(current) != 1:
                raise ValueError(
                    "Document each public parameter separately in NumPy-style docstrings."
                )
            description = []
        elif current:
            description.append(line.strip())
    save()
    return result


def _type_name(annotation: object) -> str:
    if annotation is type(None):
        return "None"
    origin = get_origin(annotation)
    if origin in {Union, types.UnionType}:
        return " | ".join(_type_name(argument) for argument in get_args(annotation))
    if origin is not None:
        arguments = ", ".join(_type_name(argument) for argument in get_args(annotation))
        return f"{_type_name(origin)}[{arguments}]"
    if isinstance(annotation, type):
        if annotation.__module__ == "builtins":
            return annotation.__name__
        module = annotation.__module__
        if module.startswith(("anndata.", "numpy.", "pandas.")):
            module = module.split(".", 1)[0]
        elif module.startswith("matplotlib.axes."):
            module = "matplotlib.axes"
        elif module != "collections.abc":
            module = module.split(".", 1)[0]
        return f"{module}.{annotation.__qualname__}"
    return str(annotation).strip("'")


def _top_level_union(annotation: str) -> list[str]:
    parts = []
    depth = 0
    start = 0
    for index, character in enumerate(annotation):
        if character in "[(":
            depth += 1
        elif character in ")]":
            depth -= 1
        elif depth == 0 and annotation[index : index + 3] == " | ":
            parts.append(annotation[start:index])
            start = index + 3
    parts.append(annotation[start:])
    return parts


def _signature_text(namespace: str, name: str, signature: inspect.Signature) -> str:
    lines = [f"def {name}("]
    has_varargs = False
    keyword_marker = False
    for parameter in signature.parameters.values():
        if (
            parameter.kind is inspect.Parameter.KEYWORD_ONLY
            and not has_varargs
            and not keyword_marker
        ):
            lines.append("    *,")
            keyword_marker = True
        if parameter.kind is inspect.Parameter.POSITIONAL_ONLY:
            raise ValueError(f"{namespace}.{name} uses an unsupported positional-only parameter.")
        prefix = "**" if parameter.kind is inspect.Parameter.VAR_KEYWORD else ""
        if parameter.kind is inspect.Parameter.VAR_POSITIONAL:
            prefix = "*"
            has_varargs = True
            keyword_marker = True
        heading = f"    {prefix}{parameter.name}: "
        annotation = _type_name(parameter.annotation)
        suffix = ""
        if parameter.default is not inspect.Parameter.empty:
            default = parameter.default
            if isinstance(default, str):
                default_text = json.dumps(default)
            elif isinstance(default, tuple):
                default_text = "(" + ", ".join(
                    json.dumps(v) if isinstance(v, str) else repr(v) for v in default
                )
                default_text += "," if len(default) == 1 else ""
                default_text += ")"
            else:
                default_text = repr(default)
            suffix = f" = {default_text}"
        item = f"{heading}{annotation}{suffix},"
        if len(item) <= 100:
            lines.append(item)
        elif len(alternatives := _top_level_union(annotation)) > 1:
            lines.append(f"{heading}{alternatives[0]}")
            lines.extend(f"    | {alternative}" for alternative in alternatives[1:-1])
            lines.append(f"    | {alternatives[-1]}{suffix},")
        else:
            raise ValueError(f"{namespace}.{name} has a signature line that needs manual wrapping.")
    lines.append(f") -> {_type_name(signature.return_annotation)}: ...")
    return "\n".join(lines)


def _format_examples(lines: list[str]) -> str:
    output: list[str] = []
    code: list[str] = []

    def flush() -> None:
        if code:
            output.extend(["```python", *code, "```", ""])
            code.clear()

    for line in lines:
        stripped = line.strip()
        if stripped.startswith(">>> ") or (stripped.startswith("... ") and code):
            statement = stripped[4:]
            if (
                code
                and code[-1].startswith("import ")
                and not statement.startswith(("import ", "from "))
            ):
                code.append("")
            code.append(statement)
        else:
            flush()
            if stripped:
                output.append(stripped)
            elif output and output[-1] != "":
                output.append("")
    flush()
    return "\n".join(output).strip()


def _render_section(name: str, lines: list[str], namespace: str) -> str:
    if name == "Parameters":
        return ""
    if name == "Examples":
        body = _format_examples(lines)
    elif name == "See Also":
        entries = []
        current = None
        description = []
        for line in [*lines, ""]:
            if line and not line[0].isspace():
                if current:
                    entries.append((current, " ".join(x.strip() for x in description).strip()))
                current, description = line.strip(), []
            elif current:
                description.append(line.strip())
        if current:
            entries.append((current, " ".join(x.strip() for x in description).strip()))
        items = []
        for target, detail in entries:
            name_part = target.split(":", 1)[0].strip().strip("`")
            destination = None
            for candidate_namespace, names in EXPECTED.items():
                if name_part in names:
                    destination = f"../{candidate_namespace}/{name_part}.md"
                    break
            label = f"[{name_part}]({destination})" if destination else f"`{name_part}`"
            items.append(f"- {label}: {detail}" if detail else f"- {label}")
        body = "\n".join(items)
    else:
        body = _format_examples(lines)
        if name in {"Returns", "Raises"}:
            blocks = []
            current = None
            description = []
            for line in [*lines, ""]:
                if line and not line[0].isspace():
                    if current:
                        blocks.append((current, " ".join(x.strip() for x in description).strip()))
                    current, description = line.strip(), []
                elif current:
                    description.append(line.strip())
            if current:
                blocks.append((current, " ".join(x.strip() for x in description).strip()))
            if blocks:
                body = "\n\n".join(
                    f"**{title}**" + (f"\n\n{detail}" if detail else "") for title, detail in blocks
                )
    if not body:
        return ""
    return f"### {name}\n\n{body}\n"


def render_function(namespace: str, name: str, function) -> str:
    signature = inspect.signature(function)
    if any(p.annotation is inspect.Parameter.empty for p in signature.parameters.values()):
        raise ValueError(f"{namespace}.{name} has an undocumented type annotation.")
    if signature.return_annotation is inspect.Signature.empty:
        raise ValueError(f"{namespace}.{name} has no return annotation.")
    signature_doc = _signature_text(namespace, name, signature)
    compile(signature_doc, f"{namespace}.{name} signature", "exec")
    doc = inspect.getdoc(function)
    if not doc:
        raise ValueError(f"{namespace}.{name} has no docstring.")
    opening, parts = sections(doc)
    missing_sections = REQUIRED_SECTIONS - parts.keys()
    if missing_sections:
        raise ValueError(
            f"{namespace}.{name} is missing docstring sections: {sorted(missing_sections)}"
        )
    documented = parameter_docs(parts["Parameters"])
    expected_parameters = set(signature.parameters)
    if expected_parameters - documented.keys():
        raise ValueError(
            f"{namespace}.{name} is missing parameter documentation: "
            f"{sorted(expected_parameters - documented.keys())}"
        )
    if any(not documented[name] for name in expected_parameters):
        raise ValueError(f"{namespace}.{name} has a parameter with an empty description.")
    if documented.keys() - expected_parameters:
        raise ValueError(
            f"{namespace}.{name} documents unknown parameters: "
            f"{sorted(documented.keys() - expected_parameters)}"
        )

    summary = opening[0].strip() if opening else ""
    description = "\n".join(line.strip() for line in opening[1:]).strip()
    output = [f"# `vm.{namespace}.{name}`", "", summary, ""]
    if description:
        output.extend([description, ""])
    output.extend(["## Signature", "", "```python", signature_doc, "```", ""])
    output.extend(
        ["## Parameters", "", "| Name | Type | Default | Description |", "|---|---|---|---|"]
    )
    for parameter in signature.parameters.values():
        annotation = _type_name(parameter.annotation)
        default = (
            "required"
            if parameter.default is inspect.Parameter.empty
            else f"`{parameter.default!r}`"
        )
        detail = documented[parameter.name].replace("|", "\\|")
        output.append(f"| `{parameter.name}` | `{annotation}` | {default} | {detail} |")
    output.append("")
    for section in ("Returns", "Raises", "Notes", "See Also", "Examples"):
        rendered = _render_section(section, parts[section], namespace)
        if rendered:
            output.extend([rendered.rstrip(), ""])
    if namespace == "pl":
        output.extend(["## Gallery", ""])
        for stem, caption, snippet in GALLERY[name]:
            output.extend(
                [
                    caption,
                    "",
                    "```python",
                    snippet,
                    "```",
                    "",
                    f"![{caption}](../../assets/plots/{stem}.svg)",
                    "",
                ]
            )
    return "\n".join(output).rstrip() + "\n"


def generated_files() -> dict[Path, str]:
    files: dict[Path, str] = {}
    version = vm.__version__
    index = (ROOT / "docs/src/index.md").read_text(encoding="utf-8")
    files[ROOT / "docs/src/index.md"] = re.sub(
        r"^Version \S+$", f"Version {version}", index, flags=re.MULTILINE
    )
    files[ROOT / "docs/src/api.md"] = (
        "# API reference\n\n"
        "veryMADpy exposes a compact preprocessing and plotting API. "
        "Each function page is generated from its public Python signature and NumPy-style docstring.\n\n"
        "- [Preprocessing (`verymadpy.pp`)](api/pp.md)\n"
        "- [Plotting (`verymadpy.pl`)](api/pl.md)\n"
    )
    config_path = ROOT / "zensical.toml"
    config = config_path.read_text(encoding="utf-8")
    start, end = "# generated-api-nav:start", "# generated-api-nav:end"
    if config.count(start) != 1 or config.count(end) != 1:
        raise ValueError("zensical.toml must contain one generated API navigation region.")
    navigation = []
    for namespace, names in EXPECTED.items():
        title = "Preprocessing" if namespace == "pp" else "Plotting"
        pages = ",\n".join(f'      "api/{namespace}/{name}.md"' for name in names)
        navigation.append(
            f'    {{ "{title}" = [\n      {{ "Overview" = "api/{namespace}.md" }},\n{pages},\n    ] }},'
        )
    before, remainder = config.split(start)
    _, after = remainder.split(end)
    files[config_path] = before + start + "\n" + "\n".join(navigation) + "\n    " + end + after

    namespaces = {"pp": vm.pp, "pl": vm.pl}
    for namespace, names in EXPECTED.items():
        exported = set(getattr(namespaces[namespace], "__all__", ()))
        if exported != set(names):
            raise ValueError(
                f"Public {namespace} exports differ from the documented API: "
                f"expected {sorted(names)}, found {sorted(exported)}"
            )
        functions = {name: getattr(namespaces[namespace], name) for name in names}
        index = [
            "# Preprocessing (`verymadpy.pp`)"
            if namespace == "pp"
            else "# Plotting (`verymadpy.pl`)",
            "",
            "| Function | Description |",
            "|---|---|",
        ]
        for name, function in functions.items():
            short_description = (inspect.getdoc(function) or "").splitlines()[0]
            index.append(f"| [`{name}`]({namespace}/{name}.md) | {short_description} |")
            path = ROOT / f"docs/src/api/{namespace}/{name}.md"
            files[path] = render_function(namespace, name, function)
        files[ROOT / f"docs/src/api/{namespace}.md"] = "\n".join(index) + "\n"
    return files


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail if generated files are stale.")
    args = parser.parse_args()
    files = generated_files()
    expected = {path.resolve() for path in files}
    existing = {path.resolve() for path in (ROOT / "docs/src/api").rglob("*.md")}
    existing.add((ROOT / "docs/src/api.md").resolve())
    unexpected = existing - expected
    if unexpected:
        raise SystemExit(
            "Unexpected generated API files: " + ", ".join(str(p) for p in sorted(unexpected))
        )
    stale = [
        path
        for path, content in files.items()
        if not path.exists() or path.read_text(encoding="utf-8") != content
    ]
    if args.check:
        if stale:
            raise SystemExit(
                "Generated documentation is stale: "
                + ", ".join(str(p.relative_to(ROOT)) for p in stale)
            )
        print(f"Checked {len(files)} generated documentation files.")
        return 0
    for path, content in files.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
    print(f"Generated {len(files)} documentation files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
