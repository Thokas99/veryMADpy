import inspect
from pathlib import Path

import verymadpy as vm


def test_documented_public_signatures_match_exports() -> None:
    api = Path(__file__).parents[1] / "docs" / "src" / "api.md"
    text = api.read_text(encoding="utf-8")
    block = text.split("<!-- api-signatures:start -->", 1)[1].split(
        "<!-- api-signatures:end -->", 1
    )[0]
    documented = [line for line in block.splitlines() if line.startswith("vm.")]

    expected = []
    for namespace, names in (
        (vm.pp, ("flag_mad_outliers", "filter", "summarize_mad", "mad_scale")),
        (vm.pl, ("violin", "raincloud", "outlier_summary", "qc_summary")),
    ):
        namespace_name = "pp" if namespace is vm.pp else "pl"
        for name in names:
            signature = inspect.signature(getattr(namespace, name))
            parameters = [
                parameter.replace(annotation=inspect.Parameter.empty)
                for parameter in signature.parameters.values()
            ]
            signature = signature.replace(
                parameters=parameters,
                return_annotation=inspect.Signature.empty,
            )
            expected.append(f"vm.{namespace_name}.{name}{signature}")

    assert documented == expected
