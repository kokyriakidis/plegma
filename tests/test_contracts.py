"""Contract tests for plegma (python3 -I tests/test_contracts.py; standard library).

Checks:
- Key public API exports in plegma/__init__.mojo are mentioned in README.md.
- Every CLI flag parsed in cli/options.mojo is documented in cli/options.mojo's USAGE help text.
- Every function declared in capi/plegma.h is exported/implemented in capi/plegma_capi.mojo.
"""

from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]

KEY_README_APIS = (
    "consensus",
    "clustered_consensus",
    "phased_consensus",
    "poa",
    "on_reference",
    "HomopolymerModel",
)


class ContractsTest(unittest.TestCase):
    def test_init_exports_consistent_with_readme(self):
        init_text = (ROOT / "plegma" / "__init__.mojo").read_text()
        readme_text = (ROOT / "README.md").read_text()

        # Verify each key API is actually exported (imported in __init__.mojo) and mentioned in README.md
        exported = set(re.findall(r"\bfrom \.\w+ import \((.*?)\)", init_text, flags=re.S))
        exported_names = set()
        for block in exported:
            exported_names.update(re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\b", block))
        for m in re.finditer(r"^from \.\w+ import ([^\n(]+)$", init_text, flags=re.M):
            exported_names.update(re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\b", m.group(1)))

        for api in KEY_README_APIS:
            with self.subTest(api=api):
                self.assertIn(api, exported_names, f"{api} not exported by plegma/__init__.mojo")
                self.assertIn(api, readme_text, f"{api} not mentioned in README.md")

    def test_cli_parsed_flags_documented_in_usage(self):
        options_text = (ROOT / "cli" / "options.mojo").read_text()
        usage_match = re.search(r'comptime USAGE = """(.*?)"""', options_text, flags=re.S)
        self.assertIsNotNone(usage_match, "USAGE string not found in cli/options.mojo")
        usage = usage_match.group(1)

        # Find all `case "-x"` or `case "--flag"` in parse()
        parsed_flags = set(re.findall(r'case "(-[A-Za-z0-9-]+)"', options_text))
        self.assertGreater(len(parsed_flags), 15, f"unexpectedly few parsed flags: {parsed_flags}")

        # Find all documented flags in USAGE lines like "    -m INT" or "    --batch INT"
        documented_flags = set(re.findall(r"^\s+(-{1,2}[A-Za-z0-9-]+)\b", usage, flags=re.M))
        undocumented = sorted(parsed_flags - documented_flags)
        self.assertEqual(undocumented, [], f"CLI flags parsed but missing from USAGE: {undocumented}")

    def test_capi_header_functions_implemented_in_mojo(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text()
        mojo_text = (ROOT / "capi" / "plegma_capi.mojo").read_text()

        declared = set(
            re.findall(r"^[a-zA-Z_][a-zA-Z0-9_ *]*\b(plegma_[a-zA-Z0-9_]+)\s*\(", header_text, flags=re.M)
        )
        implemented = set(
            re.findall(r"@export\s+(?:def|fn)\s+(plegma_[a-zA-Z0-9_]+)\s*\(", mojo_text)
        )
        self.assertGreater(len(declared), 15, f"unexpectedly few C API declarations: {declared}")

        missing_impl = sorted(declared - implemented)
        self.assertEqual(missing_impl, [], f"declared in capi/plegma.h but not exported in capi/plegma_capi.mojo: {missing_impl}")

        extra_impl = sorted(implemented - declared)
        self.assertEqual(extra_impl, [], f"exported in capi/plegma_capi.mojo but not declared in capi/plegma.h: {extra_impl}")


if __name__ == "__main__":
    unittest.main()
