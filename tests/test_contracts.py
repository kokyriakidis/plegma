"""Contract tests for plegma (python3 -I tests/test_contracts.py; standard library).

Checks:
- Every public symbol exported by plegma/__init__.mojo exists in its submodule and is
  documented or covered (in plegma/__init__.mojo docstring, README.md, or tests/*.mojo),
  and key high-level APIs are explicitly documented in README.md.
- Every CLI flag parsed in cli/options.mojo is documented in USAGE and README.md
  (flag contract, including bidirectional USAGE coverage).
- Every C API function declared in capi/plegma.h has a 1-to-1 @export in capi/plegma_capi.mojo.
- plegma_options struct layout and size agree across capi/plegma.h, capi/plegma_capi.mojo,
  capi/plegma.hpp, and python/plegma.py.
- Version strings agree across capi/plegma.h, plegma/version.mojo, pixi.toml, and pyproject.toml.
- capi/plegma.hpp wraps all core C API entry points.
- python/plegma.py exposes the public API in both top-level definitions and __all__.
"""

import ast
from pathlib import Path
import re
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]

KEY_README_APIS = (
    "consensus",
    "clustered_consensus",
    "phased_consensus",
    "poa",
    "on_reference",
    "HomopolymerModel",
    "write_gfa",
    "ConsensusScratch",
    "clustered_region",
    "phased_region",
)

# Output/diagnostic flags documented in USAGE (`plegma -h`), which README.md defers to via
# "`plegma -h` lists every option." Any other parsed flag missing from README.md fails.
README_DEFERRED_OUTPUT_FLAGS = frozenset({"-a", "-o", "-v"})

C_TYPE_SIZES = {
    "uint32_t": 4,
    "int32_t": 4,
    "float": 4,
}

C_TO_CTYPES = {
    "uint32_t": "c_uint32",
    "int32_t": "c_int32",
    "float": "c_float",
}


def _parse_init_exports(init_text: str):
    """Return list of (submodule_name, symbol_name) exported by plegma/__init__.mojo."""
    pairs = []
    for match in re.finditer(r"^from \.(\w+) import \((.*?)\)", init_text, flags=re.M | re.S):
        mod = match.group(1)
        for sym in re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\b", match.group(2)):
            pairs.append((mod, sym))
    for match in re.finditer(r"^from \.(\w+) import ([^\n(]+)$", init_text, flags=re.M):
        mod = match.group(1)
        for sym in re.findall(r"\b([A-Za-z_][A-Za-z0-9_]*)\b", match.group(2)):
            pairs.append((mod, sym))
    return pairs


def _parse_capi_declarations(header_text: str) -> set[str]:
    return set(
        re.findall(
            r"^[a-zA-Z_][a-zA-Z0-9_ *]*\b(plegma_[a-zA-Z0-9_]+)\s*\(",
            header_text,
            flags=re.M,
        )
    )


def _parse_plegma_options_fields(header_text: str) -> list[tuple[str, str]]:
    struct_match = re.search(
        r"typedef struct plegma_options \{(.*?)\} plegma_options;",
        header_text,
        flags=re.S,
    )
    if not struct_match:
        raise AssertionError("typedef struct plegma_options not found in capi/plegma.h")
    body = re.sub(r"/\*.*?\*/", "", struct_match.group(1), flags=re.S)
    body = re.sub(r"//[^\n]*", "", body)
    fields = []
    for raw_stmt in body.split(";"):
        stmt = raw_stmt.strip()
        if not stmt:
            continue
        m = re.fullmatch(r"([a-zA-Z_][a-zA-Z0-9_]*)\s+([a-zA-Z_][a-zA-Z0-9_]*)", stmt)
        if not m:
            raise AssertionError(f"unexpected plegma_options field declaration: {stmt!r}")
        fields.append((m.group(1), m.group(2)))
    return fields


class ContractsTest(unittest.TestCase):
    def test_init_exports_documented_and_covered(self):
        init_text = (ROOT / "plegma" / "__init__.mojo").read_text(encoding="utf-8")
        readme_text = (ROOT / "README.md").read_text(encoding="utf-8")

        doc_match = re.match(r'\s*"""(.*?)"""', init_text, flags=re.S)
        self.assertIsNotNone(doc_match, "module docstring missing in plegma/__init__.mojo")
        init_doc = doc_match.group(1)

        export_pairs = _parse_init_exports(init_text)
        exported_names = {sym for _, sym in export_pairs}
        self.assertGreaterEqual(
            len(exported_names), 50, f"unexpectedly few public exports: {len(exported_names)}"
        )

        # Every re-exported symbol must actually exist in its source submodule.
        missing_in_submodule = []
        mod_cache: dict[str, str] = {}
        for mod, sym in export_pairs:
            if mod not in mod_cache:
                mod_path = ROOT / "plegma" / f"{mod}.mojo"
                self.assertTrue(mod_path.is_file(), f"exported submodule missing: {mod_path}")
                mod_cache[mod] = mod_path.read_text(encoding="utf-8")
            if not re.search(rf"\b{re.escape(sym)}\b", mod_cache[mod]):
                missing_in_submodule.append(f"{mod}.{sym}")
        self.assertEqual(
            missing_in_submodule,
            [],
            f"symbols exported by plegma/__init__.mojo missing from submodules: {missing_in_submodule}",
        )

        # Every exported public symbol must be documented in __init__.mojo docstring / README.md
        # or covered in Mojo tests.
        mojo_tests_text = "\n".join(
            p.read_text(encoding="utf-8", errors="ignore") for p in (ROOT / "tests").rglob("*.mojo")
        )
        coverage_corpus = f"{init_doc}\n{readme_text}\n{mojo_tests_text}"
        uncovered = sorted(
            sym for sym in exported_names if not re.search(rf"\b{re.escape(sym)}\b", coverage_corpus)
        )
        self.assertEqual(
            uncovered,
            [],
            f"public symbols in plegma/__init__.mojo neither documented nor covered by tests: {uncovered}",
        )

        # Key high-level public APIs must be both exported and mentioned in README.md.
        for api in KEY_README_APIS:
            with self.subTest(api=api):
                self.assertIn(api, exported_names, f"{api} not exported by plegma/__init__.mojo")
                self.assertRegex(
                    readme_text,
                    rf"\b{re.escape(api)}\b",
                    f"{api} not mentioned in README.md",
                )

    def test_cli_flag_contract_usage_and_readme(self):
        options_text = (ROOT / "cli" / "options.mojo").read_text(encoding="utf-8")
        cli_text = (ROOT / "cli" / "plegma_cli.mojo").read_text(encoding="utf-8")
        readme_text = (ROOT / "README.md").read_text(encoding="utf-8")

        usage_match = re.search(r'comptime USAGE = """(.*?)"""', options_text, flags=re.S)
        self.assertIsNotNone(usage_match, "USAGE string not found in cli/options.mojo")
        usage = usage_match.group(1)

        # All `case "-x"` / `case "--flag"` in cli/options.mojo
        parsed_flags = set(re.findall(r'case "(-[A-Za-z0-9-]+)"', options_text))
        self.assertGreater(len(parsed_flags), 20, f"unexpectedly few parsed flags: {parsed_flags}")

        # All documented flags in USAGE lines like "    -m INT" or "    --batch INT"
        documented_in_usage = set(re.findall(r"^\s+(-{1,2}[A-Za-z0-9-]+)\b", usage, flags=re.M))
        undocumented_in_usage = sorted(parsed_flags - documented_in_usage)
        self.assertEqual(
            undocumented_in_usage,
            [],
            f"CLI flags parsed in cli/options.mojo but missing from USAGE: {undocumented_in_usage}",
        )

        # Bidirectional check: every flag in USAGE must be handled by options.mojo or plegma_cli.mojo.
        cli_special_flags = set(re.findall(r'== "(-{1,2}[A-Za-z0-9-]+)"', cli_text))
        self.assertIn("-h", cli_special_flags)
        self.assertIn("--help", cli_special_flags)
        self.assertIn("--version", cli_special_flags)
        stale_in_usage = sorted(documented_in_usage - (parsed_flags | cli_special_flags))
        self.assertEqual(
            stale_in_usage,
            [],
            f"CLI flags documented in USAGE but not parsed: {stale_in_usage}",
        )

        # README flag contract: every parsed flag must appear in README.md (except the narrow
        # allowlist of output/diagnostic flags deferred to `plegma -h`).
        missing_from_readme = sorted(
            flag
            for flag in parsed_flags
            if not re.search(rf"(?<![A-Za-z0-9-]){re.escape(flag)}(?![A-Za-z0-9-])", readme_text)
        )
        unexpected_missing = sorted(set(missing_from_readme) - README_DEFERRED_OUTPUT_FLAGS)
        self.assertEqual(
            unexpected_missing,
            [],
            f"CLI flags parsed in cli/options.mojo but missing from README.md: {unexpected_missing}",
        )
        for flag in ("-h", "--version"):
            self.assertRegex(
                readme_text,
                rf"(?<![A-Za-z0-9-]){re.escape(flag)}(?![A-Za-z0-9-])",
                f"{flag} not mentioned in README.md",
            )

    def test_capi_header_functions_implemented_in_mojo(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text(encoding="utf-8")
        mojo_text = (ROOT / "capi" / "plegma_capi.mojo").read_text(encoding="utf-8")

        declared = _parse_capi_declarations(header_text)
        implemented = set(
            re.findall(r"@export\s+(?:def|fn)\s+(plegma_[a-zA-Z0-9_]+)\s*\(", mojo_text)
        )
        self.assertGreaterEqual(len(declared), 25, f"unexpectedly few C API declarations: {declared}")

        missing_impl = sorted(declared - implemented)
        self.assertEqual(
            missing_impl,
            [],
            f"declared in capi/plegma.h but not exported in capi/plegma_capi.mojo: {missing_impl}",
        )

        extra_impl = sorted(implemented - declared)
        self.assertEqual(
            extra_impl,
            [],
            f"exported in capi/plegma_capi.mojo but not declared in capi/plegma.h: {extra_impl}",
        )

    def test_capi_options_struct_layout_and_size(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text(encoding="utf-8")
        mojo_text = (ROOT / "capi" / "plegma_capi.mojo").read_text(encoding="utf-8")
        hpp_text = (ROOT / "capi" / "plegma.hpp").read_text(encoding="utf-8")
        py_text = (ROOT / "python" / "plegma.py").read_text(encoding="utf-8")

        header_fields = _parse_plegma_options_fields(header_text)
        self.assertGreaterEqual(len(header_fields), 15)
        for c_type, field_name in header_fields:
            self.assertIn(
                c_type,
                C_TYPE_SIZES,
                f"unsupported type {c_type!r} for plegma_options.{field_name}",
            )
        expected_size = sum(C_TYPE_SIZES[c_type] for c_type, _ in header_fields)

        # capi/plegma_capi.mojo _OPTIONS_SIZE and _Field offsets
        size_match = re.search(r"comptime _OPTIONS_SIZE = (\d+)", mojo_text)
        self.assertIsNotNone(size_match, "_OPTIONS_SIZE not found in capi/plegma_capi.mojo")
        self.assertEqual(
            int(size_match.group(1)),
            expected_size,
            "capi/plegma_capi.mojo _OPTIONS_SIZE disagrees with capi/plegma.h plegma_options",
        )

        mojo_fields = [
            (name.lower(), int(offset))
            for name, offset in re.findall(r"comptime _([A-Z0-9_]+) = _Field\((\d+)\)", mojo_text)
        ]
        expected_mojo_fields = [
            (field_name, idx * 4) for idx, (_, field_name) in enumerate(header_fields)
        ]
        self.assertEqual(
            mojo_fields,
            expected_mojo_fields,
            "capi/plegma_capi.mojo _Field offsets/order disagree with capi/plegma.h plegma_options",
        )

        # capi/plegma.hpp static_assert(sizeof(plegma_options) == ...)
        hpp_size_match = re.search(
            r"static_assert\s*\(\s*sizeof\s*\(\s*plegma_options\s*\)\s*==\s*(\d+)",
            hpp_text,
        )
        self.assertIsNotNone(hpp_size_match, "sizeof(plegma_options) static_assert missing in capi/plegma.hpp")
        self.assertEqual(
            int(hpp_size_match.group(1)),
            expected_size,
            "capi/plegma.hpp static_assert sizeof(plegma_options) disagrees with capi/plegma.h",
        )

        # python/plegma.py _Options._fields_ parsed via AST (no shared library load required)
        tree = ast.parse(py_text)
        py_fields = None
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "_Options":
                for stmt in node.body:
                    if isinstance(stmt, ast.Assign):
                        for target in stmt.targets:
                            if isinstance(target, ast.Name) and target.id == "_fields_":
                                py_fields = []
                                for elt in stmt.value.elts:
                                    fname = ast.literal_eval(elt.elts[0])
                                    ctype_node = elt.elts[1]
                                    self.assertIsInstance(ctype_node, ast.Attribute)
                                    py_fields.append((fname, ctype_node.attr))
        self.assertIsNotNone(py_fields, "_Options._fields_ not found in python/plegma.py")
        expected_py_fields = [(fname, C_TO_CTYPES[ctype]) for ctype, fname in header_fields]
        self.assertEqual(
            py_fields,
            expected_py_fields,
            "python/plegma.py _Options._fields_ disagrees with capi/plegma.h plegma_options",
        )

    def test_version_consistency(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text(encoding="utf-8")
        version_mojo = (ROOT / "plegma" / "version.mojo").read_text(encoding="utf-8")
        pixi_data = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
        pyproject_data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))

        maj = re.search(r"#define\s+PLEGMA_VERSION_MAJOR\s+(\d+)", header_text)
        min_ = re.search(r"#define\s+PLEGMA_VERSION_MINOR\s+(\d+)", header_text)
        pat = re.search(r"#define\s+PLEGMA_VERSION_PATCH\s+(\d+)", header_text)
        self.assertTrue(maj and min_ and pat, "PLEGMA_VERSION_* macros missing from capi/plegma.h")
        header_ver = f"{maj.group(1)}.{min_.group(1)}.{pat.group(1)}"

        mojo_match = re.search(r'comptime VERSION = "([^"]+)"', version_mojo)
        self.assertIsNotNone(mojo_match, "VERSION not found in plegma/version.mojo")
        mojo_ver = mojo_match.group(1)

        pixi_ver = pixi_data["workspace"]["version"]
        pyproject_ver = pyproject_data["project"]["version"]

        versions = {
            "capi/plegma.h": header_ver,
            "plegma/version.mojo": mojo_ver,
            "pixi.toml": pixi_ver,
            "pyproject.toml": pyproject_ver,
        }
        for source, ver in versions.items():
            self.assertRegex(ver, r"^\d+\.\d+\.\d+$", f"non-semver version in {source}: {ver!r}")
        self.assertEqual(
            len(set(versions.values())),
            1,
            f"version mismatch across manifests/headers: {versions}",
        )

    def test_cpp_wrapper_covers_core_capi(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text(encoding="utf-8")
        hpp_text = (ROOT / "capi" / "plegma.hpp").read_text(encoding="utf-8")
        declared = _parse_capi_declarations(header_text)

        # Public C++ wrapper entry points expected in namespace plegma
        required_cpp_symbols = (
            "version",
            "Options",
            "Model",
            "Scratch",
            "Read",
            "Placement",
            "Clustering",
            "consensus",
            "clusteredConsensus",
            "phasedConsensus",
            "consensusBatch",
            "clusteredConsensusBatch",
            "phasedConsensusBatch",
            "msa",
            "gfa",
            "refMsa",
        )
        for sym in required_cpp_symbols:
            with self.subTest(cpp_symbol=sym):
                self.assertRegex(
                    hpp_text,
                    rf"\b{re.escape(sym)}\b",
                    f"C++ wrapper symbol {sym} missing from capi/plegma.hpp",
                )

        # Every C API function must either be called directly in capi/plegma.hpp or superseded by
        # its *_with_scratch / *_sized variant that capi/plegma.hpp calls.
        covered_by_variant = {
            "plegma_options_init": "plegma_options_init_sized",
            "plegma_consensus": "plegma_consensus_with_scratch",
            "plegma_clustered_consensus": "plegma_clustered_consensus_with_scratch",
            "plegma_phased_consensus": "plegma_phased_consensus_with_scratch",
            "plegma_msa": "plegma_msa_with_scratch",
            "plegma_gfa": "plegma_gfa_with_scratch",
        }
        unwrapped = []
        for fn in sorted(declared):
            target = covered_by_variant.get(fn, fn)
            if not re.search(rf"\b{re.escape(target)}\s*\(", hpp_text):
                unwrapped.append(fn)
        self.assertEqual(
            unwrapped,
            [],
            f"C API functions not wrapped in capi/plegma.hpp: {unwrapped}",
        )

    def test_python_bindings_public_surface(self):
        header_text = (ROOT / "capi" / "plegma.h").read_text(encoding="utf-8")
        py_text = (ROOT / "python" / "plegma.py").read_text(encoding="utf-8")
        tree = ast.parse(py_text)

        top_level_names = set()
        py_all = None
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                top_level_names.add(node.name)
            elif isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        top_level_names.add(target.id)
                        if target.id == "__all__":
                            py_all = ast.literal_eval(node.value)
                    elif isinstance(target, (ast.Tuple, ast.List)):
                        for elt in target.elts:
                            if isinstance(elt, ast.Name):
                                top_level_names.add(elt.id)

        self.assertIsInstance(py_all, list, "__all__ missing from python/plegma.py")
        all_set = set(py_all)

        # No dangling entries in __all__
        dangling = sorted(all_set - top_level_names)
        self.assertEqual(dangling, [], f"symbols in python/plegma.py __all__ not defined: {dangling}")

        required_public = (
            "consensus",
            "clustered_consensus",
            "phased_consensus",
            "msa",
            "gfa",
            "ref_msa",
            "Model",
            "Scratch",
            "Clustered",
            "Placement",
            "Error",
            "version",
            "consensus_batch",
            "clustered_consensus_batch",
            "phased_consensus_batch",
        )
        for sym in required_public:
            with self.subTest(python_symbol=sym):
                self.assertIn(sym, top_level_names, f"{sym} not defined in python/plegma.py")
                self.assertIn(sym, all_set, f"{sym} missing from __all__ in python/plegma.py")

        # Core C API entry points referenced in python/plegma.py (directly or via *_with_scratch)
        declared = _parse_capi_declarations(header_text)
        scratch_equiv = {
            "plegma_msa": "plegma_msa_with_scratch",
            "plegma_gfa": "plegma_gfa_with_scratch",
        }
        missing_capi_refs = [
            fn
            for fn in sorted(declared)
            if not re.search(rf"\b{re.escape(scratch_equiv.get(fn, fn))}\b", py_text)
        ]
        self.assertEqual(
            missing_capi_refs,
            [],
            f"C API functions not bound in python/plegma.py: {missing_capi_refs}",
        )


if __name__ == "__main__":
    unittest.main()
