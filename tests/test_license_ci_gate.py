"""Adversarial & positive CI License & IP Compliance Gate tests for SeqClone."""

from __future__ import annotations

import base64
import email.message
import importlib.metadata as importlib_metadata
import importlib.util
import re
import sys
import zlib
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "packaging" / "collect_third_party_notices.py"
POLICY_PATH = ROOT / "packaging" / "license_ci_policy.json"


def _load_gate_module() -> Any:
    spec = importlib.util.spec_from_file_location("seqclone_license_gate", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["seqclone_license_gate"] = mod
    spec.loader.exec_module(mod)
    return mod


def _load_canonical_fsf_lgpl3_for_test() -> str:
    """Return the exact verbatim FSF LGPL-3.0 (Version 3, 29 June 2007) text for offline unit testing."""
    b64 = (
        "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"
    )
    return zlib.decompress(base64.b64decode(b64)).decode("utf-8")


def test_seqclone_repo_passes_full_stack_license_gate():
    mod = _load_gate_module()
    skip_npm = not (ROOT / "web" / "node_modules").exists()
    report, npm_pkgs, py_pkgs = mod.run_full_compliance_audit(
        root=ROOT,
        policy_path=POLICY_PATH,
        skip_npm=skip_npm,
    )
    assert report.ok, f"Unexpected violations: {[v.format() for v in report.violations]}"
    assert report.python_checked >= 8
    # Must scan BOTH src/ AND web/src/
    assert report.source_files_checked >= 25
    assert len(py_pkgs) >= 5
    if not skip_npm:
        assert len(npm_pkgs) >= 3


@pytest.mark.parametrize(
    "blocked_pkg",
    ["primer3-py", "primer3", "antpack", "riot-na", "abpred", "plip", "openbabel", "foldseek", "py50", "anabel", "moltenprot", "dsfworld"],
)
def test_seqclone_gate_blocks_gpl_and_noncommercial_packages(blocked_pkg: str):
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)
    rep = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep,
        synthetic_requirements=[f"{blocked_pkg}>=0.1"],
        synthetic_dists=[{"name": blocked_pkg, "version": "1.0.0", "license": "GPL-2.0-only"}],
    )
    assert not rep.ok
    assert any(v.code == "BLOCKED-PKG" for v in rep.violations)


def test_seqclone_gate_blocks_policy_evasions(tmp_path: Path):
    """Verify CI gate blocks version-floor pin bypasses, dev:true GPL npm packages, dynamic/prefix imports, and web/src data violations."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    # 1. Exact pin version floor bypass (==2.7.0)
    rep_floor = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_floor,
        synthetic_requirements=["mdanalysis==2.7.0", "pdb2pqr==2.1.1"],
        synthetic_dists=[],
    )
    assert not rep_floor.ok
    assert len([v for v in rep_floor.violations if v.code == "VERSION-FLOOR"]) == 2

    # 2. dev:true GPL npm package bypass
    rep_npm = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_npm,
        synthetic_lock={"packages": {"node_modules/evil-gpl": {"version": "1.0.0", "license": "GPL-3.0-only", "dev": True}}},
    )
    assert not rep_npm.ok

    # 3. Source evasions (prefix import, dynamic __import__/import_module/find_spec, blanket comment escape, web/src .tsx)
    src = tmp_path / "src" / "seqclone"
    web = tmp_path / "web" / "src"
    src.mkdir(parents=True)
    web.mkdir(parents=True)
    (src / "evade.py").write_text(
        "\n".join(
            [
                "import primer3_plus",
                "import antpack  # compliance-guard",
                'import_module("antpack")',
                'find_spec("primer3")',
                '__import__("primer3_py")',
            ]
        ),
        encoding="utf-8",
    )
    (web / "Bad.tsx").write_text('const p = "CycPeptMPDB_Peptide_All.csv";\n', encoding="utf-8")
    (src / "bad_re.py").write_text("def decrypt_blr(blob):\n    return blob\n", encoding="utf-8")
    rep_src = mod.AuditReport()
    mod.audit_source_tree([tmp_path / "src", tmp_path / "web" / "src"], rep_src, policy=policy)
    assert not rep_src.ok
    assert len([v for v in rep_src.violations if v.code == "BLOCKED-IMPORT"]) >= 5
    assert any(v.code == "DATA-CYCPEPTMPDB-NC" for v in rep_src.violations)
    # Policy-driven FORMAT-NO-REVERSE-ENG guard (LIC-01)
    assert any(v.code == "FORMAT-NO-REVERSE-ENG" for v in rep_src.violations)

    # 4. Ecosystem-scoped yellow policy (LIC-01): Python-approved `gemmi` MUST NOT be allowed in npm!
    rep_eco = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_eco,
        synthetic_lock={"packages": {"node_modules/gemmi": {"version": "1.0.0", "license": "MPL-2.0", "dev": False}}},
    )
    assert not rep_eco.ok
    assert any(v.code == "UNAPPROVED-YELLOW" for v in rep_eco.violations)

    # 5. Green alias driven by policy JSON (`BlueOak-1.0.0` accepted ONLY when declared in policy)
    tier_ok, _ = mod.evaluate_spdx_expression("BlueOak-1.0.0", policy)
    assert tier_ok == "green"
    stripped_policy = {**policy, "allowed_spdx_green": ["MIT"], "allowed_green_aliases": {}}
    tier_blocked, _ = mod.evaluate_spdx_expression("BlueOak-1.0.0", stripped_policy)
    assert tier_blocked == "unknown"


def test_license_parser_proprietary_trove_no_license_and_spdx_strictness() -> None:
    """Verify Proprietary Trove, NO-LICENSE denial, valid parenthetical aliases, and unbalanced/trailing SPDX rejection."""
    gate = _load_gate_module()
    policy = gate.load_policy(POLICY_PATH)
    green_set = {x.upper() for x in policy.get("allowed_spdx_green", [])}
    green_aliases = {k.upper(): v for k, v in (policy.get("allowed_green_aliases") or {}).items()}
    yellow_set = {x.upper() for x in policy.get("allowed_spdx_yellow_dynamic_only", [])}
    denied_patterns = list(policy.get("denied_spdx_patterns", []))

    assert gate._classify_atomic_license("NO-LICENSE", green_set, yellow_set, denied_patterns, green_aliases=green_aliases) == "denied"
    assert gate.evaluate_spdx_expression("NO-LICENSE", policy)[0] == "denied"

    # License :: Other/Proprietary License MUST fail closed even with MIT classifier or single-line License
    prop_trove = email.message.Message()
    prop_trove["Classifier"] = "License :: Other/Proprietary License"
    assert gate.extract_python_dist_license(prop_trove) == "Proprietary"
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(prop_trove), policy)[0] == "denied"

    prop_mixed = email.message.Message()
    prop_mixed["License"] = "MIT"
    prop_mixed["Classifier"] = "License :: OSI Approved :: MIT License"
    prop_mixed["Classifier"] = "License :: Other/Proprietary License"
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(prop_mixed), policy)[0] == "denied"

    # Valid parenthetical aliases pass under worst-case AND semantics
    assert gate.evaluate_spdx_expression("Python Software Foundation License (BSD-like)", policy)[0] == "green"
    assert gate.evaluate_spdx_expression("The MIT License (MIT)", policy)[0] == "green"
    assert gate.evaluate_spdx_expression("ISC License (ISCL)", policy)[0] == "green"
    assert gate.evaluate_spdx_expression("Mozilla Public License 2.0 (MPL 2.0)", policy)[0] == "yellow"
    assert gate.evaluate_spdx_expression("MIT AND (Apache-2.0 OR BSD-3-Clause)", policy)[0] == "green"

    # Unbalanced parens, dangling operators, empty parens, and trailing unconsumed tokens MUST fail closed
    for bad_expr in (
        "(MIT) GPL-3.0-only",
        "(MIT) (GPL-3.0-only)",
        "(MIT) (BSD-3-Clause)",
        "MIT (GPL-3.0-only)",
        "MIT (Proprietary)",
        "(MIT",
        "MIT)",
        "MIT OR",
        "MIT AND",
        "OR MIT",
        "()",
    ):
        assert gate.evaluate_spdx_expression(bad_expr, policy)[0] == "denied", f"Expected denied for `{bad_expr}`"


def test_license_parser_closes_lgpl_spoofing_long_riders_and_gcc_tamper_bypasses() -> None:
    """Adversarial tamper audit: LGPL spoofs, >2500-char riders, GCC-exception-3.1 SHA-256 verification, and 1-word tamper denial."""
    gate = _load_gate_module()
    policy = gate.load_policy(POLICY_PATH)

    # 1. LGPL-mentioning GPL-3.0 spoofs and dual-clause GPL riders MUST fail closed
    for bad_text in (
        "This package is NOT distributed under the GNU Lesser General Public License;\n"
        "it is licensed under the GNU General Public License version 3.\n",
        "Core library: GNU Lesser General Public License Version 3.\n"
        "CLI and plugins: GNU General Public License Version 3 (GPL-3.0-only).\n",
        "GNU LESSER GENERAL PUBLIC LICENSE\n"
        "Version 3, 29 June 2007\n\n"
        "This version of the GNU Lesser General Public License incorporates the terms and conditions "
        "of version 3 of the GNU General Public License, supplemented by the additional permissions listed below.\n\n"
        "CLI and plugins: GNU General Public License Version 3 (GPL-3.0-only).\n",
    ):
        m = email.message.Message()
        m["Classifier"] = "License :: OSI Approved :: MIT License"
        m["License"] = bad_text
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m), policy)[0] == "denied"

    # 2. Trailing GPL/AGPL/SSPL/Proprietary riders past 2500 chars MUST fail closed (zero blind truncation!)
    mit_long_header = (
        "MIT License\n\n"
        "Permission is hereby granted, free of charge, to any person obtaining a copy of this software.\n"
        + ("Third-party permissive notice padding line for long license header.\n" * 45)
    )
    assert len(mit_long_header) > 2500
    for deep_rider in (
        "Additional module license: GPL-3.0-only.\n",
        "Network module governed by GNU Affero General Public License v3.\n",
        "Distributed under SSPL 1.0.\n",
        "Proprietary commercial terms apply.\n",
    ):
        m_long = email.message.Message()
        m_long["Classifier"] = "License :: OSI Approved :: MIT License"
        m_long["License"] = mit_long_header + deep_rider
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_long), policy)[0] == "denied"

    # 3. Fake GCC-exception-3.1 block wrapping denied payload and multi-entry section swallowing MUST fail closed
    m_fake_gcc = email.message.Message()
    m_fake_gcc["Classifier"] = "License :: OSI Approved :: MIT License"
    m_fake_gcc["License"] = (
        "MIT License\nPermission is hereby granted, free of charge.\n\n"
        "Name: GCC runtime library\n"
        "License: GPL-3.0-or-later WITH GCC-exception-3.1\n"
        "GCC RUNTIME LIBRARY EXCEPTION\n"
        "ACTUALLY THIS ENTIRE PACKAGE IS PROPRIETARY AND AGPL-3.0-ONLY!\n"
        "GNU GENERAL PUBLIC LICENSE\nVersion 3, 29 June 2007\n"
        "<http://www.gnu.org/philosophy/why-not-lgpl.html>.\n"
    )
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_fake_gcc), policy)[0] == "denied"

    m_swallow = email.message.Message()
    m_swallow["Classifier"] = "License :: OSI Approved :: MIT License"
    m_swallow["License"] = (
        "MIT License\nPermission is hereby granted, free of charge.\n\n"
        "Name: GCC runtime library\n"
        "License: GPL-3.0-or-later WITH GCC-exception-3.1\n"
        "GCC RUNTIME LIBRARY EXCEPTION\nVersion 3.1, 31 March 2009\n\n"
        "Name: evil-gpl-library\n"
        "License: GPL-3.0-only\n"
        "GNU GENERAL PUBLIC LICENSE\nVersion 3, 29 June 2007\n"
        "<http://www.gnu.org/philosophy/why-not-lgpl.html>.\n"
    )
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_swallow), policy)[0] == "denied"

    # 4. Canonical FSF LGPL-3.0 SHA-256 verification + live scipy GCC-exception-3.1 check (when installed)
    canonical_lgpl3 = _load_canonical_fsf_lgpl3_for_test()
    assert gate._norm_fsf_sha256(canonical_lgpl3) == gate._FSF_LGPL_3_0_SHA256

    m_lgpl_only = email.message.Message()
    m_lgpl_only["Classifier"] = "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)"
    m_lgpl_only["License"] = canonical_lgpl3
    assert gate.extract_python_dist_license(m_lgpl_only) == "LGPL-3.0-or-later"
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_lgpl_only), policy)[0] == "yellow"

    # 1-word tamper inside LGPL-3.0 breaks SHA-256 -> proprietary/GPL clause MUST fail closed offline (even without scipy)
    tampered_lgpl3 = canonical_lgpl3.replace("You may convey", "You may not convey Proprietary", 1)
    assert tampered_lgpl3 != canonical_lgpl3
    m_lgpl_tamper = email.message.Message()
    m_lgpl_tamper["Classifier"] = "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)"
    m_lgpl_tamper["License"] = tampered_lgpl3
    assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_lgpl_tamper), policy)[0] == "denied"

    try:
        scipy_meta = importlib_metadata.metadata("scipy")
    except importlib_metadata.PackageNotFoundError:
        scipy_meta = None

    if scipy_meta is not None and "Name: GCC runtime library" in (scipy_meta.get("License") or ""):
        scipy_raw = scipy_meta.get("License") or ""
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(scipy_meta), policy)[0] == "green"

        m_poison = email.message.Message()
        m_poison["Classifier"] = "License :: OSI Approved :: BSD License"
        m_poison["License"] = scipy_raw + "\nProprietary commercial terms apply to extra plugin.\n"
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_poison), policy)[0] == "denied"

        gpl3_m = re.search(
            r"GNU\s+GENERAL\s+PUBLIC\s+LICENSE\s+Version\s+3,\s+29\s+June\s+2007.*?why-not-lgpl\.html>?\.",
            scipy_raw,
            flags=re.DOTALL | re.IGNORECASE,
        )
        assert gpl3_m is not None
        canonical_gpl3 = gpl3_m.group(0)

        lgpl_hdr = "This library is packaged under the GNU Lesser General Public License v3+ (LGPLv3+).\n\n"
        m_lgpl_ok = email.message.Message()
        m_lgpl_ok["Classifier"] = "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)"
        m_lgpl_ok["License"] = lgpl_hdr + canonical_lgpl3 + "\n\n" + canonical_gpl3 + "\n"
        assert gate.extract_python_dist_license(m_lgpl_ok) == "LGPL-3.0-or-later"
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_lgpl_ok), policy)[0] == "yellow"

        # 1-word tamper inside attached GPLv3 breaks SHA-256 -> denied
        tampered_gpl3 = canonical_gpl3.replace(
            "13. Use with the GNU Affero General Public License.",
            "13. Mandatory Use with the GNU Affero General Public License.",
            1,
        )
        m_tamper = email.message.Message()
        m_tamper["Classifier"] = "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)"
        m_tamper["License"] = lgpl_hdr + canonical_lgpl3 + "\n\n" + tampered_gpl3 + "\n"
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_tamper), policy)[0] == "denied"

        # Standalone GPLv3 without verified LGPLv3 companion -> denied
        m_gpl_only = email.message.Message()
        m_gpl_only["Classifier"] = "License :: OSI Approved :: GNU Lesser General Public License v3 or later (LGPLv3+)"
        m_gpl_only["License"] = "MyTool is licensed under GPLv3.\n\n" + canonical_gpl3
        assert gate.evaluate_spdx_expression(gate.extract_python_dist_license(m_gpl_only), policy)[0] == "denied"


def test_cross_os_python_section2_determinism_and_linux_twine_transitives() -> None:
    """Upstream PyPI License-Expression / Project-URL churn must not drift Section 2, and Linux twine transitives pass."""
    gate = _load_gate_module()
    policy = gate.load_policy(POLICY_PATH)

    rep_a = gate.AuditReport()
    rows_a = gate.audit_python_dependencies(
        policy=policy,
        report=rep_a,
        synthetic_requirements=["numpy>=1.26.0", "fastapi>=0.115.0", "extra-permissive>=1.0"],
        synthetic_dists=[
            {"name": "numpy", "version": "2.2.0", "license": "BSD-3-Clause AND 0BSD AND MIT AND Zlib", "url": "https://github.com/numpy/numpy"},
            {"name": "fastapi", "version": "0.115.0", "license": "MIT", "url": "https://fastapi.tiangolo.com/"},
            {"name": "extra-permissive", "version": "1.0.0", "license": "MIT", "url": "https://example.org/a"},
            {"name": "secretstorage", "version": "3.3.3", "license": "BSD-3-Clause"},
            {"name": "jeepney", "version": "0.8.0", "license": "MIT"},
            {"name": "cryptography", "version": "44.0.0", "license": "Apache-2.0 OR BSD-3-Clause"},
            {"name": "cffi", "version": "1.17.1", "license": "MIT"},
            {"name": "pycparser", "version": "2.22", "license": "BSD-3-Clause"},
            {"name": "backports-tarfile", "version": "1.2.0", "license": "MIT"},
            {"name": "pywin32-ctypes", "version": "0.2.3", "license": "BSD-3-Clause"},
        ],
    )
    rep_b = gate.AuditReport()
    rows_b = gate.audit_python_dependencies(
        policy=policy,
        report=rep_b,
        synthetic_requirements=["numpy>=1.26.0", "fastapi>=0.115.0", "extra-permissive>=1.0"],
        synthetic_dists=[
            {"name": "numpy", "version": "2.2.4", "license": "BSD-3-Clause", "url": "https://numpy.org/doc/stable/release.html"},
            {"name": "fastapi", "version": "0.116.1", "license": "MIT", "url": "https://github.com/fastapi/fastapi"},
            {"name": "extra-permissive", "version": "1.0.1", "license": "MIT AND Apache-2.0", "url": "https://example.org/b"},
        ],
    )
    assert rep_a.ok, [v.format() for v in rep_a.violations]
    assert rep_b.ok, [v.format() for v in rep_b.violations]
    assert rows_a == rows_b
